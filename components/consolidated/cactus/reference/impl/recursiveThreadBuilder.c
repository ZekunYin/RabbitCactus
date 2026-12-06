/*
 * recursiveFileBuilder.c
 *
 *  Created on: 16 Mar 2012
 *      Author: benedictpaten
 */

#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

#include "cactus.h"
#include "sonLib.h"
#include "recursiveThreadBuilder.h"

#define RH_NUM_SHARDS 256

typedef struct {
    stHash *map;
#if defined(_OPENMP)
    omp_lock_t lock;
#endif
    char pad[64];
} RhShard;

struct _recordHolder {
    RhShard shards[RH_NUM_SHARDS];
};

static inline uint32_t rhShardIndex(Name name) {
    uint64_t h = (uint64_t)name * 0x9E3779B97F4A7C15ULL;
    h ^= h >> 33;
    return (uint32_t)(h & (RH_NUM_SHARDS - 1));
}

RecordHolder *recordHolder_construct() {
    RecordHolder *rh = st_calloc(1, sizeof(RecordHolder));
    for (int s = 0; s < RH_NUM_SHARDS; s++) {
        rh->shards[s].map = stHash_construct2(NULL, free);
#if defined(_OPENMP)
        omp_init_lock(&(rh->shards[s].lock));
#endif
    }
    return rh;
}

void recordHolder_destruct(RecordHolder *rh) {
    for (int s = 0; s < RH_NUM_SHARDS; s++) {
        stHash_destruct(rh->shards[s].map);
#if defined(_OPENMP)
        omp_destroy_lock(&(rh->shards[s].lock));
#endif
    }
    free(rh);
}

int64_t recordHolder_size(RecordHolder *rh) {
    int64_t total = 0;
    for (int s = 0; s < RH_NUM_SHARDS; s++) {
        total += stHash_size(rh->shards[s].map);
    }
    return total;
}

static void recordHolder_add(RecordHolder *rh, Name name, char *string) {
    RhShard *sh = &rh->shards[rhShardIndex(name)];
#if defined(_OPENMP)
    omp_set_lock(&(sh->lock));
#endif
    assert(stHash_search(sh->map, (void *)name) == NULL);
    stHash_insert(sh->map, (void *)name, string);
#if defined(_OPENMP)
    omp_unset_lock(&(sh->lock));
#endif
}

static char *recordHolder_remove(RecordHolder *rh, Name name) {
    RhShard *sh = &rh->shards[rhShardIndex(name)];
#if defined(_OPENMP)
    omp_set_lock(&(sh->lock));
#endif
    char *string = stHash_remove(sh->map, (void *)name);
#if defined(_OPENMP)
    omp_unset_lock(&(sh->lock));
#endif
    return string;
}

char *recordHolder_take(RecordHolder *rh, Name name) {
    return recordHolder_remove(rh, name);
}

void recordHolder_transferAll(RecordHolder *rhToAddTo, RecordHolder *rhToAdd) {
    for (int s = 0; s < RH_NUM_SHARDS; s++) {
        stHash *src = rhToAdd->shards[s].map;
        if (stHash_size(src) > 0) {
            stHashIterator *it = stHash_getIterator(src);
            void *name;
            while ((name = stHash_getNext(it)) != NULL) {
                char *string = stHash_remove(src, name);
                assert(string != NULL);
                recordHolder_add(rhToAddTo, (Name)name, string);
            }
            stHash_destructIterator(it);
        }
    }
    assert(recordHolder_size(rhToAdd) == 0);
    recordHolder_destruct(rhToAdd);
}

static void cacheNonNestedRecords(RecordHolder *rh, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
        char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    /*
     * Caches the set of terminal adjacency and segment records present in the threads.
     */
    for (int64_t i = 0; i < stList_length(caps); i++) {
        Cap *cap = stList_get(caps, i);
        //int64_t recordSize;
        while (1) {
            Cap *adjacentCap = cap_getAdjacency(cap);
            assert(adjacentCap != NULL);
            Group *group = end_getGroup(cap_getEnd(cap));
            assert(group != NULL);
            if (group_isLeaf(group)) { //Record must not be in the database already
                recordHolder_add(rh, cap_getName(cap), terminalAdjacencyWriteFn(cap, extraArg));
            }
            if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
                break;
            }
            Segment *segment = cap_getSegment(adjacentCap);
            recordHolder_add(rh, segment_getName(segment), segmentWriteFn(segment, extraArg));
        }
    }
}

static stList *getNestedRecordNames(stList *caps) {
    /*
     * Gets the names of non-terminal adjacencies as a list of cap names.
     */
    stList *getRequests = stList_construct3(0, free);
    for (int64_t i = 0; i < stList_length(caps); i++) {
        Cap *cap = stList_get(caps, i);
        while (1) {
            Cap *adjacentCap = cap_getAdjacency(cap);
            assert(adjacentCap != NULL);
            Group *group = end_getGroup(cap_getEnd(cap));
            assert(group != NULL);
            if (!group_isLeaf(group)) { //Record must be in the database already
                int64_t *j = st_malloc(sizeof(int64_t));
                j[0] = cap_getName(cap);
                stList_append(getRequests, j);
            }
            if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
                break;
            }
        }
    }
    return getRequests;
}

static void cacheNestedRecords(stKVDatabase *database, RecordHolder *rh, stList *caps) {
    /*
     * Caches all the non-terminal adjacencies by retrieving them from the database.
     */
    stList *getRequests = getNestedRecordNames(caps);
    if (stList_length(caps) > 10000) {
        st_logCritical("Going to request %" PRIi64 " records from the database: %" PRIi64 "\n", stList_length(caps));
    }
    //Do the retrieval of the records
    stList *records = NULL;
    stTry {
            records = stKVDatabase_bulkGetRecords(database, getRequests);
        }stCatch(except)
            {
                stThrowNewCause(except, ST_KV_DATABASE_EXCEPTION_ID,
                        "An unknown database error occurred when we tried to bulk get records from the database");
            }stTryEnd;
    assert(records != NULL);
    assert(stList_length(records) == stList_length(getRequests));
    //Now cache the resulting records
    while (stList_length(records) > 0) {
        stKVDatabaseBulkResult *result = stList_pop(records);
        int64_t *recordName = stList_pop(getRequests);
        int64_t recordSize;
        void *record = stKVDatabaseBulkResult_getRecord(result, &recordSize);
        assert(record != NULL);
        recordHolder_add(rh, *recordName, stString_copy(record));
        stKVDatabaseBulkResult_destruct(result); //Cleanup the memory as we go.
        free(recordName);
    }
    assert(stList_length(getRequests) == 0);
    stList_destruct(getRequests);
    stList_destruct(records);
}

static RecordHolder *cacheRecords(stKVDatabase *database, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
        char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    /*
     * Cache all the elements needed to construct the set of threads.
     */
    RecordHolder *rh = recordHolder_construct(); //stCache_construct();
    cacheNestedRecords(database, rh, caps);
    cacheNonNestedRecords(rh, caps, segmentWriteFn, terminalAdjacencyWriteFn, extraArg);
    return rh;
}

static void deleteNestedRecords(stKVDatabase *database, stList *caps) {
    /*
     * Removes the non-terminal adjacencies from the database.
     */
    stList *deleteRequests = getNestedRecordNames(caps);
    for (int64_t i = 0; i < stList_length(deleteRequests); i++) {
        int64_t *record = stList_get(deleteRequests, i);
        stList_set(deleteRequests, i, stIntTuple_construct1( record[0])); //Hack
        free(record);
    }
    stList_setDestructor(deleteRequests, (void(*)(void *)) stIntTuple_destruct);
    //Do the deletion of the records
    stTry {
            stKVDatabase_bulkRemoveRecords(database, deleteRequests);
        }stCatch(except)
            {
                stThrowNewCause(except, ST_KV_DATABASE_EXCEPTION_ID,
                        "An unknown database error occurred when we tried to bulk remove records from the database");
            }stTryEnd;
    stList_destruct(deleteRequests);
}

static char *getThread(RecordHolder *rh, Cap *startCap, bool deleteUsedRecords) {
    /*
     * Iterate through, first calculating the length of the final record, then concatenating the results.
     */
    (void)deleteUsedRecords;
    Cap *cap = startCap;
    char *stackPtrs[64];
    size_t stackLens[64];
    char **ptrs = stackPtrs;
    size_t *lens = stackLens;
    size_t count = 0, capItems = 64, totalLen = 0;

    while (1) {
        char *s = recordHolder_remove(rh, cap_getName(cap));
        assert(s != NULL);
        size_t sl = strlen(s);
        if (count == capItems) {
            capItems *= 2;
            if (ptrs == stackPtrs) {
                ptrs = st_malloc(capItems * sizeof(char *));
                lens = st_malloc(capItems * sizeof(size_t));
                memcpy(ptrs, stackPtrs, count * sizeof(char *));
                memcpy(lens, stackLens, count * sizeof(size_t));
            } else {
                ptrs = st_realloc(ptrs, capItems * sizeof(char *));
                lens = st_realloc(lens, capItems * sizeof(size_t));
            }
        }
        ptrs[count] = s;
        lens[count] = sl;
        totalLen += sl;
        count++;

        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
            break;
        }
        s = recordHolder_remove(rh, segment_getName(cap_getSegment(adjacentCap)));
        assert(s != NULL);
        sl = strlen(s);
        if (count == capItems) {
            capItems *= 2;
            if (ptrs == stackPtrs) {
                ptrs = st_malloc(capItems * sizeof(char *));
                lens = st_malloc(capItems * sizeof(size_t));
                memcpy(ptrs, stackPtrs, count * sizeof(char *));
                memcpy(lens, stackLens, count * sizeof(size_t));
            } else {
                ptrs = st_realloc(ptrs, capItems * sizeof(char *));
                lens = st_realloc(lens, capItems * sizeof(size_t));
            }
        }
        ptrs[count] = s;
        lens[count] = sl;
        totalLen += sl;
        count++;
    }

    char *out = st_malloc(totalLen + 1);
    char *dst = out;
    for (size_t i = 0; i < count; i++) {
        if (lens[i] > 0) {
            memcpy(dst, ptrs[i], lens[i]);
            dst += lens[i];
        }
        free(ptrs[i]);
    }
    *dst = '\0';
    if (ptrs != stackPtrs) {
        free(ptrs);
        free(lens);
    }
    return out;
}

void buildRecursiveThreads(stKVDatabase *database, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
                           char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    //Cache records
    RecordHolder *rh = cacheRecords(database, caps, segmentWriteFn, terminalAdjacencyWriteFn, extraArg);

    //Build new threads
    stList *records = stList_construct3(stList_length(caps), (void(*)(void *)) stKVDatabaseBulkRequest_destruct);
    for (int64_t i = 0; i < stList_length(caps); i++) {
        Cap *cap = stList_get(caps, i);
        char *string = getThread(rh, cap, 0);
        assert(string != NULL);
        stList_set(records, i, stKVDatabaseBulkRequest_constructInsertRequest(cap_getName(cap),
                                                                              string, sizeof(char)*(strlen(string)+1)));
        free(string);
    }

    //Delete old records and insert new records
    deleteNestedRecords(database, caps);
    stTry {
            stKVDatabase_bulkSetRecords(database, records);
        }stCatch(except)
            {
                stThrowNewCause(except, ST_KV_DATABASE_EXCEPTION_ID,
                        "An unknown database error occurred when we tried to bulk insert records from the database");
            }stTryEnd;

    //Cleanup
    recordHolder_destruct(rh);
    stList_destruct(records);
}

stList *buildRecursiveThreadsInListP(RecordHolder *rh, stList *caps, bool deleteUsedRecords) {
    //Build new threads
    stList *threadStrings = stList_construct3(stList_length(caps), free);
    for (int64_t i = 0; i < stList_length(caps); i++) {
        Cap *cap = stList_get(caps, i);
        stList_set(threadStrings, i, getThread(rh, cap, deleteUsedRecords));
    }
    return threadStrings;
}

stList *buildRecursiveThreadsInList(stKVDatabase *database, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
        char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    //Cache records
    RecordHolder *rh = cacheRecords(database, caps, segmentWriteFn, terminalAdjacencyWriteFn, extraArg);
    stList *threadStrings = buildRecursiveThreadsInListP(rh, caps, 0);
    recordHolder_destruct(rh);
    return threadStrings;
}

static char *buildSingleThreadDirectNoDb(RecordHolder *rh, Cap *startCap,
        char *(*segmentWriteFn)(Segment *, void *),
        char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    Cap *cap = startCap;
    char *stackPtrs[64];
    size_t stackLens[64];
    char **ptrs = stackPtrs;
    size_t *lens = stackLens;
    size_t count = 0, capItems = 64, totalLen = 0;

    while (1) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        Group *group = end_getGroup(cap_getEnd(cap));
        assert(group != NULL);
        char *s = group_isLeaf(group)
                ? terminalAdjacencyWriteFn(cap, extraArg)
                : recordHolder_remove(rh, cap_getName(cap));
        assert(s != NULL);
        size_t sl = strlen(s);
        if (count == capItems) {
            capItems *= 2;
            if (ptrs == stackPtrs) {
                ptrs = st_malloc(capItems * sizeof(char *));
                lens = st_malloc(capItems * sizeof(size_t));
                memcpy(ptrs, stackPtrs, count * sizeof(char *));
                memcpy(lens, stackLens, count * sizeof(size_t));
            } else {
                ptrs = st_realloc(ptrs, capItems * sizeof(char *));
                lens = st_realloc(lens, capItems * sizeof(size_t));
            }
        }
        ptrs[count] = s;
        lens[count] = sl;
        totalLen += sl;
        count++;

        if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
            break;
        }
        s = segmentWriteFn(cap_getSegment(adjacentCap), extraArg);
        assert(s != NULL);
        sl = strlen(s);
        if (count == capItems) {
            capItems *= 2;
            if (ptrs == stackPtrs) {
                ptrs = st_malloc(capItems * sizeof(char *));
                lens = st_malloc(capItems * sizeof(size_t));
                memcpy(ptrs, stackPtrs, count * sizeof(char *));
                memcpy(lens, stackLens, count * sizeof(size_t));
            } else {
                ptrs = st_realloc(ptrs, capItems * sizeof(char *));
                lens = st_realloc(lens, capItems * sizeof(size_t));
            }
        }
        ptrs[count] = s;
        lens[count] = sl;
        totalLen += sl;
        count++;
    }

    char *out = st_malloc(totalLen + 1);
    char *dst = out;
    for (size_t i = 0; i < count; i++) {
        if (lens[i] > 0) {
            memcpy(dst, ptrs[i], lens[i]);
            dst += lens[i];
        }
        free(ptrs[i]);
    }
    *dst = '\0';
    if (ptrs != stackPtrs) {
        free(ptrs);
        free(lens);
    }
    return out;
}

void buildRecursiveThreadsNoDb(RecordHolder *rh, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
                               char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    int64_t nCaps = stList_length(caps);
    if (nCaps == 0) {
        return;
    }
    char *stackOut[32];
    char **built = (nCaps <= 32) ? stackOut : st_malloc((size_t)nCaps * sizeof(char *));
    for (int64_t i = 0; i < nCaps; i++) {
        Cap *cap = stList_get(caps, i);
        built[i] = buildSingleThreadDirectNoDb(rh, cap, segmentWriteFn, terminalAdjacencyWriteFn, extraArg);
    }
    for (int64_t i = 0; i < nCaps; i++) {
        Cap *cap = stList_get(caps, i);
        recordHolder_add(rh, cap_getName(cap), built[i]);
    }
    if (built != stackOut) {
        free(built);
    }
}

stList *buildRecursiveThreadsInListNoDb(RecordHolder *rh, stList *caps, char *(*segmentWriteFn)(Segment *, void *),
                                        char *(*terminalAdjacencyWriteFn)(Cap *, void *), void *extraArg) {
    int64_t nCaps = stList_length(caps);
    stList *threadStrings = stList_construct3(nCaps, free);
    for (int64_t i = 0; i < nCaps; i++) {
        Cap *cap = stList_get(caps, i);
        stList_set(threadStrings, i, buildSingleThreadDirectNoDb(rh, cap, segmentWriteFn, terminalAdjacencyWriteFn, extraArg));
    }
    return threadStrings;
}


