/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "cactusGlobalsPrivate.h"
#include <stdio.h>
#include <unistd.h>
#include <math.h>
#include <time.h>

// OpenMP
#if defined(_OPENMP)
#include <omp.h>
#endif

/*
 * Functions on meta sequences.
 */

void cactusDisk_addSequence(CactusDisk *cactusDisk, Sequence *sequence) {
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    assert(stSortedSet_search(cactusDisk->sequences, sequence) == NULL);
    stSortedSet_insert(cactusDisk->sequences, sequence);
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
}

void cactusDisk_removeSequence(CactusDisk *cactusDisk, Sequence *sequence) {
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    assert(stSortedSet_search(cactusDisk->sequences, sequence) != NULL);
    stSortedSet_remove(cactusDisk->sequences, sequence);
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
}

/*
 * Functions for strings
 *
 * Sequence is held two bases to the byte rather than one. Every sequence reaching this point is
 * drawn from {A,C,G,T,N} in either case: cactus_sanitizeFastaHeaders folds the IUPAC ambiguity
 * codes to N and rejects anything else, and the ancestral base caller in blockMLString.c emits the
 * same alphabet. Ten symbols fit in a nibble with room to spare, so a genome costs half of what it
 * used to, for the whole life of the process.
 */

// Code 0 means "not a base we can store", so an unexpected character is caught rather than
// silently read back as an A.
static const uint8_t cactusDisk_baseToCode[256] = {
    ['A'] = 1, ['C'] = 2, ['G'] = 3, ['T'] = 4, ['N'] = 5,
    ['a'] = 6, ['c'] = 7, ['g'] = 8, ['t'] = 9, ['n'] = 10
};

static const char cactusDisk_codeToBase[16] = {
    0, 'A', 'C', 'G', 'T', 'N', 'a', 'c', 'g', 't', 'n', 0, 0, 0, 0, 0
};

static const char cactusDisk_codeToCompBase[16] = {
    0, 'T', 'G', 'C', 'A', 'N', 't', 'g', 'c', 'a', 'n', 0, 0, 0, 0, 0
};

static const uint8_t cactusDisk_codeToCompCode[16] = {
    0, 4, 3, 2, 1, 5, 9, 8, 7, 6, 10, 0, 0, 0, 0, 0
};

typedef struct _packedString {
    int64_t length;
    uint8_t bases[]; // Base i is in the low nibble of bases[i/2] if i is even, the high nibble if odd
} PackedString;

void *cactusDisk_packStringRaw(const char *string, int64_t length) {
    assert(length >= 0);
    PackedString *packedString = st_malloc(sizeof(PackedString) + (size_t)((length + 1) / 2));
    packedString->length = length;
    uint8_t *dst = packedString->bases;
    int64_t pairs = length >> 1;
#if defined(_OPENMP)
    if (pairs >= 1048576 && !omp_in_parallel()) {
#pragma omp parallel for schedule(static)
        for (int64_t p = 0; p < pairs; p++) {
            uint8_t c0 = cactusDisk_baseToCode[(unsigned char)string[2 * p]];
            uint8_t c1 = cactusDisk_baseToCode[(unsigned char)string[2 * p + 1]];
            if (__builtin_expect((c0 == 0) | (c1 == 0), 0)) {
                int64_t badIdx = (c0 == 0) ? (2 * p) : (2 * p + 1);
                st_errAbort("Sequence contains '%c' (0x%02x) at position %" PRIi64 ", but only A, C, G, T "
                            "and N, in either case, can be stored",
                            string[badIdx], (unsigned char)string[badIdx], badIdx);
            }
            dst[p] = (uint8_t)(c0 | (c1 << 4));
        }
    } else
#endif
    {
        for (int64_t p = 0; p < pairs; p++) {
            uint8_t c0 = cactusDisk_baseToCode[(unsigned char)string[2 * p]];
            uint8_t c1 = cactusDisk_baseToCode[(unsigned char)string[2 * p + 1]];
            if (__builtin_expect((c0 == 0) | (c1 == 0), 0)) {
                int64_t badIdx = (c0 == 0) ? (2 * p) : (2 * p + 1);
                st_errAbort("Sequence contains '%c' (0x%02x) at position %" PRIi64 ", but only A, C, G, T "
                            "and N, in either case, can be stored",
                            string[badIdx], (unsigned char)string[badIdx], badIdx);
            }
            dst[p] = (uint8_t)(c0 | (c1 << 4));
        }
    }
    if ((length & 1) != 0) {
        int64_t last = length - 1;
        uint8_t c0 = cactusDisk_baseToCode[(unsigned char)string[last]];
        if (__builtin_expect(c0 == 0, 0)) {
            st_errAbort("Sequence contains '%c' (0x%02x) at position %" PRIi64 ", but only A, C, G, T "
                        "and N, in either case, can be stored",
                        string[last], (unsigned char)string[last], last);
        }
        dst[pairs] = c0;
    }
    return packedString;
}

void *cactusDisk_packFastaSlice(const char *raw, int64_t rawLen, int64_t *outLength) {
#if defined(_OPENMP)
    if (rawLen >= (4 << 20) && !omp_in_parallel()) {
        int nThreads = omp_get_max_threads();
        if (nThreads > 1) {
            int64_t *counts = st_calloc((size_t)(nThreads + 1), sizeof(int64_t));
            int64_t chunk = (rawLen + nThreads - 1) / nThreads;
#pragma omp parallel for schedule(static)
            for (int t = 0; t < nThreads; t++) {
                int64_t s = (int64_t)t * chunk;
                int64_t e = s + chunk;
                if (e > rawLen) e = rawLen;
                int64_t cnt = 0;
                for (int64_t i = s; i < e; i++) {
                    unsigned char c = (unsigned char)raw[i];
                    if (c != '\n' && c != ' ' && c != '\t') {
                        cnt++;
                    }
                }
                counts[t + 1] = cnt;
            }
            for (int t = 0; t < nThreads; t++) {
                counts[t + 1] += counts[t];
            }
            int64_t baseLen = counts[nThreads];
            *outLength = baseLen;
            char *clean = st_malloc((size_t)(baseLen > 0 ? baseLen : 1));
#pragma omp parallel for schedule(static)
            for (int t = 0; t < nThreads; t++) {
                int64_t s = (int64_t)t * chunk;
                int64_t e = s + chunk;
                if (e > rawLen) e = rawLen;
                int64_t outIdx = counts[t];
                for (int64_t i = s; i < e; i++) {
                    unsigned char c = (unsigned char)raw[i];
                    if (c != '\n' && c != ' ' && c != '\t') {
                        if (__builtin_expect(!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '-'), 0)) {
                            st_errAbort("!!Got an unexpected character in input fasta sequence: '%c' \n", c);
                        }
                        clean[outIdx++] = (char)c;
                    }
                }
            }
            free(counts);
            void *packed = cactusDisk_packStringRaw(clean, baseLen);
            free(clean);
            return packed;
        }
    }
#endif
    /* Pass 1: exact base count (fast scan over mmap slice) */
    int64_t baseLen = 0;
    for (int64_t i = 0; i < rawLen; i++) {
        unsigned char c = (unsigned char)raw[i];
        if (c != '\n' && c != ' ' && c != '\t') {
            baseLen++;
        }
    }
    *outLength = baseLen;
    PackedString *packedString = st_malloc(sizeof(PackedString) + (size_t)((baseLen + 1) / 2));
    packedString->length = baseLen;
    uint8_t *dst = packedString->bases;
    int64_t pos = 0;
    uint8_t pendingLow = 0;
    for (int64_t i = 0; i < rawLen; i++) {
        unsigned char c = (unsigned char)raw[i];
        if (c == '\n' || c == ' ' || c == '\t') {
            continue;
        }
        uint8_t code = cactusDisk_baseToCode[c];
        if (__builtin_expect(code == 0, 0)) {
            if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '-')) {
                st_errAbort("!!Got an unexpected character in input fasta sequence: '%c' \n", c);
            }
            st_errAbort("Sequence contains '%c' (0x%02x) at position %" PRIi64 ", but only A, C, G, T "
                        "and N, in either case, can be stored", (char)c, c, pos);
        }
        if ((pos & 1) == 0) {
            pendingLow = code;
        } else {
            dst[pos >> 1] = (uint8_t)(pendingLow | (code << 4));
        }
        pos++;
    }
    if ((pos & 1) != 0) {
        dst[pos >> 1] = pendingLow;
    }
    assert(pos == baseLen);
    return packedString;
}

Name cactusDisk_registerPackedString(CactusDisk *cactusDisk, void *packedString) {
    Name name = cactusDisk_getUniqueID(cactusDisk);
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    stHash_insert(cactusDisk->allStrings, (void *)name, packedString);
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
    return name;
}

Name cactusDisk_addString(CactusDisk *cactusDisk, const char *string) {
    /*
     * Adds a string to the database.
     */
    Name name = cactusDisk_getUniqueID(cactusDisk);
    int64_t length = (int64_t)strlen(string);
    void *packedString = cactusDisk_packStringRaw(string, length);
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    stHash_insert(cactusDisk->allStrings, (void *)name, packedString); // Cheeky 64bit to pointer conversion
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
    return name;
}

const void *cactusDisk_lookupPackedString(CactusDisk *cactusDisk, Name name) {
    return stHash_search(cactusDisk->allStrings, (void *)name);
}

void cactusDisk_unpackCodesAndMaskCounts(const void *packedPtr, int64_t start, int64_t length, bool strand,
        uint8_t *dstCodes, int32_t *upperCounts, int32_t *nCounts) {
    if (length <= 0) {
        return;
    }
    const PackedString *packedString = (const PackedString *)packedPtr;
    assert(packedString != NULL);
    assert(start >= 0 && start + length <= packedString->length);
    const uint8_t *bases = packedString->bases;
    if (strand) {
        int64_t i = 0;
        int64_t j = start;
        if ((j & 1) != 0 && i < length) {
            uint8_t c = bases[j >> 1] >> 4;
            dstCodes[i] = c;
            upperCounts[i] += (c <= 5);
            nCounts[i] += (c == 5 || c == 10);
            i++;
            j++;
        }
        const uint8_t *p = bases + (j >> 1);
        for (; i + 2 <= length; i += 2) {
            uint8_t b = *p++;
            uint8_t c0 = b & 0x0f;
            uint8_t c1 = b >> 4;
            dstCodes[i] = c0;
            dstCodes[i + 1] = c1;
            upperCounts[i] += (c0 <= 5);
            upperCounts[i + 1] += (c1 <= 5);
            nCounts[i] += (c0 == 5 || c0 == 10);
            nCounts[i + 1] += (c1 == 5 || c1 == 10);
        }
        if (i < length) {
            uint8_t c = (*p) & 0x0f;
            dstCodes[i] = c;
            upperCounts[i] += (c <= 5);
            nCounts[i] += (c == 5 || c == 10);
        }
    } else {
        int64_t i = 0;
        int64_t j = start + length - 1;
        if ((j & 1) == 0 && i < length) {
            uint8_t c = cactusDisk_codeToCompCode[bases[j >> 1] & 0x0f];
            dstCodes[i] = c;
            upperCounts[i] += (c <= 5);
            nCounts[i] += (c == 5 || c == 10);
            i++;
            j--;
        }
        const uint8_t *p = bases + (j >> 1);
        for (; i + 2 <= length; i += 2) {
            uint8_t b = *p--;
            uint8_t c0 = cactusDisk_codeToCompCode[b >> 4];
            uint8_t c1 = cactusDisk_codeToCompCode[b & 0x0f];
            dstCodes[i] = c0;
            dstCodes[i + 1] = c1;
            upperCounts[i] += (c0 <= 5);
            upperCounts[i + 1] += (c1 <= 5);
            nCounts[i] += (c0 == 5 || c0 == 10);
            nCounts[i + 1] += (c1 == 5 || c1 == 10);
        }
        if (i < length) {
            uint8_t c = cactusDisk_codeToCompCode[(*p) >> 4];
            dstCodes[i] = c;
            upperCounts[i] += (c <= 5);
            nCounts[i] += (c == 5 || c == 10);
        }
    }
}

static void unpackLines100(const uint8_t *bases, int64_t startBase, int64_t numLines, char *out) {
    for (int64_t ln = 0; ln < numLines; ln++) {
        int64_t j = startBase + ln * 100;
        char *dst = out + ln * 101;
        if ((j & 1) == 0) {
            const uint8_t *p = bases + (j >> 1);
            for (int k = 0; k < 100; k += 2) {
                uint8_t b = *p++;
                dst[k] = cactusDisk_codeToBase[b & 0x0f];
                dst[k + 1] = cactusDisk_codeToBase[b >> 4];
            }
        } else {
            dst[0] = cactusDisk_codeToBase[bases[j >> 1] >> 4];
            const uint8_t *p = bases + ((j + 1) >> 1);
            for (int k = 1; k < 99; k += 2) {
                uint8_t b = *p++;
                dst[k] = cactusDisk_codeToBase[b & 0x0f];
                dst[k + 1] = cactusDisk_codeToBase[b >> 4];
            }
            dst[99] = cactusDisk_codeToBase[(*p) & 0x0f];
        }
        dst[100] = '\n';
    }
}

void cactusDisk_writePackedFasta(const void *packedPtr, int64_t start, int64_t length, const char *header, FILE *fileHandle) {
    fputc('>', fileHandle);
    size_t hdrLen = strlen(header);
    if (hdrLen > 0) {
        fwrite(header, 1, hdrLen, fileHandle);
    }
    fputc('\n', fileHandle);
    if (length <= 0) {
        return;
    }
    const PackedString *packedString = (const PackedString *)packedPtr;
    assert(packedString != NULL);
    assert(start >= 0 && start + length <= packedString->length);
    const uint8_t *bases = packedString->bases;

    int64_t fullLines = length / 100;
    int64_t rem = length - fullLines * 100;

    enum { CHUNK_LINES = 40960 }; /* ~4 MiB buffer */
    static char *sharedBuf = NULL;
    if (sharedBuf == NULL) {
        sharedBuf = st_malloc((size_t)CHUNK_LINES * 101);
    }

    int64_t doneLines = 0;
    while (doneLines < fullLines) {
        int64_t batch = fullLines - doneLines;
        if (batch > CHUNK_LINES) {
            batch = CHUNK_LINES;
        }
#if defined(_OPENMP)
        if (batch >= 1024 && !omp_in_parallel()) {
#pragma omp parallel for schedule(static)
            for (int64_t t = 0; t < batch; t += 128) {
                int64_t sub = batch - t;
                if (sub > 128) {
                    sub = 128;
                }
                unpackLines100(bases, start + (doneLines + t) * 100, sub, sharedBuf + t * 101);
            }
        } else
#endif
        {
            unpackLines100(bases, start + doneLines * 100, batch, sharedBuf);
        }
        fwrite(sharedBuf, 1, (size_t)(batch * 101), fileHandle);
        doneLines += batch;
    }

    if (rem > 0) {
        char tail[104];
        int64_t j = start + fullLines * 100;
        int64_t i = 0;
        if ((j & 1) != 0 && i < rem) {
            tail[i++] = cactusDisk_codeToBase[bases[j >> 1] >> 4];
            j++;
        }
        const uint8_t *p = bases + (j >> 1);
        for (; i + 2 <= rem; i += 2) {
            uint8_t b = *p++;
            tail[i] = cactusDisk_codeToBase[b & 0x0f];
            tail[i + 1] = cactusDisk_codeToBase[b >> 4];
        }
        if (i < rem) {
            tail[i++] = cactusDisk_codeToBase[(*p) & 0x0f];
        }
        tail[rem] = '\n';
        fwrite(tail, 1, (size_t)(rem + 1), fileHandle);
    }
}

char *cactusDisk_unpackPackedString(const void *packedPtr, int64_t start, int64_t length, int64_t strand) {
    assert(length >= 0);
    if (length == 0) {
        return stString_copy("");
    }
    const PackedString *packedString = (const PackedString *)packedPtr;
    assert(packedString != NULL);
    assert(start >= 0);
    assert(start + length <= packedString->length);
    char *string = st_malloc((size_t)length + 1);
    const uint8_t *bases = packedString->bases;
    if (strand) {
        int64_t i = 0;
        int64_t j = start;
        if ((j & 1) != 0 && i < length) {
            string[i++] = cactusDisk_codeToBase[bases[j >> 1] >> 4];
            j++;
        }
        const uint8_t *p = bases + (j >> 1);
        for (; i + 2 <= length; i += 2) {
            uint8_t b = *p++;
            string[i] = cactusDisk_codeToBase[b & 0x0f];
            string[i + 1] = cactusDisk_codeToBase[b >> 4];
        }
        if (i < length) {
            string[i] = cactusDisk_codeToBase[(*p) & 0x0f];
        }
    } else {
        /* Single-pass unpack + reverse complement! */
        int64_t i = 0;
        int64_t j = start + length - 1;
        if ((j & 1) == 0 && i < length) {
            string[i++] = cactusDisk_codeToCompBase[bases[j >> 1] & 0x0f];
            j--;
        }
        const uint8_t *p = bases + (j >> 1);
        for (; i + 2 <= length; i += 2) {
            uint8_t b = *p--;
            string[i] = cactusDisk_codeToCompBase[b >> 4];
            string[i + 1] = cactusDisk_codeToCompBase[b & 0x0f];
        }
        if (i < length) {
            string[i] = cactusDisk_codeToCompBase[(*p) >> 4];
        }
    }
    string[length] = '\0';
    return string;
}

static inline uint32_t cactusDisk_flowerShardIdx(Name flowerName) {
    uint64_t h = (uint64_t)flowerName * 0x9E3779B97F4A7C15ULL;
    h ^= h >> 33;
    return (uint32_t)(h & (CACTUS_FLOWER_SHARDS - 1));
}

////////////////////////////////////////////////
////////////////////////////////////////////////
////////////////////////////////////////////////
//Basic flower disk functions.
////////////////////////////////////////////////
////////////////////////////////////////////////
////////////////////////////////////////////////

static int cactusDisk_constructFlowersP(const void *o1, const void *o2) {
    return cactusMisc_nameCompare(flower_getName((Flower *) o1), flower_getName((Flower *) o2));
}

static int cactusDisk_constructSequencesP(const void *o1, const void *o2) {
    return cactusMisc_nameCompare(sequence_getName((Sequence *) o1), sequence_getName((Sequence *) o2));
}

/*
 * The following two functions compress and decompress the data in the cactus disk..
 */

CactusDisk *cactusDisk_construct() {
    CactusDisk *cactusDisk = st_calloc(1, sizeof(CactusDisk));
    cactusDisk->sequences = stSortedSet_construct3(cactusDisk_constructSequencesP, NULL);
    for (int s = 0; s < CACTUS_FLOWER_SHARDS; s++) {
        cactusDisk->flowerShards[s].set = stSortedSet_construct3(cactusDisk_constructFlowersP, NULL);
#if defined(_OPENMP)
        omp_init_lock(&(cactusDisk->flowerShards[s].lock));
#endif
    }
    cactusDisk->eventTree = NULL;
    cactusDisk->allStrings = stHash_construct2(NULL, free);
    cactusDisk->currentName = 1; // Start the naming of objects from 1
#if defined(_OPENMP)
    omp_init_lock(&(cactusDisk->writelock));
#endif
    return cactusDisk;
}

void cactusDisk_destruct(CactusDisk *cactusDisk) {
    for (int s = 0; s < CACTUS_FLOWER_SHARDS; s++) {
        Flower *flower;
        while ((flower = stSortedSet_getFirst(cactusDisk->flowerShards[s].set)) != NULL) {
            flower_destruct(flower, FALSE, FALSE);
        }
        stSortedSet_destruct(cactusDisk->flowerShards[s].set);
#if defined(_OPENMP)
        omp_destroy_lock(&(cactusDisk->flowerShards[s].lock));
#endif
    }

    Sequence *sequence;
    while ((sequence = stSortedSet_getFirst(cactusDisk->sequences)) != NULL) {
        sequence_destruct(sequence);
    }
    stSortedSet_destruct(cactusDisk->sequences);
    stHash_destruct(cactusDisk->allStrings); // cleanup the library of strings we hold in memory

    if(cactusDisk->eventTree != NULL) {
        eventTree_destruct(cactusDisk->eventTree);
    }

#if defined(_OPENMP)
    omp_destroy_lock(&(cactusDisk->writelock));
#endif

    free(cactusDisk);
}

Flower *cactusDisk_getFlower(CactusDisk *cactusDisk, Name flowerName) {
    Flower flower;
    flower.name = flowerName;
    CactusFlowerShard *sh = &cactusDisk->flowerShards[cactusDisk_flowerShardIdx(flowerName)];
#if defined(_OPENMP)
    omp_set_lock(&(sh->lock));
#endif
    Flower *flower2 = stSortedSet_search(sh->set, &flower);
#if defined(_OPENMP)
    omp_unset_lock(&(sh->lock));
#endif
    return flower2;
}

Sequence *cactusDisk_getSequence(CactusDisk *cactusDisk, Name sequenceName) {
    /* Read-only AVL tree during all multithreaded phases: lock-free! */
    Sequence sequence;
    sequence.name = sequenceName;
    return stSortedSet_search(cactusDisk->sequences, &sequence);
}

/*
 * Private functions.
 */

void cactusDisk_addFlower(CactusDisk *cactusDisk, Flower *flower) {
    CactusFlowerShard *sh = &cactusDisk->flowerShards[cactusDisk_flowerShardIdx(flower_getName(flower))];
#if defined(_OPENMP)
    omp_set_lock(&(sh->lock));
#endif
    stSortedSet_insert(sh->set, flower);
#if defined(_OPENMP)
    omp_unset_lock(&(sh->lock));
#endif
}

void cactusDisk_removeFlower(CactusDisk *cactusDisk, Flower *flower) {
    CactusFlowerShard *sh = &cactusDisk->flowerShards[cactusDisk_flowerShardIdx(flower_getName(flower))];
#if defined(_OPENMP)
    omp_set_lock(&(sh->lock));
#endif
    stSortedSet_remove(sh->set, flower);
#if defined(_OPENMP)
    omp_unset_lock(&(sh->lock));
#endif
}

void cactusDisk_setEventTree(CactusDisk *cactusDisk, EventTree *eventTree) {
    cactusDisk->eventTree = eventTree;
}

/*
 * Function to get unique ID.
 */

/*
 * The interval a parallel loop has handed to this thread, if any.  See
 * cactusDisk_pushNameInterval in cactusDisk.h.
 */
#if defined(__GNUC__) || defined(__clang__)
#define CACTUS_THREAD_LOCAL __thread
#else
#define CACTUS_THREAD_LOCAL
#endif

static CACTUS_THREAD_LOCAL Name intervalNext = 0;
static CACTUS_THREAD_LOCAL int64_t intervalRemaining = 0;
static CACTUS_THREAD_LOCAL bool intervalActive = 0;

int64_t cactusDisk_getUniqueIDInterval(CactusDisk *cactusDisk, int64_t intervalSize) {
    if (intervalRemaining >= intervalSize) { // Thread has names of its own left, so no lock and no shared state
        Name n = intervalNext;
        intervalNext += intervalSize;
        intervalRemaining -= intervalSize;
        return n;
    }
    if (intervalActive) { // Ran out: correct, but the names stop being reproducible from here on
        static bool warned = 0;
        if (!warned) {
            warned = 1;
            st_logCritical("Warning: ran out of reserved names in a parallel region, so names, and any "
                           "output containing them, will not be identical from run to run\n");
        }
    }
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    Name n = cactusDisk->currentName;
    cactusDisk->currentName += intervalSize;
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
    return n;
}

int64_t cactusDisk_getUniqueID(CactusDisk *cactusDisk) {
    return cactusDisk_getUniqueIDInterval(cactusDisk, 1);
}

Name cactusDisk_reserveNames(CactusDisk *cactusDisk, int64_t nameNumber) {
    assert(nameNumber >= 0);
    assert(!intervalActive); // Reserving is done outside the parallel loop that uses the names
#if defined(_OPENMP)
    omp_set_lock(&(cactusDisk->writelock));
#endif
    Name n = cactusDisk->currentName;
    cactusDisk->currentName += nameNumber;
    assert(cactusDisk->currentName > n || nameNumber == 0); // Overflow of the name space
#if defined(_OPENMP)
    omp_unset_lock(&(cactusDisk->writelock));
#endif
    return n;
}

void cactusDisk_pushNameInterval(CactusDisk *cactusDisk, Name start, int64_t nameNumber) {
    assert(nameNumber >= 0);
    assert(!intervalActive); // Intervals do not nest
    intervalNext = start;
    intervalRemaining = nameNumber;
    intervalActive = 1;
}

void cactusDisk_popNameInterval(CactusDisk *cactusDisk) {
    assert(intervalActive);
    intervalNext = 0;
    intervalRemaining = 0;
    intervalActive = 0;
}

EventTree *cactusDisk_getEventTree(CactusDisk *cactusDisk) {
    return cactusDisk->eventTree;
}
