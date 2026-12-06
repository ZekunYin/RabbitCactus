/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#ifndef CACTUS_DISK_PRIVATE_H_
#define CACTUS_DISK_PRIVATE_H_

#include "cactusGlobals.h"
#if defined(_OPENMP)
#include <omp.h>
#endif

#define CACTUS_FLOWER_SHARDS 64

typedef struct _cactusFlowerShard {
    stSortedSet *set;
#if defined(_OPENMP)
    omp_lock_t lock;
#endif
    char pad[64];
} CactusFlowerShard;

struct _cactusDisk {
    stSortedSet *sequences;
    CactusFlowerShard flowerShards[CACTUS_FLOWER_SHARDS];
    EventTree *eventTree;
#if defined(_OPENMP)
    omp_lock_t writelock; // Gates rare writes to sequences / allStrings
#endif
    stHash *allStrings; // A map of names to sequence, held packed two bases to the byte (see cactusDisk.c)
    Name currentName; // Used as a counter for issuing names
};

////////////////////////////////////////////////
////////////////////////////////////////////////
////////////////////////////////////////////////
//Cactus disk functions.
////////////////////////////////////////////////
////////////////////////////////////////////////
////////////////////////////////////////////////

/*
 * Adds a newly constructed flower to the memory of the cactusDisk.
 */
void cactusDisk_addFlower(CactusDisk *cactusDisk, Flower *flower);

/*
 * Registers the flower is being freed from memory.
 */
void cactusDisk_removeFlower(CactusDisk *cactusDisk, Flower *flower);

/*
 * Functions on meta sequences.
 */

/*
 * Adds a newly constructed meta sequence to the memory of the cactusDisk.
 */
void cactusDisk_addSequence(CactusDisk *cactusDisk,
        Sequence *sequence);

/*
 * Registers the meta sequence is being freed from memory.
 */
void cactusDisk_removeSequence(CactusDisk *cactusDisk,
        Sequence *sequence);

/*
 * Functions on strings stored by the cactus disk.
 */

/*
 * Adds the sequence string to the database.
 */
Name cactusDisk_addString(CactusDisk *cactusDisk, const char *string);

/*
 * Retrieves a string from the bucket of sequence.
 */
const void *cactusDisk_lookupPackedString(CactusDisk *cactusDisk, Name name);
char *cactusDisk_unpackPackedString(const void *packedPtr, int64_t start, int64_t length, int64_t strand);
void cactusDisk_writePackedFasta(const void *packedPtr, int64_t start, int64_t length, const char *header, FILE *fileHandle);
void cactusDisk_unpackCodesAndMaskCounts(const void *packedPtr, int64_t start, int64_t length, bool strand,
        uint8_t *dstCodes, int32_t *upperCounts, int32_t *nCounts);

/*
 * Set the event tree for this disk. (Hopefully this only happens once.)
 */
void cactusDisk_setEventTree(CactusDisk *cactusDisk, EventTree *eventTree);

#endif
