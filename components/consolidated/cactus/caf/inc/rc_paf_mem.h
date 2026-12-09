/*
 * Zero-temp-file parallel mmap PAF coordinate converter & pre-coalesced stPinchIterator
 * for rabbit-cactus (100% bit-exact drop-in replacement for convertAlignmentCoordinates + paf_read2).
 */

#ifndef RC_PAF_MEM_H_
#define RC_PAF_MEM_H_

#include <stdbool.h>
#include <stdint.h>
#include "cactus.h"
#include "stPinchIterator.h"

typedef struct _rcPinchRun {
    uint32_t dx;
    uint32_t dy;
    uint32_t len;
} RcPinchRun;

typedef struct _rcPafRec {
    Name name1;
    Name name2;
    int64_t qstart;
    int64_t tstart;
    int64_t score;
    uint64_t runOffset;
    uint32_t runCount;
    uint8_t sameStrand;
} RcPafRec;

typedef struct _rcPafDataset {
    RcPafRec *recs;
    int64_t numRecs;
    RcPinchRun *runs;
    uint64_t numRuns;
} RcPafDataset;

/*
 * Parse input PAF file via mmap + OpenMP threads, validate and convert coordinates (+2 & Cap Name)
 * against flower BEFORE stripUniqueIdsFromLeafSequences, and pre-coalesce M/=/X runs.
 */
RcPafDataset *rcPafDataset_loadAndConvert(const char *alignmentFile, Flower *flower);

void rcPafDataset_destruct(RcPafDataset *ds);

/*
 * Construct an stPinchIterator over an in-memory RcPafDataset.
 * When sortByScoreDesc is true, iterates in stable descending AS:i: score order
 * (matching awk + LC_ALL=C sort -s -k1,1nr). Does not take ownership of ds.
 */
stPinchIterator *rcPinchIterator_constructFromDataset(const RcPafDataset *ds, bool sortByScoreDesc);

/*
 * If it was constructed via rcPinchIterator_constructFromDataset, outputs ds, optional order array,
 * and current alignmentTrim, returning true; otherwise returns false.
 */
bool rcPinchIterator_getDataset(const stPinchIterator *it,
                                const RcPafDataset **dsOut,
                                const int64_t **orderOut,
                                int64_t *trimOut);

#endif /* RC_PAF_MEM_H_ */
