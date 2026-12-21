/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "endAligner.h"
#include "multipleAligner.h"
#include "adjacencySequences.h"
#include "pairwiseAligner.h"

AlignedPair *alignedPair_construct(int64_t subsequenceIdentifier1, int64_t position1, bool strand1,
        int64_t subsequenceIdentifier2, int64_t position2, bool strand2, int64_t score, int64_t rScore) {
    AlignedPair *alignedPair = st_malloc(sizeof(AlignedPair));
    alignedPair->subsequenceIdentifier = subsequenceIdentifier1;
    alignedPair->position = position1;
    alignedPair->strand = strand1;

    alignedPair->reverse = st_malloc(sizeof(AlignedPair));
    alignedPair->reverse->reverse = alignedPair;

    alignedPair->reverse->subsequenceIdentifier = subsequenceIdentifier2;
    alignedPair->reverse->position = position2;
    alignedPair->reverse->strand = strand2;

    alignedPair->score = score;
    alignedPair->reverse->score = rScore;

    return alignedPair;
}

void alignedPair_destruct(AlignedPair *alignedPair) {
    free(alignedPair); //We assume the reverse will be free independently.
}

static int alignedPair_cmpFnP(const AlignedPair *alignedPair1, const AlignedPair *alignedPair2) {
    int i = cactusMisc_nameCompare(alignedPair1->subsequenceIdentifier, alignedPair2->subsequenceIdentifier);
    if(i == 0) {
        i = alignedPair1->position > alignedPair2->position ? 1 : (alignedPair1->position < alignedPair2->position ? -1 : 0);
        if(i == 0) {
            i = alignedPair1->strand == alignedPair2->strand ? 0 : (alignedPair1->strand ? 1 : -1);
        }
    }
    return i;
}

int alignedPair_cmpFn(const AlignedPair *alignedPair1, const AlignedPair *alignedPair2) {
    int i = alignedPair_cmpFnP(alignedPair1, alignedPair2);
    if(i == 0) {
        i = alignedPair_cmpFnP(alignedPair1->reverse, alignedPair2->reverse);
    }
    return i;
}

stSortedSet *makeEndAlignment(StateMachine *sM, End *end, int64_t spanningTrees, int64_t maxSequenceLength,
        bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    //Make an alignment of the sequences in the ends

    //Get the adjacency sequences to be aligned.
    Cap *cap;
    End_InstanceIterator *it = end_getInstanceIterator(end);
    stList *sequences = stList_construct3(0, (void (*)(void *))adjacencySequence_destruct);
    stList *seqFrags = stList_construct3(0, (void (*)(void *))seqFrag_destruct);
    stHash *endInstanceNumbers = stHash_construct2(NULL, free);
    while((cap = end_getNext(it)) != NULL) {
        if(cap_getSide(cap)) {
            cap = cap_getReverse(cap);
        }
        AdjacencySequence *adjacencySequence = adjacencySequence_construct(cap, maxSequenceLength);
        stList_append(sequences, adjacencySequence);
        assert(cap_getAdjacency(cap) != NULL);
        End *otherEnd = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        stList_append(seqFrags, seqFrag_construct(adjacencySequence->string, 0, end_getName(otherEnd)));
        //Increase count of seqfrags with a given end.
        int64_t *c = stHash_search(endInstanceNumbers, otherEnd);
        if(c == NULL) {
            c = st_calloc(1, sizeof(int64_t));
            assert(*c == 0);
            stHash_insert(endInstanceNumbers, otherEnd, c);
        }
        (*c)++;
    }
    end_destructInstanceIterator(it);

    //Get the alignment.
    MultipleAlignment *mA  = makeAlignment(sM, seqFrags, spanningTrees, 100000000, useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);

    //Build an array of weights to reweight pairs in the alignment.
    int64_t *pairwiseAlignmentsPerSequenceNonCommonEnds = st_calloc(stList_length(seqFrags), sizeof(int64_t));
    int64_t *pairwiseAlignmentsPerSequenceCommonEnds = st_calloc(stList_length(seqFrags), sizeof(int64_t));
    //First build array on number of pairwise alignments to each sequence, distinguishing alignments between sequences sharing
    //common ends.
    for(int64_t i=0; i<stList_length(mA->chosenPairwiseAlignments); i++) {
        stIntTuple *pairwiseAlignment = stList_get(mA->chosenPairwiseAlignments, i);
        int64_t seq1 = stIntTuple_get(pairwiseAlignment, 1);
        int64_t seq2 = stIntTuple_get(pairwiseAlignment, 2);
        assert(seq1 != seq2);
        SeqFrag *seqFrag1 = stList_get(seqFrags, seq1);
        SeqFrag *seqFrag2 = stList_get(seqFrags, seq2);
        int64_t *pairwiseAlignmentsPerSequence = seqFrag1->rightEndId == seqFrag2->rightEndId
                ? pairwiseAlignmentsPerSequenceCommonEnds : pairwiseAlignmentsPerSequenceNonCommonEnds;
        pairwiseAlignmentsPerSequence[seq1]++;
        pairwiseAlignmentsPerSequence[seq2]++;
    }
    //Now calculate score adjustments.
    double *scoreAdjustmentsNonCommonEnds = st_malloc(stList_length(seqFrags) * sizeof(double));
    double *scoreAdjustmentsCommonEnds = st_malloc(stList_length(seqFrags) * sizeof(double));
    for(int64_t i=0; i<stList_length(seqFrags); i++) {
        SeqFrag *seqFrag = stList_get(seqFrags, i);
        End *otherEnd = flower_getEnd(end_getFlower(end), seqFrag->rightEndId);
        assert(otherEnd != NULL);
        assert(stHash_search(endInstanceNumbers, otherEnd) != NULL);
        int64_t commonInstanceNumber = *(int64_t *)stHash_search(endInstanceNumbers, otherEnd);
        int64_t nonCommonInstanceNumber = stList_length(seqFrags) - commonInstanceNumber;

        assert(commonInstanceNumber > 0 && nonCommonInstanceNumber >= 0);
        assert(pairwiseAlignmentsPerSequenceNonCommonEnds[i] <= nonCommonInstanceNumber);
        assert(pairwiseAlignmentsPerSequenceNonCommonEnds[i] >= 0);
        assert(pairwiseAlignmentsPerSequenceCommonEnds[i] < commonInstanceNumber);
        assert(pairwiseAlignmentsPerSequenceCommonEnds[i] >= 0);

        //scoreAdjustmentsNonCommonEnds[i] = ((double)nonCommonInstanceNumber + commonInstanceNumber - 1)/(pairwiseAlignmentsPerSequenceNonCommonEnds[i] + pairwiseAlignmentsPerSequenceCommonEnds[i]);
        //scoreAdjustmentsCommonEnds[i] = scoreAdjustmentsNonCommonEnds[i];
        if(pairwiseAlignmentsPerSequenceNonCommonEnds[i] > 0) {
          scoreAdjustmentsNonCommonEnds[i] = ((double)nonCommonInstanceNumber)/pairwiseAlignmentsPerSequenceNonCommonEnds[i];
          assert(scoreAdjustmentsNonCommonEnds[i] >= 1.0);
          assert(scoreAdjustmentsNonCommonEnds[i] <= nonCommonInstanceNumber);
        }
        else {
          scoreAdjustmentsNonCommonEnds[i] = INT64_MIN;
        }
        if(pairwiseAlignmentsPerSequenceCommonEnds[i] > 0) {
          scoreAdjustmentsCommonEnds[i] = ((double)commonInstanceNumber-1)/pairwiseAlignmentsPerSequenceCommonEnds[i];
          assert(scoreAdjustmentsCommonEnds[i] >= 1.0);
          assert(scoreAdjustmentsCommonEnds[i] <= commonInstanceNumber-1);
        }
        else {
          scoreAdjustmentsCommonEnds[i] = INT64_MIN;
        }
    }

    //Convert the alignment pairs to an alignment of the caps..
    stSortedSet *sortedAlignment =
                stSortedSet_construct3((int (*)(const void *, const void *))alignedPair_cmpFn,
                (void (*)(void *))alignedPair_destruct);
    while(stList_length(mA->alignedPairs) > 0) {
        stIntTuple *alignedPair = stList_pop(mA->alignedPairs);
        assert(stIntTuple_length(alignedPair) == 5);
        int64_t seqIndex1 = stIntTuple_get(alignedPair, 1);
        int64_t seqIndex2 = stIntTuple_get(alignedPair, 3);
        AdjacencySequence *i = stList_get(sequences, seqIndex1);
        AdjacencySequence *j = stList_get(sequences, seqIndex2);
        assert(i != j);
        int64_t offset1 = stIntTuple_get(alignedPair, 2);
        int64_t offset2 = stIntTuple_get(alignedPair, 4);
        int64_t score = stIntTuple_get(alignedPair, 0);
        if(score <= 0) { //Happens when indel probs are included
            score = 1; //This is the minimum
        }
        assert(score > 0 && score <= PAIR_ALIGNMENT_PROB_1);
        SeqFrag *seqFrag1 = stList_get(seqFrags, seqIndex1);
        SeqFrag *seqFrag2 = stList_get(seqFrags, seqIndex2);
        assert(seqFrag1 != seqFrag2);
        double *scoreAdjustments = seqFrag1->rightEndId == seqFrag2->rightEndId ? scoreAdjustmentsCommonEnds : scoreAdjustmentsNonCommonEnds;
        assert(scoreAdjustments[seqIndex1] != INT64_MIN);
        assert(scoreAdjustments[seqIndex2] != INT64_MIN);
        AlignedPair *alignedPair2 = alignedPair_construct(
                i->subsequenceIdentifier, i->start + (i->strand ? offset1 : -offset1), i->strand,
                j->subsequenceIdentifier, j->start + (j->strand ? offset2 : -offset2), j->strand,
                score*scoreAdjustments[seqIndex1], score*scoreAdjustments[seqIndex2]); //Do the reweighting here.
        assert(stSortedSet_search(sortedAlignment, alignedPair2) == NULL);
        assert(stSortedSet_search(sortedAlignment, alignedPair2->reverse) == NULL);
        stSortedSet_insert(sortedAlignment, alignedPair2);
        stSortedSet_insert(sortedAlignment, alignedPair2->reverse);
        stIntTuple_destruct(alignedPair);
    }
    //Cleanup
    stList_destruct(seqFrags);
    stList_destruct(sequences);
    free(pairwiseAlignmentsPerSequenceNonCommonEnds);
    free(pairwiseAlignmentsPerSequenceCommonEnds);
    free(scoreAdjustmentsNonCommonEnds);
    free(scoreAdjustmentsCommonEnds);
    multipleAlignment_destruct(mA);
    stHash_destruct(endInstanceNumbers);

    return sortedAlignment;
}

void writeEndAlignmentToDisk(End *end, stSortedSet *endAlignment, FILE *fileHandle) {
    fprintf(fileHandle, "%" PRIi64 " %" PRIi64 "\n", end_getName(end), stSortedSet_size(endAlignment));
    stSortedSetIterator *it = stSortedSet_getIterator(endAlignment);
    AlignedPair *aP;
    while((aP = stSortedSet_getNext(it)) != NULL) {
        fprintf(fileHandle, "%" PRIi64 " %" PRIi64 " %i %" PRIi64 " ", aP->subsequenceIdentifier, aP->position, aP->strand, aP->score);
        aP = aP->reverse;
        fprintf(fileHandle, "%" PRIi64 " %" PRIi64 " %i %" PRIi64 "\n", aP->subsequenceIdentifier, aP->position, aP->strand, aP->score);
    }
    stSortedSet_destructIterator(it);
}

stSortedSet *loadEndAlignmentFromDisk(Flower *flower, FILE *fileHandle, End **end) {
    stSortedSet *endAlignment =
                stSortedSet_construct3((int (*)(const void *, const void *))alignedPair_cmpFn,
                (void (*)(void *))alignedPair_destruct);
    char *line = stFile_getLineFromFile(fileHandle);
    if(line == NULL) {
        *end = NULL;
        return NULL;
    }
    Name flowerName;
    int64_t lineNumber;
    int64_t i = sscanf(line, "%" PRIi64 " %" PRIi64 "", &flowerName, &lineNumber);
    if(i != 2 || lineNumber < 0) {
        st_errAbort("We encountered a mis-specified name in loading the first line of an end alignment from the disk: '%s'\n", line);
    }
    *end = flower_getEnd(flower, flowerName);
    if(*end == NULL) {
        st_errAbort("We encountered an end name that is not in the database: '%s'\n", line);
    }
    free(line);    
    for(int64_t i=0; i<lineNumber; i++) {
        line = stFile_getLineFromFile(fileHandle);
        if(line == NULL) {
            st_errAbort("Got a null line when parsing an end alignment\n");
        }
        int64_t sI1, sI2;
        int64_t p1, st1, p2, st2, score1, score2;
        int64_t i = sscanf(line, "%" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 "", &sI1, &p1, &st1, &score1, &sI2, &p2, &st2, &score2);
        (void)i;
        if(i != 8) {
            st_errAbort("We encountered a mis-specified name in loading an end alignment from the disk: '%s'\n", line);
        }
        stSortedSet_insert(endAlignment, alignedPair_construct(sI1, p1, st1, sI2, p2, st2, score1, score2));
        free(line);
    }
    return endAlignment;
}

typedef struct {
    int64_t  subsequenceIdentifier;
    int64_t  start;
    int64_t  rightEndId;
    uint32_t seqLen;
    uint8_t  strand;
    uint8_t  pad[3];
} RcCapWireDesc;

typedef struct {
    uint64_t taskId;
    int64_t  endName;
    uint32_t numPairs;
    uint32_t reserved;
} RcEndResultWireHdr;

typedef struct {
    int64_t sI1;
    int64_t p1;
    int64_t score1;
    int64_t sI2;
    int64_t p2;
    int64_t score2;
    uint8_t st1;
    uint8_t st2;
    uint8_t pad[6];
} RcAlignedPairWire;

static void rcBar_bufAppend(uint8_t **buf, size_t *len, size_t *cap, const void *src, size_t n) {
    if (n == 0) return;
    if (*len + n > *cap) {
        size_t ncap = (*cap == 0) ? 65536u : (*cap * 2u);
        while (ncap < *len + n) ncap *= 2u;
        *buf = (uint8_t *)st_realloc(*buf, ncap);
        *cap = ncap;
    }
    memcpy(*buf + *len, src, n);
    *len += n;
}

void rcBar_serializeEndTask(End *end, int64_t maxSequenceLength, uint64_t taskId,
                            uint8_t **ioBuf, size_t *ioLen, size_t *ioCap) {
    stList *sequences = stList_construct3(0, (void (*)(void *))adjacencySequence_destruct);
    stList *rightIds  = stList_construct3(0, free);

    End_InstanceIterator *it = end_getInstanceIterator(end);
    Cap *cap;
    uint32_t totalSeqBytes = 0;
    while ((cap = end_getNext(it)) != NULL) {
        if (cap_getSide(cap)) {
            cap = cap_getReverse(cap);
        }
        AdjacencySequence *adj = adjacencySequence_construct(cap, maxSequenceLength);
        stList_append(sequences, adj);
        End *otherEnd = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        int64_t *rid = (int64_t *)st_malloc(sizeof(int64_t));
        *rid = end_getName(otherEnd);
        stList_append(rightIds, rid);
        totalSeqBytes += (uint32_t)strlen(adj->string);
    }
    end_destructInstanceIterator(it);

    uint32_t numCaps = (uint32_t)stList_length(sequences);
    RcFlowerTaskHeader hdr;
    hdr.taskId        = taskId;
    hdr.endName       = end_getName(end);
    hdr.numCaps       = numCaps;
    hdr.totalSeqBytes = totalSeqBytes;
    rcBar_bufAppend(ioBuf, ioLen, ioCap, &hdr, sizeof(hdr));

    for (uint32_t i = 0; i < numCaps; i++) {
        AdjacencySequence *adj = stList_get(sequences, i);
        int64_t *rid = stList_get(rightIds, i);
        RcCapWireDesc cd;
        memset(&cd, 0, sizeof(cd));
        cd.subsequenceIdentifier = adj->subsequenceIdentifier;
        cd.start                 = adj->start;
        cd.rightEndId            = *rid;
        cd.seqLen                = (uint32_t)strlen(adj->string);
        cd.strand                = adj->strand ? 1u : 0u;
        rcBar_bufAppend(ioBuf, ioLen, ioCap, &cd, sizeof(cd));
        rcBar_bufAppend(ioBuf, ioLen, ioCap, adj->string, cd.seqLen);
    }

    stList_destruct(rightIds);
    stList_destruct(sequences);
}

size_t rcBar_peekSerializedTaskSize(const uint8_t *taskPtr, size_t availBytes) {
    assert(availBytes >= sizeof(RcFlowerTaskHeader));
    RcFlowerTaskHeader hdr;
    memcpy(&hdr, taskPtr, sizeof(hdr));
    return sizeof(RcFlowerTaskHeader) +
           (size_t)hdr.numCaps * sizeof(RcCapWireDesc) +
           (size_t)hdr.totalSeqBytes;
}

void rcBar_computeSerializedEndTask(StateMachine *sM,
                                    const uint8_t *taskPtr, size_t taskBytes, size_t *outConsumed,
                                    int64_t spanningTrees, bool useProgressiveMerging, float gapGamma,
                                    PairwiseAlignmentParameters *p,
                                    uint8_t **ioOutBuf, size_t *ioOutLen, size_t *ioOutCap) {
    assert(taskBytes >= sizeof(RcFlowerTaskHeader));
    RcFlowerTaskHeader hdr;
    memcpy(&hdr, taskPtr, sizeof(hdr));
    size_t pos = sizeof(hdr);

    uint32_t nCaps = hdr.numCaps;
    RcCapWireDesc *caps = (RcCapWireDesc *)st_malloc(sizeof(RcCapWireDesc) * (nCaps > 0 ? nCaps : 1));
    stList *seqFrags = stList_construct3(0, (void (*)(void *))seqFrag_destruct);

    for (uint32_t i = 0; i < nCaps; i++) {
        assert(pos + sizeof(RcCapWireDesc) <= taskBytes);
        memcpy(&caps[i], taskPtr + pos, sizeof(RcCapWireDesc));
        pos += sizeof(RcCapWireDesc);
        assert(pos + caps[i].seqLen <= taskBytes);
        char *sCopy = (char *)st_malloc((size_t)caps[i].seqLen + 1u);
        if (caps[i].seqLen > 0) memcpy(sCopy, taskPtr + pos, caps[i].seqLen);
        sCopy[caps[i].seqLen] = '\0';
        pos += caps[i].seqLen;
        stList_append(seqFrags, seqFrag_construct(sCopy, 0, caps[i].rightEndId));
        free(sCopy);
    }
    if (outConsumed) *outConsumed = pos;

    MultipleAlignment *mA = makeAlignment(sM, seqFrags, spanningTrees, 100000000,
                                          useProgressiveMerging, gapGamma, p);

    int64_t nSeqs = stList_length(seqFrags);
    int64_t *pwNonCommon = (int64_t *)st_calloc(nSeqs > 0 ? nSeqs : 1, sizeof(int64_t));
    int64_t *pwCommon    = (int64_t *)st_calloc(nSeqs > 0 ? nSeqs : 1, sizeof(int64_t));
    for (int64_t i = 0; i < stList_length(mA->chosenPairwiseAlignments); i++) {
        stIntTuple *pa = stList_get(mA->chosenPairwiseAlignments, i);
        int64_t s1 = stIntTuple_get(pa, 1);
        int64_t s2 = stIntTuple_get(pa, 2);
        SeqFrag *f1 = stList_get(seqFrags, s1);
        SeqFrag *f2 = stList_get(seqFrags, s2);
        int64_t *arr = (f1->rightEndId == f2->rightEndId) ? pwCommon : pwNonCommon;
        arr[s1]++;
        arr[s2]++;
    }

    double *adjNonCommon = (double *)st_malloc(sizeof(double) * (nSeqs > 0 ? nSeqs : 1));
    double *adjCommon    = (double *)st_malloc(sizeof(double) * (nSeqs > 0 ? nSeqs : 1));
    for (int64_t i = 0; i < nSeqs; i++) {
        SeqFrag *fi = stList_get(seqFrags, i);
        int64_t commonCnt = 0;
        for (int64_t j = 0; j < nSeqs; j++) {
            SeqFrag *fj = stList_get(seqFrags, j);
            if (fj->rightEndId == fi->rightEndId) commonCnt++;
        }
        int64_t nonCommonCnt = nSeqs - commonCnt;
        adjNonCommon[i] = (pwNonCommon[i] > 0) ? (((double)nonCommonCnt) / pwNonCommon[i]) : (double)INT64_MIN;
        adjCommon[i]    = (pwCommon[i] > 0) ? (((double)(commonCnt - 1)) / pwCommon[i]) : (double)INT64_MIN;
    }

    uint32_t nPairs = (uint32_t)stList_length(mA->alignedPairs);
    RcEndResultWireHdr rhdr;
    rhdr.taskId   = hdr.taskId;
    rhdr.endName  = hdr.endName;
    rhdr.numPairs = nPairs;
    rhdr.reserved = 0;
    rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &rhdr, sizeof(rhdr));

    while (stList_length(mA->alignedPairs) > 0) {
        stIntTuple *ap = stList_pop(mA->alignedPairs);
        int64_t idx1 = stIntTuple_get(ap, 1);
        int64_t off1 = stIntTuple_get(ap, 2);
        int64_t idx2 = stIntTuple_get(ap, 3);
        int64_t off2 = stIntTuple_get(ap, 4);
        int64_t sc   = stIntTuple_get(ap, 0);
        if (sc <= 0) sc = 1;
        SeqFrag *f1 = stList_get(seqFrags, idx1);
        SeqFrag *f2 = stList_get(seqFrags, idx2);
        double *sa = (f1->rightEndId == f2->rightEndId) ? adjCommon : adjNonCommon;

        RcAlignedPairWire pw;
        memset(&pw, 0, sizeof(pw));
        pw.sI1    = caps[idx1].subsequenceIdentifier;
        pw.p1     = caps[idx1].start + (caps[idx1].strand ? off1 : -off1);
        pw.st1    = caps[idx1].strand;
        pw.score1 = (int64_t)(sc * sa[idx1]);
        pw.sI2    = caps[idx2].subsequenceIdentifier;
        pw.p2     = caps[idx2].start + (caps[idx2].strand ? off2 : -off2);
        pw.st2    = caps[idx2].strand;
        pw.score2 = (int64_t)(sc * sa[idx2]);
        rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &pw, sizeof(pw));
        stIntTuple_destruct(ap);
    }

    stList_destruct(seqFrags);
    free(caps);
    free(pwNonCommon);
    free(pwCommon);
    free(adjNonCommon);
    free(adjCommon);
    multipleAlignment_destruct(mA);
}

size_t rcBar_peekSerializedResultSize(const uint8_t *resPtr, size_t availBytes) {
    assert(availBytes >= sizeof(RcEndResultWireHdr));
    RcEndResultWireHdr rhdr;
    memcpy(&rhdr, resPtr, sizeof(rhdr));
    return sizeof(RcEndResultWireHdr) + (size_t)rhdr.numPairs * sizeof(RcAlignedPairWire);
}

stSortedSet *rcBar_deserializeEndResult(const uint8_t *resPtr, size_t resAvail,
                                        uint64_t *outTaskId, size_t *outConsumed) {
    assert(resAvail >= sizeof(RcEndResultWireHdr));
    RcEndResultWireHdr rhdr;
    memcpy(&rhdr, resPtr, sizeof(rhdr));
    if (outTaskId) *outTaskId = rhdr.taskId;
    size_t pos = sizeof(rhdr);
    assert(pos + (size_t)rhdr.numPairs * sizeof(RcAlignedPairWire) <= resAvail);

    stSortedSet *sortedAlignment = stSortedSet_construct3(
        (int (*)(const void *, const void *))alignedPair_cmpFn,
        (void (*)(void *))alignedPair_destruct);
    for (uint32_t i = 0; i < rhdr.numPairs; i++) {
        RcAlignedPairWire pw;
        memcpy(&pw, resPtr + pos, sizeof(pw));
        pos += sizeof(pw);
        AlignedPair *ap = alignedPair_construct(
            pw.sI1, pw.p1, pw.st1 != 0,
            pw.sI2, pw.p2, pw.st2 != 0,
            pw.score1, pw.score2);
        stSortedSet_insert(sortedAlignment, ap);
        stSortedSet_insert(sortedAlignment, ap->reverse);
    }
    if (outConsumed) *outConsumed = pos;
    return sortedAlignment;
}

