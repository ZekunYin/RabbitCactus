#include "cactus.h"
#include "bioioC.h"

static char *formatSequenceHeader(Sequence *sequence) {
    const char *sequenceHeader = sequence_getHeader(sequence);
    if (strlen(sequenceHeader) > 0) {
        char *cA = st_malloc(sizeof(char) * (1 + strlen(sequenceHeader)));
        sscanf(sequenceHeader, "%s", cA);
        return cA;
    } else {
        return cactusMisc_nameToString(sequence_getName(sequence));
    }
}

void getReferenceSequences(FILE *fileHandle, Flower *flower, char *referenceEventString){
    setvbuf(fileHandle, NULL, _IOFBF, 1 << 20);
    //get names of all the sequences in 'flower' for event with name 'referenceEventString'
    Sequence *sequence;
    Flower_SequenceIterator * seqIterator = flower_getSequenceIterator(flower);
    while((sequence = flower_getNextSequence(seqIterator)) != NULL)
    {
        Event* event = sequence_getEvent(sequence);
        const char* eventName = event_getHeader(event);
        if (strcmp(eventName, referenceEventString) == 0 &&
            sequence_getLength(sequence) > 0 &&
            !sequence_isTrivialSequence(sequence)) {
            char *sequenceHeader = formatSequenceHeader(sequence);
            st_logDebug("Sequence %s\n", sequenceHeader);
            sequence_writeFasta(sequence, sequenceHeader, fileHandle);
            free(sequenceHeader);
        }
    }
    flower_destructSequenceIterator(seqIterator);
    return;
}
