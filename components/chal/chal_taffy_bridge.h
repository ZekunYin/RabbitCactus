#pragma once

#include "chal_format.h"
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace chal {

struct MafNormOptions {
    int64_t maxBlockLengthToMerge = 200;
    int64_t maxGapLength          = 30;
    int64_t minSharedRows         = 1;
    float   fractionSharedRows    = 0.0f;
    bool    filterGapCausingDupes = false;
    bool    emitHeader            = true;
    std::string dupFilterMode;    /* "" | "single" | "single-ref" */
};

/*
 * Thread-safe, zero-disk-I/O in-memory MAF normalization + genome-order sorting:
 *   raw MAF bytes -> taffy norm (-a CHAL -k) -> taffy sort (-n genomeList) -> MAF text
 */
void normalizeAndSortMafChunkInMemory(const ChalAlignment &alnWithLoadedDna,
                                      const char *rawMafData,
                                      size_t rawMafLen,
                                      const std::vector<std::string> &genomeSortOrder,
                                      const MafNormOptions &opts,
                                      std::vector<char> &outNormMaf);

/* Compress arbitrary byte buffer into RFC/SAM-compliant 64 KiB BGZF blocks using libdeflate. */
void compressBgzfBlocks(const char *src, size_t srcLen, int compressionLevel, std::vector<uint8_t> &dstBgzf);

/* Append the standard 28-byte BGZF EOF marker block. */
void appendBgzfEofBlock(std::vector<uint8_t> &dstBgzf);

} // namespace chal
