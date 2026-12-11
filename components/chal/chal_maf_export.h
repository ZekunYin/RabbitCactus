#pragma once

#include "chal_format.h"

#include <string>
#include <vector>

namespace chal {

struct ChalMafOptions {
    std::string halPath;
    std::string mafPath;
    std::string refGenomeName;
    std::string rootGenomeName;
    std::string targetGenomes;
    std::string refSequenceName;
    std::string refTargetsPath;
    hal_index_t start = 0;
    hal_size_t length = 0;
    hal_size_t maxRefGap = 0;
    hal_index_t maxBlockLen = 1000; // MafBlock::defaultMaxLength = 1000
    bool noDupes = false;
    bool noAncestors = false;
    bool ucscNames = true; // !onlySequenceNames
    bool unique = false;
    bool append = false;
    bool global = false;
    bool printTree = false;
    bool onlyOrthologs = false;
    bool keepEmptyRefBlocks = false;
    int numThreads = 1;
};

void runChal2Maf(ChalAlignment &aln, const ChalMafOptions &opts);

class ChalMafBatchExporter {
  public:
    ChalMafBatchExporter(ChalAlignment &aln, const ChalMafOptions &baseOpts, int initThreads);
    ~ChalMafBatchExporter();

    void exportChunkToBuffer(const std::string &refSeqName,
                             hal_index_t start,
                             hal_size_t length,
                             int innerThreads,
                             std::vector<char> &outBuf) const;

    bool isStreamingMode() const;
    void evictStreamingCachesIfNeeded() const;

  private:
    struct Impl;
    Impl *impl_ = nullptr;
};

} // namespace chal
