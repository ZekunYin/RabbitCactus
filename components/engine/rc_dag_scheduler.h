#ifndef RC_ENGINE_DAG_SCHEDULER_H_
#define RC_ENGINE_DAG_SCHEDULER_H_

#include "rc_preprocess.h"
#include "rc_tree_planner.h"
#include "rc_xml_config.h"

#include <cstdint>
#include <string>

namespace rc_engine {

struct EngineRunOptions {
    std::string seqFilePath;
    std::string outputHalPath;
    std::string shardSubtreesDir; /* Optional B10K clade-sharded .chal output directory */
    std::string configPath;
    std::string rootEvent;
    std::string chromInfoPath;
    std::string workDir;
    std::string logFilePath;

    int      maxCores        = 0; /* 0 = auto hardware concurrency */
    int      consCores       = 0; /* 0 = maxCores */
    uint64_t maxMemoryBytes  = 0;
    double   branchScale     = 1.0;
    int      maxOutgroups    = -1;
    std::string maskMode     = "default";
    bool     remask          = false;
    bool     skipPreprocessor = false;
    bool     validateHal     = false;
    bool     noMonolithicHal = false;
    bool     verbose         = true;
};

struct EngineBinPaths {
    std::string lastzBin;
    std::string paffyBin;
    std::string faffyBin;
    std::string consolidatedBin;

    static EngineBinPaths discover(const char *argv0);
};

struct EngineRunStats {
    double planSeconds       = 0.0;
    double preprocessSeconds = 0.0;
    double alignAndConsSeconds = 0.0;
    double halExportSeconds  = 0.0;
    double totalWallSeconds  = 0.0;
    size_t totalChunkPairsAligned = 0;
    size_t totalAncestorsBuilt    = 0;
    uint64_t peakShmWindowBytes   = 0;
    size_t reclaimedSeqEvents     = 0;
};

EngineRunStats executeProgressiveWorkflow(const EngineRunOptions &opts, const EngineBinPaths &bins);

} // namespace rc_engine

#endif /* RC_ENGINE_DAG_SCHEDULER_H_ */
