#ifndef RC_ENGINE_MPI_RUNNER_H_
#define RC_ENGINE_MPI_RUNNER_H_

#include "rc_dag_scheduler.h"
#include "rc_mpi_transport.h"

#include <string>

namespace rc_engine {

struct MpiEngineOptions {
    EngineRunOptions base;
    std::string      shardSubtreesDir; /* Optional B10K clade-sharded .chal output directory */
    bool             resume = false;   /* Resume from committed ancestor checkpoints in workDir */
    bool             dedicatedCoord = false; /* Phase 1.1: Dedicate Rank 0 solely to DAG coordination */
};

EngineRunStats executeMpiProgressiveWorkflow(MpiTransport &mpi,
                                             const MpiEngineOptions &opts,
                                             const EngineBinPaths &bins);

} // namespace rc_engine

#endif /* RC_ENGINE_MPI_RUNNER_H_ */
