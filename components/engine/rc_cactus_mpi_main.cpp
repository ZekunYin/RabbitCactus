#include "rc_mpi_runner.h"
#include "rc_zygote.h"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using namespace rc_engine;

namespace {

static uint64_t parseHumanBytes(const std::string &s) {
    if (s.empty()) return 0;
    size_t endIdx = 0;
    double val = std::stod(s, &endIdx);
    std::string suf = s.substr(endIdx);
    while (!suf.empty() && std::isspace(static_cast<unsigned char>(suf.front()))) suf.erase(suf.begin());
    if (suf.empty()) return static_cast<uint64_t>(val);
    char c = static_cast<char>(std::toupper(static_cast<unsigned char>(suf[0])));
    bool bin = (suf.size() >= 2 && (suf[1] == 'i' || suf[1] == 'I'));
    double base = bin ? 1024.0 : 1000.0;
    double mult = 1.0;
    switch (c) {
        case 'K': mult = base; break;
        case 'M': mult = base * base; break;
        case 'G': mult = base * base * base; break;
        case 'T': mult = base * base * base * base; break;
        default: break;
    }
    return static_cast<uint64_t>(val * mult);
}

static void printHelp() {
    std::cerr << "rabbit-cactus-mpi: Distributed Cluster MPI + OpenMP Progressive Cactus Engine (Mode 1A)\n"
              << "Usage: mpirun -np <R> rabbit-cactus-mpi [<jobStore>] <seqFile> <outputHal> [options]\n\n"
              << "Options:\n"
              << "  --configFile <xml>      Custom Cactus configuration XML (default: embedded 94b1d5b6 XML)\n"
              << "  --root <event>          Subtree ancestor root to reconstruct\n"
              << "  --maxCores <N>          Total CPU threads per physical node [default: all hardware threads]\n"
              << "  --consCores <N>         Max threads per cactus_consolidated job [default: maxCores]\n"
              << "  --shardSubtrees <dir>   Write B10K distributed per-ancestor .chal shards + manifest.json\n"
              << "  --noMonolithicHal       Skip Rank-0 monolithic .hal merge when --shardSubtrees is set\n"
              << "  --workDir <dir>         Shared scratch/checkpoint directory across cluster nodes\n"
              << "  --resume                Resume from completed leaf/ancestor checkpoints in --workDir\n"
              << "  --dedicatedCoord        Dedicate Rank 0 solely to DAG control-plane scheduling (recommended at >=256 ranks)\n"
              << "  --maxOutgroups <N>      Override max_num_outgroups\n"
              << "  --chromInfo <tsv>       Sex chromosome specification file\n"
              << "  --branchScale <float>   Scale branch lengths by factor [default: 1.0]\n"
              << "  --maskMode <mode>       Masking mode (default, red, none)\n"
              << "  --remask                Enable remasking of over-masked contigs\n"
              << "  --skipPreprocessor      Skip Red repeat masking preprocessor\n"
              << "  --validate              Verify all leaf genome sequences in output .chal\n"
              << "  --logFile <path>        Write execution summary to log file\n";
}

} // namespace

int main(int argc, char **argv) {
    /*
     * CRITICAL: Fork clean tiny Pre-MPI Zygote server strictly BEFORE MPI_Init_thread()!
     * Thereafter, the MPI process NEVER calls fork(), eliminating InfiniBand UCX RDMA
     * Copy-On-Write receive buffer corruption and multi-GB PTE-copy stalls.
     */
    ZygoteClient::initBeforeMpi();
    struct ZygoteShutdownGuard {
        ~ZygoteShutdownGuard() { ZygoteClient::shutdown(); }
    } zygGuard;

    MpiTransport mpi(&argc, &argv);

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "-h") == 0 || std::strcmp(argv[i], "--help") == 0) {
            if (mpi.rank() == 0) printHelp();
            return 0;
        }
    }

    MpiEngineOptions mopts;
    auto &opts = mopts.base;
    std::vector<std::string> posArgs;

    try {
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto nextVal = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for option " + arg);
                return argv[++i];
            };

            if (arg == "--configFile")            opts.configPath       = nextVal();
            else if (arg == "--root")             opts.rootEvent        = nextVal();
            else if (arg == "--chromInfo")        opts.chromInfoPath    = nextVal();
            else if (arg == "--workDir")          opts.workDir          = nextVal();
            else if (arg == "--logFile")          opts.logFilePath      = nextVal();
            else if (arg == "--shardSubtrees")    { mopts.shardSubtreesDir = nextVal(); opts.shardSubtreesDir = mopts.shardSubtreesDir; }
            else if (arg == "--noMonolithicHal")  opts.noMonolithicHal = true;
            else if (arg == "--resume")           mopts.resume         = true;
            else if (arg == "--dedicatedCoord")   mopts.dedicatedCoord = true;
            else if (arg == "--maxCores" || arg == "--threads") opts.maxCores = std::stoi(nextVal());
            else if (arg == "--consCores")        opts.consCores        = std::stoi(nextVal());
            else if (arg == "--maxMemory")        opts.maxMemoryBytes   = parseHumanBytes(nextVal());
            else if (arg == "--branchScale")      opts.branchScale      = std::stod(nextVal());
            else if (arg == "--maxOutgroups")     opts.maxOutgroups     = std::stoi(nextVal());
            else if (arg == "--maskMode")         opts.maskMode         = nextVal();
            else if (arg == "--remask")           opts.remask           = true;
            else if (arg == "--skipPreprocessor") opts.skipPreprocessor = true;
            else if (arg == "--validate")         opts.validateHal      = true;
            else if (arg == "--stats" || arg == "--latest" || arg == "--restart" ||
                     arg == "--fastga" || arg == "--realTimeLogging") {
                if (arg == "--realTimeLogging" && i + 1 < argc &&
                    (std::strcmp(argv[i + 1], "true") == 0 || std::strcmp(argv[i + 1], "True") == 0 ||
                     std::strcmp(argv[i + 1], "false") == 0 || std::strcmp(argv[i + 1], "False") == 0)) {
                    ++i;
                }
            } else if (arg == "--binariesMode" || arg == "--batchSystem" || arg == "--coordinationDir" ||
                       arg == "--clean" || arg == "--consMemory" || arg == "--consRetainPages" ||
                       arg == "--lastzCores" || arg == "--lastzMemory" || arg == "--logLevel" ||
                       arg == "--hdf5Codec" || arg == "--intermediateResultsUrl" || arg == "--containerImage") {
                if (i + 1 < argc && argv[i + 1][0] != '-') ++i;
            } else if (!arg.empty() && arg[0] != '-') {
                posArgs.push_back(arg);
            } else if (posArgs.size() >= 3 && i + 1 < argc && argv[i + 1][0] != '-') {
                ++i;
            }
        }

        if (opts.noMonolithicHal && !mopts.shardSubtreesDir.empty() && !posArgs.empty()) {
            opts.seqFilePath = (posArgs.size() == 1) ? posArgs[0] : posArgs[1];
            opts.outputHalPath.clear();
        } else if (posArgs.size() == 1 && !mopts.shardSubtreesDir.empty()) {
            opts.seqFilePath = posArgs[0];
        } else if (posArgs.size() == 2) {
            opts.seqFilePath   = posArgs[0];
            opts.outputHalPath = posArgs[1];
        } else if (posArgs.size() >= 3) {
            opts.seqFilePath   = posArgs[1];
            opts.outputHalPath = posArgs[2];
        } else {
            if (mpi.rank() == 0) printHelp();
            return 1;
        }
        if (opts.noMonolithicHal && !mopts.shardSubtreesDir.empty()) {
            opts.outputHalPath.clear();
        }

        EngineBinPaths bins = EngineBinPaths::discover(argv[0]);
        EngineRunStats st   = executeMpiProgressiveWorkflow(mpi, mopts, bins);

        if (mpi.rank() == 0) {
            std::cerr << "[rabbit-cactus-mpi] Progressive alignment across " << mpi.world_size()
                      << " MPI ranks (" << mpi.num_nodes() << " nodes) finished in "
                      << st.totalWallSeconds << "s (plan=" << st.planSeconds
                      << "s, preprocess=" << st.preprocessSeconds
                      << "s, align+cons=" << st.alignAndConsSeconds
                      << "s, hal_export=" << st.halExportSeconds
                      << "s; ancestors=" << st.totalAncestorsBuilt
                      << ", chunk_pairs=" << st.totalChunkPairsAligned << ")\n";
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[Rank " << mpi.rank() << "] rabbit-cactus-mpi error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
