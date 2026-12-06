#include "chal_cli.h"

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <iostream>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace chal;

namespace {

inline void appendI64Text(std::vector<char> &buf, int64_t v) {
    char tmp[32];
    int n = std::snprintf(tmp, sizeof(tmp), "%lld", static_cast<long long>(v));
    if (n > 0) {
        buf.insert(buf.end(), tmp, tmp + n);
    }
}

inline void appendU64Text(std::vector<char> &buf, uint64_t v) {
    char tmp[32];
    int n = std::snprintf(tmp, sizeof(tmp), "%llu", static_cast<unsigned long long>(v));
    if (n > 0) {
        buf.insert(buf.end(), tmp, tmp + n);
    }
}

void writeAllFile(const std::string &path, const char *data, size_t len) {
    FILE *fp = std::fopen(path.c_str(), "wb");
    if (!fp) {
        throw chal_exception("Unable to open " + path + " for writing");
    }
    if (len > 0 && std::fwrite(data, 1, len, fp) != len) {
        std::fclose(fp);
        throw chal_exception("Failed writing to " + path);
    }
    if (std::fclose(fp) != 0) {
        throw chal_exception("Failed closing " + path);
    }
}

std::string realpathSafe(const std::string &p) {
    char buf[PATH_MAX];
    if (::realpath(p.c_str(), buf) != nullptr) {
        return std::string(buf);
    }
    return p;
}

std::string dirnameSafe(const std::string &p) {
    size_t s = p.find_last_of('/');
    return (s == std::string::npos) ? "." : p.substr(0, s);
}

bool isOurRabbitWrapper(const std::string &candPath, const std::string &selfDir) {
    std::string rp = realpathSafe(candPath);
    if (rp.find("rabbit-hal") != std::string::npos) {
        return true;
    }
    std::string candDir = realpathSafe(dirnameSafe(candPath));
    if (!selfDir.empty() && candDir == selfDir) {
        return true;
    }
    return false;
}

std::string locateStockBinary(const std::string &toolName, const std::string &explicitPath) {
    std::string selfExe = realpathSafe("/proc/self/exe");
    std::string selfDir = dirnameSafe(selfExe);
    std::string repoRoot = dirnameSafe(selfDir);
    std::string dropinDir = realpathSafe(repoRoot + "/dropin");

    auto validCand = [&](const std::string &c) -> bool {
        if (c.empty() || ::access(c.c_str(), X_OK) != 0) {
            return false;
        }
        std::string cDir = realpathSafe(dirnameSafe(c));
        if (cDir == selfDir || cDir == dropinDir || isOurRabbitWrapper(c, selfDir)) {
            return false;
        }
        return true;
    };

    if (!explicitPath.empty()) {
        if (::access(explicitPath.c_str(), X_OK) != 0) {
            throw chal_exception("Specified stock binary is not executable: " + explicitPath);
        }
        return explicitPath;
    }

    if (const char *envDir = std::getenv("REAL_HAL_BIN_DIR")) {
        std::string cand = std::string(envDir) + "/" + toolName;
        if (validCand(cand)) {
            return cand;
        }
    }

    if (const char *pathEnv = std::getenv("PATH")) {
        for (const std::string &d : splitChar(pathEnv, ':')) {
            if (d.empty()) continue;
            std::string cand = d + "/" + toolName;
            if (validCand(cand)) {
                return cand;
            }
        }
    }

    // Check common local/remote fixture binary locations as convenience fallback
    std::vector<std::string> extraDirs;
    if (const char *home = std::getenv("HOME")) {
        extraDirs.push_back(std::string(home) + "/workspace/rabbit-cactus-fixtures/bin");
        extraDirs.push_back(std::string(home) + "/workspace/cactus-hal-codec-20261126/bin");
    }
    for (const std::string &d : extraDirs) {
        std::string cand = d + "/" + toolName;
        if (validCand(cand)) {
            return cand;
        }
    }
    return "";
}

void runSubprocessChecked(const std::vector<std::string> &args) {
    std::vector<char *> cargs;
    cargs.reserve(args.size() + 1);
    for (const auto &s : args) {
        cargs.push_back(const_cast<char *>(s.c_str()));
    }
    cargs.push_back(nullptr);

    pid_t pid = ::fork();
    if (pid < 0) {
        throw chal_exception("fork() failed");
    }
    if (pid == 0) {
        ::execv(cargs[0], cargs.data());
        std::perror("execv");
        _exit(127);
    }
    int status = 0;
    while (::waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) {
            throw chal_exception("waitpid() failed");
        }
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        int code = WIFEXITED(status) ? WEXITSTATUS(status) : 128;
        throw chal_exception("Subprocess '" + args[0] + "' failed with exit code " + std::to_string(code));
    }
}

void writeSubtreeBundle(const ChalAlignment &aln, int32_t parentGIdx,
                        const std::string &c2hPath, const std::string &faPath, const std::string &nwPath) {
    const ChalGenome &pg = aln.genomes[static_cast<size_t>(parentGIdx)];

    // 1. Subtree Newick: (C0:b0,C1:b1,...)Parent;
    std::string nw;
    if (!pg.childGenomeIdxs.empty()) {
        nw.push_back('(');
        for (size_t i = 0; i < pg.childGenomeIdxs.size(); ++i) {
            if (i > 0) nw.push_back(',');
            const ChalGenome &cg = aln.genomes[static_cast<size_t>(pg.childGenomeIdxs[i])];
            nw.append(cg.name);
            if (std::isfinite(cg.branchLength)) {
                char bbuf[64];
                int n = std::snprintf(bbuf, sizeof(bbuf), ":%.17g", cg.branchLength);
                if (n > 0) nw.append(bbuf, static_cast<size_t>(n));
            }
        }
        nw.push_back(')');
    }
    nw.append(pg.name);
    nw.append(";\n");
    writeAllFile(nwPath, nw.data(), nw.size());

    // 2. Subtree .c2h and .fa
    std::vector<char> c2hBuf;
    std::vector<char> faBuf;
    c2hBuf.reserve(1024 * 1024);
    faBuf.reserve(pg.totalSequenceLength + 1024);

    auto appendSeqFa = [&](const ChalGenome &g, const ChalSequence &seq) {
        faBuf.push_back('>');
        faBuf.insert(faBuf.end(), seq.name.begin(), seq.name.end());
        faBuf.push_back('\n');
        if (seq.length > 0) {
            size_t oldSz = faBuf.size();
            faBuf.resize(oldSz + seq.length);
            if (!g.dnaAscii.empty()) {
                std::memcpy(faBuf.data() + oldSz, g.dnaAscii.data() + seq.startPos, seq.length);
            } else {
                unpackDnaSlice(g.dnaPacked.data(), seq.startPos, seq.length, faBuf.data() + oldSz);
            }
            faBuf.push_back('\n');
        }
    };

    // Emit parent sequences (bottom view = 1)
    // Note: segment Name in Cactus must be != NULL_NAME (0), so we use (b + 1) >= 1!
    for (const ChalSequence &seq : pg.sequences) {
        std::string sHdr = "s\t'" + pg.name + "'\t'" + seq.name + "'\t1\n";
        c2hBuf.insert(c2hBuf.end(), sHdr.begin(), sHdr.end());
        appendSeqFa(pg, seq);

        for (hal_size_t k = 0; k < seq.numBotSegs; ++k) {
            hal_index_t b = seq.botSegStart + static_cast<hal_index_t>(k);
            hal_index_t relStart = pg.botStart[static_cast<size_t>(b)] - seq.startPos;
            hal_size_t len = pg.botLength(b);
            c2hBuf.push_back('a');
            c2hBuf.push_back('\t');
            appendI64Text(c2hBuf, b + 1);
            c2hBuf.push_back('\t');
            appendI64Text(c2hBuf, relStart);
            c2hBuf.push_back('\t');
            appendU64Text(c2hBuf, len);
            c2hBuf.push_back('\n');
        }
    }

    // Emit child sequences (top view = 0)
    for (int32_t cGIdx : pg.childGenomeIdxs) {
        const ChalGenome &cg = aln.genomes[static_cast<size_t>(cGIdx)];
        for (const ChalSequence &seq : cg.sequences) {
            std::string sHdr = "s\t'" + cg.name + "'\t'" + seq.name + "'\t0\n";
            c2hBuf.insert(c2hBuf.end(), sHdr.begin(), sHdr.end());
            appendSeqFa(cg, seq);

            for (hal_size_t k = 0; k < seq.numTopSegs; ++k) {
                hal_index_t t = seq.topSegStart + static_cast<hal_index_t>(k);
                hal_index_t relStart = cg.topStart[static_cast<size_t>(t)] - seq.startPos;
                hal_size_t len = cg.topLength(t);
                hal_index_t pIdx = cg.topParent[static_cast<size_t>(t)];

                c2hBuf.push_back('a');
                c2hBuf.push_back('\t');
                appendI64Text(c2hBuf, relStart);
                c2hBuf.push_back('\t');
                appendU64Text(c2hBuf, len);
                if (pIdx != NULL_INDEX) {
                    c2hBuf.push_back('\t');
                    appendI64Text(c2hBuf, pIdx + 1);
                    c2hBuf.push_back('\t');
                    c2hBuf.push_back(cg.topParentRev[static_cast<size_t>(t)] ? '0' : '1');
                }
                c2hBuf.push_back('\n');
            }
        }
    }

    writeAllFile(c2hPath, c2hBuf.data(), c2hBuf.size());
    writeAllFile(faPath, faBuf.data(), faBuf.size());
}

} // namespace

int main(int argc, char **argv) {
    ChalCliParser parser("Losslessly convert a .chal archive to an official HDF5 .hal file");
    parser.addArgument("inChalFile");
    parser.addArgument("outHalFile");
    parser.addOption("stockHalAppend", "");
    parser.addOption("stockHalSetMetadata", "");
    parser.addOption("exportC2hDir", "");
    parser.addOption("tempDir", "");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    try {
        const std::string &inPath = parser.getArg(0);
        const std::string &outPath = parser.getArg(1);
        std::string hdf5Codec = parser.getStr("hdf5Codec");
        std::string exportDir = parser.getStr("exportC2hDir");
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));

        ChalAlignment aln = ChalAlignment::open(inPath, true, numThreads);
        if (aln.genomes.empty() || aln.rootGenomeIdx < 0) {
            throw chal_exception("Input .chal archive is empty");
        }
        // Unpack all DNA in parallel once
        for (ChalGenome &g : aln.genomes) {
            unpackFullGenomeDna(g.dnaPacked.data(), g.totalSequenceLength, g.dnaAscii, numThreads);
        }

        // Collect internal nodes in BFS order from root (or single root if 1-genome alignment)
        std::vector<int32_t> bfsParents;
        std::deque<int32_t> q = {aln.rootGenomeIdx};
        while (!q.empty()) {
            int32_t u = q.front();
            q.pop_front();
            const ChalGenome &g = aln.genomes[static_cast<size_t>(u)];
            if (!g.childGenomeIdxs.empty() || u == aln.rootGenomeIdx) {
                if (!g.childGenomeIdxs.empty() || aln.genomes.size() == 1) {
                    bfsParents.push_back(u);
                }
            }
            for (int32_t c : g.childGenomeIdxs) {
                q.push_back(c);
            }
        }

        if (!exportDir.empty()) {
            ::mkdir(exportDir.c_str(), 0775);
            for (size_t i = 0; i < bfsParents.size(); ++i) {
                const std::string &pName = aln.genomes[static_cast<size_t>(bfsParents[i])].name;
                std::string pref = exportDir + "/" + std::to_string(i) + "_" + pName;
                writeSubtreeBundle(aln, bfsParents[i], pref + ".c2h", pref + ".fa", pref + ".nw");
            }
            return 0;
        }

        std::string stockAppend = locateStockBinary("halAppendCactusSubtree", parser.getStr("stockHalAppend"));
        if (stockAppend.empty()) {
            throw chal_exception("Could not locate stock 'halAppendCactusSubtree' binary on PATH or REAL_HAL_BIN_DIR. "
                                 "Pass --stockHalAppend <path> or set REAL_HAL_BIN_DIR.");
        }
        std::string stockMeta = locateStockBinary("halSetMetadata", parser.getStr("stockHalSetMetadata"));

        // Choose fast temporary directory (/dev/shm if writable and spacious, else /tmp)
        std::string baseTmp = parser.getStr("tempDir");
        if (baseTmp.empty()) {
            if (::access("/dev/shm", W_OK | X_OK) == 0) {
                baseTmp = "/dev/shm";
            } else {
                baseTmp = "/tmp";
            }
        }
        std::string tmpTemplate = baseTmp + "/chal2hal_XXXXXX";
        std::vector<char> tmpBuf(tmpTemplate.begin(), tmpTemplate.end());
        tmpBuf.push_back('\0');
        char *madeDir = ::mkdtemp(tmpBuf.data());
        if (!madeDir) {
            throw chal_exception("mkdtemp failed in " + baseTmp);
        }
        std::string workDir(madeDir);

        auto cleanupWorkDir = [&]() {
            ::unlink((workDir + "/sub.c2h").c_str());
            ::unlink((workDir + "/sub.fa").c_str());
            ::unlink((workDir + "/sub.nw").c_str());
            ::rmdir(workDir.c_str());
        };

        try {
            ::unlink(outPath.c_str());
            std::string c2hTmp = workDir + "/sub.c2h";
            std::string faTmp = workDir + "/sub.fa";
            std::string nwTmp = workDir + "/sub.nw";

            for (size_t i = 0; i < bfsParents.size(); ++i) {
                writeSubtreeBundle(aln, bfsParents[i], c2hTmp, faTmp, nwTmp);
                std::vector<std::string> cmd = {stockAppend, c2hTmp, faTmp, nwTmp, outPath, "--inMemory"};
                if (!hdf5Codec.empty()) {
                    cmd.push_back("--hdf5Codec");
                    cmd.push_back(hdf5Codec);
                }
                runSubprocessChecked(cmd);
            }

            if (!stockMeta.empty()) {
                for (const auto &kv : aln.metaData) {
                    runSubprocessChecked({stockMeta, outPath, kv.first, kv.second});
                }
                for (const ChalGenome &g : aln.genomes) {
                    for (const auto &kv : g.metaData) {
                        runSubprocessChecked({stockMeta, outPath, kv.first, kv.second, "--genome", g.name});
                    }
                }
            }
        } catch (...) {
            cleanupWorkDir();
            throw;
        }
        cleanupWorkDir();
    } catch (const chal_exception &e) {
        std::cerr << "chal2hal error: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
