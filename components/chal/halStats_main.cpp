#include "chal_cli.h"

#include <algorithm>
#include <iostream>

using namespace chal;

namespace {

void collectPreorder(const ChalAlignment &aln, int32_t gIdx, std::vector<int32_t> &out) {
    if (gIdx < 0) {
        return;
    }
    out.push_back(gIdx);
    for (int32_t c : aln.genomes[static_cast<size_t>(gIdx)].childGenomeIdxs) {
        collectPreorder(aln, c, out);
    }
}

} // namespace

int main(int argc, char **argv) {
    ChalCliParser parser("Retrieve statistics from a .chal or .hal database (drop-in for halStats)");
    parser.addArgument("halFile");
    parser.addFlag("genomes");
    parser.addOption("sequences", "");
    parser.addOption("sequenceStats", "");
    parser.addOption("bedSequences", "");
    parser.addFlag("tree");
    parser.addFlag("branches");
    parser.addOption("span", "");
    parser.addOption("spanRoot", "");
    parser.addOption("children", "");
    parser.addFlag("root");
    parser.addOption("parent", "");
    parser.addOption("branchLength", "");
    parser.addOption("numSegments", "");
    parser.addOption("baseComp", "");
    parser.addOption("genomeMetaData", "");
    parser.addFlag("metaData");
    parser.addOption("chromSizes", "");
    parser.addOption("topSegments", "");
    parser.addOption("bottomSegments", "");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &path = parser.getArg(0);
    if (detectAlignmentFormat(path) == AlignmentFileFormat::HDF5_HAL) {
        execStockHalTool("halStats", argc, argv);
    }

    try {
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));
        ChalAlignment aln = ChalAlignment::open(path, false, numThreads);

        auto requireGenome = [&](const std::string &name) -> const ChalGenome & {
            const ChalGenome *g = aln.openGenome(name);
            if (g == nullptr) {
                throw chal_exception("Genome " + name + " not found.");
            }
            return *g;
        };

        if (parser.getFlag("genomes")) {
            if (!aln.genomes.empty()) {
                std::vector<int32_t> order;
                collectPreorder(aln, aln.rootGenomeIdx, order);
                for (size_t i = 0; i < order.size(); ++i) {
                    if (i > 0) {
                        std::cout << ' ';
                    }
                    std::cout << aln.genomes[static_cast<size_t>(order[i])].name;
                }
                std::cout << '\n';
            }
        } else if (!parser.getStr("sequences").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("sequences"));
            for (size_t i = 0; i < g.sequences.size(); ++i) {
                if (i > 0) {
                    std::cout << ',';
                }
                std::cout << g.sequences[i].name;
            }
            std::cout << '\n';
        } else if (parser.getFlag("tree")) {
            std::cout << aln.getNewickTree() << '\n';
        } else if (!parser.getStr("sequenceStats").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("sequenceStats"));
            if (!g.sequences.empty()) {
                std::cout << "SequenceName, Length, NumTopSegments, NumBottomSegments\n";
                for (const ChalSequence &seq : g.sequences) {
                    std::cout << seq.name << ", " << seq.length << ", " << seq.numTopSegs << ", " << seq.numBotSegs
                              << '\n';
                }
            }
            std::cout << '\n';
        } else if (!parser.getStr("bedSequences").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("bedSequences"));
            for (const ChalSequence &seq : g.sequences) {
                std::cout << seq.name << '\t' << 0 << '\t' << seq.length << '\n';
            }
        } else if (!parser.getStr("chromSizes").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("chromSizes"));
            for (const ChalSequence &seq : g.sequences) {
                std::cout << seq.name << '\t' << seq.length << '\n';
            }
        } else if (parser.getFlag("branches")) {
            std::vector<int32_t> order;
            collectPreorder(aln, aln.rootGenomeIdx, order);
            bool first = true;
            for (int32_t idx : order) {
                if (aln.genomes[static_cast<size_t>(idx)].parentGenomeIdx >= 0) {
                    if (!first) {
                        std::cout << ' ';
                    }
                    first = false;
                    std::cout << aln.genomes[static_cast<size_t>(idx)].name;
                }
            }
            std::cout << '\n';
        } else if (!parser.getStr("children").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("children"));
            for (size_t i = 0; i < g.childGenomeIdxs.size(); ++i) {
                if (i > 0) {
                    std::cout << ' ';
                }
                std::cout << aln.genomes[static_cast<size_t>(g.childGenomeIdxs[i])].name;
            }
            std::cout << '\n';
        } else if (!parser.getStr("parent").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("parent"));
            if (g.parentGenomeIdx >= 0) {
                std::cout << aln.genomes[static_cast<size_t>(g.parentGenomeIdx)].name << '\n';
            }
        } else if (parser.getFlag("root")) {
            if (aln.rootGenomeIdx >= 0) {
                std::cout << aln.genomes[static_cast<size_t>(aln.rootGenomeIdx)].name << '\n';
            }
        } else if (!parser.getStr("branchLength").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("branchLength"));
            if (g.parentGenomeIdx >= 0) {
                std::cout << g.branchLength << '\n';
            }
        } else if (!parser.getStr("numSegments").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("numSegments"));
            std::cout << g.numTopSegs << ' ' << g.numBotSegs << '\n';
        } else if (!parser.getStr("genomeMetaData").empty()) {
            const ChalGenome &g = requireGenome(parser.getStr("genomeMetaData"));
            for (const auto &kv : g.metaData) {
                std::cout << kv.first << '\t' << kv.second << '\n';
            }
        } else if (parser.getFlag("metaData")) {
            for (const auto &kv : aln.metaData) {
                std::cout << kv.first << '\t' << kv.second << '\n';
            }
        } else if (!parser.getStr("span").empty() || !parser.getStr("spanRoot").empty()) {
            bool keepRoot = !parser.getStr("spanRoot").empty();
            std::string arg = keepRoot ? parser.getStr("spanRoot") : parser.getStr("span");
            std::vector<std::string> names = splitChar(arg, ',');
            std::vector<int32_t> inIds;
            for (const auto &nm : names) {
                inIds.push_back(requireGenome(nm).genomeIdx);
            }
            std::vector<uint8_t> mask = aln.getSpanningTreeMask(inIds);
            for (size_t i = 0; i < aln.genomes.size(); ++i) {
                if (!mask[i]) {
                    continue;
                }
                const ChalGenome &g = aln.genomes[i];
                if (keepRoot || (g.parentGenomeIdx >= 0 && mask[static_cast<size_t>(g.parentGenomeIdx)])) {
                    std::cout << g.name << ' ';
                }
            }
            std::cout << '\n';
        } else if (!parser.getStr("baseComp").empty()) {
            std::vector<std::string> toks = splitChar(parser.getStr("baseComp"), ',');
            if (toks.size() != 2) {
                throw chal_exception("Invalid value for --baseComp");
            }
            const ChalGenome &g = requireGenome(toks[0]);
            hal_size_t step = static_cast<hal_size_t>(std::stoull(toks[1]));
            if (step == 0) {
                throw chal_exception("step cannot be 0 in --baseComp");
            }
            aln.loadGenomeDna(g.genomeIdx, numThreads);
            if (step >= g.totalSequenceLength) {
                step = 1;
            }
            uint64_t nA = 0, nC = 0, nG = 0, nT = 0;
            for (hal_size_t p = 0; p < g.totalSequenceLength; p += step) {
                char c = dnaUnpackBase(g.dnaPacked.data(), static_cast<hal_index_t>(p));
                switch (c) {
                case 'a': case 'A': ++nA; break;
                case 'c': case 'C': ++nC; break;
                case 'g': case 'G': ++nG; break;
                case 't': case 'T': ++nT; break;
                default: break;
                }
            }
            double tot = static_cast<double>(nA + nC + nG + nT);
            std::cout << (nA / tot) << '\t' << (nC / tot) << '\t' << (nG / tot) << '\t' << (nT / tot) << '\n';
        } else if (!parser.getStr("topSegments").empty() || !parser.getStr("bottomSegments").empty()) {
            bool top = !parser.getStr("topSegments").empty();
            const ChalGenome &g = requireGenome(top ? parser.getStr("topSegments") : parser.getStr("bottomSegments"));
            if (top) {
                aln.loadGenomeTop(g.genomeIdx, numThreads);
                for (const ChalSequence &seq : g.sequences) {
                    for (hal_size_t i = 0; i < seq.numTopSegs; ++i) {
                        hal_index_t idx = seq.topSegStart + static_cast<hal_index_t>(i);
                        hal_index_t s = g.topStart[static_cast<size_t>(idx)] - seq.startPos;
                        hal_index_t e = g.topStart[static_cast<size_t>(idx) + 1] - seq.startPos;
                        std::cout << seq.name << '\t' << s << '\t' << e << '\n';
                    }
                }
            } else {
                aln.loadGenomeBot(g.genomeIdx, numThreads);
                for (const ChalSequence &seq : g.sequences) {
                    for (hal_size_t i = 0; i < seq.numBotSegs; ++i) {
                        hal_index_t idx = seq.botSegStart + static_cast<hal_index_t>(i);
                        hal_index_t s = g.botStart[static_cast<size_t>(idx)] - seq.startPos;
                        hal_index_t e = g.botStart[static_cast<size_t>(idx) + 1] - seq.startPos;
                        std::cout << seq.name << '\t' << s << '\t' << e << '\n';
                    }
                }
            }
        } else {
            // Default bare halStats summary (parsed by cactus_validate.py!)
            std::cout << "\nhal v" << HAL_COMPAT_VERSION << "\n";
            std::cout << aln.getNewickTree() << "\n\n";
            std::cout << "GenomeName, NumChildren, Length, NumSequences, NumTopSegments, NumBottomSegments\n";
            std::vector<int32_t> order;
            collectPreorder(aln, aln.rootGenomeIdx, order);
            for (int32_t idx : order) {
                const ChalGenome &g = aln.genomes[static_cast<size_t>(idx)];
                std::cout << g.name << ", " << g.childGenomeIdxs.size() << ", " << g.totalSequenceLength << ", "
                          << g.sequences.size() << ", " << g.numTopSegs << ", " << g.numBotSegs << '\n';
            }
            std::cout << '\n';
        }
        std::cout.flush();
        if (!std::cout) {
            throw chal_exception("Failed writing halStats output to stdout");
        }
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
