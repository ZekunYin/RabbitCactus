#include "chal_cli.h"
#include "chal_maf_export.h"

#include <iostream>

using namespace chal;

int main(int argc, char **argv) {
    ChalCliParser parser("Convert .chal or .hal alignment database to MAF (drop-in for hal2maf)");
    parser.addArgument("halFile");
    parser.addArgument("mafFile");
    parser.addOption("refGenome", "");
    parser.addOption("refSequence", "");
    parser.addOption("refTargets", "");
    parser.addOption("start", "0");
    parser.addOption("length", "0");
    parser.addOption("rootGenome", "");
    parser.addOption("targetGenomes", "");
    parser.addOption("maxRefGap", "0");
    parser.addOption("maxBlockLen", "1000");
    parser.addFlag("noDupes");
    parser.addFlag("noAncestors");
    parser.addFlag("onlySequenceNames");
    parser.addFlag("unique");
    parser.addFlag("append");
    parser.addFlag("global");
    parser.addFlag("printTree");
    parser.addFlag("onlyOrthologs");
    parser.addFlag("keepEmptyRefBlocks");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &halPath = parser.getArg(0);
    if (detectAlignmentFormat(halPath) == AlignmentFileFormat::HDF5_HAL) {
        execStockHalTool("hal2maf", argc, argv);
    }

    try {
        ChalMafOptions opts;
        opts.halPath = halPath;
        opts.mafPath = cleanHalOptString(parser.getArg(1));
        opts.refGenomeName = parser.getStr("refGenome");
        opts.rootGenomeName = parser.getStr("rootGenome");
        opts.targetGenomes = parser.getStr("targetGenomes");
        opts.refSequenceName = parser.getStr("refSequence");
        opts.refTargetsPath = parser.getStr("refTargets");
        opts.start = parser.getInt64("start");
        opts.length = parser.getUInt64("length");
        opts.maxRefGap = parser.getUInt64("maxRefGap");
        opts.maxBlockLen = parser.getInt64("maxBlockLen");
        opts.noDupes = parser.getFlag("noDupes");
        opts.noAncestors = parser.getFlag("noAncestors");
        opts.ucscNames = !parser.getFlag("onlySequenceNames");
        opts.unique = parser.getFlag("unique");
        opts.append = parser.getFlag("append");
        opts.global = parser.getFlag("global");
        opts.printTree = parser.getFlag("printTree");
        opts.onlyOrthologs = parser.getFlag("onlyOrthologs");
        opts.keepEmptyRefBlocks = parser.getFlag("keepEmptyRefBlocks");

        int reqThreads = static_cast<int>(parser.getInt64("threads"));
        if (reqThreads <= 0) {
            if (const char *v = std::getenv("RABBIT_HAL2MAF_THREADS")) {
                reqThreads = std::atoi(v);
            }
        }
        opts.numThreads = resolveThreadCount(reqThreads);

        if ((opts.length != 0 || opts.start != 0) && opts.refSequenceName.empty()) {
            throw chal_exception("--start and --length require --refSequence");
        }
        if (!opts.rootGenomeName.empty() && !opts.targetGenomes.empty()) {
            throw chal_exception("--rootGenome and --targetGenomes options are mutually exclusive");
        }
        if (!opts.refTargetsPath.empty() &&
            (opts.start != 0 || opts.length != 0 || !opts.refSequenceName.empty())) {
            throw chal_exception("--refSequence, --start, and --length options are unsupported when using BED input");
        }

        ChalAlignment aln = ChalAlignment::open(opts.halPath, false, opts.numThreads);
        runChal2Maf(aln, opts);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
