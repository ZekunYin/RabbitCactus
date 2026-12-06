#include "chal_cli.h"

#include <iostream>
#include <memory>

using namespace chal;

int main(int argc, char **argv) {
    ChalCliParser parser("Append a subtree .chal into a main .chal alignment (drop-in for halAppendSubtree)");
    parser.addArgument("mainFile");
    parser.addArgument("appendFile");
    parser.addArgument("parentName");
    parser.addArgument("rootName");
    parser.addOption("bridgeFile", "");
    parser.addOption("branchLength", "0.0");
    parser.addFlag("noMarkAncestors");
    parser.addFlag("merge");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    try {
        const std::string &mainPath = parser.getArg(0);
        const std::string &appendPath = parser.getArg(1);
        const std::string &parentName = parser.getArg(2);
        const std::string &rootName = parser.getArg(3);
        std::string bridgePath = parser.getStr("bridgeFile");
        double branchLength = parser.getDouble("branchLength");
        bool noMarkAncestors = parser.getFlag("noMarkAncestors");
        bool merge = parser.getFlag("merge");
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));
        int zstdLevel = static_cast<int>(parser.getInt64("zstdLevel"));

        AlignmentFileFormat mainFmt = detectAlignmentFormat(mainPath);
        AlignmentFileFormat appFmt = detectAlignmentFormat(appendPath);
        if (mainFmt == AlignmentFileFormat::HDF5_HAL || appFmt == AlignmentFileFormat::HDF5_HAL) {
            execStockHalTool("halAppendSubtree", argc, argv);
        }

        ChalAlignment mainAln = ChalAlignment::open(mainPath, false, numThreads);
        ChalAlignment appendAln = ChalAlignment::open(appendPath, false, numThreads);
        std::unique_ptr<ChalAlignment> bridgeAln;
        if (!merge) {
            if (bridgePath.empty()) {
                throw chal_exception("need a bridge alignment if not merging nodes");
            }
            bridgeAln = std::make_unique<ChalAlignment>(ChalAlignment::open(bridgePath, false, numThreads));
        }

        appendHalSubtree(mainAln, appendAln, bridgeAln.get(), parentName, rootName, branchLength, merge,
                         noMarkAncestors, numThreads);
        mainAln.save(mainPath, true, numThreads, zstdLevel);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
