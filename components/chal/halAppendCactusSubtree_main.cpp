#include "chal_cli.h"

#include <iostream>

using namespace chal;

int main(int argc, char **argv) {
    ChalCliParser parser("Append a cactus .c2h/.fa/.nw subtree to a .chal archive (drop-in for halAppendCactusSubtree)");
    parser.addArgument("c2hFile");
    parser.addArgument("faFile");
    parser.addArgument("newickFile");
    parser.addArgument("outputHalPath");
    parser.addOption("outgroups", "");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    try {
        const std::string &c2hPath = parser.getArg(0);
        const std::string &faPath = parser.getArg(1);
        const std::string &nwPath = parser.getArg(2);
        const std::string &outPath = parser.getArg(3);
        std::string ogStr = parser.getStr("outgroups");
        std::vector<std::string> outgroups = ogStr.empty() ? std::vector<std::string>{} : splitChar(ogStr, ',');
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));
        int zstdLevel = static_cast<int>(parser.getInt64("zstdLevel"));

        AlignmentFileFormat fmt = detectAlignmentFormat(outPath);
        if (fmt == AlignmentFileFormat::HDF5_HAL) {
            execStockHalTool("halAppendCactusSubtree", argc, argv);
        }

        ChalAlignment aln;
        bool updateInPlace = false;
        if (fmt == AlignmentFileFormat::CHAL) {
            aln = ChalAlignment::open(outPath, false, numThreads);
            updateInPlace = true;
        }

        appendCactusSubtree(aln, c2hPath, faPath, nwPath, outgroups, numThreads);
        aln.save(outPath, updateInPlace, numThreads, zstdLevel);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
