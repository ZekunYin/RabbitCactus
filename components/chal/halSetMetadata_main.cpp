#include "chal_cli.h"

#include <iostream>

using namespace chal;

int main(int argc, char **argv) {
    ChalCliParser parser("Set metadata for a .chal or .hal alignment or genome (drop-in for halSetMetadata)");
    parser.addArgument("halFile");
    parser.addArgument("key");
    parser.addArgument("value");
    parser.addOption("genome", "");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &halPath = parser.getArg(0);
    if (detectAlignmentFormat(halPath) == AlignmentFileFormat::HDF5_HAL) {
        execStockHalTool("halSetMetadata", argc, argv);
    }

    try {
        const std::string &key = parser.getArg(1);
        const std::string &val = parser.getArg(2);
        std::string genomeName = parser.getStr("genome");
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));
        int zstdLevel = static_cast<int>(parser.getInt64("zstdLevel"));

        ChalAlignment aln = ChalAlignment::open(halPath, false, numThreads);
        if (genomeName.empty()) {
            aln.metaData[key] = val;
        } else {
            ChalGenome *g = aln.openGenomeMutable(genomeName);
            if (g == nullptr) {
                throw chal_exception("No genome named " + genomeName + " in alignment");
            }
            g->metaData[key] = val;
        }
        aln.save(halPath, true, numThreads, zstdLevel);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
