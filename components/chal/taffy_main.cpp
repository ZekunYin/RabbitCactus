#include "chal_cli.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

extern "C" {
#include "taffy/inc/taf.h"
#include "sonLib.h"
int taf_norm_main(int argc, char *argv[]);
int taf_index_main(int argc, char *argv[]);
int taf_view_main(int argc, char *argv[]);
int taf_sort_main(int argc, char *argv[]);
int taf_stats_main(int argc, char *argv[]);
int taf_annotate_main(int argc, char *argv[]);
}

static void usage() {
    std::fprintf(stderr, "rabbit-taffy: CHAL0001-native TAF/MAF toolkit for RabbitCactus\n");
    std::fprintf(stderr, "usage: taffy <command> [options]\n\n");
    std::fprintf(stderr, "commands:\n");
    std::fprintf(stderr, "    view       MAF / TAF conversion and region extraction\n");
    std::fprintf(stderr, "    norm       normalize TAF/MAF blocks (natively supports -a <file.chal>)\n");
    std::fprintf(stderr, "    index      create a .tai index\n");
    std::fprintf(stderr, "    sort       sort the rows of a TAF/MAF file\n");
    std::fprintf(stderr, "    stats      print statistics of a TAF/MAF file\n");
    std::fprintf(stderr, "    annotate   annotate a TAF file with wiggle labels\n");
}

int main(int argc, char *argv[]) {
    /* If -a <halFile> is passed to `taffy norm` and the file is a legacy HDF5 .hal,
     * transparently delegate to stock `taffy` so existing HDF5 workflows never break! */
    if (argc >= 2 && std::strcmp(argv[1], "norm") == 0) {
        for (int i = 2; i < argc - 1; ++i) {
            if ((std::strcmp(argv[i], "-a") == 0 || std::strcmp(argv[i], "--halFile") == 0)) {
                const char *halPath = argv[i + 1];
                if (halPath && halPath[0] && chal::detectAlignmentFormat(halPath) != chal::AlignmentFileFormat::CHAL) {
                    chal::execStockHalTool("taffy", argc, argv);
                }
            }
        }
    }

    LW_check_stdout_at_exit();
    if (argc < 2 || std::strcmp(argv[1], "-h") == 0 || std::strcmp(argv[1], "--help") == 0) {
        usage();
        return 0;
    }
    if (std::strcmp(argv[1], "view") == 0)     return taf_view_main(argc - 1, argv + 1);
    if (std::strcmp(argv[1], "norm") == 0)     return taf_norm_main(argc - 1, argv + 1);
    if (std::strcmp(argv[1], "index") == 0)    return taf_index_main(argc - 1, argv + 1);
    if (std::strcmp(argv[1], "sort") == 0)     return taf_sort_main(argc - 1, argv + 1);
    if (std::strcmp(argv[1], "stats") == 0)    return taf_stats_main(argc - 1, argv + 1);
    if (std::strcmp(argv[1], "annotate") == 0) return taf_annotate_main(argc - 1, argv + 1);

    /* Delegate any rare subcommands (e.g. coverage) to stock taffy if available */
    chal::execStockHalTool("taffy", argc, argv);
    return 1;
}
