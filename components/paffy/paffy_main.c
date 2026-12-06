#include <stdio.h>
#include <string.h>
#include "../consolidated/deps/paffy/inc/paf.h"

int paffy_view_main(int argc, char *argv[]);
int paffy_add_mismatches_main(int argc, char *argv[]);
int paffy_chain_main(int argc, char *argv[]);
int paffy_dechunk_main(int argc, char *argv[]);
int paffy_dedupe_main(int argc, char *argv[]);
int paffy_filter_main(int argc, char *argv[]);
int paffy_invert_main(int argc, char *argv[]);
int paffy_left_align_main(int argc, char *argv[]);
int paffy_shatter_main(int argc, char *argv[]);
int paffy_split_file_main(int argc, char *argv[]);
int paffy_tile_main(int argc, char *argv[]);
int paffy_to_bed_main(int argc, char *argv[]);
int paffy_trim_main(int argc, char *argv[]);
int paffy_upconvert_main(int argc, char *argv[]);

static void usage(void) {
    fprintf(stderr, "rabbit-paffy: high-performance PAF manipulation toolkit for RabbitCactus\n");
    fprintf(stderr, "usage: paffy <command> [options]\n\n");
    fprintf(stderr, "commands:\n");
    fprintf(stderr, "  view            View and compute stats on PAF records\n");
    fprintf(stderr, "  add_mismatches  Replace M Cigar ops with =/X\n");
    fprintf(stderr, "  chain           Chain PAF alignments\n");
    fprintf(stderr, "  dechunk         Convert chunked PAF coordinates back to full contig coords\n");
    fprintf(stderr, "  dedupe          Remove duplicate PAF records\n");
    fprintf(stderr, "  filter          Filter PAF alignments by score/tile/size\n");
    fprintf(stderr, "  invert          Swap query and target in PAF records\n");
    fprintf(stderr, "  left_align      Left/canonically align indels\n");
    fprintf(stderr, "  shatter         Break PAF alignments into gapless blocks\n");
    fprintf(stderr, "  split_file      Split PAF file into multiple shards\n");
    fprintf(stderr, "  tile            Assign alignment coverage tile levels (tl:i)\n");
    fprintf(stderr, "  to_bed          Export query coverage intervals as BED\n");
    fprintf(stderr, "  trim            Trim low-identity alignment tails\n");
    fprintf(stderr, "  upconvert       Convert old lastz CIGAR/PAF format\n");
}

int main(int argc, char *argv[]) {
    paf_check_stdout_at_exit();
    if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        usage();
        return (argc < 2) ? 1 : 0;
    }
    const char *cmd = argv[1];
    if (strcmp(cmd, "view") == 0)           return paffy_view_main(argc - 1, argv + 1);
    if (strcmp(cmd, "add_mismatches") == 0) return paffy_add_mismatches_main(argc - 1, argv + 1);
    if (strcmp(cmd, "chain") == 0)          return paffy_chain_main(argc - 1, argv + 1);
    if (strcmp(cmd, "dechunk") == 0)        return paffy_dechunk_main(argc - 1, argv + 1);
    if (strcmp(cmd, "dedupe") == 0)         return paffy_dedupe_main(argc - 1, argv + 1);
    if (strcmp(cmd, "filter") == 0)         return paffy_filter_main(argc - 1, argv + 1);
    if (strcmp(cmd, "invert") == 0)         return paffy_invert_main(argc - 1, argv + 1);
    if (strcmp(cmd, "left_align") == 0)     return paffy_left_align_main(argc - 1, argv + 1);
    if (strcmp(cmd, "shatter") == 0)        return paffy_shatter_main(argc - 1, argv + 1);
    if (strcmp(cmd, "split_file") == 0)     return paffy_split_file_main(argc - 1, argv + 1);
    if (strcmp(cmd, "tile") == 0)           return paffy_tile_main(argc - 1, argv + 1);
    if (strcmp(cmd, "to_bed") == 0)         return paffy_to_bed_main(argc - 1, argv + 1);
    if (strcmp(cmd, "trim") == 0)           return paffy_trim_main(argc - 1, argv + 1);
    if (strcmp(cmd, "upconvert") == 0)      return paffy_upconvert_main(argc - 1, argv + 1);

    fprintf(stderr, "Unrecognized paffy command: %s\n", cmd);
    usage();
    return 1;
}
