#include <stdio.h>
#include <string.h>
#include "../consolidated/deps/paffy/inc/paf.h"

int faffy_chunk_main(int argc, char *argv[]);
int faffy_extract_main(int argc, char *argv[]);
int faffy_merge_main(int argc, char *argv[]);

static void usage(void) {
    fprintf(stderr, "rabbit-faffy: FASTA chunking/merging toolkit for RabbitCactus\n");
    fprintf(stderr, "usage: faffy <command> [options]\n\n");
    fprintf(stderr, "commands:\n");
    fprintf(stderr, "  chunk    Split FASTA sequences into overlapping chunks\n");
    fprintf(stderr, "  extract  Extract sub-intervals from FASTA\n");
    fprintf(stderr, "  merge    Re-assemble chunked FASTA sequences\n");
}

int main(int argc, char *argv[]) {
    paf_check_stdout_at_exit();
    if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        usage();
        return (argc < 2) ? 1 : 0;
    }
    const char *cmd = argv[1];
    if (strcmp(cmd, "chunk") == 0)   return faffy_chunk_main(argc - 1, argv + 1);
    if (strcmp(cmd, "extract") == 0) return faffy_extract_main(argc - 1, argv + 1);
    if (strcmp(cmd, "merge") == 0)   return faffy_merge_main(argc - 1, argv + 1);

    fprintf(stderr, "Unrecognized faffy command: %s\n", cmd);
    usage();
    return 1;
}
