#include "remote_io.h"
#include "sonLib.h"
#ifdef USE_HTSLIB
#include "htslib/hfile.h"
#endif
#include <string.h>
#include <stdlib.h>
#include <errno.h>

bool is_url(const char *path) {
    if (path == NULL) return false;
    return strstr(path, "://") != NULL;
}

char *tai_path_for(const char *input) {
    assert(input != NULL);
    size_t n = strlen(input);
    char *ret = (char *) st_calloc(n + 5, sizeof(char));
    sprintf(ret, "%s.tai", input);
    return ret;
}

FILE *open_tai_for_reading(const char *path) {
    if (!is_url(path)) {
        return fopen(path, "r");
    }
#ifdef USE_HTSLIB
    hFILE *hf = hopen(path, "r");
    if (hf == NULL) return NULL;
    size_t cap = 65536, len = 0;
    char *buf = (char *) malloc(cap);
    for (;;) {
        if (len == cap) { cap *= 2; buf = (char *) realloc(buf, cap); }
        ssize_t n = hread(hf, buf + len, cap - len);
        if (n <= 0) break;
        len += (size_t) n;
    }
    hclose(hf);
    FILE *fh = tmpfile();
    fwrite(buf, 1, len, fh);
    free(buf);
    rewind(fh);
    return fh;
#else
    fprintf(stderr, "URL inputs require htslib support: %s\n", path);
    return NULL;
#endif
}
