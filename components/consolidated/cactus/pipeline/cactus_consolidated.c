/*
 * Released under the MIT license, see LICENSE.txt
 */

// gethostname and sysconf are POSIX, and this file is compiled as strict c99, which declares
// neither.  Ask for POSIX 2001 only; _GNU_SOURCE would also change declarations already in use here.
#define _POSIX_C_SOURCE 200112L
// On Mac, asking for POSIX hides _SC_NPROCESSORS_ONLN, which is an extension there too
#if defined(__APPLE__)
#define _DARWIN_C_SOURCE
#endif
#include <time.h>
#include <errno.h>
#include <getopt.h>
#include <string.h>
#include <math.h>
#include <dlfcn.h>
#include <sys/types.h>
#include <sys/resource.h>
#include <unistd.h>
#include "sonLib.h"
#include "cactus.h"
#include "cactus_setup.h"
#include "stCaf.h"
#include "poaBarAligner.h"
#include "cactusReference.h"
#include "addReferenceCoordinates.h"
#include "traverseFlowers.h"
#include "blockMLString.h"
#include "hal.h"
#include "convertAlignmentCoordinates.h"
#include "mimalloc.h"

// OpenMP
#if defined(_OPENMP)
#include <omp.h>
#endif

extern void rc_cons_elastic_bar_handshake(void);
extern void rc_cons_refresh_caf_lease(void);
extern void rc_cons_restore_post_bar_affinity(void);

static double rc_cons_cpu_sec(void) {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return (double)ru.ru_utime.tv_sec + (double)ru.ru_utime.tv_usec * 1e-6 +
               (double)ru.ru_stime.tv_sec + (double)ru.ru_stime.tv_usec * 1e-6;
    }
    return 0.0;
}

static void rc_cons_notify_ref_ready(void) {
    const char *fdEnv = getenv("RC_CONS_REF_READY_FD");
    if (fdEnv == NULL || fdEnv[0] == '\0') return;
    int fd = atoi(fdEnv);
    if (fd < 0) return;
    unsigned char tag = (unsigned char)'R';
    ssize_t w;
    do {
        w = write(fd, &tag, 1);
    } while (w < 0 && errno == EINTR);
    close(fd);
}

/*
 * TODOs:
 *
 * cleanup the python
 * cleanup input alignment format
 *
 */

/*
 * Retain freed pages instead of returning them to the OS.  abPOA allocates its DP matrix
 * with posix_memalign at gigabyte sizes and frees it per alignment window; by default
 * jemalloc hands those pages back and the next window faults them all in again.  Keeping
 * them trades memory for that fault traffic, and on real workloads the trade is lopsided.
 *
 * Every setting below was measured on VGP data (cactus_consolidated wall time, 64 cores,
 * nesting off).  The two marked "chosen" are what this function sets.
 *
 *   MammalsAnc0  dirty 10s  muzzy 0   (stock)      13433 s    90 GiB
 *                dirty 10s  muzzy 30s..5min     17700-19552 s ~92 GiB   REJECTED: slower than stock
 *                dirty 10s  muzzy -1               5573 s   282 GiB    2.4x
 *                dirty -1   muzzy -1               3224 s   299 GiB    4.2x   chosen
 *   AnuraAnc6    dirty -1   muzzy 0                9726 s   702 GiB   REJECTED: all the memory, half the speed
 *                dirty -1   muzzy -1               5483 s   686 GiB    1.8x   chosen
 *   oversize_threshold raised above the matrix size          +66% memory, +25% time   REJECTED
 *
 * Why the positive muzzy values lose to stock 0: a page then pays MADV_FREE *and* later
 * MADV_DONTNEED and still refaults, so it is strictly worse than either extreme.  Note the
 * stock muzzy_decay_ms in this build really is 0, not the 10000 the jemalloc docs suggest --
 * an explicit 10000 is the *worst* case, not a no-op.  Both decays are set because dirty
 * alone carries the entire memory cost for under half the speed, and muzzy on top of it is
 * nearly free.  oversize_threshold is additionally read-only after startup.
 *
 * On salamander Anc3 (22 Gb genomes) this and the nesting removal together took bar from
 * 76130 s to 6031 s and, unexpectedly, CAF from 29767 s to 23866 s.
 *
 * MALLOC_CONF only takes effect before main, and an environment variable set by a Toil
 * leader may not reach the worker, so this is done at runtime instead.  mallctl is looked
 * up rather than linked: builds with jemalloc off (Mac, CGL_DEBUG=ultra, legacy arch) then
 * simply find nothing and carry on.
 */
// A weak reference resolves to jemalloc's mallctl when it is linked and stays null when it
// is not, with no dlfcn and no _GNU_SOURCE (RTLD_DEFAULT is a GNU extension, and defining
// _GNU_SOURCE for this one call would change other declarations in this file).
#if defined(__APPLE__)
// Mach-O will not link a weak reference that nothing defines, and jemalloc is never linked on Mac
static int (*const mallctl)(const char *, void *, size_t *, void *, size_t) = NULL;
#else
extern int mallctl(const char *, void *, size_t *, void *, size_t) __attribute__((weak));
#endif

static void cactus_jemalloc_retain_pages(CactusParams *params) {
    // Which jemalloc actually got loaded.  Reported before anything below can return early:
    // retention off is exactly where an allocator comparison needs this, and it was the one
    // path that never reached it.  jemalloc is linked dynamically and its runpath is relative,
    // so LD_LIBRARY_PATH decides, and nothing else in the log records the outcome.
    int (*mallctl_fn)(const char *, void *, size_t *, void *, size_t) = mallctl;
    if (mallctl_fn == NULL) {
        // a statically linked jemalloc may not pull ctl.o in on a weak reference alone,
        // so ask the dynamic loader before giving up.  dlopen(NULL) and RTLD_LAZY are POSIX.
        void *self = dlopen(NULL, RTLD_LAZY);
        if (self != NULL) {
            *(void **)(&mallctl_fn) = dlsym(self, "mallctl");
        }
    }
    if (mallctl_fn != NULL) {
        const char *je_version = NULL;
        size_t je_version_sz = sizeof(je_version);
        if (mallctl_fn("version", &je_version, &je_version_sz, NULL, 0) == 0 && je_version != NULL) {
            st_logInfo("jemalloc version %s\n", je_version);
        }
    }

    // Retaining pages trades memory for speed and is sized for cluster nodes; on a small machine
    // it can exhaust memory (a caf-only run of a 5-genome fish ancestor went from 10 GB to 18 GB).
    // The <consolidated retain_pages> parameter decides: "0" leaves jemalloc's purging alone,
    // "1" retains, and "auto" (the shipped default) is resolved by the workflow against the memory
    // the job can get, and written as "0" or "1" into the config it hands this program; run by
    // hand with "auto" still present, retention is on. CACTUS_JEMALLOC_RETAIN=0 in the
    // environment switches it off regardless, for a benchmark harness.
    //
    // Except under strict overcommit (cactus_strictOvercommit), where retention is what keeps
    // jemalloc from running the process out of memory mappings, so it is on whatever retain_pages
    // says: the workflow decides on the leader, which cannot see how the node this lands on is set.
    // A glibc build (mallctl_fn NULL) has no such problem: the legacy release ran the same job under
    // strict overcommit with at most 944 mappings.
    bool strict = mallctl_fn != NULL && cactus_strictOvercommit();
    const char *retain = getenv("CACTUS_JEMALLOC_RETAIN");
    if (retain != NULL && strcmp(retain, "0") == 0) {
        st_logInfo("jemalloc page retention disabled by CACTUS_JEMALLOC_RETAIN=0\n");
        if (strict) {
            st_logCritical("WARNING: vm.overcommit_memory = 2 on this machine, and without page "
                           "retention jemalloc can run this process out of memory mappings "
                           "(vm.max_map_count), when allocations fail with memory to spare "
                           "(https://github.com/jemalloc/jemalloc/issues/1328)\n");
        }
        return;
    }
    bool overridden = false;
    if (cactusParams_has(params, 2, "consolidated", "retain_pages")) {
        char *setting = cactusParams_get_string(params, 2, "consolidated", "retain_pages");
        bool off = strcmp(setting, "0") == 0;
        // The workflow already logs this decision, with the resulting request beside it, which is
        // the part a reader can act on.  Report by exception here, as the failure path below does.
        st_logDebug("<consolidated retain_pages=\"%s\">: jemalloc page retention %s\n", setting, off ? "off" : "on");
        free(setting);
        if (off && !strict) {
            return;
        }
        overridden = off;
    }
    if (mallctl_fn == NULL) {
        st_logInfo("no jemalloc in this build, so page retention is not available\n");
        return;
    }
    if (strict) {
        long maxMapCount = -1;
        FILE *f = fopen("/proc/sys/vm/max_map_count", "r");
        if (f != NULL) {
            if (fscanf(f, "%ld", &maxMapCount) != 1) {
                maxMapCount = -1;
            }
            fclose(f);
        }
        const char *guard = getenv("CACTUS_RETENTION_OFF_MB");
        // Critical, so it shows at any log level: it changes how much memory the job will use.
        st_logCritical("vm.overcommit_memory = 2 on this machine (strict overcommit).  Under it jemalloc "
                       "gives freed memory back by remapping it, which can run this process out of "
                       "memory mappings (vm.max_map_count %ld) so that allocations fail with memory to "
                       "spare (https://github.com/jemalloc/jemalloc/issues/1328).  Turning jemalloc page "
                       "retention on to prevent it%s%s; expect more memory use than without "
                       "retention.\n",
                       maxMapCount, overridden ? ", overriding retain_pages=0" : "",
                       guard != NULL && atoll(guard) > 0 ? ", with the memory guard off" : "");
    }

    const char *names[2] = { "dirty_decay_ms", "muzzy_decay_ms" };
    bool applied = true;
    for (int w = 0; w < 2; w++) {
        ssize_t v = -1;   // never purge
        char key[64];
        // the default every arena created from here on inherits -- most of them, since
        // arenas are made lazily as threads first allocate and the OMP threads do not exist yet
        snprintf(key, sizeof(key), "arenas.%s", names[w]);
        int rc_default = mallctl_fn(key, NULL, NULL, &v, sizeof(v));

        // and the handful that already exist, one at a time: MALLCTL_ARENAS_ALL is
        // rejected here (EFAULT), so relying on it would silently leave them purging
        unsigned narenas = 0;
        size_t nsz = sizeof(narenas);
        int set = 0, declined = 0;
        if (mallctl_fn("arenas.narenas", &narenas, &nsz, NULL, 0) == 0) {
            for (unsigned i = 0; i < narenas; i++) {
                snprintf(key, sizeof(key), "arena.%u.%s", i, names[w]);
                if (mallctl_fn(key, NULL, NULL, &v, sizeof(v)) == 0) {
                    set++;
                } else {
                    declined++;   // uninitialised arenas refuse, harmlessly: they inherit
                }
            }
        }
        ssize_t readback = 0;
        size_t sz = sizeof(readback);
        snprintf(key, sizeof(key), "arenas.%s", names[w]);
        mallctl_fn(key, &readback, &sz, NULL, 0);
        // "declined" is the healthy case, not a failure: jemalloc pre-allocates arena slots but
        // only initialises the ones in use, and an uninitialised slot refuses the write -- it
        // inherits the default above when it is eventually created.  Only the default taking
        // matters, so that is what the one line reports; the rest is for --logDebug.
        if (rc_default != 0 || readback != -1) {
            applied = false;
        }
        st_logDebug("jemalloc %s: default rc=%i (reads back %" PRIi64 "), "
                    "%i of %u existing arenas set, %i declined\n",
                    names[w], rc_default, (int64_t)readback, set, narenas, declined);
    }
    // report by exception: the workflow has already logged which way it decided, so this only
    // speaks up when the decision could not be carried out.
    if (applied) {
        st_logDebug("jemalloc page retention applied: dirty_decay_ms and muzzy_decay_ms set to -1\n");
    } else if (strict) {
        st_logCritical("WARNING: jemalloc page retention could NOT be applied, so under strict "
                       "overcommit this process may run out of memory mappings\n");
    } else {
        st_logInfo("jemalloc page retention was requested but could NOT be applied; "
                   "pages will be returned to the OS\n");
    }
}

/*
 * Which machine this ran on. A run's phase timings are only comparable with another run's when
 * both ran on the same kind of node, and a heterogeneous cluster makes that easy to get wrong:
 * the batch system knows, but nothing it records reaches this log.
 */
static void cactus_log_host(void) {
    char hostname[256];
    if (gethostname(hostname, sizeof(hostname)) != 0) {
        strncpy(hostname, "unknown", sizeof(hostname));
    }
    hostname[sizeof(hostname) - 1] = '\0';

    char *model = NULL;
    FILE *cpuinfo = fopen("/proc/cpuinfo", "r"); // Linux only; elsewhere the model is simply not reported
    if (cpuinfo != NULL) {
        char line[512];
        while (fgets(line, sizeof(line), cpuinfo) != NULL) {
            if (strncmp(line, "model name", strlen("model name")) == 0) {
                char *value = strchr(line, ':');
                if (value != NULL) {
                    value++;
                    while (*value == ' ' || *value == '\t') {
                        value++;
                    }
                    size_t length = strlen(value);
                    while (length > 0 && (value[length - 1] == '\n' || value[length - 1] == ' ')) {
                        value[--length] = '\0';
                    }
                    model = stString_copy(value);
                }
                break;
            }
        }
        fclose(cpuinfo);
    }

    long processors = sysconf(_SC_NPROCESSORS_ONLN);
    st_logInfo("caf-host: %s cpu \"%s\" processors %ld\n", hostname, model != NULL ? model : "unknown", processors);
    free(model);
}

void usage() {
    fprintf(stderr, "cactus_consolidated, version 0.2\n");
    fprintf(stderr, "-l --logLevel : Set the log level\n");
    fprintf(stderr, "-p --params : [Required] The cactus config file\n");
    fprintf(stderr, "-f --outputFile : [Required] The file to write the combined cactus to hal output\n");
    fprintf(stderr, "-F --outputHalFastaFile : The file to write the sequences in to build the hal file.\n");
    fprintf(stderr, "-G --outputReferenceFile : The file to write the sequences of the reference in (used in the progressive recursion).\n");
    fprintf(stderr, "-s --sequences [Required unless --seqFile given] : eventName fastaFile/Directory]xN: The sequences\n");
    fprintf(stderr, "-e --seqFile [Required unless --sequences and --speciesTree give] : seqfile containing tree and sequences\n"); 
    fprintf(stderr, "-a --alignments : [Required] The alignments file\n");
    fprintf(stderr, "-S --secondaryAlignments : The secondary alignments file\n");
    fprintf(stderr, "-c --constraintAlignments : The constraint alignments file\n");
    fprintf(stderr, "-g --speciesTree : [Required unless --seqFile given] The species tree, which will form the skeleton of the event tree\n");
    fprintf(stderr, "-o --outgroupEvents : Leaf events in the species tree identified as outgroups\n");
    fprintf(stderr, "-r --referenceEvent : [Required] The name of the reference event\n");
    fprintf(stderr, "-t --runChecks : Run cactus checks after each stage, used for debugging\n");
    fprintf(stderr, "-T --threads : (int > 0) Use up to this many threads [default: all available]\n");
    fprintf(stderr, "-h --help : Print this help message\n");
}

static void parse_seqfile(const char *seqFilePath, char **outSequencesAndEvents, char **outSpeciesTree) {
    assert(seqFilePath != NULL && *outSequencesAndEvents == NULL && *outSpeciesTree == NULL);
    
    FILE *seq_file = fopen(seqFilePath, "r");
    if (!seq_file) {
        st_errAbort("unable to open input seqfile \"%s\"\n", seqFilePath);        
    }
    
    int64_t buf_size = 65536;
    char* buf = st_malloc(buf_size * sizeof(char));
    int64_t line_no = 0;
    stList *speciesEventsList = stList_construct3(0, free);
    while (benLine(&buf, &buf_size, seq_file) != -1) {
        if (strlen(buf) > 0 && buf[0] != '#') {
            if (line_no == 0) {
                *outSpeciesTree = stString_copy(buf);
            } else {
                stList *line_toks = stString_split(buf);
                if (stList_length(line_toks) != 2) {
                    st_errAbort("unable to parse seqfile line %d: %s\n", (int)line_no, buf);
                }
                stList_append(speciesEventsList, stString_copy((char*)stList_get(line_toks, 0)));
                stList_append(speciesEventsList, stString_copy((char*)stList_get(line_toks, 1)));                
            }
            ++line_no;
        }
    }
    if (stList_length(speciesEventsList) == 0) {
        st_errAbort("unable to parse empty seqfile %s\n", seqFilePath);
    }
    *outSequencesAndEvents = stString_join2(" ", speciesEventsList);

    stList_destruct(speciesEventsList);
    free(buf);
}

#include "mimalloc.h"
#include "rc_paf_mem.h"

static char *convertAlignments(char *alignmentsFile, Flower *flower) {
    char *tempFile = getTempFile();
    convertAlignmentCoordinates(alignmentsFile, tempFile, flower);
    return tempFile;
}

static void callBottomUp(Flower *flower, RecordHolder *rh, void *extraArg) {
    bottomUpNoDb(flower, rh, (Name)extraArg, 0, generateJukesCantorMatrix);
}

static void callHalFn(Flower *flower, RecordHolder *rh, void *extraArg) {
    makeHalFormatNoDb(flower, rh, (Name)extraArg, NULL);
}

static RecordHolder *doBottomUpTraversal(stList *flowerLayers,
                                         void (*bottomUpFn)(Flower *, RecordHolder *, void *), void *extraArgs) {
    /* Shared 256-shard concurrent RecordHolder across each layer: zero per-flower stHash allocation or serial merge! */
    RecordHolder *rh = recordHolder_construct();
    for (int64_t i = stList_length(flowerLayers) - 1; i > 0; i--) {
        stList *flowers = stList_get(flowerLayers, i);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (int64_t j = 0; j < stList_length(flowers); j++) {
            Flower *f = stList_get(flowers, j);
            st_randomSeed(flower_getName(f));
            bottomUpFn(f, rh, extraArgs);
        }
    }
    return rh;
}

// check if a reference fasta was provided with the --sequences option
// if it was, then we don't need to run the reference phase
static bool refSequenceProvided(char *sequenceFilesAndEvents, char *referenceEventString) {
    stList *sequenceFilesAndEventsList = stString_split(sequenceFilesAndEvents);

    bool found_ref = false;
    for (int64_t i = 0; i < stList_length(sequenceFilesAndEventsList) && !found_ref; i += 2) {
        char *eventName = stList_get(sequenceFilesAndEventsList, i);
        if (strcmp(eventName, referenceEventString) == 0) {
            found_ref = true;
        }
    }
    stList_destruct(sequenceFilesAndEventsList);    
    return found_ref;
}

// compute the total base lengths of each flower in parallel
stHash *compute_flower_length_hash(stList *flowers) {
    // compute lengths in parallel
    stList *flower_lengths = stList_construct2(stList_length(flowers));
#pragma omp parallel for schedule(dynamic)
    for (int64_t i = 0; i < stList_length(flowers); ++i) {
        stList_set(flower_lengths, i, (void*)flower_getTotalBaseLength((Flower*)stList_get(flowers, i)));
    }
    // add the lengths to the hash
    stHash *flower_to_length = stHash_construct();
    for (int64_t i = 0; i < stList_length(flowers); ++i) {
        stHash_insert(flower_to_length, stList_get(flowers, i), stList_get(flower_lengths, i));
    }
    stList_destruct(flower_lengths);
    return flower_to_length;
}

// Flowers of equal size are ordered by name.  The sort decides which flower gets
// which interval of names, so leaving equal-sized flowers to be separated by
// whatever qsort does with them would tie the output to the C library's sort.
static int flower_nameCmpFn(const void *a, const void *b) {
    return cactusMisc_nameCompare(flower_getName((Flower *)a), flower_getName((Flower *)b));
}

int flower_lengthCmpFn(const void *a, const void *b, void *flower_to_length_hash) {
    // Sort by hashed length value of the flowers
    int64_t i = (int64_t)stHash_search((stHash*)flower_to_length_hash, (void*)a);
    int64_t j = (int64_t)stHash_search((stHash*)flower_to_length_hash, (void*)b);
    return i < j ? 1 : (i > j ? -1 : flower_nameCmpFn(a, b)); // Sort in descending order
}

int flower_sizeCmpFn(const void *a, const void *b) {
    // Sort by number of caps the flowers contains
    int64_t i = flower_getCapNumber((Flower *)a), j = flower_getCapNumber((Flower *)b);
    return i < j ? 1 : (i > j ? -1 : flower_nameCmpFn(a, b)); // Sort in descending order
}

int main(int argc, char *argv[]) {
    time_t startTime = time(NULL);

    /*
     * Arguments/options
     */
    char *logLevelString = NULL;
    char *paramsFile = NULL;
    char *outputFile = NULL;
    char *outputHalFastaFile = NULL;
    char *outputReferenceFile = NULL;
    char *sequenceFilesAndEvents = NULL;
    char *seqFile = NULL;
    char *alignmentsFile = NULL;
    char *secondaryAlignmentsFile = NULL;
    char *constraintAlignmentsFile = NULL;
    char *speciesTree = NULL;
    char *outgroupEvents = NULL;
    char *referenceEventString = NULL;
    bool runChecks = 0;

    ///////////////////////////////////////////////////////////////////////////
    // (0) Parse the inputs handed by genomeCactus.py / setup stuff.
    ///////////////////////////////////////////////////////////////////////////

    //sleep(10);
    //assert(0);

    if(argc <= 1) {
        usage();
        return 0;
    }

    while (1) {
        static struct option long_options[] = { { "logLevel", required_argument, 0, 'l' },
                { "params", required_argument, 0, 'p' },
                { "outputFile", required_argument, 0, 'f' },
                { "outputHalFastaFile", required_argument, 0, 'F' },
                { "outputReferenceFile", required_argument, 0, 'G' },
                { "sequences", required_argument, 0, 's' },
                { "seqFile", required_argument, 0, 'e' },
                { "alignments", required_argument, 0, 'a' },
                { "secondaryAlignments", required_argument, 0, 'S' },
                { "speciesTree", required_argument, 0, 'g' },
                { "constraintAlignments", required_argument, 0, 'c' },
                { "outgroupEvents", required_argument, 0, 'o' },
                { "help", no_argument, 0, 'h' },
                { "referenceEvent", required_argument, 0, 'r' },
                { "runChecks", no_argument, 0, 't' },
                { "threads", required_argument, 0, 'T' }, 
                { 0, 0, 0, 0 } };

        int option_index = 0;

        int64_t key = getopt_long(argc, argv, "l:p:s:a:S:e:c:g:o:hr:F:G:tT:", long_options, &option_index);

        if (key == -1) {
            break;
        }

        switch (key) {
            case 'l':
                logLevelString = optarg;
                break;
            case 'p':
                paramsFile = optarg;
                break;
            case 'f':
                outputFile = optarg;
                break;
            case 'F':
                outputHalFastaFile = optarg;
                break;
            case 'G':
                outputReferenceFile = optarg;
                break;
            case 's':
                sequenceFilesAndEvents = optarg;
                break;
            case 'e':
                seqFile = optarg;
                break;                                
            case 'a':
                alignmentsFile = optarg;
                break;
            case 'S':
                secondaryAlignmentsFile = optarg;
                break;
            case 'c':
                constraintAlignmentsFile = optarg;
                break;
            case 'g':
                speciesTree = optarg;
                break;
            case 'o':
                outgroupEvents = optarg;
                break;
            case 'r':
                referenceEventString = optarg;
                break;
            case 't':
                runChecks = 1;
                break;
            case 'T':
            {
                int num_threads = 0;
                int si = sscanf(optarg, "%d", &num_threads);
                assert(si == 1 && num_threads > 0);
                omp_set_num_threads(num_threads);
                break;
            }
            case 'h':
                usage();
                return 0;
            default:
                usage();
                return 1;
        }
    }

    // Optional environment override (RABBIT_CONS_THREADS or CACTUS_CONS_THREADS)
    const char *envThreads = getenv("RABBIT_CONS_THREADS");
    if (envThreads == NULL || envThreads[0] == '\0') {
        envThreads = getenv("CACTUS_CONS_THREADS");
    }
    if (envThreads != NULL && envThreads[0] != '\0') {
        int nt = atoi(envThreads);
        if (nt > 0) {
            omp_set_num_threads(nt);
        }
    }

    // Phase 4 (v4.4): Distributed Stage-A BAR helper worker mode (reads RcFlowerTaskHeader batches on stdin, writes results on stdout)
    const char *barWorkerMode = getenv("RC_BAR_WORKER_MODE");
    if (barWorkerMode != NULL && strcmp(barWorkerMode, "1") == 0) {
        if (paramsFile == NULL) {
            st_errAbort("RC_BAR_WORKER_MODE=1 requires --params (-p)");
        }
        mi_option_set(mi_option_purge_delay, 2000);
        mi_option_set(mi_option_arena_eager_commit, 0);
        CactusParams *wParams = cactusParams_load(paramsFile);
        extern void rcBar_runDistributedWorkerLoop(CactusParams *params);
        rcBar_runDistributedWorkerLoop(wParams);
        cactusParams_destruct(wParams);
        return 0;
    }

    ///////////////////////////////////////////////////////////////////////////
    // (0) Check the inputs.
    ///////////////////////////////////////////////////////////////////////////

    if (paramsFile == NULL) {
        st_errAbort("must supply --params (-p)");
    }
    if (outputFile == NULL) {
        st_errAbort("must supply --outputFile (-f))");
    }
    if (sequenceFilesAndEvents == NULL && seqFile == NULL) {
        st_errAbort("must supply --sequences (-s) OR --seqFile (-e)");
    }
    if (alignmentsFile == NULL) {
        st_errAbort("must supply --alignments (-a)");
    }
    if (speciesTree == NULL && seqFile == NULL) {
        st_errAbort("must supply --speciesTree (-f) OR --seqFile (-e)");
    }
    if (referenceEventString == NULL) {
        st_errAbort("must supply --referenceEvent (-r)");
    }
    if (seqFile != NULL && (sequenceFilesAndEvents != NULL || speciesTree != NULL)) {
        st_errAbort("--seqFile (-e) cannot be used with --sequences (-s) or --speciesTree (-f)\n");
    }

    // Configure mimalloc bounded page purge delay (avoid 0ms page-fault thrashing AND avoid infinite 299 GiB retention)
    mi_option_set(mi_option_purge_delay, 2000);
    mi_option_set(mi_option_arena_eager_commit, 0);
    const char *rcTimingEnv = getenv("RC_CONS_TIMING");
    const int rcTimingOn = (rcTimingEnv != NULL && rcTimingEnv[0] == '1');
    double rcT0Wall = stCaf_now(), rcT0Cpu = rc_cons_cpu_sec();
    double rcSetupWall = 0.0, rcSetupCpu = 0.0;
    double rcCafWall   = 0.0, rcCafCpu   = 0.0;
    double rcBarWall   = 0.0, rcBarCpu   = 0.0;
    double rcRefWall   = 0.0, rcRefCpu   = 0.0;
    double rcC2hWall   = 0.0, rcC2hCpu   = 0.0;
    double rcBarExtendWall = 0.0, rcBarCoreWall = 0.0;
    double rcRefMakeWall = 0.0, rcRefBuLayersWall = 0.0, rcRefBuRootWall = 0.0, rcRefTdWall = 0.0;
    double rcC2hLayersWall = 0.0, rcC2hRootWall = 0.0, rcC2hHalfaWall = 0.0, rcC2hRefseqWall = 0.0;

    //////////////////////////////////////////////
    //Set up logging
    //////////////////////////////////////////////

    st_setLogLevelFromString(logLevelString);

    cactus_log_host();

    //////////////////////////////////////////////
    //Log the inputs
    //////////////////////////////////////////////

    st_logInfo("Params file: %s\n", paramsFile);
    st_logInfo("Output file string : %s\n", outputFile);
    st_logInfo("Output hal fasta file string : %s\n", outputHalFastaFile);
    st_logInfo("Output reference fasta file string : %s\n", outputReferenceFile);
    st_logInfo("Sequence files and events: %s\n", sequenceFilesAndEvents);
    st_logInfo("Alignments file: %s\n", alignmentsFile);
    st_logInfo("Secondary alignments file: %s\n", secondaryAlignmentsFile);
    st_logInfo("Constraint alignments file: %s\n", constraintAlignmentsFile);
    st_logInfo("Species tree: %s\n", speciesTree);
    st_logInfo("Outgroup events: %s\n", outgroupEvents);
    st_logInfo("Reference event: %s\n", referenceEventString);

    //////////////////////////////////////////////
    //Parse stuff
    //////////////////////////////////////////////

    // Load the params file
    CactusParams *params = cactusParams_load(paramsFile);

    cactus_jemalloc_retain_pages(params);

    if (cactusParams_has(params, 2, "reference", "reconstructionTree")) {
        char *reconstructionTree = cactusParams_get_string(params, 2, "reference", "reconstructionTree");
        st_logInfo("Taking the reconstruction branch lengths from %s\n", reconstructionTree);
        setReconstructionTree(reconstructionTree);
        free(reconstructionTree);
    }
    st_logInfo("Loaded the parameters files, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);

    // Load the cactus disk
    CactusDisk *cactusDisk = cactusDisk_construct();

    st_logInfo("Set up the cactus disk, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);

    // Load the seqfile
    if (seqFile) {
        parse_seqfile(seqFile, &sequenceFilesAndEvents, &speciesTree);
    }

    //////////////////////////////////////////////
    //Call cactus setup
    //////////////////////////////////////////////

    double tSetup = stCaf_now();
    Flower *flower = cactus_setup_first_flower(cactusDisk, params, speciesTree, outgroupEvents, sequenceFilesAndEvents);
    st_logInfo("Established the first Flower in the hierarchy (%.3fs), %" PRIi64 " seconds have elapsed\n", stCaf_now() - tSetup, time(NULL) - startTime);

    // The alignment sees the event tree's branch lengths and the reconstruction sees these
    EventTree_Iterator *eventIt = eventTree_getIterator(flower_getEventTree(flower));
    Event *event;
    while ((event = eventTree_getNext(eventIt)) != NULL) {
        // (the event tree keeps its lengths as floats)
        if (event_getParent(event) != NULL && fabs(getReconstructionBranchLength(event) - event_getBranchLength(event)) > 1e-6) {
            st_logInfo("Branch above %s: %g for alignment, %g for reconstruction\n", event_getHeader(event),
                       event_getBranchLength(event), getReconstructionBranchLength(event));
        }
    }
    eventTree_destructIterator(eventIt);

    if(runChecks) {
        flower_checkRecursive(flower);
        st_logInfo("Checked the first flower in the hierarchy, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);
    }

    // Get the Name of the reference event - do this early so we don't fail late in the process
    Event *referenceEvent = eventTree_getEventByHeader(flower_getEventTree(flower), referenceEventString);
    if (referenceEvent == NULL) {
        st_errAbort("Reference event %s not found in tree. Check your "
                    "--referenceEventString option", referenceEventString);
    }
    Name referenceEventName = event_getName(referenceEvent);

    // Check if we got the reference sequence as input
    bool skipReferencePhase = refSequenceProvided(sequenceFilesAndEvents, referenceEventString);

    //////////////////////////////////////////////
    //Convert alignment coordinates (in-memory mmap + OpenMP parallel, zero temp files!)
    //////////////////////////////////////////////

    double tPhase = stCaf_now();
    RcPafDataset *alignmentsDs = rcPafDataset_loadAndConvert(alignmentsFile, flower);
    RcPafDataset *secondaryDs = secondaryAlignmentsFile != NULL ? rcPafDataset_loadAndConvert(secondaryAlignmentsFile, flower) : NULL;
    RcPafDataset *constraintsDs = constraintAlignmentsFile != NULL ? rcPafDataset_loadAndConvert(constraintAlignmentsFile, flower) : NULL;
    st_logInfo("Converted alignment coordinates (%" PRIi64 " recs, %" PRIu64 " runs in %.3fs), %" PRIi64 " seconds have elapsed\n",
               alignmentsDs->numRecs, alignmentsDs->numRuns, stCaf_now() - tPhase, time(NULL) - startTime);

    //////////////////////////////////////////////
    //Strip the unique IDs
    //////////////////////////////////////////////

    tPhase = stCaf_now();
    stripUniqueIdsFromLeafSequences(flower);
    st_logInfo("Stripped any unique IDs (%.3fs), %" PRIi64 " seconds have elapsed\n", stCaf_now() - tPhase, time(NULL) - startTime);
    double rcCafStartW = stCaf_now(), rcCafStartC = rc_cons_cpu_sec();
    rcSetupWall = rcCafStartW - rcT0Wall;
    rcSetupCpu  = rcCafStartC - rcT0Cpu;

    //////////////////////////////////////////////
    //Call cactus caf
    //////////////////////////////////////////////

    tPhase = stCaf_now();
    assert(!flower_builtBlocks(flower));
    rc_cons_refresh_caf_lease();
    stCaf_setLeaseRefreshHook(rc_cons_refresh_caf_lease);
    caf_fromDatasets(flower, params, alignmentsDs, secondaryDs, constraintsDs, referenceEvent);
    stCaf_setLeaseRefreshHook(NULL);
    assert(flower_builtBlocks(flower));
    rcPafDataset_destruct(alignmentsDs);
    rcPafDataset_destruct(secondaryDs);
    rcPafDataset_destruct(constraintsDs);
    st_logInfo("Ran cactus caf (%.3fs), %" PRIi64 " seconds have elapsed\n", stCaf_now() - tPhase, time(NULL) - startTime);
    // Caf's melting rounds check the guard themselves, but stCaf_finish runs after the last of
    // them and is where salamander Anc3 crossed the limit unnoticed.
    cactus_retentionGuard();

    if(runChecks) {
        flower_checkRecursive(flower);
        st_logInfo("Checked the flowers in the hierarchy created by CAF, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);
    }

    // Benchmarking/profiling hook: stop here so that a run is not dominated by bar and reference.
    // No output files are written, so this must never be set in a real pipeline run.
    if (getenv("CACTUS_CAF_ONLY") != NULL) {
        st_logCritical("CACTUS_CAF_ONLY is set: stopping after caf, no output files will be written\n");
        return 0;
    }
    mi_collect(true);
    double rcBarHandshakeW = stCaf_now(), rcBarHandshakeC = rc_cons_cpu_sec();
    rcCafWall = rcBarHandshakeW - rcCafStartW;
    rcCafCpu  = rcBarHandshakeC - rcCafStartC;
    rc_cons_elastic_bar_handshake();
    double rcBarStartW = stCaf_now(), rcBarStartC = rc_cons_cpu_sec();

    //////////////////////////////////////////////
    //Call cactus bar
    //////////////////////////////////////////////

    if (cactusParams_get_int(params, 2, "bar", "runBar")) {
        tPhase = stCaf_now();
        stList *leafFlowers = extendFlowersAndSortParallel(flower, 1); // Parallel deterministic nested flowers + descending length sort
        rcBarExtendWall = stCaf_now() - tPhase;
        st_logInfo("Ran extended flowers ready for bar on %" PRIi64 " flowers (%.3fs), %" PRIi64 " seconds have elapsed\n",
                   stList_length(leafFlowers), rcBarExtendWall, time(NULL) - startTime);
        // Last chance before bar starts allocating: extending and sorting 18M flowers is minutes
        // of work with no other check in it.
        cactus_retentionGuard();

        tPhase = stCaf_now();
        bar(leafFlowers, params, cactusDisk, NULL);
        rcBarCoreWall = stCaf_now() - tPhase;
        st_logInfo("Ran cactus bar (%s) (%.3fs), %" PRIi64 " seconds have elapsed\n",
                   baseAligner_toString(baseAligner_constructFromCactusParams(params)), rcBarCoreWall, time(NULL) - startTime);

        stList_destruct(leafFlowers);
        mi_collect(true);

        if(runChecks) {
            flower_checkRecursive(flower);
            st_logInfo("Checked the flowers in the hierarchy created by BAR, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);
        }
    }

    //////////////////////////////////////////////
    //Call cactus reference
    //////////////////////////////////////////////
    double rcRefStartW = stCaf_now(), rcRefStartC = rc_cons_cpu_sec();
    rcBarWall = rcRefStartW - rcBarStartW;
    rcBarCpu  = rcRefStartC - rcBarStartC;
    rc_cons_restore_post_bar_affinity();

    // Get the flowers in the tree so that level 0 contains just the root flower,
    // level 1 contains the flowers that are children of the root flower, etc.
    stList *flowerLayers = getFlowerHierarchyInLayers(flower);
    for(int64_t i=0; i<stList_length(flowerLayers); i++) {
        // Sort by descending order of size, so that we start processing the
        // largest flower as quickly as possible
        sortFlowerLayerByCapSizeParallel(stList_get(flowerLayers, i));
    }
    st_logInfo("There are %" PRIi64 " layers in the flowers hierarchy\n", stList_length(flowerLayers));

    RecordHolder *rh = NULL;
    bool refDumpedEarly = false;
    if (!skipReferencePhase) {
        // Top-down this constructs the reference sequence
        tPhase = stCaf_now();
        for(int64_t i=0; i<stList_length(flowerLayers); i++) {
            stList *flowerLayer = stList_get(flowerLayers, i);
            st_logInfo("In the %" PRIi64 " layer there are %" PRIi64 " flowers in the flowers hierarchy\n", i,
                       stList_length(flowerLayer));
            cactus_make_reference(flowerLayer, referenceEventString, cactusDisk, params);
        }
        rcRefMakeWall = stCaf_now() - tPhase;
        st_logInfo("Ran cactus make reference (%.3fs), %" PRIi64 " seconds have elapsed\n", rcRefMakeWall, time(NULL) - startTime);
        mi_collect(true);

        // Bottom-up reference coordinates phase
        tPhase = stCaf_now();
        RecordHolder *rh = doBottomUpTraversal(flowerLayers, callBottomUp, (void *)referenceEventName);
        double tSub = stCaf_now() - tPhase;
        rcRefBuLayersWall = tSub;
        double tRoot = stCaf_now();
        // The traversal above left this thread's generator wherever the flowers it
        // happened to be handed took it, so seed the root flower like any other
        st_randomSeed(flower_getName(flower));
        bottomUpNoDb(flower, rh, referenceEventName, 1, generateJukesCantorMatrix);
        assert(recordHolder_size(rh) == 0);
        recordHolder_destruct(rh);
        rcRefBuRootWall = stCaf_now() - tRoot;
        st_logInfo("Ran cactus make reference bottom up coordinates (layers %.3fs, root %.3fs), %" PRIi64 " seconds have elapsed\n",
                   tSub, rcRefBuRootWall, time(NULL) - startTime);

        // Root Sequence 2-bit PackedStrings are now immutable: flush <event>.ref.fa and signal engine early!
        if (outputReferenceFile != NULL) {
            double tRefSeq = stCaf_now();
            FILE *refFh = st_fopen(outputReferenceFile, "w");
            getReferenceSequences(refFh, flower, referenceEventString);
            st_fclose(refFh, outputReferenceFile);
            rcC2hRefseqWall = stCaf_now() - tRefSeq;
            refDumpedEarly = true;
            st_logInfo("Dumped reference sequences early after bottomUp (%.3fs), %" PRIi64 " seconds have elapsed\n",
                       rcC2hRefseqWall, time(NULL) - startTime);
            rc_cons_notify_ref_ready();
        }

        // Top-down reference coordinates phase
        tPhase = stCaf_now();
        for(int64_t i=0; i<stList_length(flowerLayers); i++) {
            stList *flowers = stList_get(flowerLayers, i);
            int64_t nFlowers = stList_length(flowers);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic) if(nFlowers > 1)
#endif
            for(int64_t j=0; j<nFlowers; j++) {
                topDown(stList_get(flowers, j), referenceEventName);
            }
        }
        rcRefTdWall = stCaf_now() - tPhase;
        st_logInfo("Ran cactus make reference top down coordinates (%.3fs), %" PRIi64 " seconds have elapsed\n", rcRefTdWall, time(NULL) - startTime);
    } else {
        st_logInfo("Skipped reference phase because input sequence was provided for %s\n", referenceEventString);
    }
    
    if(runChecks) {
        flower_checkRecursive(flower);
        st_logInfo("Ran cactus check, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);
    }

    //////////////////////////////////////////////
    //Make c2h files, then build hal
    //////////////////////////////////////////////
    double rcC2hStartW = stCaf_now(), rcC2hStartC = rc_cons_cpu_sec();
    rcRefWall = rcC2hStartW - rcRefStartW;
    rcRefCpu  = rcC2hStartC - rcRefStartC;
    rc_cons_restore_post_bar_affinity();

    tPhase = stCaf_now();
    rh = doBottomUpTraversal(flowerLayers, callHalFn, (void *)referenceEventName);
    double tHalLayers = stCaf_now() - tPhase;
    rcC2hLayersWall = tHalLayers;
    rc_cons_restore_post_bar_affinity();
    double tHalRoot = stCaf_now();
    // c2h is line oriented and self delimiting, so a truncated one parses
    // perfectly and simply describes fewer threads -- it has to be checked here
    // because nothing downstream can tell it apart from a complete file
    FILE *fileHandle = st_fopen(outputFile, "w");
    makeHalFormatNoDb(flower, rh, referenceEventName, fileHandle);
    st_fclose(fileHandle, outputFile);
    assert(recordHolder_size(rh) == 0);
    recordHolder_destruct(rh);
    rcC2hRootWall = stCaf_now() - tHalRoot;
    st_logInfo("Ran cactus to hal stage (layers %.3fs, root %.3fs), %" PRIi64 " seconds have elapsed\n",
               tHalLayers, rcC2hRootWall, time(NULL) - startTime);

    //////////////////////////////////////////////
    //Get reference sequences
    //////////////////////////////////////////////

    if(outputHalFastaFile != NULL) {
        tPhase = stCaf_now();
        fileHandle = st_fopen(outputHalFastaFile, "w");
        printFastaSequences(flower, fileHandle, referenceEventName);
        st_fclose(fileHandle, outputHalFastaFile);
        rcC2hHalfaWall = stCaf_now() - tPhase;
        st_logInfo("Dumped sequences for hal file (%.3fs), %" PRIi64 " seconds have elapsed\n", rcC2hHalfaWall, time(NULL) - startTime);
    }

    if(outputReferenceFile != NULL && !refDumpedEarly) {
        tPhase = stCaf_now();
        fileHandle = st_fopen(outputReferenceFile, "w");
        getReferenceSequences(fileHandle, flower, referenceEventString);
        st_fclose(fileHandle, outputReferenceFile);
        rcC2hRefseqWall = stCaf_now() - tPhase;
        st_logInfo("Dumped reference sequences (%.3fs), %" PRIi64 " seconds have elapsed\n", rcC2hRefseqWall, time(NULL) - startTime);
        rc_cons_notify_ref_ready();
    }

    //////////////////////////////////////////////
    //Cleanup
    //////////////////////////////////////////////

    // Note: No temporary PAF files were written on disk, and caller's original input PAF is preserved!
    if (rcTimingOn) {
        double rcEndW = stCaf_now(), rcEndC = rc_cons_cpu_sec();
        rcC2hWall = rcEndW - rcC2hStartW;
        rcC2hCpu  = rcEndC - rcC2hStartC;
        double totW = rcEndW - rcT0Wall, totC = rcEndC - rcT0Cpu;
        fprintf(stderr,
            "[M::rc_cons_timing] {\"event\":\"%s\","
            "\"total_wall_s\":%.3f,\"total_cpu_s\":%.3f,\"total_avg_cores\":%.2f,"
            "\"setup_wall_s\":%.3f,\"setup_cpu_s\":%.3f,\"setup_avg_cores\":%.2f,"
            "\"caf_wall_s\":%.3f,\"caf_cpu_s\":%.3f,\"caf_avg_cores\":%.2f,"
            "\"bar_wall_s\":%.3f,\"bar_cpu_s\":%.3f,\"bar_avg_cores\":%.2f,"
            "\"bar_extend_wall_s\":%.3f,\"bar_core_wall_s\":%.3f,"
            "\"ref_wall_s\":%.3f,\"ref_cpu_s\":%.3f,\"ref_avg_cores\":%.2f,"
            "\"ref_make_wall_s\":%.3f,\"ref_bu_layers_wall_s\":%.3f,\"ref_bu_root_wall_s\":%.3f,\"ref_td_wall_s\":%.3f,"
            "\"c2h_wall_s\":%.3f,\"c2h_cpu_s\":%.3f,\"c2h_avg_cores\":%.2f,"
            "\"c2h_layers_wall_s\":%.3f,\"c2h_root_wall_s\":%.3f,\"c2h_halfa_wall_s\":%.3f,\"c2h_refseq_wall_s\":%.3f}\n",
            referenceEventString ? referenceEventString : "",
            totW, totC, totW > 1e-6 ? totC / totW : 0.0,
            rcSetupWall, rcSetupCpu, rcSetupWall > 1e-6 ? rcSetupCpu / rcSetupWall : 0.0,
            rcCafWall, rcCafCpu, rcCafWall > 1e-6 ? rcCafCpu / rcCafWall : 0.0,
            rcBarWall, rcBarCpu, rcBarWall > 1e-6 ? rcBarCpu / rcBarWall : 0.0,
            rcBarExtendWall, rcBarCoreWall,
            rcRefWall, rcRefCpu, rcRefWall > 1e-6 ? rcRefCpu / rcRefWall : 0.0,
            rcRefMakeWall, rcRefBuLayersWall, rcRefBuRootWall, rcRefTdWall,
            rcC2hWall, rcC2hCpu, rcC2hWall > 1e-6 ? rcC2hCpu / rcC2hWall : 0.0,
            rcC2hLayersWall, rcC2hRootWall, rcC2hHalfaWall, rcC2hRefseqWall);
    }
    st_logInfo("Cactus consolidated is done!, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);

    return 0; // Exit without cleaning

    // Cleanup the memory
    stList_destruct(flowerLayers);
    cactusParams_destruct(params);
    cactusDisk_destruct(cactusDisk);
    if (seqFile) {
        free(speciesTree);
        free(sequenceFilesAndEvents);
    }

    st_logInfo("Cactus consolidated cleanup is done!, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);

    //while(1);
    //assert(0);

    return 0;
}
