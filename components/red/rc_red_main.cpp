#include "rc_red_engine.h"

#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>

#include "src/nonltr/ChromosomeOneDigit.h"
#include "src/nonltr/HMM.h"
#include "src/nonltr/Scanner.h"
#include "src/utility/Util.h"

using namespace std;
using namespace nonltr;
using namespace utility;

int main(int argc, char *argv[]) {
    if (argc == 2 && (string(argv[1]) == "--help" || string(argv[1]) == "-h" || string(argv[1]) == "--version")) {
        cout << "RabbitRed (deterministic OpenMP Red 2.0 drop-in for RabbitCactus)\n";
        return 0;
    }

    const set<string> validFlags = {
        "-len", "-gnm", "-ord", "-gau", "-thr",
        "-hmi", "-seq", "-sci", "-tbl", "-sco", "-hmo",
        "-msk", "-rpt", "-cnd", "-dir",
        "-min", "-mincopy", "-cap", "-sketch", "-frm",
        "-threads", "-sketchThreads"
    };

    if (argc <= 1 || (argc % 2) != 1) {
        cerr << "Usage: Red -gnm <genome_dir> -msk <out_dir> [-cap 99.8] [-sketch 1] [-mincopy 8] [-threads N]\n";
        return EXIT_FAILURE;
    }

    map<string, string> params;
    for (int i = 1; i < argc - 1; i += 2) {
        string flag = argv[i];
        string val  = argv[i + 1];
        if (validFlags.count(flag) == 0) {
            cerr << "Invalid argument: " << flag << " " << val << endl;
            return EXIT_FAILURE;
        }
        params[flag] = val;
    }

    if (params.count("-thr") && atoi(params["-thr"].c_str()) < 1) {
        cerr << "The threshold cannot be less than 1." << endl;
        return EXIT_FAILURE;
    }
    if (params.count("-min") && atoi(params["-min"].c_str()) < 0) {
        cerr << "The minimum of the observed count of k-mers cannot be less than 0." << endl;
        return EXIT_FAILURE;
    }
    if (params.count("-mincopy") && atoi(params["-mincopy"].c_str()) < 0) {
        cerr << "The minimum copy number cannot be less than 0." << endl;
        return EXIT_FAILURE;
    }
    if (params.count("-cap")) {
        double c = atof(params["-cap"].c_str());
        if (c <= 0.0 || c >= 100.0) {
            cerr << "The count cap is a percentile and must be above 0 and below 100." << endl;
            return EXIT_FAILURE;
        }
    }
    if (params.count("-sketch") && params["-sketch"] != "0" && params["-sketch"] != "1") {
        cerr << "The sketch option is 0 (off) or 1 (on)." << endl;
        return EXIT_FAILURE;
    }
    if (params.count("-frm")) {
        int f = atoi(params["-frm"].c_str());
        if (f != Scanner::FRMT_POS && f != Scanner::FRMT_BED) {
            cerr << "Invalid -frm value: " << f << endl;
            return EXIT_FAILURE;
        }
    }

    int threads = params.count("-threads") ? atoi(params["-threads"].c_str()) : 0;

    try {
        if (params.count("-gnm")) {
            return rc_red::run_red_cli_params(&params, threads);
        } else if (params.count("-hmi")) {
            if (!params.count("-seq") || !params.count("-sci") || !params.count("-len")) {
                cerr << "-hmi requires -seq, -sci, and -len." << endl;
                return EXIT_FAILURE;
            }
            int k = atoi(params["-len"].c_str());
            HMM hmm(params["-hmi"]);
            ChromosomeOneDigit chrom(params["-seq"]);
            Scanner scanner(&hmm, k, &chrom, params["-sci"]);
            if (params.count("-rpt")) {
                int f = params.count("-frm") ? atoi(params["-frm"].c_str()) : Scanner::FRMT_POS;
                scanner.printIndex(params["-rpt"], false, f);
            }
            if (params.count("-msk")) {
                Chromosome oChrom(params["-seq"]);
                scanner.printMasked(params["-msk"], oChrom, false);
            }
            return EXIT_SUCCESS;
        } else {
            cerr << "Either -gnm or -hmi is required." << endl;
            return EXIT_FAILURE;
        }
    } catch (const std::exception &e) {
        cerr << endl << "Red failed: " << e.what() << endl;
        return EXIT_FAILURE;
    }
}
