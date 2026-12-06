#include "chal_cli.h"

#include <cctype>
#include <deque>
#include <fstream>
#include <iostream>

using namespace chal;

namespace {

void writeSequenceFasta(std::ostream &os, const ChalGenome &g, const ChalSequence &seq,
                        hal_size_t start, hal_size_t length, hal_size_t lineWidth,
                        bool fullNames, bool upper) {
    if (start >= seq.length && seq.length > 0) {
        throw chal_exception("Out-of-range --start for sequence " + seq.name);
    }
    hal_size_t rem = (length == 0) ? (seq.length - start) : std::min(length, seq.length - start);
    os << '>' << (fullNames ? (g.name + "." + seq.name) : seq.name) << '\n';
    if (rem == 0) {
        return;
    }

    std::vector<char> seqBuf(rem);
    unpackDnaSlice(g.dnaPacked.data(), seq.startPos + static_cast<hal_index_t>(start), rem, seqBuf.data());
    if (upper) {
        for (char &c : seqBuf) {
            if (c >= 'a' && c <= 'z') {
                c = static_cast<char>(c - ('a' - 'A'));
            }
        }
    }

    if (lineWidth == 0) {
        os.write(seqBuf.data(), static_cast<std::streamsize>(rem));
        os.put('\n');
    } else {
        size_t pos = 0;
        while (pos < rem) {
            size_t chunk = std::min(static_cast<size_t>(lineWidth), static_cast<size_t>(rem) - pos);
            os.write(seqBuf.data() + pos, static_cast<std::streamsize>(chunk));
            os.put('\n');
            pos += chunk;
        }
    }
}

} // namespace

int main(int argc, char **argv) {
    ChalCliParser parser("Export sequences from a .chal or .hal database to FASTA (drop-in for hal2fasta)");
    parser.addArgument("inHalPath");
    parser.addArgument("genome");
    parser.addOption("outFaPath", "stdout");
    parser.addFlag("ucscSequenceNames");
    parser.addOption("lineWidth", "80");
    parser.addOption("sequence", "");
    parser.addOption("start", "0");
    parser.addOption("length", "0");
    parser.addFlag("subtree");
    parser.addFlag("upper");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &halPath = parser.getArg(0);
    if (detectAlignmentFormat(halPath) == AlignmentFileFormat::HDF5_HAL) {
        execStockHalTool("hal2fasta", argc, argv);
    }

    try {
        const std::string &genomeName = parser.getArg(1);
        std::string outFaPath = parser.getStr("outFaPath");
        bool fullNames = parser.getFlag("ucscSequenceNames");
        hal_size_t lineWidth = parser.getUInt64("lineWidth");
        std::string seqName = parser.getStr("sequence");
        hal_size_t start = parser.getUInt64("start");
        hal_size_t length = parser.getUInt64("length");
        bool subtree = parser.getFlag("subtree");
        bool upper = parser.getFlag("upper");
        int numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));

        if (subtree && (start != 0 || length != 0 || !seqName.empty())) {
            throw chal_exception("--start, --length, and --sequence cannot be used with --subtree");
        }

        ChalAlignment aln = ChalAlignment::open(halPath, false, numThreads);
        if (aln.genomes.empty()) {
            throw chal_exception("input hal alignment is empty");
        }

        std::ofstream ofile;
        if (outFaPath != "stdout") {
            ofile.open(outFaPath, std::ios::out | std::ios::binary);
            if (!ofile) {
                throw chal_exception("Error opening output file " + outFaPath);
            }
        }
        std::ostream &outStream = (outFaPath == "stdout") ? std::cout : ofile;

        std::deque<std::string> bfsQueue = {genomeName};
        while (!bfsQueue.empty()) {
            std::string curName = bfsQueue.front();
            bfsQueue.pop_front();
            const ChalGenome *g = aln.openGenome(curName);
            if (g == nullptr) {
                throw chal_exception("Genome " + curName + " not found");
            }
            aln.loadGenomeDna(g->genomeIdx, numThreads);

            if (!seqName.empty()) {
                const ChalSequence *seq = g->getSequence(seqName);
                if (seq == nullptr) {
                    throw chal_exception("Sequence " + seqName + " not found in genome " + curName);
                }
                writeSequenceFasta(outStream, *g, *seq, start, length, lineWidth, fullNames, upper);
            } else if (start == 0 && length == 0) {
                for (const ChalSequence &seq : g->sequences) {
                    writeSequenceFasta(outStream, *g, seq, 0, 0, lineWidth, fullNames, upper);
                }
            } else {
                // Genome-level coordinate range
                hal_size_t end = (length == 0) ? g->totalSequenceLength : std::min(g->totalSequenceLength, start + length);
                hal_size_t cur = start;
                while (cur < end) {
                    const ChalSequence *seq = g->getSequenceBySite(static_cast<hal_index_t>(cur));
                    if (seq == nullptr) {
                        break;
                    }
                    hal_size_t seqRelStart = cur - static_cast<hal_size_t>(seq->startPos);
                    hal_size_t seqTake = std::min(end - cur, seq->length - seqRelStart);
                    writeSequenceFasta(outStream, *g, *seq, seqRelStart, seqTake, lineWidth, fullNames, upper);
                    cur += seqTake;
                }
            }

            if (subtree) {
                for (int32_t cIdx : g->childGenomeIdxs) {
                    bfsQueue.push_back(aln.genomes[static_cast<size_t>(cIdx)].name);
                }
            }
        }

        outStream.flush();
        if (!outStream) {
            throw chal_exception("Failed writing FASTA output to " + outFaPath);
        }
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
