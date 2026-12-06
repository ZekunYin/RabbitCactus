/*
 * Scanner.cpp
 *
 *  Created on: Aug 19, 2013
 *      Author: Hani Zakaria Girgis, PhD
 */
#include "Scanner.h"

#include <algorithm>
#include <climits>
#include <omp.h>

namespace nonltr {

Scanner::Scanner(HMM * hmmIn, int kIn, ChromosomeOneDigit * chromIn,
		string scoresFile) {
	// ToDo: Fix this operation
	string msg("Scanning file of scores is temporarily disabled.");
	throw InvalidOperationException(msg);

	hmm = hmmIn;
	k = kIn;
	chrom = chromIn;
	segmentList = chrom->getSegment();
	scorer = NULL;
	scoreList = new vector<int>();
	ifstream in(scoresFile.c_str());
	if (in) {
		string header;
		getline(in, header);

		string score;
		while (in >> score) {
			scoreList->push_back(atoi(score.c_str()));
		}
		in.close();
	} else {
		string msg(scoresFile);
		msg.append(" does not exist.");
		throw FileDoesNotExistException(msg);
	}

	regionList = new vector<ILocation *>();

	// Start scanning
	start();
}

Scanner::Scanner(HMM * hmmIn, int kIn, ChromosomeOneDigit * chromIn,
		ITableView<unsigned long, int> * table) {
	hmm = hmmIn;
	k = kIn;

	chrom = chromIn;
	segmentList = chrom->getSegment();
	scorer = new Scorer(chrom, table);
	scorer->takeLog(hmm->getBase());
	scoreList = scorer->getScores();
	regionList = new vector<ILocation *>();

	// Start scanning
	start();
}

Scanner::~Scanner() {
	releaseScores();

	Util::deleteInVector(regionList);
	delete regionList;
}

/**
 * Free the per-base score array; only the regions are wanted after start().
 *
 * The forward-strand Scanner is kept alive while the reverse complement and the
 * reverse are scanned, so its four-bytes-per-base scores would otherwise sit in
 * memory next to theirs -- eight bytes per base of the longest sequence, which
 * on a multi-gigabase chromosome is tens of gigabytes.  printScores is the only
 * thing that still needs the scores and it has no caller, so releasing them as
 * soon as scanning is done costs nothing.
 */
void Scanner::releaseScores() {
	if (scorer != NULL) {
		// The Scorer owns scoreList.
		delete scorer;
		scorer = NULL;
	} else if (scoreList != NULL) {
		scoreList->clear();
		delete scoreList;
	}
	scoreList = NULL;
}

void Scanner::start() {
	check();

	decode();

	extendByK();

	merge();
}

void Scanner::check() {
	if (chrom->size() != scoreList->size()) {
		string msg("The size of the sequence is not the same as the size of ");
		msg.append("the scores. The size of sequence is: ");
		msg.append(Util::int2string(chrom->size()));
		msg.append(". The size of the scores is: ");
		msg.append(Util::int2string(scoreList->size()));
		msg.append(".");
		throw InvalidStateException(msg);
	}
}

void Scanner::decode() {
	int segmentCount = segmentList->size();
	if (!omp_in_parallel() && segmentCount >= 4) {
		vector<vector<ILocation *> > perSeg(segmentCount);
		#pragma omp parallel for schedule(dynamic, 1)
		for (int tt = 0; tt < segmentCount; tt++) {
			vector<int> * segment = segmentList->at(tt);
			hmm->decode(segment->at(0), segment->at(1), scoreList, perSeg[tt]);
		}
		size_t total = 0;
		for (int tt = 0; tt < segmentCount; tt++) total += perSeg[tt].size();
		regionList->reserve(regionList->size() + total);
		for (int tt = 0; tt < segmentCount; tt++) {
			regionList->insert(regionList->end(), perSeg[tt].begin(), perSeg[tt].end());
		}
		return;
	}
	for (int tt = 0; tt < segmentCount; tt++) {
		vector<int> * segment = segmentList->at(tt);
		hmm->decode(segment->at(0), segment->at(1), scoreList, *regionList);
	}
}

void Scanner::extendByK() {
	int regionCount = regionList->size();
	if (regionCount > 0) {
		int firstCandIndex = 0;
		int lastCandIndex = 0;
		int segmentNumber = segmentList->size();
		for (int i = 0; i < segmentNumber; i++) {
			vector<int> * s = segmentList->at(i);
			ILocation * c = regionList->at(firstCandIndex);
			// Sometimes a segment have no repeats
			if (Util::isOverlapping(s->at(0), s->at(1), c->getStart(),
					c->getEnd())) {
				lastCandIndex = extendByKHelper(s->at(0), s->at(1),
						firstCandIndex);
				firstCandIndex = lastCandIndex + 1;
				if (firstCandIndex >= regionCount) {
					break;
				}
			}
		}
	}
}

int Scanner::extendByKHelper(int segStart, int segEnd, int firstCandIndex) {
	ILocation * cand = regionList->at(firstCandIndex);

	// Make sure that the first region is overlapping with the segment
	if (!Util::isOverlapping(segStart, segEnd, cand->getStart(),
			cand->getEnd())) {
		string msg("The first region is not overlapping with the segment.");
		msg.append(" Region: ");
		msg.append(Util::int2string(cand->getStart()));
		msg.append(":");
		msg.append(Util::int2string(cand->getEnd()));
		msg.append(" Segment: ");
		msg.append(Util::int2string(segStart));
		msg.append(":");
		msg.append(Util::int2string(segEnd));
		throw InvalidInputException(msg);
	}

	int lastCandIndex = -1;
	int candidateNumber = regionList->size();
	for (int c = firstCandIndex; c < candidateNumber; c++) {
		ILocation * cand = regionList->at(c);
		if (Util::isOverlapping(segStart, segEnd, cand->getStart(),
				cand->getEnd())) {
			int newEnd = cand->getEnd() + k - 1;
			if (newEnd > segEnd) {
				newEnd = segEnd;
			}
			cand->setEnd(newEnd);
			lastCandIndex = c;
		} else {
			break;
		}
	}

	if (lastCandIndex < 0) {
		string msg("The index of the last region cannot be negative.");
		throw InvalidStateException(msg);
	}

	return lastCandIndex;
}

/**
 * Collapse overlapping neighbours in the (sorted) region list.
 *
 * This used to erase the absorbed region from the middle of the vector, which
 * shifts everything after it.  On a repeat-rich chromosome the list holds
 * millions of regions and a large fraction of them merge -- extendByK widens
 * every one of them by k-1 first -- so the shifting alone was quadratic.  The
 * same merges are done here by compacting in place: one forward pass, each
 * surviving region written to its final slot.
 */
void Scanner::merge() {
	const int regionCount = regionList->size();
	if (regionCount == 0) {
		return;
	}

	int write = 0;
	for (int read = 1; read < regionCount; read++) {
		ILocation * kept = (*regionList)[write];
		ILocation * region = (*regionList)[read];

		int pStart = kept->getStart();
		int pEnd = kept->getEnd();
		int regionStart = region->getStart();
		int regionEnd = region->getEnd();

		if (Util::isOverlapping(pStart, pEnd, regionStart, regionEnd)) {
			if (regionEnd > pEnd) {
				kept->setEnd(regionEnd);
			}
			delete region;
		} else {
			write++;
			(*regionList)[write] = region;
		}
	}

	regionList->resize(write + 1);
}

void Scanner::mergeWithOtherRegions(const vector<ILocation *> * otherList) {
	vector<ILocation *> * mergedList = new vector<ILocation *>();

	int i = 0;
	int j = 0;
	int iLimit = regionList->size();
	int jLimit = otherList->size();

	mergedList->reserve(iLimit + jLimit);

	// Continue until one list is finished
	while (i < iLimit && j < jLimit) {
		ILocation * iLoc = regionList->at(i);
		ILocation * jLoc = otherList->at(j);

		if (iLoc->getStart() < jLoc->getStart()) {
			mergedList->push_back(iLoc);
			i++;
		} else {
			mergedList->push_back(new Location(*jLoc));
			j++;
		}
	}

	// Once one list is finished, copy the rest of the other list
	if (i == iLimit) {
		for (; j < jLimit; j++) {
			mergedList->push_back(new Location(*(otherList->at(j))));
		}
	} else if (j == jLimit) {
		for (; i < iLimit; i++) {
			mergedList->push_back(regionList->at(i));
		}
	}

	// Once done
	// Util::deleteInVector(regionList);
	// @@ Need to be tested
	regionList->clear();
	delete regionList;
	regionList = mergedList;

	merge();

	//Ensure that the list is sorted
	for (int h = 1; h < regionList->size(); h++) {
		if (regionList->at(h)->getStart() < regionList->at(h - 1)->getStart()) {
			throw InvalidStateException(string("This list is not sorted."));
		}
	}
}

/**
 * Regions covered by the k-mers flagged in highKmers (see TableBuilder's count
 * cap), appended to outList sorted and with overlapping or touching k-mers
 * coalesced.  chrom must be on its forward strand and encoded, since the keys are
 * computed from its bases as the table computes them: first base most significant.
 * The caller owns the Locations.
 */
void Scanner::findCapRegions(ChromosomeOneDigit * chrom, int k,
		const vector<unsigned long> & highKmers, vector<ILocation *> * outList) {
	const char * b = chrom->getBase()->c_str();
	const vector<vector<int> *> * segments = chrom->getSegment();
	const unsigned long keyMask = (1UL << (2 * k)) - 1;

	int runStart = -1;
	int runEnd = -1;
	for (int s = 0; s < segments->size(); s++) {
		int segStart = segments->at(s)->at(0);
		int segEnd = segments->at(s)->at(1);
		if (segEnd - segStart + 1 < k) {
			continue;
		}
		unsigned long key = 0;
		for (int i = segStart; i < segStart + k - 1; i++) {
			key = (key << 2) | (unsigned long) b[i];
		}
		for (int i = segStart; i + k - 1 <= segEnd; i++) {
			key = ((key << 2) | (unsigned long) b[i + k - 1]) & keyMask;
			if ((highKmers[key >> 6] >> (key & 63)) & 1UL) {
				if (runStart >= 0 && i <= runEnd + 1) {
					runEnd = i + k - 1;
				} else {
					if (runStart >= 0) {
						outList->push_back(new Location(runStart, runEnd));
					}
					runStart = i;
					runEnd = i + k - 1;
				}
			}
		}
	}
	if (runStart >= 0) {
		outList->push_back(new Location(runStart, runEnd));
	}
}

long Scanner::dropLowCopyRegions(int minCopy, const int * values, vector<long> & bpByCopy) {
	const char * b = chrom->getBase()->c_str();
	const vector<vector<int> *> * segments = chrom->getSegment();
	const int segCount = segments->size();
	const unsigned long keyMask = (1UL << (2 * k)) - 1;
	const int shift = 2 * (k - 1);
	const int regionCount = regionList->size();

	vector<char> drop(regionCount, 0);
	vector<int> vals;
	long dropped = 0;
	int s = 0;
	for (int r = 0; r < regionCount; r++) {
		const int rs = regionList->at(r)->getStart();
		const int re = regionList->at(r)->getEnd();
		vals.clear();
		while (s < segCount && segments->at(s)->at(1) < rs) {
			s++;
		}
		for (int t = s; t < segCount && segments->at(t)->at(0) <= re; t++) {
			const int a = max(rs, segments->at(t)->at(0));
			const int last = min(re, segments->at(t)->at(1) - k + 1);
			if (last < a) {
				continue;
			}
			unsigned long fwd = 0;
			unsigned long rc = 0;
			for (int i = a; i < a + k - 1; i++) {
				const unsigned long c = (unsigned long) b[i];
				fwd = (fwd << 2) | c;
				rc = (rc >> 2) | ((3UL - c) << shift);
			}
			for (int i = a; i <= last; i++) {
				const unsigned long c = (unsigned long) b[i + k - 1];
				fwd = ((fwd << 2) | c) & keyMask;
				rc = (rc >> 2) | ((3UL - c) << shift);
				long v = (long) values[fwd] + (rc == fwd ? 0L : (long) values[rc]);
				vals.push_back(v < INT_MAX ? (int) v : INT_MAX);
			}
		}
		if (vals.empty()) {
			continue;
		}
		nth_element(vals.begin(), vals.begin() + vals.size() / 2, vals.end());
		const int median = vals[vals.size() / 2];
		int bin = 0;
		for (int m = median; m > 0 && bin < COPY_BINS - 1; m >>= 1) {
			bin++;
		}
		const long len = (long) re - rs + 1;
		bpByCopy[bin] += len;
		if (median < minCopy) {
			drop[r] = 1;
			dropped += len;
		}
	}

	int kept = 0;
	for (int r = 0; r < regionCount; r++) {
		if (drop[r]) {
			delete regionList->at(r);
		} else {
			regionList->at(kept++) = regionList->at(r);
		}
	}
	regionList->resize(kept);
	return dropped;
}

void Scanner::makeForwardCoordinates() {
	int regionNum = regionList->size();
	int lastBase = chrom->size() - 1;

	// Calculate the coordinate on the main strand
	for (int i = 0; i < regionNum; i++) {
		ILocation * oldLoc = regionList->at(i);
		regionList->at(i) = new Location(lastBase - oldLoc->getEnd(),
				lastBase - oldLoc->getStart());
		delete oldLoc;
	}

	// Reverse the regions within the list
	int lastRegion = regionNum - 1;
	int middle = regionNum / 2;
	for (int i = 0; i < middle; i++) {
		ILocation * temp = regionList->at(lastRegion - i);
		regionList->at(lastRegion - i) = regionList->at(i);
		regionList->at(i) = temp;
	}

}

/**
 * Warning: this method prints the logarithm values of the scores
 */
void Scanner::printScores(string outputFile, bool canAppend) {
	cout << "Printing the logarithmic values of the scores ";
	cout << "NOT the original scores." << endl;

	ofstream outScores;
	if (canAppend) {
		outScores.open(outputFile.c_str(), ios::out | ios::app);
	} else {
		outScores.open(outputFile.c_str(), ios::out);
	}

	Util::checkStream(outScores, outputFile, "open");

	int step = 50;
	outScores << chrom->getHeader() << endl;
	int len = scoreList->size();
	for (int i = 0; i < len; i = i + step) {
		int e = (i + step - 1 > len - 1) ? len - 1 : i + step - 1;
		for (int k = i; k <= e; k++) {
			outScores << scoreList->at(k) << " ";
		}
		outScores << endl;
	}
	outScores << endl;
	outScores.flush();
	Util::checkStream(outScores, outputFile, "write to");
	outScores.close();
	Util::checkStream(outScores, outputFile, "close");
}

void Scanner::printIndex(string outputFile, bool canAppend, int frmt) {
	printIndexRegions(outputFile, chrom->getHeader(), regionList, canAppend, frmt);
}

void Scanner::printIndexRegions(string outputFile, const string & header,
		const vector<ILocation *> * regionList, bool canAppend, int frmt) {

	if(frmt != FRMT_POS && frmt != FRMT_BED){
		string msg("Unknown output format: ");
		msg.append(Util::int2string(frmt));
		msg.append(". The known formats are: ");
		msg.append(Util::int2string(FRMT_POS));
		msg.append(" and ");
		msg.append(Util::int2string(FRMT_BED));
		msg.append(".");
		throw InvalidInputException(msg);
	}

	ofstream outIndex;
	if (canAppend) {
		outIndex.open(outputFile.c_str(), ios::out | ios::app);
	} else {
		outIndex.open(outputFile.c_str(), ios::out);
	}

	Util::checkStream(outIndex, outputFile, "open");

	// Write the index of the repeat segment [x,y[

	// "\n" rather than endl: endl flushes, and flushing once per region turns
	// a few large writes into one syscall per line.  The stream is still
	// flushed and checked below.
	if(frmt == FRMT_POS){
		for (int j = 0; j < regionList->size(); j++) {
			outIndex << header << ":";
			outIndex << ((int) (regionList->at(j)->getStart())) << "-";
			outIndex << ((int) (regionList->at(j)->getEnd() + 1));
			outIndex << "\n";
		}
	}else if(frmt == FRMT_BED){
		for (int j = 0; j < regionList->size(); j++) {
			outIndex << header << "\t";
			outIndex << ((int) (regionList->at(j)->getStart())) << "\t";
			outIndex << ((int) (regionList->at(j)->getEnd() + 1));
			outIndex << "\n";
		}
	}

	outIndex.flush();
	Util::checkStream(outIndex, outputFile, "write to");
	outIndex.close();
	Util::checkStream(outIndex, outputFile, "close");
}

/**
 * A byte-indexed stand-in for tolower(), for the same reason Chromosome has one
 * for toupper(): it runs once per masked base.
 */
static const char * makeLowerTable() {
	static char t[256];
	for (int i = 0; i < 256; i++) {
		t[i] = (i >= 'A' && i <= 'Z') ? (char) (i - 'A' + 'a') : (char) i;
	}
	return t;
}
static const char * const LOWER_TABLE = makeLowerTable();

void Scanner::printMasked(string outputFile, Chromosome& oChrom,
		bool canAppend) {
	printMaskedRegions(outputFile, oChrom, regionList, canAppend);
}

void Scanner::printMaskedRegions(string outputFile, Chromosome& oChrom,
		const vector<ILocation *> * regionList, bool canAppend) {

	ofstream outMask;

	if (canAppend) {
		outMask.open(outputFile.c_str(), ios::out | ios::app);
	} else {
		outMask.open(outputFile.c_str(), ios::out);
	}

	Util::checkStream(outMask, outputFile, "open");

	// This used to copy the whole chromosome so it could be lower-cased in
	// place -- a second full-length string on top of the two copies of the
	// genome the scan already holds -- and then push the result out one
	// character at a time, ending every 50-base line with endl.  endl flushes,
	// so that was a write syscall every 50 bases.
	//
	// Instead the sorted, disjoint region list is walked in step with the
	// output, and complete blocks of lines are handed to the stream at once.
	const string & original = *(oChrom.getBase());
	const char * const src = original.data();
	const int len = original.size();
	const int step = 50;

	string header = oChrom.getHeader();
	outMask.write(header.data(), header.size());
	outMask.put('\n');

	const int LINES_PER_BLOCK = 1024;
	string buffer;
	buffer.reserve((size_t) LINES_PER_BLOCK * (step + 1));

	const int regionCount = regionList->size();
	int regionIndex = 0;
	int curStart = (regionCount > 0) ? regionList->at(0)->getStart() : len;
	int curEnd = (regionCount > 0) ? regionList->at(0)->getEnd() : len;

	int lineCount = 0;
	for (int i = 0; i < len; i = i + step) {
		int e = (i + step - 1 > len - 1) ? len - 1 : i + step - 1;
		for (int k = i; k <= e; k++) {
			while (k > curEnd && regionIndex + 1 < regionCount) {
				regionIndex++;
				curStart = regionList->at(regionIndex)->getStart();
				curEnd = regionList->at(regionIndex)->getEnd();
			}
			char c = src[k];
			if (k >= curStart && k <= curEnd) {
				c = LOWER_TABLE[(unsigned char) c];
			}
			buffer.push_back(c);
		}
		buffer.push_back('\n');

		if (++lineCount == LINES_PER_BLOCK) {
			outMask.write(buffer.data(), buffer.size());
			buffer.clear();
			lineCount = 0;
		}
	}

	if (!buffer.empty()) {
		outMask.write(buffer.data(), buffer.size());
	}
	// a failed write only shows up in the stream state, and the buffer is not
	// necessarily handed to the OS until the flush and the close, so all three
	// have to be checked.  Without this, running out of disk here produces a
	// silently truncated sequence and an exit status of zero.
	outMask.flush();
	Util::checkStream(outMask, outputFile, "write to");
	outMask.close();
	Util::checkStream(outMask, outputFile, "close");
}

const vector<ILocation*>* Scanner::getRegionList() {
	return regionList;
}

} /* namespace nonltr */
