//(c) 2026 by Authors
//This file is a part of the Flye package.
//Released under the BSD license (see LICENSE file)

//Separates a read-to-contig alignment into bubbles for the polisher.
//A C++ port of flye/polishing/bubbles.py (and the parts of
//flye/utils/sam_parser.py and flye/polishing/alignment.py it relies on),
//written to produce the same bubbles as the Python implementation.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

//Parameters of bubble separation. Defaults mirror flye/config/py_cfg.py.
struct BubbleParams
{
	int    simpleKmerLength = 4;
	int    solidKmerLength = 10;
	int    maxBubbleLength = 500;
	int    maxBubbleBranches = 50;
	int    maxReadCoverage = 1000;
	int    minPolishAlnLen = 500;
	double solidMismatchRate = 0.3;
	double solidIndelRate = 0.3;
	int64_t chunkSize = 1000000;
};

//Summary of a bubble separation run, consumed by the Python driver.
struct BubbleStats
{
	struct ContigCoverage
	{
		std::string contigId;
		int64_t coverage;
	};

	int64_t numBubbles = 0;
	int64_t numLongBubbles = 0;
	int64_t numEmptyBubbles = 0;
	int64_t numLongBranches = 0;
	double  meanAlnError = 0.0;
	std::vector<ContigCoverage> contigCoverage;	//in contig file order
};

class BubbleMaker
{
public:
	BubbleMaker(const std::string& samtoolsBin, const BubbleParams& params):
		_samtoolsBin(samtoolsBin), _params(params) {}

	//Reads the indexed BAM chunk by chunk, writes bubbles to bubblesOut
	//(in contig / position order) and returns the run summary.
	BubbleStats makeBubbles(const std::string& bamPath,
							const std::string& contigsPath,
							const std::string& bubblesOut,
							int numThreads) const;

private:
	const std::string _samtoolsBin;
	const BubbleParams _params;
};
