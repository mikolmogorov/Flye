//(c) 2026 by Authors
//This file is a part of the Flye package.
//Released under the BSD license (see LICENSE file)

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <getopt.h>
#include <iostream>
#include <stdexcept>

#include "bubbles_maker.h"

namespace
{
	struct BubblesArgs
	{
		std::string bamPath;
		std::string contigsPath;
		std::string bubblesOut;
		std::string statsOut;
		std::string samtoolsBin = "flye-samtools";
		int numThreads = 1;
		BubbleParams params;
	};

	bool parseArgs(int argc, char** argv, BubblesArgs& args)
	{
		auto printUsage = []()
		{
			std::cerr << "Usage: flye-modules bubbles "
					  << " --bam path --contigs path --out path --stats path\n"
					  << "\t\t[--threads num] [--samtools path]\n"
					  << "\t\t[--solid-mismatch rate] [--solid-indel rate]\n"
					  << "\t\t[--max-coverage num] [-h]\n\n"
					  << "Required arguments:\n"
					  << "  --bam path\tindexed BAM of reads aligned to contigs\n"
					  << "  --contigs path\tcontigs in FASTA format\n"
					  << "  --out path\tpath to output bubbles file\n"
					  << "  --stats path\tpath to output run summary\n\n"
					  << "Optional arguments:\n"
					  << "  --threads num\tnumber of parallel threads [default = 1]\n"
					  << "  --samtools path\tsamtools binary [default = flye-samtools]\n"
					  << "  --solid-mismatch rate\tmax mismatch rate of a solid position "
					  << "[default = 0.3]\n"
					  << "  --solid-indel rate\tmax indel rate of a solid position "
					  << "[default = 0.3]\n"
					  << "  --max-coverage num\tmax read coverage used per region "
					  << "[default = 1000]\n";
		};

		int optionIndex = 0;
		static option longOptions[] =
		{
			{"bam", required_argument, 0, 0},
			{"contigs", required_argument, 0, 0},
			{"out", required_argument, 0, 0},
			{"stats", required_argument, 0, 0},
			{"threads", required_argument, 0, 0},
			{"samtools", required_argument, 0, 0},
			{"solid-mismatch", required_argument, 0, 0},
			{"solid-indel", required_argument, 0, 0},
			{"max-coverage", required_argument, 0, 0},
			{0, 0, 0, 0}
		};

		int opt = 0;
		while ((opt = getopt_long(argc, argv, "h", longOptions, &optionIndex)) != -1)
		{
			if (opt == 'h')
			{
				printUsage();
				exit(0);
			}
			if (opt != 0) continue;

			const char* name = longOptions[optionIndex].name;
			if (!strcmp(name, "bam")) args.bamPath = optarg;
			else if (!strcmp(name, "contigs")) args.contigsPath = optarg;
			else if (!strcmp(name, "out")) args.bubblesOut = optarg;
			else if (!strcmp(name, "stats")) args.statsOut = optarg;
			else if (!strcmp(name, "threads")) args.numThreads = atoi(optarg);
			else if (!strcmp(name, "samtools")) args.samtoolsBin = optarg;
			else if (!strcmp(name, "solid-mismatch")) args.params.solidMismatchRate = atof(optarg);
			else if (!strcmp(name, "solid-indel")) args.params.solidIndelRate = atof(optarg);
			else if (!strcmp(name, "max-coverage")) args.params.maxReadCoverage = atoi(optarg);
		}
		if (args.bamPath.empty() || args.contigsPath.empty() ||
			args.bubblesOut.empty() || args.statsOut.empty())
		{
			printUsage();
			return false;
		}
		return true;
	}

	//tab-separated summary read back by flye/polishing/bubbles.py
	void writeStats(const BubbleStats& stats, const std::string& path)
	{
		std::ofstream output(path);
		if (!output) throw std::runtime_error("Can't open " + path);

		char meanAlnError[64];
		snprintf(meanAlnError, sizeof(meanAlnError), "%.17g", stats.meanAlnError);
		output << "mean_aln_error\t" << meanAlnError << "\n"
			   << "bubbles\t" << stats.numBubbles << "\n"
			   << "long_bubbles\t" << stats.numLongBubbles << "\n"
			   << "empty_bubbles\t" << stats.numEmptyBubbles << "\n"
			   << "long_branches\t" << stats.numLongBranches << "\n";
		for (const auto& contig : stats.contigCoverage)
		{
			output << "coverage\t" << contig.contigId << "\t" << contig.coverage << "\n";
		}
	}
}

int bubbles_main(int argc, char** argv)
{
	BubblesArgs args;
	if (!parseArgs(argc, argv, args)) return 1;

	try
	{
		BubbleMaker maker(args.samtoolsBin, args.params);
		writeStats(maker.makeBubbles(args.bamPath, args.contigsPath,
									 args.bubblesOut, args.numThreads),
				   args.statsOut);
	}
	catch (const std::exception& e)
	{
		std::cerr << "ERROR: " << e.what() << std::endl;
		return 1;
	}
	return 0;
}
