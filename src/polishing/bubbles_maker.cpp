//(c) 2026 by Authors
//This file is a part of the Flye package.
//Released under the BSD license (see LICENSE file)

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "../common/parallel.h"
#include "bubbles_maker.h"

namespace
{
	struct ContigRegion
	{
		size_t  contigIndex;
		int64_t start;
		int64_t end;
	};

	//One read-to-contig alignment, as gapped strings of equal length
	struct ReadAlignment
	{
		std::string qryId;
		int64_t qryStart;
		int64_t qryEnd;
		int64_t trgStart;
		int64_t trgEnd;
		int64_t trgLen;
		std::string qrySeq;
		std::string trgSeq;
		double  errRate;
		bool    isSecondary;
		int     mapQv;
	};

	struct Bubble
	{
		int64_t position;
		int     subPosition;
		std::string consensus;
		std::vector<std::string> branches;
	};

	//Per-position alignment statistics of one contig region
	struct Profile
	{
		explicit Profile(const std::string& refSequence):
			nucl(refSequence), coverage(refSequence.size(), 0),
			numDeletions(refSequence.size(), 0),
			numMismatch(refSequence.size(), 0),
			propagatedIns(refSequence.size(), 0) {}

		size_t size() const {return nucl.size();}

		const std::string& nucl;
		std::vector<int32_t> coverage;
		std::vector<int32_t> numDeletions;
		std::vector<int32_t> numMismatch;
		std::vector<int32_t> propagatedIns;
	};

	struct ChunkResult
	{
		bool    hasBubbles = false;
		int64_t numBubbles = 0;
		int64_t numLongBubbles = 0;
		int64_t numEmptyBubbles = 0;
		int64_t numLongBranches = 0;
		double  coverage = 0.0;
		std::vector<double> alnErrors;
		std::string bubblesText;
	};

	//Python's random.Random(seed).shuffle(), reproduced so that alignments
	//are visited in the same order as in the Python implementation
	class PythonRandom
	{
	public:
		explicit PythonRandom(uint32_t seed)
		{
			this->initGenrand(19650218U);
			size_t i = 1;
			for (size_t k = STATE_SIZE; k > 0; --k)
			{
				_state[i] = (_state[i] ^ ((_state[i - 1] ^ (_state[i - 1] >> 30)) *
										  1664525U)) + seed;
				if (++i >= STATE_SIZE) {_state[0] = _state[STATE_SIZE - 1]; i = 1;}
			}
			for (size_t k = STATE_SIZE - 1; k > 0; --k)
			{
				_state[i] = (_state[i] ^ ((_state[i - 1] ^ (_state[i - 1] >> 30)) *
										  1566083941U)) - (uint32_t)i;
				if (++i >= STATE_SIZE) {_state[0] = _state[STATE_SIZE - 1]; i = 1;}
			}
			_state[0] = 0x80000000U;
		}

		template <class T>
		void shuffle(std::vector<T>& items)
		{
			for (size_t i = items.size(); i-- > 1;)
			{
				std::swap(items[i], items[this->randBelow((uint32_t)i + 1)]);
			}
		}

	private:
		static const size_t STATE_SIZE = 624;

		void initGenrand(uint32_t seed)
		{
			_state[0] = seed;
			for (size_t i = 1; i < STATE_SIZE; ++i)
			{
				_state[i] = 1812433253U * (_state[i - 1] ^ (_state[i - 1] >> 30)) +
							(uint32_t)i;
			}
			_next = STATE_SIZE;
		}

		uint32_t nextUint32()
		{
			static const size_t SHIFT = 397;
			static const uint32_t MAGIC[2] = {0x0U, 0x9908b0dfU};
			if (_next >= STATE_SIZE)
			{
				size_t k = 0;
				for (; k < STATE_SIZE - SHIFT; ++k)
				{
					uint32_t y = (_state[k] & 0x80000000U) | (_state[k + 1] & 0x7fffffffU);
					_state[k] = _state[k + SHIFT] ^ (y >> 1) ^ MAGIC[y & 0x1U];
				}
				for (; k < STATE_SIZE - 1; ++k)
				{
					uint32_t y = (_state[k] & 0x80000000U) | (_state[k + 1] & 0x7fffffffU);
					_state[k] = _state[k + SHIFT - STATE_SIZE] ^ (y >> 1) ^ MAGIC[y & 0x1U];
				}
				uint32_t y = (_state[STATE_SIZE - 1] & 0x80000000U) |
							 (_state[0] & 0x7fffffffU);
				_state[STATE_SIZE - 1] = _state[SHIFT - 1] ^ (y >> 1) ^ MAGIC[y & 0x1U];
				_next = 0;
			}
			uint32_t y = _state[_next++];
			y ^= (y >> 11);
			y ^= (y << 7) & 0x9d2c5680U;
			y ^= (y << 15) & 0xefc60000U;
			y ^= (y >> 18);
			return y;
		}

		//uniform integer in [0, bound), bound >= 2
		uint32_t randBelow(uint32_t bound)
		{
			int numBits = 0;
			for (uint32_t rest = bound; rest > 0; rest >>= 1) ++numBits;
			uint32_t value = this->nextUint32() >> (32 - numBits);
			while (value >= bound) value = this->nextUint32() >> (32 - numBits);
			return value;
		}

		uint32_t _state[STATE_SIZE];
		size_t   _next;
	};

	std::string shellQuote(const std::string& text)
	{
		std::string quoted = "'";
		for (char symbol : text)
		{
			if (symbol == '\'') quoted += "'\\''";
			else quoted += symbol;
		}
		return quoted + "'";
	}

	std::string runCommand(const std::string& command)
	{
		FILE* pipe = popen(command.c_str(), "r");
		if (!pipe) throw std::runtime_error("Can't run: " + command);

		std::string output;
		char buffer[1 << 16];
		size_t numRead = 0;
		while ((numRead = fread(buffer, 1, sizeof(buffer), pipe)) > 0)
		{
			output.append(buffer, numRead);
		}
		if (pclose(pipe) != 0) throw std::runtime_error("Command failed: " + command);
		return output;
	}

	std::string regionString(const std::string& contigId, int64_t start, int64_t end)
	{
		return shellQuote(contigId + ":" + std::to_string(start) +
						  "-" + std::to_string(end));
	}

	//median as Python's get_median: mean of the two middle values if even
	template <class T>
	double median(std::vector<T> values)
	{
		if (values.empty()) throw std::runtime_error("median of an empty sequence");
		std::sort(values.begin(), values.end());
		size_t middle = values.size() / 2;
		if (values.size() % 2 == 1) return (double)values[middle];
		return ((double)values[middle - 1] + (double)values[middle]) / 2;
	}

	char toUpperAscii(char symbol)
	{
		return (symbol >= 'a' && symbol <= 'z') ? symbol - 'a' + 'A' : symbol;
	}

	//non-ACGT symbols are converted to arbitrary ACGTs, as in fasta_parser.py
	char toAcgt(char symbol)
	{
		static const std::string FROM = "URYKMSWBVDHNXurykmswbvdhnx";
		static const std::string TO   = "ACGTACGTACGTAacgtacgtacgta";
		size_t index = FROM.find(symbol);
		return index == std::string::npos ? symbol : TO[index];
	}

	//reads contigs in file order; sequences are converted to upper-case ACGT
	void readContigs(const std::string& path, std::vector<std::string>& ids,
					 std::vector<std::string>& sequences)
	{
		std::ifstream input(path);
		if (!input) throw std::runtime_error("Can't open " + path);

		std::unordered_map<std::string, size_t> idToIndex;
		size_t current = 0;
		bool   hasCurrent = false;
		std::string line;
		while (std::getline(input, line))
		{
			size_t begin = line.find_first_not_of(" \t\r\n");
			if (begin == std::string::npos) continue;
			size_t end = line.find_last_not_of(" \t\r\n");
			line = line.substr(begin, end - begin + 1);

			if (line[0] == '>')
			{
				std::string header = line.substr(1, line.find_first_of(" \t", 1) - 1);
				auto found = idToIndex.find(header);
				if (found == idToIndex.end())
				{
					idToIndex[header] = ids.size();
					current = ids.size();
					ids.push_back(header);
					sequences.emplace_back();
				}
				else	//a repeated header replaces the earlier sequence
				{
					current = found->second;
					sequences[current].clear();
				}
				hasCurrent = true;
			}
			else if (hasCurrent)
			{
				for (char symbol : line)
				{
					sequences[current] += toUpperAscii(toAcgt(symbol));
				}
			}
		}
	}

	std::vector<ContigRegion> makeRegions(const std::vector<std::string>& sequences,
										  int64_t chunkSize)
	{
		std::vector<ContigRegion> regions;
		for (size_t i = 0; i < sequences.size(); ++i)
		{
			int64_t contigLen = sequences[i].size();
			if (contigLen == 0) continue;

			int64_t numChunks = std::max(contigLen / chunkSize, (int64_t)1);
			for (int64_t chunk = 0; chunk < numChunks; ++chunk)
			{
				int64_t start = chunk * chunkSize;
				int64_t end = (chunk + 1) * chunkSize;
				if (contigLen - end < chunkSize) end = contigLen;
				regions.push_back({i, start, end});
			}
		}
		return regions;
	}

	std::string clampedSubstr(const std::string& text, int64_t begin, int64_t length)
	{
		if (begin >= (int64_t)text.size()) return std::string();
		return text.substr(begin, length);
	}

	//converts a CIGAR into gapped query / target strings and fills the
	//coordinates of the alignment; contigPos is 1-based
	void parseCigar(const char* cigar, size_t cigarLen, const std::string& readSeq,
					const std::string& contigSeq, int64_t contigPos,
					ReadAlignment& aln)
	{
		int64_t trgPos = contigPos - 1;
		int64_t qryPos = 0;
		int64_t qryStart = 0;
		bool leftHard = true;
		bool leftSoft = true;
		int64_t hardClippedLeft = 0;
		int64_t softClippedLeft = 0;
		int64_t softClippedRight = 0;
		int64_t matches = 0;
		int64_t totalLen = 0;
		aln.trgStart = contigPos - 1;

		int64_t size = 0;
		bool hasSize = false;
		for (size_t i = 0; i < cigarLen; ++i)
		{
			char op = cigar[i];
			if (op >= '0' && op <= '9')
			{
				size = size * 10 + (op - '0');
				hasSize = true;
				continue;
			}
			if (!hasSize || !strchr("MIDNSHP=X", op))
			{
				size = 0;
				hasSize = false;
				continue;
			}

			if (op == 'H')
			{
				if (leftHard)
				{
					qryStart += size;
					hardClippedLeft += size;
				}
			}
			else if (op == 'S')
			{
				qryPos += size;
				if (leftSoft) softClippedLeft += size;
				else softClippedRight += size;
			}
			else if (op == 'M' || op == 'X' || op == '=')
			{
				std::string qrySegment = clampedSubstr(readSeq, qryPos, size);
				std::string trgSegment = clampedSubstr(contigSeq, trgPos, size);
				size_t common = std::min(qrySegment.size(), trgSegment.size());
				int64_t mismatches = 0;
				for (size_t j = 0; j < common; ++j)
				{
					mismatches += (qrySegment[j] != trgSegment[j]);
				}
				matches += size - mismatches;
				aln.qrySeq += qrySegment;
				aln.trgSeq += trgSegment;
				qryPos += size;
				trgPos += size;
				totalLen += size;
			}
			else if (op == 'I')
			{
				aln.qrySeq += clampedSubstr(readSeq, qryPos, size);
				aln.trgSeq.append(size, '-');
				qryPos += size;
				totalLen += size;
			}
			else if (op == 'D')
			{
				aln.qrySeq.append(size, '-');
				aln.trgSeq += clampedSubstr(contigSeq, trgPos, size);
				trgPos += size;
				totalLen += size;
			}
			else
			{
				throw std::runtime_error(std::string("Unsupported CIGAR operation: ") + op);
			}
			leftHard = false;
			if (op != 'H') leftSoft = false;
			size = 0;
			hasSize = false;
		}
		if (totalLen == 0) throw std::runtime_error("Alignment without aligned bases");

		aln.errRate = 1 - (double)matches / (double)totalLen;
		aln.trgEnd = trgPos;
		aln.trgLen = contigSeq.size();
		aln.qryEnd = qryPos + hardClippedLeft - softClippedRight;
		aln.qryStart = qryStart + softClippedLeft;
	}

	//reads alignments overlapping the region, capped at maxCoverage,
	//sorted by read id and then by decreasing aligned query length
	std::vector<ReadAlignment>
		readAlignments(const std::string& samtoolsBin, const std::string& bamPath,
					   const std::string& contigId, const std::string& contigSeq,
					   const ContigRegion& region, int maxCoverage)
	{
		static const size_t MIN_SAM_FIELDS = 11;
		std::string samText = runCommand(shellQuote(samtoolsBin) + " view " +
										 shellQuote(bamPath) + " " +
										 regionString(contigId, region.start, region.end));

		//shuffle so that alignments kept under the coverage cap are uniform
		std::vector<std::pair<size_t, size_t>> lines;
		for (size_t begin = 0; begin < samText.size();)
		{
			size_t end = samText.find('\n', begin);
			if (end == std::string::npos) end = samText.size();
			lines.push_back({begin, end});
			begin = end + 1;
		}
		PythonRandom(42).shuffle(lines);

		std::vector<ReadAlignment> alignments;
		int64_t sequenceLength = 0;
		std::vector<std::pair<size_t, size_t>> fields;
		for (const auto& line : lines)
		{
			fields.clear();
			for (size_t pos = line.first; pos < line.second && fields.size() < MIN_SAM_FIELDS;)
			{
				while (pos < line.second && isspace((unsigned char)samText[pos])) ++pos;
				size_t fieldBegin = pos;
				while (pos < line.second && !isspace((unsigned char)samText[pos])) ++pos;
				if (pos > fieldBegin) fields.push_back({fieldBegin, pos});
			}
			if (fields.size() < MIN_SAM_FIELDS) continue;
			auto field = [&samText, &fields](size_t index)
			{
				return samText.substr(fields[index].first,
									  fields[index].second - fields[index].first);
			};

			int flags = atoi(field(1).c_str());
			if (flags & 0x4) continue;
			std::string readSeq = field(9);
			if (readSeq == "*") continue;
			for (char& symbol : readSeq) symbol = toUpperAscii(symbol);

			ReadAlignment aln;
			aln.qryId = field(0);
			aln.isSecondary = flags & 0x100;
			aln.mapQv = atoi(field(4).c_str());
			parseCigar(samText.data() + fields[5].first,
					   fields[5].second - fields[5].first, readSeq, contigSeq,
					   atoll(field(3).c_str()), aln);

			sequenceLength += aln.qryEnd - aln.qryStart;
			alignments.push_back(std::move(aln));
			if (sequenceLength / (int64_t)contigSeq.size() > maxCoverage) break;
		}

		std::stable_sort(alignments.begin(), alignments.end(),
			[](const ReadAlignment& a, const ReadAlignment& b)
			{
				int order = a.qryId.compare(b.qryId);
				if (order != 0) return order < 0;
				return a.qryEnd - a.qryStart > b.qryEnd - b.qryStart;
			});
		return alignments;
	}

	//trims alignments to the region and shifts coordinates relative to it
	std::vector<ReadAlignment>
		trimAndTranspose(std::vector<ReadAlignment>& alignments, const ContigRegion& region)
	{
		static const int64_t MIN_ALN = 100;

		std::vector<ReadAlignment> trimmed;
		for (auto& aln : alignments)
		{
			if (aln.trgStart >= region.start && aln.trgEnd <= region.end)
			{
				trimmed.push_back(std::move(aln));
				continue;
			}
			int64_t alnLen = aln.trgSeq.size();

			int64_t leftOffset = 0;
			for (int64_t i = 0; i < alnLen; ++i)
			{
				leftOffset = i;
				if (aln.trgStart >= region.start) break;
				if (aln.trgSeq[i] != '-') ++aln.trgStart;
				if (aln.qrySeq[i] != '-') ++aln.qryStart;
			}

			int64_t rightOffset = 0;
			for (int64_t i = 0; i < alnLen; ++i)
			{
				rightOffset = i;
				if (aln.trgEnd <= region.end) break;
				if (aln.trgSeq[alnLen - 1 - i] != '-') --aln.trgEnd;
				if (aln.qrySeq[alnLen - 1 - i] != '-') --aln.qryEnd;
			}

			//the comparison of target end against query end is kept as in
			//the Python implementation
			if (aln.trgEnd - aln.qryEnd > MIN_ALN)
			{
				int64_t newLen = std::max(alnLen - rightOffset - leftOffset, (int64_t)0);
				aln.qrySeq = aln.qrySeq.substr(leftOffset, newLen);
				aln.trgSeq = aln.trgSeq.substr(leftOffset, newLen);
				trimmed.push_back(std::move(aln));
			}
		}

		for (auto& aln : trimmed)
		{
			aln.trgStart -= region.start;
			aln.trgEnd -= region.start;
			aln.trgLen = region.end - region.start;
		}
		return trimmed;
	}

	//keeps reliable alignments and those secondary ones that add coverage
	//where it is low; returns the median window coverage of the selection
	std::vector<ReadAlignment>
		uniformAlignments(std::vector<ReadAlignment>& alignments, double& outMedianCoverage)
	{
		static const int64_t WINDOW = 100;
		static const int MIN_COV = 20;
		static const double GOOD_RATE = 0.66;
		static const int MIN_QV = 20;

		struct SecondaryScore
		{
			int64_t good;
			int64_t bad;
			size_t  alnIndex;
		};
		auto isReliable = [](const ReadAlignment& aln)
		{
			return !aln.isSecondary && aln.mapQv >= MIN_QV;
		};

		//coverage of reliable alignments per window
		std::vector<int32_t> windowCoverage(alignments.front().trgLen / WINDOW + 1, 0);
		for (const auto& aln : alignments)
		{
			if (!isReliable(aln)) continue;
			for (int64_t i = aln.trgStart / WINDOW; i <= aln.trgEnd / WINDOW; ++i)
			{
				++windowCoverage.at(i);
			}
		}
		int covThreshold = std::max((int)median(windowCoverage), MIN_COV);

		auto alnScore = [&windowCoverage, covThreshold](const ReadAlignment& aln,
														 int64_t& good, int64_t& bad)
		{
			good = 0;
			bad = 0;
			for (int64_t i = aln.trgStart / WINDOW; i <= aln.trgEnd / WINDOW; ++i)
			{
				if (windowCoverage.at(i) < covThreshold) ++good;
				else ++bad;
			}
		};

		//reliable alignments are always kept; others are scored, one per read
		std::vector<size_t> selected;
		std::vector<SecondaryScore> scores;
		std::unordered_map<std::string, size_t> scoreOfRead;
		for (size_t i = 0; i < alignments.size(); ++i)
		{
			if (isReliable(alignments[i]))
			{
				selected.push_back(i);
				continue;
			}
			SecondaryScore score = {0, 0, i};
			alnScore(alignments[i], score.good, score.bad);
			auto inserted = scoreOfRead.insert({alignments[i].qryId, scores.size()});
			if (inserted.second) scores.push_back(score);
			else scores[inserted.first->second] = score;
		}

		//greedily add the remaining alignments while they add useful coverage
		std::stable_sort(scores.begin(), scores.end(),
			[&alignments](const SecondaryScore& a, const SecondaryScore& b)
			{
				int64_t scoreA = a.good - 2 * a.bad;
				int64_t scoreB = b.good - 2 * b.bad;
				if (scoreA != scoreB) return scoreA > scoreB;
				const auto& alnA = alignments[a.alnIndex];
				const auto& alnB = alignments[b.alnIndex];
				return alnA.trgEnd - alnA.trgStart > alnB.trgEnd - alnB.trgStart;
			});
		for (const auto& score : scores)
		{
			const auto& aln = alignments[score.alnIndex];
			int64_t good = 0;
			int64_t bad = 0;
			alnScore(aln, good, bad);
			if ((double)good / (double)(good + bad) > GOOD_RATE)
			{
				selected.push_back(score.alnIndex);
				for (int64_t i = aln.trgStart / WINDOW; i <= aln.trgEnd / WINDOW; ++i)
				{
					++windowCoverage[i];
				}
			}
		}
		outMedianCoverage = median(windowCoverage);

		std::vector<ReadAlignment> result;
		result.reserve(selected.size());
		for (size_t index : selected) result.push_back(std::move(alignments[index]));
		return result;
	}

	//shifts all ambiguous query gaps to the right
	void shiftGaps(const std::string& target, std::string& query)
	{
		int64_t length = query.size();
		size_t pos = 0;
		while (true)
		{
			size_t found = query.find('-', pos);
			if (found == std::string::npos) break;
			int64_t gapStart = found;
			int64_t gapEnd = gapStart + 1;
			while (gapEnd < length && query[gapEnd] == '-') ++gapEnd;

			int64_t swapLeft = gapStart - 1;
			int64_t swapRight = gapEnd - 1;
			while (swapLeft >= 0 && swapRight >= gapStart &&
				   query[swapLeft] == target[swapRight])
			{
				query[swapRight] = query[swapLeft];
				query[swapLeft] = '-';
				--swapLeft;
				--swapRight;
			}
			pos = gapEnd + 1;
		}
	}

	void computeProfile(const std::vector<ReadAlignment>& alignments, int minPolishAlnLen,
						Profile& profile, std::vector<double>& outAlnErrors)
	{
		struct Insertion
		{
			int64_t position;
			int32_t readIndex;
			int32_t length;
		};
		int64_t regionLen = profile.size();
		int64_t minAlnLen = std::min((int64_t)minPolishAlnLen, regionLen / 2);

		//per-position coverage, mismatches and deletions; insertions are
		//collected per (position, read)
		std::vector<Insertion> insertions;
		std::unordered_map<std::string, int32_t> readIndexes;
		std::string qrySeq;
		std::string trgSeq;
		for (const auto& aln : alignments)
		{
			if ((int64_t)aln.qrySeq.size() < minAlnLen) continue;
			outAlnErrors.push_back(aln.errRate);

			qrySeq = aln.qrySeq;
			trgSeq = aln.trgSeq;
			shiftGaps(aln.trgSeq, qrySeq);
			shiftGaps(qrySeq, trgSeq);
			int32_t readIndex =
				readIndexes.insert({aln.qryId, (int32_t)readIndexes.size()}).first->second;

			int64_t trgPos = aln.trgStart;
			for (size_t i = 0; i < trgSeq.size(); ++i)
			{
				if (trgSeq[i] == '-')
				{
					//an insertion before the first position wraps to the last one
					int64_t position = trgPos > 0 ? trgPos - 1 : regionLen - 1;
					if (!insertions.empty() && insertions.back().position == position &&
						insertions.back().readIndex == readIndex)
					{
						++insertions.back().length;
					}
					else insertions.push_back({position, readIndex, 1});
					continue;
				}

				if (trgPos >= regionLen) throw std::runtime_error("Alignment beyond contig end");
				++profile.coverage[trgPos];
				if (qrySeq[i] == '-') ++profile.numDeletions[trgPos];
				else if (trgSeq[i] != qrySeq[i]) ++profile.numMismatch[trgPos];
				++trgPos;
			}
		}

		//each read's insertion at a position counts once, and is propagated
		//to neighbouring positions within its length
		std::sort(insertions.begin(), insertions.end(),
			[](const Insertion& a, const Insertion& b)
			{
				if (a.position != b.position) return a.position < b.position;
				return a.readIndex < b.readIndex;
			});
		for (size_t i = 0; i < insertions.size();)
		{
			int64_t position = insertions[i].position;
			int64_t span = 0;
			size_t next = i;
			for (; next < insertions.size() && insertions[next].position == position &&
				   insertions[next].readIndex == insertions[i].readIndex; ++next)
			{
				span += insertions[next].length;
			}
			int64_t begin = std::max((int64_t)0, position - span);
			int64_t end = std::min(position + span + 1, regionLen);
			for (int64_t j = begin; j < end; ++j) ++profile.propagatedIns[j];
			i = next;
		}
	}

	bool isSolidKmer(const Profile& profile, int64_t position, const BubbleParams& params)
	{
		for (int64_t i = position; i < position + params.solidKmerLength; ++i)
		{
			if (profile.coverage[i] == 0) return false;
			double coverage = profile.coverage[i];
			double localMismatch = (profile.numMismatch[i] + profile.numDeletions[i]) / coverage;
			double localIns = profile.propagatedIns[i] / coverage;
			if (localMismatch > params.solidMismatchRate ||
				localIns > params.solidIndelRate) return false;
		}
		return true;
	}

	//a k-mer centred at the position is simple if it has no single- or
	//di-nucleotide repeats
	bool isSimpleKmer(const Profile& profile, int64_t position, int simpleLen)
	{
		const char* nucl = profile.nucl.data() + position - simpleLen;
		for (int i = simpleLen / 2; i < simpleLen + simpleLen / 2 - 1; ++i)
		{
			if (nucl[i] == nucl[i + 1]) return false;
		}
		for (int shift = 0; shift < 2; ++shift)
		{
			for (int i = 0; i < simpleLen - shift - 1; ++i)
			{
				int pos = shift + i * 2;
				if (nucl[pos] == nucl[pos + 2] && nucl[pos + 1] == nucl[pos + 3]) return false;
			}
		}
		return true;
	}

	//partitions the region at solid, simple k-mers
	std::vector<int64_t> getPartition(const Profile& profile, const BubbleParams& params,
									  int64_t& outLongBubbles)
	{
		int64_t solidLen = params.solidKmerLength;
		int64_t simpleLen = params.simpleKmerLength;
		int64_t profileLen = profile.size();

		std::vector<char> solidFlags(profileLen, 0);
		for (int64_t pos = 0; pos < profileLen - solidLen;)
		{
			if (isSolidKmer(profile, pos, params))
			{
				std::fill(solidFlags.begin() + pos, solidFlags.begin() + pos + solidLen, 1);
				pos += solidLen;
			}
			else ++pos;
		}

		std::vector<int64_t> partition;
		int64_t prevPartition = solidLen;
		outLongBubbles = 0;
		for (int64_t pos = solidLen; pos < profileLen - solidLen;)
		{
			int64_t curPartition = pos + simpleLen / 2;
			bool landmark = std::all_of(solidFlags.begin() + pos,
										solidFlags.begin() + pos + simpleLen,
										[](char flag) {return flag != 0;}) &&
							isSimpleKmer(profile, curPartition, simpleLen);
			bool tooLong = pos - prevPartition > params.maxBubbleLength;
			if (tooLong) ++outLongBubbles;

			if (landmark || tooLong)
			{
				partition.push_back(curPartition);
				prevPartition = curPartition;
				pos += solidLen;
			}
			else ++pos;
		}
		return partition;
	}

	std::string ungappedAcgt(const std::string& gapped, size_t begin, size_t end)
	{
		std::string result;
		result.reserve(end - begin);
		for (size_t i = begin; i < end; ++i)
		{
			if (gapped[i] != '-') result += toAcgt(gapped[i]);
		}
		return result;
	}

	//cuts every alignment at the partition points into bubble branches;
	//alignment sequences are released as they are consumed
	std::vector<Bubble> getBubbleSeqs(std::vector<ReadAlignment>& alignments,
									  const Profile& profile,
									  const std::vector<int64_t>& partition)
	{
		std::vector<Bubble> bubbles;
		if (partition.empty() || alignments.empty()) return bubbles;

		std::vector<int64_t> extPartition;
		extPartition.push_back(0);
		extPartition.insert(extPartition.end(), partition.begin(), partition.end());
		extPartition.push_back(alignments.front().trgLen);
		for (size_t i = 0; i + 1 < extPartition.size(); ++i)
		{
			bubbles.push_back({extPartition[i], 0,
							   profile.nucl.substr(extPartition[i],
												   extPartition[i + 1] - extPartition[i]),
							   {}});
		}
		auto bubbleAt = [&extPartition](int64_t position)
		{
			return std::upper_bound(extPartition.begin(), extPartition.end(), position) -
				   extPartition.begin() - 1;
		};

		for (auto& aln : alignments)
		{
			if (aln.trgStart >= extPartition.back())
			{
				throw std::runtime_error("Alignment starts beyond contig end");
			}
			int64_t bubbleId = bubbleAt(aln.trgStart);
			int64_t nextBubbleStart = extPartition[bubbleId + 1];
			bool incompleteSegment = aln.trgStart > extPartition[bubbleId];

			int64_t trgPos = aln.trgStart;
			size_t branchStart = 0;
			for (size_t i = 0; i < aln.trgSeq.size(); ++i)
			{
				if (aln.trgSeq[i] == '-') continue;
				if (trgPos >= nextBubbleStart)
				{
					if (!incompleteSegment)
					{
						bubbles[bubbleId].branches.push_back(
							ungappedAcgt(aln.qrySeq, branchStart, i));
					}
					incompleteSegment = false;
					bubbleId = bubbleAt(trgPos);
					nextBubbleStart = extPartition[bubbleId + 1];
					branchStart = i;
				}
				++trgPos;
			}

			if (aln.trgEnd >= extPartition.back())
			{
				bubbles.back().branches.push_back(
					ungappedAcgt(aln.qrySeq, branchStart, aln.qrySeq.size()));
			}
			std::string().swap(aln.qrySeq);
			std::string().swap(aln.trgSeq);
		}
		return bubbles;
	}

	//branches ordered by length, ties in their original order
	std::vector<const std::string*> sortedByLength(const std::vector<std::string>& branches)
	{
		std::vector<const std::string*> sorted;
		sorted.reserve(branches.size());
		for (const auto& branch : branches) sorted.push_back(&branch);
		std::stable_sort(sorted.begin(), sorted.end(),
						 [](const std::string* a, const std::string* b)
						 {return a->size() < b->size();});
		return sorted;
	}

	//drops empty bubbles and branches inconsistent with the median length
	std::vector<Bubble> postprocessBubbles(std::vector<Bubble>& bubbles,
										   const BubbleParams& params,
										   int64_t& outNumEmpty)
	{
		std::vector<Bubble> result;
		outNumEmpty = 0;
		for (auto& bubble : bubbles)
		{
			if (bubble.branches.empty())
			{
				++outNumEmpty;
				continue;
			}
			const std::string medianBranch =
				*sortedByLength(bubble.branches)[bubble.branches.size() / 2];
			int64_t medianLen = medianBranch.size();
			if (medianLen == 0)
			{
				++outNumEmpty;
				continue;
			}

			std::vector<std::string> newBranches;
			for (auto& branch : bubble.branches)
			{
				int64_t branchLen = branch.size();
				double inconsRate = (double)std::abs(branchLen - medianLen) / (double)medianLen;
				if (inconsRate < 0.5 && branchLen > 0) newBranches.push_back(std::move(branch));
			}
			if (newBranches.empty())
			{
				++outNumEmpty;
				continue;
			}

			//a consensus very different in length is replaced with the median branch
			if (std::abs(medianLen - (int64_t)bubble.consensus.size()) > medianLen / 2)
			{
				bubble.consensus = medianBranch;
			}

			if ((int)newBranches.size() > params.maxBubbleBranches)
			{
				size_t left = newBranches.size() / 2 - params.maxBubbleBranches / 2;
				auto sorted = sortedByLength(newBranches);
				std::vector<std::string> middle;
				for (size_t i = left; i < left + params.maxBubbleBranches; ++i)
				{
					middle.push_back(*sorted[i]);
				}
				newBranches.swap(middle);
			}
			result.push_back({bubble.position, 0, std::move(bubble.consensus),
							  std::move(newBranches)});
		}
		return result;
	}

	std::vector<Bubble> splitLongBubbles(std::vector<Bubble>& bubbles,
										 const BubbleParams& params,
										 int64_t& outNumLongBranches)
	{
		std::vector<Bubble> result;
		outNumLongBranches = 0;
		for (auto& bubble : bubbles)
		{
			size_t medianLen = sortedByLength(bubble.branches)[bubble.branches.size() / 2]->size();
			size_t numChunks = medianLen / params.maxBubbleLength;
			if (numChunks <= 1)
			{
				result.push_back(std::move(bubble));
				continue;
			}

			++outNumLongBranches;
			for (size_t part = 0; part < numChunks; ++part)
			{
				Bubble piece = {bubble.position, (int)part, "", {}};
				for (const auto& branch : bubble.branches)
				{
					size_t chunkLen = branch.size() / numChunks;
					size_t start = part * chunkLen;
					size_t end = part != numChunks - 1 ? (part + 1) * chunkLen : branch.size();
					piece.branches.push_back(branch.substr(start, end - start));
				}
				piece.consensus = piece.branches.front();
				result.push_back(std::move(piece));
			}
		}
		return result;
	}

	//bubbles are released as they are written
	std::string formatBubbles(std::vector<Bubble>& bubbles, const std::string& contigId,
							  int64_t regionStart)
	{
		std::string text;
		for (auto& bubble : bubbles)
		{
			if (bubble.branches.empty()) throw std::runtime_error("No branches in a bubble");
			text += ">" + contigId + " " + std::to_string(bubble.position + regionStart) + " " +
					std::to_string(bubble.branches.size()) + " " +
					std::to_string(bubble.subPosition) + "\n";
			text += bubble.consensus + "\n";
			for (size_t i = 0; i < bubble.branches.size(); ++i)
			{
				text += ">" + std::to_string(i) + "\n" + bubble.branches[i] + "\n";
			}
			std::vector<std::string>().swap(bubble.branches);
		}
		return text;
	}

	double medianDepth(const std::string& samtoolsBin, const std::string& bamPath,
					   const std::string& contigId, const ContigRegion& region)
	{
		std::string depthText = runCommand(shellQuote(samtoolsBin) + " depth " +
										   shellQuote(bamPath) + " -r " +
										   regionString(contigId, region.start, region.end) +
										   " -a -m 0 -Q 10 -l 100");
		std::vector<double> depths;
		std::istringstream lines(depthText);
		std::string contig;
		int64_t position = 0;
		double depth = 0;
		while (lines >> contig >> position >> depth) depths.push_back(depth);
		return depths.empty() ? 0.0 : median(depths);
	}

	ChunkResult processRegion(const std::string& samtoolsBin, const std::string& bamPath,
							  const std::string& contigId, const std::string& contigSeq,
							  const ContigRegion& region, const BubbleParams& params)
	{
		ChunkResult result;

		//alignments within the region, in region coordinates
		auto allAlignments = readAlignments(samtoolsBin, bamPath, contigId, contigSeq,
											region, params.maxReadCoverage);
		if (allAlignments.empty()) return result;
		auto trimmed = trimAndTranspose(allAlignments, region);
		if (trimmed.empty()) return result;
		auto alignments = uniformAlignments(trimmed, result.coverage);
		if (alignments.empty()) return result;

		//bubbles between landmarks of the alignment profile
		const std::string refSequence = contigSeq.substr(region.start, region.end - region.start);
		Profile profile(refSequence);
		computeProfile(alignments, params.minPolishAlnLen, profile, result.alnErrors);
		auto partition = getPartition(profile, params, result.numLongBubbles);
		auto rawBubbles = getBubbleSeqs(alignments, profile, partition);

		//at the coverage cap the selection underestimates the real depth
		if (result.coverage > 0.9 * params.maxReadCoverage)
		{
			result.coverage = medianDepth(samtoolsBin, bamPath, contigId, region);
		}

		auto filtered = postprocessBubbles(rawBubbles, params, result.numEmptyBubbles);
		auto bubbles = splitLongBubbles(filtered, params, result.numLongBranches);
		result.numBubbles = bubbles.size();
		result.bubblesText = formatBubbles(bubbles, contigId, region.start);
		result.hasBubbles = true;
		return result;
	}
}

BubbleStats BubbleMaker::makeBubbles(const std::string& bamPath,
									 const std::string& contigsPath,
									 const std::string& bubblesOut,
									 int numThreads) const
{
	if (!std::ifstream(bamPath)) throw std::runtime_error("Can't open " + bamPath);
	if (!std::ifstream(bamPath + ".bai") && !std::ifstream(bamPath + ".csi"))
	{
		throw std::runtime_error("Bam not indexed: " + bamPath);
	}

	std::vector<std::string> contigIds;
	std::vector<std::string> contigSeqs;
	readContigs(contigsPath, contigIds, contigSeqs);
	const auto regions = makeRegions(contigSeqs, _params.chunkSize);

	std::ofstream output(bubblesOut);
	if (!output) throw std::runtime_error("Can't open " + bubblesOut);

	//regions are processed in parallel; bubbles are written in region order
	std::vector<ChunkResult> results(regions.size());
	std::vector<char> finished(regions.size(), 0);
	size_t nextToWrite = 0;
	std::mutex outputMutex;
	std::string errorMessage;
	std::vector<size_t> regionIndexes(regions.size());
	for (size_t i = 0; i < regions.size(); ++i) regionIndexes[i] = i;

	std::function<void(const size_t&)> processTask =
	[&] (const size_t& index)
	{
		ChunkResult result;
		std::string error;
		try
		{
			const auto& region = regions[index];
			result = processRegion(_samtoolsBin, bamPath, contigIds[region.contigIndex],
								   contigSeqs[region.contigIndex], region, _params);
		}
		catch (const std::exception& e)
		{
			error = e.what();
		}

		std::lock_guard<std::mutex> lock(outputMutex);
		if (!error.empty() && errorMessage.empty()) errorMessage = error;
		results[index] = std::move(result);
		finished[index] = 1;
		for (; nextToWrite < regions.size() && finished[nextToWrite]; ++nextToWrite)
		{
			output << results[nextToWrite].bubblesText;
			std::string().swap(results[nextToWrite].bubblesText);
		}
	};
	processInParallel(regionIndexes, processTask, std::max(numThreads, 1), false);
	if (!errorMessage.empty()) throw std::runtime_error(errorMessage);

	//summary: per-contig coverage is the mean over its regions
	BubbleStats stats;
	double sumAlnErrors = 0.0;
	size_t numAlnErrors = 0;
	std::vector<double> coverageSum(contigIds.size(), 0.0);
	std::vector<int> coverageCount(contigIds.size(), 0);
	for (size_t i = 0; i < regions.size(); ++i)
	{
		const auto& result = results[i];
		if (!result.hasBubbles) continue;
		stats.numBubbles += result.numBubbles;
		stats.numLongBubbles += result.numLongBubbles;
		stats.numEmptyBubbles += result.numEmptyBubbles;
		stats.numLongBranches += result.numLongBranches;
		for (double error : result.alnErrors) sumAlnErrors += error;
		numAlnErrors += result.alnErrors.size();
		coverageSum[regions[i].contigIndex] += result.coverage;
		++coverageCount[regions[i].contigIndex];
	}
	stats.meanAlnError = sumAlnErrors / (double)(numAlnErrors + 1);
	for (size_t i = 0; i < contigIds.size(); ++i)
	{
		if (coverageCount[i] == 0) continue;
		stats.contigCoverage.push_back({contigIds[i],
										(int64_t)(coverageSum[i] / coverageCount[i])});
	}
	return stats;
}
