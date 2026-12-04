#(c) 2016 by Authors
#This file is a part of ABruijn program.
#Released under the BSD license (see LICENSE file)

"""
Separates alignment into small bubbles for further correction.
The work is done by the "bubbles" module of flye-modules.
"""

from __future__ import absolute_import
import logging
import os
import subprocess

import flye.config.py_cfg as cfg


logger = logging.getLogger()
BUBBLES_BIN = "flye-modules"
SAMTOOLS_BIN = "flye-samtools"


class BubblesException(Exception):
    pass


def make_bubbles(alignment_path, contigs_info, contigs_path,
                 err_mode, num_proc, bubbles_out):
    """
    The main function: takes an alignment and returns bubbles
    """
    stats_path = bubbles_out + ".stats"
    cmdline = [BUBBLES_BIN, "bubbles", "--bam", alignment_path,
               "--contigs", contigs_path, "--out", bubbles_out,
               "--stats", stats_path, "--threads", str(num_proc),
               "--samtools", SAMTOOLS_BIN,
               "--solid-mismatch", str(cfg.vals["err_modes"][err_mode]["solid_missmatch"]),
               "--solid-indel", str(cfg.vals["err_modes"][err_mode]["solid_indel"]),
               "--max-coverage", str(cfg.vals["max_read_coverage"])]
    try:
        subprocess.check_call(cmdline)
    except (subprocess.CalledProcessError, OSError) as e:
        raise BubblesException("Error while separating alignment into bubbles: " + str(e))

    coverage_stats, mean_aln_error, counts = _read_stats(stats_path)
    os.remove(stats_path)
    logger.debug("Generated %d bubbles", counts["bubbles"])
    logger.debug("Split %d long bubbles", counts["long_bubbles"])
    logger.debug("Skipped %d empty bubbles", counts["empty_bubbles"])
    logger.debug("Skipped %d bubbles with long branches", counts["long_branches"])

    return coverage_stats, mean_aln_error


def _read_stats(stats_path):
    """
    Returns per-contig coverage, mean alignment error and bubble counts
    """
    coverage_stats = {}
    mean_aln_error = None
    counts = {}
    with open(stats_path, "r") as f:
        for line in f:
            tokens = line.rstrip("\n").split("\t")
            if tokens[0] == "coverage":
                coverage_stats[tokens[1]] = int(tokens[2])
            elif tokens[0] == "mean_aln_error":
                mean_aln_error = float(tokens[1])
            else:
                counts[tokens[0]] = int(tokens[1])

    return coverage_stats, mean_aln_error, counts
