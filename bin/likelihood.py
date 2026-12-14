# Portions of this file are adapted from Emu (https://github.com/treangenlab/emu),
# Copyright (c) 2021 Kristen Curry, Qi Wang, Michael G. Nute, Alona Tyshaieva,
# Qinglong Wu, Tor Savidge, Alexander Dilthey, Todd J. Treangen. MIT License;
# see THIRD_PARTY_LICENSES for the full text.
# Adapted here: get_align_stats, get_align_len, cigar_profile
# (get_cigar_op_log_probabilities) and read_scores_from_records (log_prob_rgs_dict):
# Emu's CIGAR-based read score.

"""
Read likelihoods for NanoVI.

1. CIGAR operation log-probabilities estimated from the sample's primary alignments
2. Per-read log-likelihood of each candidate species

score_reads does both from one pass over the alignments (LIKELIHOOD, F24); the
estimators (em_estimator.py, variational_inference_bayesian.py) take the
per-read scores it returns.
"""

import csv
import math
from array import array
from collections import defaultdict

import numpy as np
import pysam
from operator import mul
from sys import stdout

# The read-scores layout, in a module without pysam that the estimators share (F52)
from read_scores import read_scores_to_arrays

CIGAR_OPS = [1, 2, 4, 10]
CIGAR_OPS_ALL = [0, 1, 2, 4, 5]

def get_align_stats(alignment, cigar_stats=None):
    if cigar_stats is None:
        cigar_stats = alignment.get_cigar_stats()[0]
    n_mismatch = cigar_stats[10] - cigar_stats[1] - cigar_stats[2]
    # Supplementary alignments (0x800) without minimap2 -Y encode clipped ends as hard clips (H, op 5)
    n_clip = cigar_stats[4] + cigar_stats[5]
    return [cigar_stats[1], cigar_stats[2], n_clip, n_mismatch]

def get_align_len(alignment, cigar_stats=None):
    if cigar_stats is None:
        cigar_stats = alignment.get_cigar_stats()[0]
    return sum(cigar_stats[cigar_op] for cigar_op in CIGAR_OPS_ALL)

class AlignmentRecords:
    """What the read score needs from each alignment, read in one pass (F24).

    Per alignment, in file order: the read (an index into names), the
    reference (an index into ref_names, -1 when unmapped), the aligned length
    (M + I + D + S + H), the counts of I, D, S+H clips and mismatches, and whether it is a
    primary mapped alignment. Integers are kept in array.array, about 60 bytes
    per alignment, so the alignments are not held as pysam objects.
    """

    def __init__(self, sam_path):
        self.sam_path = sam_path
        self.names = []
        self.read = array("q")
        self.ref = array("q")
        self.length = array("q")
        self.stats = array("q")
        self.primary = array("b")
        read_index = {}
        with pysam.AlignmentFile(sam_path) as sam_pysam:
            self.ref_names = list(sam_pysam.references)
            for alignment in sam_pysam:
                query_name = alignment.query_name
                r = read_index.get(query_name)
                if r is None:
                    r = read_index[query_name] = len(self.names)
                    self.names.append(query_name)
                self.read.append(r)
                self.ref.append(alignment.reference_id if alignment.reference_name else -1)
                # The CIGAR is parsed once per alignment
                cigar_stats = alignment.get_cigar_stats()[0]
                self.length.append(get_align_len(alignment, cigar_stats))
                self.stats.extend(get_align_stats(alignment, cigar_stats))
                self.primary.append(
                    not alignment.is_unmapped and not alignment.is_secondary and not alignment.is_supplementary
                )

    def __len__(self):
        return len(self.read)

    def align_stats(self, i):
        return list(self.stats[4 * i:4 * i + 4])


def read_alignment_records(sam_path):
    """Read a SAM or BAM file once into AlignmentRecords."""
    return AlignmentRecords(sam_path)


def cigar_profile(records):
    """Error profile and longest alignments from AlignmentRecords.

    Returns what get_cigar_op_log_probabilities returns.
    """
    longest = np.full(len(records.names), -1, dtype=np.int64)
    np.maximum.at(longest, np.frombuffer(records.read, dtype=np.int64),
                  np.frombuffer(records.length, dtype=np.int64))
    # The error profile comes from primary mapped alignments only, as in Emu (F03, D3)
    primary = np.frombuffer(records.primary, dtype=np.int8).astype(bool)
    n_mapped = int(primary.sum())
    stats = np.frombuffer(records.stats, dtype=np.int64).reshape(-1, len(CIGAR_OPS))
    cigar_stats_primary = [int(x) for x in stats[primary].sum(axis=0)]

    if n_mapped == 0:
        raise ValueError(
            f"No primary mapped alignments in {records.sam_path}. Check that the reads overlap with the "
            "reference database and that filtering (--min_length, --max_length) left reads to align."
        )

    zero_locs = [i for i, e in enumerate(cigar_stats_primary) if e == 0]
    if zero_locs:
        for i in sorted(zero_locs, reverse=True):
            del cigar_stats_primary[i]

    n_char = sum(cigar_stats_primary)
    dict_longest_align = dict(zip(records.names, longest.tolist()))
    if n_char == 0:
        # Error-free primary alignments (simulated or spike-in reads): every operation has
        # zero count, so a perfect alignment scores 0 and any other is skipped, instead of
        # the step failing (F45)
        return [], zero_locs, dict_longest_align
    return [math.log(x) for x in np.array(cigar_stats_primary) / n_char], zero_locs, dict_longest_align


def get_cigar_op_log_probabilities(sam_path):
    """Compute global log-probabilities for each CIGAR operation from the alignments.

    Reads the SAM or BAM once into AlignmentRecords (memory grows with the number
    of alignments, about 60 bytes each). Returns (log_probs, zero_locs, dict_longest_align):
    the log share of each error operation (I, D, S, X) over the primary mapped
    alignments, with the operations of zero count removed (F03); the indices of
    those operations in CIGAR_OPS; and each read's longest alignment over all of
    its alignments, secondary and supplementary included (F04).

    Raises ValueError when the SAM holds no primary mapped alignment. When those
    alignments have no error operation, every operation is a zero loc and
    log_probs is empty: perfect alignments score 0 (F45).
    """
    return cigar_profile(read_alignment_records(sam_path))

def read_allele_species_weights(weights_path):
    """Read allele_species_weights.tsv into {allele_id: [(tax_id_int, log_weight_float), ...]}."""
    mapping = defaultdict(list)
    with open(weights_path, newline="", encoding="utf8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            allele_id = (row.get("allele_id") or "").strip()
            tax_id = (row.get("tax_id") or "").strip()
            if not allele_id or not tax_id:
                continue
            if "log_weight" in row and (row["log_weight"] or "").strip():
                log_w = float(row["log_weight"])
            else:
                log_w = math.log(float(row["weight"]))
            mapping[allele_id].append((int(tax_id), log_w))
    return dict(mapping)


def _logsumexp(terms):
    if len(terms) == 1:
        return terms[0]
    top = max(terms)
    if not math.isfinite(top):
        return top
    return top + math.log(sum(math.exp(v - top) for v in terms))


def read_scores_from_records(records, log_p_cigar_op, dict_longest_align, p_cigar_op_zero_locs=None,
                             allele_weights=None):
    """log_prob_rgs_dict on AlignmentRecords: supports both legacy species_taxid headers and allele_species_weights."""
    zero_locs = sorted(p_cigar_op_zero_locs or [], reverse=True)
    log_p_rgs, unassigned_set = {}, set()

    if allele_weights is None:
        species_tids = {}
        for i in range(len(records)):
            query_name = records.names[records.read[i]]
            align_len = records.length[i]
            ref = records.ref[i]
            if not (ref >= 0 and align_len):
                unassigned_set.add(query_name)
                continue
            cigar_stats = records.align_stats(i)
            if any(cigar_stats[j] for j in zero_locs):
                unassigned_set.add(query_name)
                continue
            for j in zero_locs:
                del cigar_stats[j]
            log_score = sum(list(map(mul, log_p_cigar_op, cigar_stats))) * (dict_longest_align[query_name] / align_len)
            species_tid = species_tids.get(ref)
            if species_tid is None:
                species_tid = species_tids[ref] = int(records.ref_names[ref].split(":")[0])
            if query_name not in log_p_rgs:
                log_p_rgs[query_name] = ([species_tid], [log_score])
            elif species_tid not in log_p_rgs[query_name][0]:
                log_p_rgs[query_name][0].append(species_tid)
                log_p_rgs[query_name][1].append(log_score)
            else:
                logprgs_idx = log_p_rgs[query_name][0].index(species_tid)
                if log_p_rgs[query_name][1][logprgs_idx] < log_score:
                    log_p_rgs[query_name][1][logprgs_idx] = log_score
    else:
        ref_carriers = {}
        per_read_alleles = {}
        for i in range(len(records)):
            query_name = records.names[records.read[i]]
            align_len = records.length[i]
            ref = records.ref[i]
            if not (ref >= 0 and align_len):
                unassigned_set.add(query_name)
                continue
            cigar_stats = records.align_stats(i)
            if any(cigar_stats[j] for j in zero_locs):
                unassigned_set.add(query_name)
                continue
            for j in zero_locs:
                del cigar_stats[j]
            log_score = sum(list(map(mul, log_p_cigar_op, cigar_stats))) * (dict_longest_align[query_name] / align_len)
            read_alleles = per_read_alleles.get(query_name)
            if read_alleles is None:
                per_read_alleles[query_name] = {ref: log_score}
            elif ref not in read_alleles or read_alleles[ref] < log_score:
                read_alleles[ref] = log_score

        for query_name, read_alleles in per_read_alleles.items():
            sp_terms = {}
            for ref, best_allele_score in read_alleles.items():
                carriers = ref_carriers.get(ref)
                if carriers is None:
                    ref_name = records.ref_names[ref]
                    if ref_name in allele_weights:
                        carriers = allele_weights[ref_name]
                    elif ":" in ref_name:
                        carriers = [(int(ref_name.split(":")[0]), 0.0)]
                    else:
                        raise KeyError(f"Reference {ref_name!r} not found in allele_species_weights.tsv")
                    ref_carriers[ref] = carriers
                for species_tid, log_w in carriers:
                    terms = sp_terms.get(species_tid)
                    if terms is None:
                        sp_terms[species_tid] = [best_allele_score + log_w]
                    else:
                        terms.append(best_allele_score + log_w)
            if sp_terms:
                log_p_rgs[query_name] = (
                    list(sp_terms.keys()),
                    [_logsumexp(terms) for terms in sp_terms.values()],
                )

    assigned_reads = set(log_p_rgs.keys())
    unassigned_reads = unassigned_set - assigned_reads
    unassigned_count = len(unassigned_reads)
    stdout.write(f"Unassigned read count: {unassigned_count}\n")

    return log_p_rgs, unassigned_count, len(assigned_reads)

def log_prob_rgs_dict(sam_path, log_p_cigar_op, dict_longest_align, p_cigar_op_zero_locs=None,
                      allele_weights=None):
    """Build dict mapping read_name -> (species_ids, log_scores) from SAM alignments."""
    return read_scores_from_records(
        read_alignment_records(sam_path), log_p_cigar_op, dict_longest_align, p_cigar_op_zero_locs,
        allele_weights=allele_weights,
    )

def score_reads(sam_path, unassigned_names=False, allele_weights=None):
    """Error profile and read scores from one pass over a SAM or BAM file (F24).

    Returns (log_p_rgs, unassigned_count, assigned_count), as log_prob_rgs_dict
    does after get_cigar_op_log_probabilities, which read the file twice. With no
    primary mapped alignment (a blank, or a sample whose reads all failed the
    length filter) no read is scored and every read is unassigned (F45). With
    unassigned_names=True a fourth value lists the unassigned reads, in the
    order of the file (F55).
    """
    records = read_alignment_records(sam_path)
    if not any(records.primary):
        stdout.write(f"Unassigned read count: {len(records.names)}\n")
        result = {}, len(records.names), 0
    else:
        log_probs, zero_locs, dict_longest_align = cigar_profile(records)
        result = read_scores_from_records(
            records, log_probs, dict_longest_align, zero_locs, allele_weights=allele_weights
        )
    if unassigned_names:
        # Every read of the file has an alignment record, so a read without a score is unassigned
        return (*result, [name for name in records.names if name not in result[0]])
    return result

