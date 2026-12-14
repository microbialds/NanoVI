#!/usr/bin/env python3
"""
build_gtdb_db.py — Build a NanoVI allele-graph database from GTDB SSU data.

Works with any GTDB release that provides the SSU FASTA file (r214, r220,
r226, r232...). Taxonomic lineages and coordinate annotations are parsed
directly from GTDB's FASTA headers.

Outputs written to --output-dir:
  alleles.fasta              globally deduplicated 16S alleles (>allele_<id>)
  allele_species_weights.tsv assembly-prevalence weights per (allele_id, tax_id)
  taxonomy.tsv               species-to-superkingdom table keyed by integer tax_id
  identical_16s.tsv          congeneric species sharing at least one 16S allele
  cross_genus_identical.tsv  16S alleles shared across distinct genera
  db_build_stats.tsv         compaction, trimming, suffix-merge, and coverage stats
  merged_species.tsv         written when --merge-gtdb-suffixes is active (default)
  copy_numbers.tsv           written when --gtdb-metadata or --copy-numbers is given
  species_taxid.fasta        written when --export-species-fasta is given (>taxid:db:n)

Every CLI option accepts both hyphenated and underscore spellings.
"""

import argparse
import csv
import gzip
import hashlib
import math
import os
import re
import sys
from collections import defaultdict

import copy_numbers
import identical_16s


# ─── Constants ────────────────────────────────────────────────────────────────
RANKS_OUT = ["tax_id", "species", "genus", "family", "order", "class", "phylum", "superkingdom"]
WEIGHT_COLUMNS = ["allele_id", "tax_id", "n_complete", "n_draft", "weight", "log_weight"]
STATS_COLUMNS = ["metric", "value"]

GTDB_PREFIX_TO_RANK = {
    "d__": "superkingdom",
    "p__": "phylum",
    "c__": "class",
    "o__": "order",
    "f__": "family",
    "g__": "genus",
    "s__": "species",
}

CONTAINMENT_MAX_FRAGMENT_LENGTH = 1450
WEIGHT_EPSILON = 1e-3
COMPLETE_GENOME_LEVEL = "Complete Genome"
DRAFT_GENOME_LEVELS = {"Chromosome", "Scaffold", "Contig"}

_TAG_RE = re.compile(r"\[([A-Za-z0-9_]+)=([^\]]*)\]")
_LOC_RE = re.compile(r"^(complement\()?<?(\d+)\.\.>?(\d+)(\))?$")
_REVCOMP_TABLE = str.maketrans(
    "ACGTRYMKWSBDHVNacgtrymkwsbdhvn",
    "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn",
)

# Exact pigeonhole anchor parameters for fast substring containment on large species:
# any substring of length >= 263 (= 64 + 200 - 1) inside a parent sequence overlaps at
# least one 64-bp parent anchor placed every 200 bp (0, 200, 400, ...).
_ANCHOR_K = 64
_ANCHOR_STEP = 200
_ANCHOR_MIN_LEN = _ANCHOR_K + _ANCHOR_STEP - 1
_ANCHOR_MIN_PARENTS = 48


# ─── Parsing & Contig Trimming ────────────────────────────────────────────────

def normalize_gtdb_name(name: str) -> str:
    """Remove GTDB-specific clade suffixes ('Pseudomonas_E aeruginosa' -> 'Pseudomonas aeruginosa')."""
    return identical_16s.strip_gtdb_suffixes(name)


def merged_lineage(lineage: dict) -> dict:
    """A rank dictionary with GTDB's clade suffixes stripped from every name."""
    return {rank: normalize_gtdb_name(name) for rank, name in lineage.items()}


def parse_gtdb_lineage(lineage_str: str, merge_suffixes: bool = False) -> dict:
    """Parse a GTDB lineage string into a rank dictionary."""
    result = {rank: "" for rank in GTDB_PREFIX_TO_RANK.values()}
    for part in lineage_str.strip().split(";"):
        part = part.strip()
        for prefix, rank in GTDB_PREFIX_TO_RANK.items():
            if part.startswith(prefix):
                result[rank] = part[len(prefix):]
                break
    return merged_lineage(result) if merge_suffixes else result


def parse_ssu_header(header: str, merge_suffixes: bool = False):
    """
    Parse a GTDB SSU FASTA header line.

    Format:
      >genome_id~contig_id d__Bacteria;p__...;s__Species [location=...] [ssu_len=...] [contig_len=...]

    Returns (genome_id: str, lineage: dict) or (None, None) if unparseable.
    """
    header = header.lstrip(">").strip()
    parts = header.split(" ", 1)
    if len(parts) < 2:
        return None, None

    seq_id = parts[0]
    desc = parts[1]
    genome_id = seq_id.split("~")[0]

    lineage_str = desc.split("[")[0].strip()
    if not lineage_str.startswith("d__"):
        return None, None

    return genome_id, parse_gtdb_lineage(lineage_str, merge_suffixes)


def parse_ssu_tags(header: str) -> dict:
    """
    Parse bracketed GTDB header tags: [location=...], [ssu_len=...], [contig_len=...].

    Returns dict with keys:
      location   : (start: int, end: int, is_complement: bool) or None (1-based closed)
      ssu_len    : int or None
      contig_len : int or None
    """
    tags = {"location": None, "ssu_len": None, "contig_len": None}
    for key, val in _TAG_RE.findall(header):
        val = val.strip()
        if key in ("ssu_len", "contig_len"):
            try:
                tags[key] = int(val)
            except ValueError:
                tags[key] = None
        elif key == "location":
            m = _LOC_RE.match(val)
            if m and bool(m.group(1)) == bool(m.group(4)):
                start, end = int(m.group(2)), int(m.group(3))
                if 1 <= start <= end:
                    tags["location"] = (start, end, bool(m.group(1)))
    return tags


def reverse_complement(seq: str) -> str:
    """Reverse-complement a nucleotide string."""
    return seq.translate(_REVCOMP_TABLE)[::-1]


def resolve_ssu_sequence(seq: str, tags: dict, min_length: int, max_length: int):
    """
    Normalize, optionally trim unextracted genomic contigs to annotated SSU coordinates,
    and enforce [min_length, max_length].

    An input record is treated as an unextracted contig when:
      - contig_len is annotated, len(seq) == contig_len, and either len(seq) > max_length
        or [location=start..end] specifies a proper sub-interval whose length agrees with
        ssu_len (when ssu_len is present); or
      - contig_len is absent, len(seq) > max_length, and [location=start..end] specifies
        a proper sub-interval within seq whose length agrees with ssu_len (when present).

    Already-extracted SSU records (len(seq) != contig_len and len(seq) <= max_length, or
    extracted >max_length intron-bearing SSU hits where len(seq) != contig_len and
    contig_len is present) are never re-sliced.

    Returns (cleaned_seq_or_None, status) where status is one of:
      'kept', 'trimmed', 'too_short', 'too_long', 'contig_too_short', 'contig_too_long'
    """
    seq = seq.strip().upper()
    seq_len = len(seq)
    loc = tags.get("location")
    ssu_len = tags.get("ssu_len")
    contig_len = tags.get("contig_len")

    loc_valid_subinterval = False
    if loc is not None:
        start, end, is_comp = loc
        coord_len = end - start + 1
        if 1 <= start <= end <= seq_len and coord_len < seq_len and (ssu_len is None or ssu_len == coord_len):
            loc_valid_subinterval = True

    is_unextracted_contig = False
    if contig_len is not None and seq_len == contig_len:
        if seq_len > max_length or loc_valid_subinterval or (ssu_len is not None and ssu_len < seq_len):
            is_unextracted_contig = True
    elif contig_len is None and seq_len > max_length and (loc_valid_subinterval or loc is None):
        # Raw contig without [contig_len=...]: trim if valid [location=...] exists, else exclude as contig
        if loc_valid_subinterval or ssu_len is None or (ssu_len is not None and ssu_len != seq_len):
            is_unextracted_contig = True

    if is_unextracted_contig:
        if loc_valid_subinterval:
            start, end, is_comp = loc
            sub = seq[start - 1:end]
            if is_comp:
                sub = reverse_complement(sub)
            if len(sub) < min_length:
                return None, "contig_too_short"
            if len(sub) > max_length:
                return None, "contig_too_long"
            return sub, "trimmed"
        # Unextracted contig without valid SSU sub-coordinates
        if ssu_len is not None and ssu_len < min_length and seq_len <= max_length:
            return None, "contig_too_short"
        return None, "contig_too_long"

    if seq_len < min_length:
        return None, "too_short"
    if seq_len > max_length:
        return None, "too_long"
    return seq, "kept"


# ─── Metadata & Containment Helpers ───────────────────────────────────────────

open_fasta = identical_16s.open_fasta
fasta_records = identical_16s.fasta_records


def _open_text(path: str):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf8", newline="")
    return open(path, encoding="utf8", newline="")


def read_gtdb_assembly_metadata(paths, merge_suffixes: bool):
    """
    Read GTDB bac120_metadata / ar53_metadata files for genome assembly levels and
    total GTDB species counts.

    Returns (genome_is_complete, all_effective_species, all_raw_species):
      genome_is_complete   : dict mapping genome accession -> bool (True iff 'Complete Genome')
      all_effective_species: set of non-empty species names (suffix-stripped when merge_suffixes)
      all_raw_species      : set of non-empty raw GTDB species names
    """
    genome_is_complete = {}
    all_effective_species = set()
    all_raw_species = set()
    needed = ["gtdb_taxonomy", "ncbi_assembly_level"]

    for path in paths:
        with _open_text(path) as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            missing = [c for c in needed if c not in header]
            if missing:
                raise ValueError(f"{path}: not a GTDB metadata file (no {', '.join(missing)} column)")
            i_acc = header.index("accession") if "accession" in header else 0
            i_tax = header.index("gtdb_taxonomy")
            i_lvl = header.index("ncbi_assembly_level")
            width = max(i_acc, i_tax, i_lvl) + 1
            for line in fh:
                row = line.rstrip("\r\n").split("\t")
                if len(row) < width:
                    continue
                acc = row[i_acc].strip()
                lvl = row[i_lvl].strip()
                is_comp = (lvl == COMPLETE_GENOME_LEVEL)
                if acc:
                    genome_is_complete[acc] = is_comp
                    if acc.startswith(("RS_", "GB_")):
                        genome_is_complete.setdefault(acc[3:], is_comp)
                raw_sp = parse_gtdb_lineage(row[i_tax], merge_suffixes=False)["species"]
                if raw_sp:
                    all_raw_species.add(raw_sp)
                    eff_sp = normalize_gtdb_name(raw_sp) if merge_suffixes else raw_sp
                    if eff_sp:
                        all_effective_species.add(eff_sp)

    return genome_is_complete, all_effective_species, all_raw_species


def collapse_species_substrings(seq_entries: dict, max_fragment_length: int = CONTAINMENT_MAX_FRAGMENT_LENGTH):
    """
    Exact within-species substring containment collapse.

    Sorts a species' distinct sequences by descending length (-len(seq), seq) and merges
    shorter fragments (len <= max_fragment_length) that are exact contiguous substrings
    of strictly longer conspecific alleles into all matching kept parent alleles, unioning
    unique source genome IDs across parents without double-counting.

    Returns (kept_items, n_collapsed) where kept_items is a list of (seq, entry_dict)
    ordered by first_seen in the input FASTA.
    """
    sorted_seqs = sorted(seq_entries.keys(), key=lambda s: (-len(s), s))
    kept = []
    anchor_index = defaultdict(list)
    indexed_upto = 0
    n_collapsed = 0

    def _ensure_anchors():
        nonlocal indexed_upto
        while indexed_upto < len(kept):
            p = kept[indexed_upto]
            if len(p) >= _ANCHOR_K:
                for off in range(0, len(p) - _ANCHOR_K + 1, _ANCHOR_STEP):
                    anchor_index[p[off:off + _ANCHOR_K]].append(indexed_upto)
            indexed_upto += 1

    for seq in sorted_seqs:
        seq_len = len(seq)
        parents = []
        if seq_len <= max_fragment_length and kept and len(kept[0]) > seq_len:
            if len(kept) >= _ANCHOR_MIN_PARENTS and seq_len >= _ANCHOR_MIN_LEN:
                _ensure_anchors()
                cand_idxs = set()
                limit = min(_ANCHOR_STEP, seq_len - _ANCHOR_K + 1)
                for j in range(limit):
                    hits = anchor_index.get(seq[j:j + _ANCHOR_K])
                    if hits:
                        cand_idxs.update(hits)
                for idx in sorted(cand_idxs):
                    p = kept[idx]
                    if len(p) > seq_len and seq in p:
                        parents.append(p)
            else:
                parents = [p for p in kept if len(p) > seq_len and seq in p]

        if parents:
            n_collapsed += 1
            frag_entry = seq_entries[seq]
            for p in parents:
                p_entry = seq_entries[p]
                p_entry["genomes"] |= frag_entry["genomes"]
                p_entry["raw_records"] += frag_entry["raw_records"]
            for raw_sp in frag_entry["raw_gtdb_species"]:
                if not any(raw_sp in seq_entries[p]["raw_gtdb_species"] for p in parents):
                    for p in parents:
                        seq_entries[p]["raw_gtdb_species"].add(raw_sp)
        else:
            kept.append(seq)

    kept_items = sorted(((s, seq_entries[s]) for s in kept), key=lambda item: item[1]["first_seen"])
    return kept_items, n_collapsed


def compute_species_weights(edges_by_taxid: dict, genome_is_complete, draft_weight: float, metadata_supplied: bool):
    """
    Compute assembly-prevalence weights w_sm for each (allele_id, tax_id) edge:
      w_sm = (c_complete + gamma * c_draft + 1e-3) / sum_{m' in M(s)} (c_complete' + gamma * c_draft' + 1e-3)
    with gamma = draft_weight when metadata_supplied else 1.0.
    """
    gamma = float(draft_weight) if metadata_supplied else 1.0
    weight_rows = []

    for tax_id_str, edges in edges_by_taxid.items():
        if not edges:
            continue
        counts = []
        raw_scores = []
        for allele_id, allele_num, entry in edges:
            genomes = entry["genomes"]
            if metadata_supplied:
                n_comp = sum(1 for g in genomes if genome_is_complete.get(g, False))
                n_draft = len(genomes) - n_comp
            else:
                n_comp = 0
                n_draft = len(genomes)
            score = n_comp + gamma * n_draft + WEIGHT_EPSILON
            counts.append((allele_id, allele_num, n_comp, n_draft))
            raw_scores.append(score)
        denom = sum(raw_scores)
        for (allele_id, allele_num, n_comp, n_draft), score in zip(counts, raw_scores):
            w = score / denom
            log_w = 0.0 if len(counts) == 1 else math.log(w)
            weight_rows.append((
                allele_num,
                int(tax_id_str),
                {
                    "allele_id": allele_id,
                    "tax_id": tax_id_str,
                    "n_complete": str(n_comp),
                    "n_draft": str(n_draft),
                    "weight": f"{w:.12g}",
                    "log_weight": f"{log_w:.12g}",
                },
            ))

    weight_rows.sort(key=lambda item: (item[0], item[1]))
    return [row for _, _, row in weight_rows]


# ─── Main Build Function ──────────────────────────────────────────────────────

def build_database(ssu_path: str, db_name: str, output_dir: str, min_length: int = 900,
                   max_length: int = 2200, merge_suffixes: bool = True,
                   cross_genus_rule: str = "keep", gtdb_metadata=None,
                   copy_number_table=None, draft_weight: float = 0.25,
                   export_species_fasta: bool = False):
    """
    Build a NanoVI allele-graph database (alleles.fasta, allele_species_weights.tsv,
    taxonomy.tsv, identical_16s.tsv, cross_genus_identical.tsv, db_build_stats.tsv,
    and optional copy_numbers.tsv, merged_species.tsv, species_taxid.fasta) from a
    GTDB SSU FASTA file.
    """
    if cross_genus_rule not in identical_16s.CROSS_GENUS_RULES:
        raise ValueError(f"unknown cross-genus rule {cross_genus_rule!r}")
    if min_length < 1:
        raise ValueError(f"min_length must be >= 1 (got {min_length})")
    if max_length < min_length:
        raise ValueError(f"max_length ({max_length}) must be >= min_length ({min_length})")
    if draft_weight < 0 or not math.isfinite(draft_weight):
        raise ValueError(f"draft_weight must be a non-negative finite number (got {draft_weight})")

    # Validate and read metadata / copy-number sources before creating output_dir
    copy_number_source = copy_numbers.read_copy_number_source(
        gtdb_metadata=gtdb_metadata,
        table=copy_number_table,
        species_of=lambda lineage: parse_gtdb_lineage(lineage, merge_suffixes)["species"],
    )
    metadata_supplied = bool(gtdb_metadata)
    if metadata_supplied:
        genome_is_complete, meta_effective_species, meta_raw_species = read_gtdb_assembly_metadata(
            gtdb_metadata, merge_suffixes=merge_suffixes
        )
    else:
        genome_is_complete, meta_effective_species, meta_raw_species = {}, set(), set()

    os.makedirs(output_dir, exist_ok=True)

    # ── Pass 1: collect unique species and their lineages ─────────────────────
    print("Pass 1: Scanning headers to collect unique species...")
    species_to_lineage = {}
    merged_sources = defaultdict(dict)
    raw_species_in_ssu = set()
    n_total, n_skipped = 0, 0

    for header, _ in fasta_records(ssu_path):
        n_total += 1
        _, raw = parse_ssu_header(header)
        if raw is None or not raw.get("species"):
            n_skipped += 1
            continue
        raw_species_in_ssu.add(raw["species"])
        lineage = merged_lineage(raw) if merge_suffixes else raw
        sp = lineage["species"]
        if sp not in species_to_lineage:
            species_to_lineage[sp] = lineage
        if merge_suffixes:
            merged_sources[sp].setdefault(raw["species"], raw)

    n_species = len(species_to_lineage)
    print(f"  Total sequences scanned : {n_total:,}")
    print(f"  Skipped (no taxonomy)   : {n_skipped:,}")
    print(f"  Unique species found    : {n_species:,}")

    species_sorted = sorted(species_to_lineage.keys())
    species_to_taxid = {sp: i + 1 for i, sp in enumerate(species_sorted)}

    # ── Pass 2: length/contig filtering and within-species exact deduplication ─
    print(f"\nPass 2: Filtering sequences ({min_length}–{max_length} bp) and collapsing conspecific fragments...")
    per_species_seqs = defaultdict(dict)  # taxid -> seq -> {genomes, raw_records, raw_gtdb_species, first_seen}
    n_short = 0
    n_long = 0
    n_trimmed_contigs = 0
    n_excluded_contigs = 0
    n_valid_records = 0
    n_within_species_dups = 0
    seen_order = 0

    for rec_idx, (header, raw_seq) in enumerate(fasta_records(ssu_path), 1):
        genome_id, raw = parse_ssu_header(header)
        if raw is None or not raw.get("species"):
            continue
        lineage = merged_lineage(raw) if merge_suffixes else raw
        sp = lineage["species"]
        taxid = species_to_taxid.get(sp)
        if taxid is None:
            continue

        tags = parse_ssu_tags(header)
        seq, status = resolve_ssu_sequence(raw_seq, tags, min_length=min_length, max_length=max_length)
        if status == "trimmed":
            n_trimmed_contigs += 1
        elif status == "contig_too_short":
            n_excluded_contigs += 1
            n_short += 1
            continue
        elif status == "contig_too_long":
            n_excluded_contigs += 1
            n_long += 1
            continue
        elif status == "too_short":
            n_short += 1
            continue
        elif status == "too_long":
            n_long += 1
            continue

        n_valid_records += 1
        g_key = genome_id if genome_id else f"record_{rec_idx}"
        sp_dict = per_species_seqs[taxid]
        entry = sp_dict.get(seq)
        if entry is None:
            seen_order += 1
            sp_dict[seq] = {
                "genomes": {g_key},
                "raw_records": 1,
                "raw_gtdb_species": {raw["species"]},
                "first_seen": seen_order,
            }
        else:
            n_within_species_dups += 1
            entry["genomes"].add(g_key)
            entry["raw_records"] += 1
            entry["raw_gtdb_species"].add(raw["species"])

    n_pre_containment = sum(len(d) for d in per_species_seqs.values())

    # Within-species exact substring containment collapse (900..1450 bp fragments)
    post_species_entries = []  # (first_seen, taxid_str, seq, entry)
    n_contained_collapsed = 0
    for taxid in sorted(per_species_seqs.keys()):
        kept_items, collapsed = collapse_species_substrings(
            per_species_seqs[taxid],
            max_fragment_length=CONTAINMENT_MAX_FRAGMENT_LENGTH,
        )
        n_contained_collapsed += collapsed
        taxid_str = str(taxid)
        for seq, entry in kept_items:
            post_species_entries.append((entry["first_seen"], taxid_str, seq, entry))

    post_species_entries.sort(key=lambda item: item[0])
    n_post_containment = len(post_species_entries)

    # Assign stable global allele IDs and optional species_taxid.fasta sequence numbers
    seq_to_allele = {}       # seq -> (allele_num, allele_id, md5)
    allele_num_to_seq = {}   # allele_num -> seq
    all_edges = []           # list of dicts representing (allele, tax_id) edges

    for species_seq_num, (_, taxid_str, seq, entry) in enumerate(post_species_entries, 1):
        allele_meta = seq_to_allele.get(seq)
        if allele_meta is None:
            allele_num = len(seq_to_allele) + 1
            allele_id = f"allele_{allele_num}"
            seq_md5 = hashlib.md5(seq.encode()).hexdigest()
            allele_meta = (allele_num, allele_id, seq_md5)
            seq_to_allele[seq] = allele_meta
            allele_num_to_seq[allele_num] = seq
        allele_num, allele_id, seq_md5 = allele_meta
        all_edges.append({
            "allele_num": allele_num,
            "allele_id": allele_id,
            "md5": seq_md5,
            "tax_id": taxid_str,
            "entry": entry,
            "species_rec_id": f"{taxid_str}:{db_name}:{species_seq_num}",
            "edge_id": f"{taxid_str}:{allele_id}",
        })

    print(f"  Trimmed unextracted contigs          : {n_trimmed_contigs:,}")
    print(f"  Excluded unextracted contigs         : {n_excluded_contigs:,}")
    print(f"  Excluded (< {min_length} bp)                 : {n_short:,}")
    print(f"  Excluded (> {max_length} bp)                : {n_long:,}")
    print(f"  Within-species exact duplicates      : {n_within_species_dups:,}")
    print(f"  Pre-containment species sequences    : {n_pre_containment:,}")
    print(f"  Contained fragments collapsed        : {n_contained_collapsed:,}")
    print(f"  Post-containment species sequences   : {n_post_containment:,}")

    # ── Write taxonomy.tsv ────────────────────────────────────────────────────
    tax_out = os.path.join(output_dir, "taxonomy.tsv")
    print(f"\nWriting {tax_out} ...")
    with open(tax_out, "w", encoding="utf8") as fh:
        fh.write("\t".join(RANKS_OUT) + "\n")
        for sp in species_sorted:
            lin = species_to_lineage[sp]
            row = [
                str(species_to_taxid[sp]),
                sp,
                lin.get("genus", ""),
                lin.get("family", ""),
                lin.get("order", ""),
                lin.get("class", ""),
                lin.get("phylum", ""),
                lin.get("superkingdom", ""),
            ]
            fh.write("\t".join(row) + "\n")
    print(f"  Done. ({n_species:,} species)")

    # ── Identical-16S & Cross-Genus Reports (from allele-species graph) ───────
    taxonomy_dict = identical_16s.read_taxonomy(tax_out)

    def _carrier_items_from_edges(edges):
        by_allele = defaultdict(list)
        md5_by_allele = {}
        for e in edges:
            aid = e["allele_id"]
            md5_by_allele[aid] = e["md5"]
            by_allele[aid].append(e)
        for aid, a_edges in by_allele.items():
            kept_e = [e for e in a_edges if taxonomy_dict.get(e["tax_id"], {}).get("genus")]
            if len(kept_e) > 1:
                yield md5_by_allele[aid], ([e["tax_id"] for e in kept_e], [e["edge_id"] for e in kept_e])

    identical_16s.remove_rule_reports(output_dir)
    rows, cross = identical_16s.reports_from_carrier_items(_carrier_items_from_edges(all_edges), taxonomy_dict)
    cross_out = os.path.join(output_dir, "cross_genus_identical.tsv")
    identical_out = os.path.join(output_dir, "identical_16s.tsv")
    identical_16s.write_tsv(cross, identical_16s.CROSS_GENUS_COLUMNS, cross_out)

    surviving_edges = all_edges
    n_cross_removed = 0
    if cross_genus_rule != "keep":
        entries_per_tax = defaultdict(int)
        for e in all_edges:
            entries_per_tax[e["tax_id"]] += 1
        genus_entries = defaultdict(int)
        for t, cnt in entries_per_tax.items():
            genus_entries[identical_16s.strip_gtdb_suffixes(taxonomy_dict.get(t, {}).get("genus", ""))] += cnt
        copies_map = {e["edge_id"]: e["entry"]["raw_records"] for e in all_edges}
        removed = identical_16s.cross_genus_removals(
            cross, taxonomy_dict, cross_genus_rule, copies=copies_map, genus_entries=genus_entries
        )
        n_cross_removed = len(removed)
        md5_of = {s: r["md5"] for r in cross for s in r["sequence_ids"].split(";")}
        lost = defaultdict(int)
        surviving_edges = []
        for e in all_edges:
            if e["edge_id"] in removed:
                lost[e["tax_id"]] += 1
            else:
                surviving_edges.append(e)
        identical_16s.write_tsv(
            [
                {
                    "sequence_id": s,
                    "tax_id": s.split(":")[0],
                    "species": taxonomy_dict[s.split(":")[0]]["species"],
                    "genus": taxonomy_dict[s.split(":")[0]]["genus"],
                    "md5": md5_of[s],
                    "rule": cross_genus_rule,
                    "kept_in": kept_g,
                }
                for s, kept_g in removed.items()
            ],
            identical_16s.REMOVED_COLUMNS,
            os.path.join(output_dir, "cross_genus_removed.tsv"),
        )
        emptied = sorted(
            (t for t, cnt in lost.items() if cnt == entries_per_tax[t]),
            key=lambda t: (taxonomy_dict[t]["species"], int(t) if t.isdigit() else 0, t),
        )
        identical_16s.write_tsv(
            [
                {
                    "tax_id": t,
                    "species": taxonomy_dict[t]["species"],
                    "genus": taxonomy_dict[t]["genus"],
                    "sequences_removed": lost[t],
                }
                for t in emptied
            ],
            identical_16s.EMPTIED_COLUMNS,
            os.path.join(output_dir, "cross_genus_emptied.tsv"),
        )
        print(
            f"Cross-genus rule '{cross_genus_rule}': {len(removed):,} entries of {len(lost):,} species removed; "
            f"{len(emptied):,} species left with no sequence"
        )
        rows, _ = identical_16s.reports_from_carrier_items(_carrier_items_from_edges(surviving_edges), taxonomy_dict)

    identical_16s.write_tsv(rows, identical_16s.GROUP_COLUMNS, identical_out)
    n_ident_groups = len({r["group"] for r in rows})
    print(f"Species sharing an identical 16S within their genus: {len(rows):,} in {n_ident_groups:,} groups ({identical_out})")
    print(
        f"Sequences identical across genera: {len(cross):,} in {sum(c['species_count'] for c in cross):,} "
        f"species entries ({cross_out})"
    )

    # ── Write alleles.fasta & allele_species_weights.tsv ──────────────────────
    surviving_allele_nums = sorted({e["allele_num"] for e in surviving_edges})
    alleles_out = os.path.join(output_dir, "alleles.fasta")
    print(f"\nWriting {alleles_out} ...")
    with open(alleles_out, "w", encoding="utf8") as fh:
        for anum in surviving_allele_nums:
            fh.write(f">allele_{anum}\n{allele_num_to_seq[anum]}\n")
    print(f"  Done. ({len(surviving_allele_nums):,} unique global alleles)")

    edges_by_taxid = defaultdict(list)
    for e in surviving_edges:
        edges_by_taxid[e["tax_id"]].append((e["allele_id"], e["allele_num"], e["entry"]))

    weight_rows = compute_species_weights(
        edges_by_taxid,
        genome_is_complete=genome_is_complete,
        draft_weight=draft_weight,
        metadata_supplied=metadata_supplied,
    )
    weights_out = os.path.join(output_dir, "allele_species_weights.tsv")
    print(f"Writing {weights_out} ...")
    identical_16s.write_tsv(weight_rows, WEIGHT_COLUMNS, weights_out)
    print(f"  Done. ({len(weight_rows):,} allele-species weight edges)")

    # ── Optional species_taxid.fasta export for comparator tools ──────────────
    species_fasta_out = os.path.join(output_dir, "species_taxid.fasta")
    if export_species_fasta:
        print(f"Writing {species_fasta_out} (--export-species-fasta) ...")
        with open(species_fasta_out, "w", encoding="utf8") as fh:
            for e in surviving_edges:
                fh.write(f">{e['species_rec_id']}\n{allele_num_to_seq[e['allele_num']]}\n")
        print(f"  Done. ({len(surviving_edges):,} species-tagged sequences)")
    elif os.path.exists(species_fasta_out):
        os.remove(species_fasta_out)

    # ── Copy numbers ──────────────────────────────────────────────────────────
    copy_numbers.build_copy_numbers(output_dir, tax_out, source=copy_number_source)

    # ── Suffix-merged species & 16S separability statistics ───────────────────
    with_sequence = {raw_sp for e in surviving_edges for raw_sp in e["entry"]["raw_gtdb_species"]}
    merged_out = os.path.join(output_dir, "merged_species.tsv")
    n_merged = 0
    suffix_pairs_total = 0
    suffix_pairs_separable = 0
    suffix_pairs_identical = 0

    if merge_suffixes:
        n_merged = write_merged_species(merged_sources, species_to_taxid, merged_out, with_sequence)
        print(f"  GTDB species merged by suffix stripping: {n_merged:,} names (merged_species.tsv)")
        for sp in sorted(merged_sources):
            raw_names = sorted(name for name in merged_sources[sp] if name in with_sequence)
            if len(raw_names) < 2:
                continue
            tax_id_str = str(species_to_taxid[sp])
            alleles_of_raw = {r: set() for r in raw_names}
            for allele_id, _, entry in edges_by_taxid.get(tax_id_str, ()):
                for r in entry["raw_gtdb_species"]:
                    if r in alleles_of_raw:
                        alleles_of_raw[r].add(allele_id)
            for i in range(len(raw_names)):
                a_i = alleles_of_raw[raw_names[i]]
                for j in range(i + 1, len(raw_names)):
                    suffix_pairs_total += 1
                    if a_i & alleles_of_raw[raw_names[j]]:
                        suffix_pairs_identical += 1
                    else:
                        suffix_pairs_separable += 1
    elif os.path.exists(merged_out):
        os.remove(merged_out)

    # ── Write db_build_stats.tsv ──────────────────────────────────────────────
    n_species_with_16s = len(edges_by_taxid)
    n_unique_alleles = len(surviving_allele_nums)
    n_final_edges = len(weight_rows)
    ssu_cov_pct = (100.0 * n_species_with_16s / n_species) if n_species else 0.0
    if metadata_supplied and meta_effective_species:
        gtdb_cov_pct = 100.0 * n_species_with_16s / len(meta_effective_species)
        raw_cov_pct = (100.0 * len(with_sequence) / len(meta_raw_species)) if meta_raw_species else 0.0
        cov_denom = "gtdb_metadata"
    else:
        gtdb_cov_pct = ssu_cov_pct
        raw_cov_pct = None
        cov_denom = "ssu_fasta"

    species_to_global_ratio = (n_final_edges / n_unique_alleles) if n_unique_alleles else 0.0
    raw_to_global_ratio = (n_valid_records / n_unique_alleles) if n_unique_alleles else 0.0
    sep_pct = (100.0 * suffix_pairs_separable / suffix_pairs_total) if suffix_pairs_total else 0.0
    eff_gamma = float(draft_weight) if metadata_supplied else 1.0

    stats_rows = [
        ("db_name", db_name),
        ("min_length", str(min_length)),
        ("max_length", str(max_length)),
        ("containment_max_fragment_length", str(CONTAINMENT_MAX_FRAGMENT_LENGTH)),
        ("merge_gtdb_suffixes", "true" if merge_suffixes else "false"),
        ("cross_genus_rule", cross_genus_rule),
        ("draft_weight", f"{eff_gamma:g}"),
        ("metadata_supplied", "true" if metadata_supplied else "false"),
        ("export_species_fasta", "true" if export_species_fasta else "false"),
        ("total_records_scanned", str(n_total)),
        ("skipped_no_species_taxonomy", str(n_skipped)),
        ("unextracted_contigs_trimmed", str(n_trimmed_contigs)),
        ("unextracted_contigs_excluded", str(n_excluded_contigs)),
        ("excluded_below_min_length", str(n_short)),
        ("excluded_above_max_length", str(n_long)),
        ("valid_length_records", str(n_valid_records)),
        ("within_species_exact_duplicates", str(n_within_species_dups)),
        ("pre_containment_species_sequences", str(n_pre_containment)),
        ("within_species_contained_fragments_collapsed", str(n_contained_collapsed)),
        ("post_containment_species_sequences", str(n_post_containment)),
        ("cross_genus_species_sequences_removed", str(n_cross_removed)),
        ("final_species_allele_edges", str(n_final_edges)),
        ("unique_global_alleles", str(n_unique_alleles)),
        ("species_to_global_compaction_ratio", f"{species_to_global_ratio:.4f}"),
        ("raw_to_global_compaction_ratio", f"{raw_to_global_ratio:.4f}"),
        ("total_species_in_taxonomy", str(n_species)),
        ("species_with_valid_16s", str(n_species_with_16s)),
        ("raw_gtdb_species_in_ssu_fasta", str(len(raw_species_in_ssu))),
        ("raw_gtdb_species_with_valid_16s", str(len(with_sequence))),
        ("ssu_species_coverage_pct", f"{ssu_cov_pct:.4f}"),
        ("total_gtdb_species_metadata", str(len(meta_effective_species)) if metadata_supplied else ""),
        ("gtdb_species_coverage_pct", f"{gtdb_cov_pct:.4f}"),
        ("total_raw_gtdb_species_metadata", str(len(meta_raw_species)) if metadata_supplied else ""),
        ("raw_gtdb_species_coverage_pct", f"{raw_cov_pct:.4f}" if raw_cov_pct is not None else ""),
        ("gtdb_coverage_denominator", cov_denom),
        ("within_genus_identical_species", str(len(rows))),
        ("within_genus_identical_groups", str(n_ident_groups)),
        ("cross_genus_identical_alleles", str(len(cross))),
        ("suffix_merged_species_names", str(n_merged)),
        ("suffix_merged_pairs_total", str(suffix_pairs_total)),
        ("suffix_merged_pairs_16s_separable", str(suffix_pairs_separable)),
        ("suffix_merged_pairs_16s_identical", str(suffix_pairs_identical)),
        ("suffix_merged_pairs_16s_separable_pct", f"{sep_pct:.4f}"),
    ]

    stats_out = os.path.join(output_dir, "db_build_stats.tsv")
    with open(stats_out, "w", encoding="utf8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(STATS_COLUMNS)
        w.writerows(stats_rows)

    print("\n" + "=" * 60)
    print("Database build complete!")
    print(f"  Output directory      : {output_dir}")
    print(f"  Species (with 16S)    : {n_species_with_16s:,} / {n_species:,} in SSU ({gtdb_cov_pct:.1f}% GTDB coverage)")
    print(f"  Species-allele edges  : {n_final_edges:,}")
    print(f"  Unique global alleles : {n_unique_alleles:,}")
    if n_species_with_16s:
        print(f"  Avg alleles/species   : {n_final_edges / n_species_with_16s:.2f}")
    print("=" * 60)
    print("\nNext step: pass the directory as --db; the pipeline builds the minimap2")
    print("index (with --type and --kmer_size) and keeps it in --index_cache_dir.")
    print("To build it yourself for --db_index, use the same settings, e.g.:")
    print(f"  minimap2 -x map-ont -k 21 -d {output_dir}/alleles.map-ont.k21.mmi {alleles_out}")


def write_merged_species(merged_sources, species_to_taxid, path, with_sequence):
    """Write merged_species.tsv: names built from two or more GTDB species with valid sequences."""
    rows = []
    for sp in sorted(merged_sources):
        first = next(iter(merged_sources[sp]))
        sources = {name: lin for name, lin in merged_sources[sp].items() if name in with_sequence}
        if len(sources) < 2:
            continue
        conflicts = [rank for rank in RANKS_OUT[2:]
                     if len({normalize_gtdb_name(lin[rank]) for lin in sources.values()}) > 1]
        rows.append([
            str(species_to_taxid[sp]), sp, str(len(sources)), ";".join(sorted(sources)),
            ";".join(sorted({lin["genus"] for lin in sources.values()})), ",".join(conflicts), first,
        ])
    with open(path, "w", encoding="utf8") as fh:
        fh.write("\t".join(["tax_id", "species", "gtdb_species_merged", "gtdb_species", "gtdb_genera",
                            "ranks_in_conflict", "lineage_from"]) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    return len(rows)


# ─── CLI ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--ssu", required=True,
        help="Path to GTDB SSU FASTA (.fna or .fna.gz). "
             "Download from https://data.gtdb.ecogenomic.org/releases/latest/",
    )
    parser.add_argument(
        "--db-name", "--db_name", default="db_gtdb",
        help="Short label for the database (embedded in exported species_taxid.fasta headers). [db_gtdb]",
    )
    parser.add_argument(
        "--output-dir", "--output_dir", default="./db",
        help="Directory where alleles.fasta, allele_species_weights.tsv, and taxonomy.tsv are written. [./db]",
    )
    parser.add_argument(
        "--min-length", "--min_length", type=int, default=900,
        help="Minimum 16S reference sequence length in bp to include. [900]",
    )
    parser.add_argument(
        "--max-length", "--max_length", type=int, default=2200,
        help="Maximum 16S reference sequence length in bp to include (unextracted contigs with valid "
             "[location=...] coordinates are trimmed first). [2200]",
    )
    parser.add_argument(
        "--draft-weight", "--draft_weight", type=float, default=0.25,
        help="Relative weight gamma assigned to draft assemblies (Chromosome, Scaffold, Contig) vs "
             "Complete Genomes when --gtdb-metadata is supplied (1.0 when metadata are omitted). [0.25]",
    )
    parser.add_argument(
        "--export-species-fasta", "--export_species_fasta",
        action=argparse.BooleanOptionalAction, default=False,
        help="Also export Emu-compatible species_taxid.fasta (>taxid:db_name:seq_id) for comparator tools. [False]",
    )
    parser.add_argument(
        "--no_export_species_fasta", dest="export_species_fasta",
        action="store_false", help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--merge-gtdb-suffixes", "--merge_gtdb_suffixes",
        action=argparse.BooleanOptionalAction, default=True,
        help="Strip GTDB clade suffixes ('Listeria monocytogenes_B' -> 'Listeria monocytogenes'), "
             "merging the species and genera they separate, and write merged_species.tsv (default). "
             "Pass --no-merge-gtdb-suffixes (or --no_merge_gtdb_suffixes) to keep names as GTDB writes them.",
    )
    parser.add_argument(
        "--no_merge_gtdb_suffixes", dest="merge_gtdb_suffixes",
        action="store_false", help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--cross-genus-rule", "--cross_genus_rule", choices=identical_16s.CROSS_GENUS_RULES, default="keep",
        help="How to handle sequences shared across genera (cross_genus_identical.tsv): keep (default), "
             "remove, best-genus, or most-copies.",
    )
    copy_source = parser.add_mutually_exclusive_group()
    copy_source.add_argument(
        "--gtdb-metadata", "--gtdb_metadata", nargs="+", metavar="FILE",
        help="GTDB bac120_metadata and ar53_metadata files (.tsv or .tsv.gz): used for assembly-level "
             "allele prevalence weights, total GTDB species coverage, and copy_numbers.tsv.",
    )
    copy_source.add_argument(
        "--copy-numbers", "--copy_numbers", metavar="FILE",
        help="A TSV with 'species' and 'copy_number' columns to write copy_numbers.tsv from instead.",
    )
    args = parser.parse_args()

    for path in [args.ssu] + (args.gtdb_metadata or []) + ([args.copy_numbers] if args.copy_numbers else []):
        if not os.path.exists(path):
            sys.exit(f"ERROR: file not found: {path}")

    build_database(
        ssu_path=args.ssu,
        db_name=args.db_name,
        output_dir=args.output_dir,
        min_length=args.min_length,
        max_length=args.max_length,
        merge_suffixes=args.merge_gtdb_suffixes,
        cross_genus_rule=args.cross_genus_rule,
        gtdb_metadata=args.gtdb_metadata,
        copy_number_table=args.copy_numbers,
        draft_weight=args.draft_weight,
        export_species_fasta=args.export_species_fasta,
    )


if __name__ == "__main__":
    main()
