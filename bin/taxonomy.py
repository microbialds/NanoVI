# Portions of this file are adapted from Emu (https://github.com/treangenlab/emu),
# Copyright (c) 2021 Kristen Curry, Qi Wang, Michael G. Nute, Alona Tyshaieva,
# Qinglong Wu, Tor Savidge, Alexander Dilthey, Todd J. Treangen. MIT License;
# see THIRD_PARTY_LICENSES for the full text.
# Adapted here: lineage_dict_from_tid, the database builders
# (create_nodes_dict to build_direct_taxonomy), freq_to_lineage_df, collapse_rank
# and combine_outputs.

"""
Taxonomy utilities for NanoVI output generation.

Provides functions for converting species frequency vectors into
lineage-annotated abundance tables, collapsing tables to higher
taxonomic ranks, and combining per-sample results into matrices.
"""

# taxonomy.py

import os
import re
import sys
import math
import numpy as np
import pandas as pd
import pathlib 

# Define rank lists consistently
TAXONOMY_RANKS = ["species", "genus", "family", "order", "class", "phylum", "superkingdom"]
RANKS_PRINTOUT = ["tax_id"] + TAXONOMY_RANKS
# In some places we also need the same ranks in order:
RANKS_ORDER = RANKS_PRINTOUT[:]  # copy

# Species labels for rows without a taxonomy entry (F01)
UNASSIGNED_ID = "unassigned"
UNASSIGNED_LABEL = "Unassigned"
UNKNOWN_TAXID_LABEL = "Unknown taxid"
# Species label for reads whose species were all pruned by the VI (F06)
BELOW_DETECTION_ID = "below_detection"
BELOW_DETECTION_LABEL = "Below detection"

# Per-tax_id read summary from estimate_abundance.py ("alpha" from VB only),
# summed over the tax_ids that share a species name, and the columns built from
# it: shared_read_fraction always (D27), the interval columns on request
POSTERIOR_COLUMNS = ["alpha", "expected_reads", "shared_reads"]
SHARED_COLUMN = "shared_read_fraction"
INTERVAL_COLUMNS = ["ci_lower", "ci_upper"]
# Species of the same genus that share an identical 16S with the row's species
IDENTICAL_COLUMN = "identical_16s_species"
# Species of other genera that share an identical 16S with the row's species
CROSS_GENUS_IDENTICAL_COLUMN = "cross_genus_identical_species"

def natural_key(text):
    """V2 before V10: digits compare as numbers (the run report's and the consolidated tables' sample order).

    IDs that compare equal so (S1 and S01, s1 and S1) are ordered by the text itself, so the
    order never depends on the order they came in.
    """
    text = str(text)
    return [(0, int(t), "") if t.isdigit() else (1, 0, t.lower()) for t in re.split(r"(\d+)", text) if t], text


def lineage_dict_from_tid(taxid, nodes_dict, names_dict):
    """
    Given a taxid, walk up the tree (using nodes_dict, names_dict) and produce
    a tuple with (tax_id, species, genus, family, order, class, phylum, superkingdom).

    Post-2024 NCBI taxdumps rename the top-level prokaryotic rank from
    'superkingdom' to 'domain'; 'domain' fills the 'superkingdom' slot when no
    'superkingdom' rank is present in the lineage.
    """
    taxid = str(taxid)
    lineage_list = [taxid] + [""] * (len(RANKS_PRINTOUT) - 1)
    superkingdom_idx = RANKS_PRINTOUT.index("superkingdom")
    visited = set()
    while taxid in nodes_dict and names_dict.get(taxid) != "root" and taxid not in visited:
        visited.add(taxid)
        parent, rank = nodes_dict[taxid]
        if rank in TAXONOMY_RANKS:
            idx = RANKS_PRINTOUT.index(rank)
            lineage_list[idx] = names_dict[taxid]
        elif rank == "domain" and not lineage_list[superkingdom_idx]:
            lineage_list[superkingdom_idx] = names_dict[taxid]
        if parent == taxid:
            break
        taxid = parent
    return tuple(lineage_list)

def create_nodes_dict(nodes_path):
    """
    Reads NCBI 'nodes.dmp' file and returns a dict:
    { tax_id: (parent_tax_id, rank) }
    """
    node_headers = ['tax_id', 'parent_tax_id', 'rank']
    nodes_df = pd.read_csv(nodes_path, sep='|', header=None, usecols=[0, 1, 2], dtype=str)
    nodes_df.columns = node_headers
    for col in nodes_df.columns:
        nodes_df[col] = nodes_df[col].str.strip()
    return dict(zip(nodes_df['tax_id'], tuple(zip(nodes_df['parent_tax_id'], nodes_df['rank']))))

def create_names_dict(names_path):
    """
    Reads NCBI 'names.dmp' file and returns a dict { tax_id: name_txt } 
    for only 'scientific name' entries.
    """
    name_headers = ['tax_id', 'name_txt', 'name_class']
    names_df = pd.read_csv(names_path, sep='|', header=None, usecols=[0, 1, 3], dtype=str)
    names_df.columns = name_headers
    for col in names_df.columns:
        names_df[col] = names_df[col].str.strip()
    names_df = names_df[names_df["name_class"] == "scientific name"]
    return dict(zip(names_df['tax_id'], names_df['name_txt']))

def get_species_tid(tid, nodes_dict):
    """
    Given an arbitrary taxid, walk up the lineage until we hit a recognized rank (species, genus, etc.).
    Returns that 'species-level' taxid (or whichever rank from TAXONOMY_RANKS / 'domain' is encountered).
    Raises ValueError if the taxid is missing, hits an unmapped parent, or reaches a root self-loop / cycle
    without encountering any recognized rank.
    """
    orig_tid = tid
    cur = str(tid)
    if cur not in nodes_dict:
        raise ValueError(f"Taxid:{orig_tid} not found in nodes file.")
    recognized_ranks = set(TAXONOMY_RANKS) | {"domain"}
    visited = set()
    while nodes_dict[cur][1] not in recognized_ranks:
        visited.add(cur)
        parent = nodes_dict[cur][0]
        if parent == cur or parent in visited:
            raise ValueError(
                f"Taxid:{orig_tid} has no recognized taxonomic rank before root ({cur})."
            )
        if parent not in nodes_dict:
            raise ValueError(
                f"Parent taxid:{parent} of taxid:{orig_tid} not found in nodes file."
            )
        cur = parent
    return cur

def validate_integer_tax_ids(tax_ids, source="--seq2tax"):
    """
    Ensure every tax_id is a canonical non-negative 64-bit integer string,
    as required by likelihood.py (int(...)) and read_scores.py (np.int64).
    """
    max_int64 = int(np.iinfo(np.int64).max)
    for tid in tax_ids:
        s = str(tid)
        try:
            val = int(s)
        except ValueError as exc:
            raise ValueError(
                f"Invalid tax_id {tid!r} in {source}: NanoVI requires integer tax_ids (e.g. 1, 287)."
            ) from exc
        if val < 0 or val > max_int64 or str(val) != s:
            raise ValueError(
                f"Invalid tax_id {tid!r} in {source}: tax_id must be a canonical non-negative 64-bit integer."
            )

def create_species_seq2tax_dict(seq2tax_path, nodes_dict):
    """
    For each sequence ID -> taxid from seq2tax_path,
    find the 'species-level' tid. Returns dict: { sequence_id: species_tid }
    """
    seq2tax_dict, species_id_dict = {}, {}
    with open(seq2tax_path, encoding="utf8") as file:
        for line in file:
            if not line.strip():
                continue
            seqid, tid = line.rstrip().split("\t")
            if tid in species_id_dict:
                species_tid = species_id_dict[tid]
            else:
                species_tid = get_species_tid(tid, nodes_dict)
                species_id_dict[tid] = species_tid
            seq2tax_dict[seqid] = species_tid
    return seq2tax_dict

def create_direct_seq2tax_dict(seq2tax_path):
    """
    If we already have a direct mapping of seqid -> final taxid (no lineage walking needed),
    read them from seq2tax_path. Returns dict { seqid: taxid }.
    """
    seq2_taxid = {}
    with open(seq2tax_path, encoding="utf8") as file:
        for line in file:
            if not line.strip():
                continue
            seqid, taxid = line.rstrip().split("\t")
            seq2_taxid[seqid] = taxid
    return seq2_taxid

def create_unique_seq_dict(db_fasta_path, seq2tax_dict):
    """
    For each unique sequence (or reverse complement),
    store the taxids and descriptions in a dictionary to remove redundancy.
    Sequences are normalized to uppercase so soft-masked lowercase bases
    deduplicate identically.
    Returns: { Seq: { taxid: [list_of_descriptions] } }
    """
    # Biopython is imported here, not for every step that uses this module (F51)
    from Bio import SeqIO

    fasta_dict = {}
    for record in SeqIO.parse(db_fasta_path, "fasta"):
        tid = seq2tax_dict.get(record.id)
        if tid:
            seq = record.seq.upper()
            # Check if we already have this seq or its revcomp
            if seq in fasta_dict:
                if tid in fasta_dict[seq]:
                    fasta_dict[seq][tid].append(record.description)
                else:
                    fasta_dict[seq][tid] = [record.description]
            else:
                revcomp = seq.reverse_complement()
                if revcomp in fasta_dict:
                    if tid in fasta_dict[revcomp]:
                        fasta_dict[revcomp][tid].append(record.description)
                    else:
                        fasta_dict[revcomp][tid] = [record.description]
                else:
                    # new entry
                    fasta_dict[seq] = {tid: [record.description]}
    return fasta_dict

def create_reduced_fasta(fasta_dict, db_name):
    """
    Flatten fasta_dict into a list of SeqRecords, giving each unique (seq, tid) pair
    a new ID: e.g. taxid:db_name:count. annotations['copies'] is the number of
    input sequences the record stands for (the cross-genus rule most-copies, F56).
    """
    from Bio.SeqRecord import SeqRecord

    records = []
    count = 1
    for seq, tid_dict in fasta_dict.items():
        for taxid, descriptions in tid_dict.items():
            rec_id = f"{taxid}:{db_name}:{count}"
            rec_desc = "; ".join(descriptions)
            records.append(SeqRecord(seq, id=rec_id, description=rec_desc,
                                     annotations={"copies": len(descriptions)}))
            count += 1
    return records

def tax_id_sort_key(tid):
    """Numeric tax IDs in numeric order, then any others as text."""
    tid = str(tid)
    return (0, int(tid), "") if tid.isdigit() else (1, 0, tid)

def build_ncbi_taxonomy(unique_tids, nodes_dict, names_dict, filepath):
    """
    Write a 'taxonomy.tsv' with columns: tax_id, species, genus, ..., superkingdom
    for each tid in unique_tids, using NCBI nodes + names dicts. Rows are sorted by
    tax_id (numerically), so the same database always gives the same file (F41).
    """
    with open(filepath, "w", encoding="utf8") as file:
        # Write header
        header_str = "\t".join(RANKS_PRINTOUT) + "\n"
        file.write(header_str)

        for tid in sorted(unique_tids, key=tax_id_sort_key):
            lineage_tuple = lineage_dict_from_tid(tid, nodes_dict, names_dict)
            line_str = "\t".join(lineage_tuple) + "\n"
            file.write(line_str)

def build_direct_taxonomy(tid_set, lineage_path, taxonomy_file):
    """
    If we have a pre-existing lineage file (lineage_path),
    filter only the TIDs in tid_set, and write them out to 'taxonomy_file'.
    """
    with open(taxonomy_file, 'w', encoding="utf8") as tax_output_file:
        with open(lineage_path, encoding="utf8") as in_file:
            # Write the first line's columns, but replace the first col name with 'tax_id'
            first_line = in_file.readline()
            tax_output_file.write(f"{RANKS_PRINTOUT[0]}\t")
            # everything after the first tab
            remainder = first_line.split("\t", 1)[1]
            tax_output_file.write(remainder)

            for line in in_file:
                tax_id = line.split("\t", 1)[0]
                if tax_id in tid_set:
                    tax_output_file.write(line)

def binomial_name(name):
    """Genus and epithet of a species name; 'Candidatus' names keep three words (F17).

    'Escherichia coli O157' -> 'Escherichia coli';
    'Candidatus Pelagibacter ubique HTCC1062' -> 'Candidatus Pelagibacter ubique'.
    """
    words = name.split(' ')
    return ' '.join(words[:3] if words[0] == 'Candidatus' else words[:2])


def species_row_columns(df, binomial=False):
    """The columns that name a table row, filled in: (df, group_columns).

    Rows with the same species name and lineage are one row of the table
    (unify_species_abundance); with binomial=True the names are first cut to
    genus and epithet, so 'Escherichia coli O157' joins 'Escherichia coli'.
    """
    if 'species' not in df.columns:
        raise ValueError("Column 'species' not found in DataFrame. Check input format.")

    taxonomic_levels = ["genus", "family", "order", "class", "phylum", "superkingdom"]
    for level in taxonomic_levels:
        if level not in df.columns:
            df[level] = "Unknown"

    group_columns = ['species'] + taxonomic_levels
    df[group_columns] = df[group_columns].fillna('')

    if binomial:
        is_placeholder = (df['species'].isin([UNASSIGNED_LABEL, BELOW_DETECTION_LABEL])
                          | df['species'].str.startswith(UNKNOWN_TAXID_LABEL + " "))
        df['species'] = df['species'].where(is_placeholder, df['species'].map(binomial_name))
        for ident_col in (IDENTICAL_COLUMN, CROSS_GENUS_IDENTICAL_COLUMN):
            if ident_col in df.columns:
                # The sharing species are named the same way, so a row's own strains drop out below
                df[ident_col] = ["; ".join(binomial_name(n) for n in v.split("; ") if n)
                                 for v in df[ident_col]]
    return df, group_columns


def species_row_keys(tax_ids, taxonomy_df, binomial=False):
    """The table row each tax ID is reported in, as a hashable key (F46).

    Two tax IDs get the same key exactly when freq_to_lineage_df sums them into
    one row: the same species name (cut by binomial_name with binomial=True) and
    lineage. A tax ID missing from taxonomy_df, or with no species name there,
    is a row of its own ('Unknown taxid <id>').
    """
    df = pd.DataFrame(index=pd.Index([str(t) for t in tax_ids], name="tax_id"))
    df = label_lineages(df, taxonomy_df, warn=False)
    df, group_columns = species_row_columns(df, binomial)
    keys = list(df[group_columns].itertuples(index=False, name=None))
    assert len(keys) == len(tax_ids)
    return keys


def table_row_of_ids(tax_ids, species_df, taxonomy_df, binomial=False):
    """tax ID -> the index of its row in species_df, the table freq_to_lineage_df wrote.

    Rows are matched on their species name and lineage (species_row_keys), so tax IDs
    summed into one row (F46, --binomial_names) map to it. One pass over the taxonomy;
    the group table (F57) and the cell table (F58) share it.
    """
    taxa = species_df[~species_df["species"].isin([BELOW_DETECTION_LABEL, UNASSIGNED_LABEL])]
    row_of_key = {tuple(r): i for i, r in zip(taxa.index, taxa[TAXONOMY_RANKS].itertuples(index=False, name=None))}
    ids = [str(t) for t in tax_ids]
    return dict(zip(ids, (row_of_key[k] for k in species_row_keys(ids, taxonomy_df, binomial))))


def unify_species_abundance(df, binomial=False):
    """
    Sums the rows that share a species name and lineage. Names are kept whole
    (F17); with binomial=True they are first cut to genus and epithet
    (binomial_name), so 'Escherichia coli O157' joins 'Escherichia coli'.
    Retains genus, family, order, etc. The placeholder labels 'Unassigned',
    'Below detection' and 'Unknown taxid <id>' are kept as they are. Empty
    ranks are kept as '' (F01).
    """
    df, group_columns = species_row_columns(df, binomial)

    # Summed with abundance: the posterior quantities behind the interval columns
    summed = ['abundance'] + [c for c in POSTERIOR_COLUMNS if c in df.columns]
    agg = {c: 'sum' for c in summed}
    for ident_col in (IDENTICAL_COLUMN, CROSS_GENUS_IDENTICAL_COLUMN):
        if ident_col in df.columns:
            # The union over the row's tax IDs
            agg[ident_col] = lambda names: "; ".join(sorted({n for v in names for n in v.split("; ") if n}))
    df_grouped = df.groupby(group_columns, as_index=False, sort=True).agg(agg)
    for ident_col in (IDENTICAL_COLUMN, CROSS_GENUS_IDENTICAL_COLUMN):
        if ident_col in df_grouped.columns:
            # A species never lists itself (names cut by binomial can meet, as can strains of one species)
            df_grouped[ident_col] = [
                "; ".join(n for n in names.split("; ") if n and n != sp)
                for sp, names in zip(df_grouped['species'], df_grouped[ident_col])
            ]
    return df_grouped

def largest_remainder(weights, total):
    """
    Round weights * total to integers that sum exactly to total (F08).
    The weights (abundances; total is a read count) are first divided by
    their sum, so counts add up to total even when the abundances sum to a
    little more or less than 1 (F48). Each value is floored, then the reads
    left over go one each to the largest fractional parts (ties to the
    earlier row). When every weight is 0 no row gets a read.
    """
    total = int(total)
    weights = np.asarray(weights, dtype=float)
    if weights.size == 0 or not weights.sum() > 0:
        return np.zeros(weights.size, dtype=int)
    raw = weights / weights.sum() * total
    floors = np.floor(raw).astype(int)
    # Fewer than one read per row is left, up to rounding in the sum
    left = total - int(floors.sum())
    order = np.argsort(-(raw - floors), kind='stable')
    floors += left // raw.size
    floors[order[:left % raw.size]] += 1
    return floors

def label_lineages(results_df, taxonomy_df, warn=True):
    """Join rows indexed by tax_id with their lineage and label the rows without one.

    Returns the rows with tax_id as a column. The Below detection and Unassigned
    rows, and tax IDs without a species name in taxonomy_df ('Unknown taxid
    <id>', with a warning on stderr when warn is True), get their label as
    species name instead of being dropped by the groupby (F01). A tax_id listed
    more than once in taxonomy_df takes its first lineage, so it is one row of
    the table, as in species_row_keys (F46).
    """
    duplicated = taxonomy_df.index.astype(str).duplicated()
    if duplicated.any():
        if warn:
            for tid in sorted(set(taxonomy_df.index[duplicated].astype(str))):
                print(f"Warning: tax_id {tid} is listed more than once in taxonomy.tsv; using its first lineage",
                      file=sys.stderr)
        taxonomy_df = taxonomy_df[~duplicated]
    # Join with the full taxonomy info
    results_df = results_df.join(taxonomy_df, how='left').reset_index()
    if 'species' not in results_df.columns:
        results_df['species'] = pd.Series(pd.NA, index=results_df.index, dtype=object)

    # Label rows that have no species name instead of letting groupby drop them (F01)
    is_unassigned = results_df["tax_id"] == UNASSIGNED_ID
    is_below = results_df["tax_id"] == BELOW_DETECTION_ID
    is_unknown = (results_df["species"].isna() | (results_df["species"].astype(str).str.strip() == "")) \
        & ~is_unassigned & ~is_below
    known_ids = set(taxonomy_df.index.astype(str))
    if warn:
        for tid in results_df.loc[is_unknown, "tax_id"]:
            reason = "is missing from taxonomy.tsv" if tid not in known_ids else "has no species name in taxonomy.tsv"
            print(f"Warning: tax_id {tid} {reason}; reported as '{UNKNOWN_TAXID_LABEL} {tid}'", file=sys.stderr)
    results_df.loc[is_unknown, "species"] = UNKNOWN_TAXID_LABEL + " " + results_df.loc[is_unknown, "tax_id"]
    results_df.loc[is_below, "species"] = BELOW_DETECTION_LABEL
    results_df.loc[is_unassigned, "species"] = UNASSIGNED_LABEL

    # Blank ranks of these rows take the row's label, so that collapsing or combining
    # at a higher rank keeps them apart from each other and from real taxa
    placeholder = is_unassigned | is_below | is_unknown
    for rank in TAXONOMY_RANKS[1:]:
        if rank in results_df.columns:
            blank = results_df[rank].isna() | (results_df[rank].astype(str).str.strip() == "")
            results_df.loc[placeholder & blank, rank] = results_df.loc[placeholder & blank, "species"]
    return results_df


def freq_to_lineage_df(freq, tsv_output_path, taxonomy_df, assigned_count, unassigned_count, counts=False,
                       below_detection_count=0, posterior=None, identical=None, binomial=False,
                       intervals=False, cross_genus_identical=None):
    """
    Convert frequency dict (taxid -> freq) to a DataFrame, unify taxonomy, and write to .tsv.
    freq: dict { tax_id: freq_val }
    tsv_output_path: base path (no .tsv extension) for final file
    taxonomy_df: DataFrame with columns matching RANKS_PRINTOUT (index=tax_id).
    assigned_count / unassigned_count: number of reads assigned/unassigned
    counts: if True, add 'estimated counts' column
    below_detection_count: assigned reads whose species were all pruned (F06);
        they get their own 'Below detection' row and are not spread over the
        reported species
    posterior: optional { tax_id: {"expected_reads", "shared_reads"[, "alpha"]} },
        the read summary of estimate_abundance.py; adds shared_read_fraction
        (D27), left empty on the Below detection and Unassigned rows
    intervals: also add ci_lower and ci_upper (95% interval of the mean-field
        Beta marginal; needs "alpha", from the Bayesian VI), sampling intervals
        that ignore how shared reads are split (D7, D27)
    identical: optional { tax_id: "name; name" }, the species of the same genus
        that share an identical 16S with each tax ID (identical_16s.tsv, D24);
        adds the identical_16s_species column (empty for tax IDs not listed)
    binomial: cut species names to genus and epithet, keeping 'Candidatus'
        names whole, and sum the rows that then share a name (F17); off, names
        are kept as taxonomy.tsv gives them
    The 'Below detection' and 'Unassigned' rows (abundance 0) are always written,
    in that order, as the last two rows.
    """
    # Build a DataFrame from freq plus 'below detection' and 'unassigned' rows
    results_df = pd.DataFrame(
        zip(list(freq.keys()) + [BELOW_DETECTION_ID, UNASSIGNED_ID],
            list(freq.values()) + [0.0, 0.0]),
        columns=["tax_id", "abundance"]
    )
    results_df["tax_id"] = results_df["tax_id"].astype(str)
    results_df = results_df.set_index('tax_id')

    if posterior is not None:
        posterior = {str(k): v for k, v in posterior.items()}
        if intervals and not all("alpha" in v for v in posterior.values()):
            raise ValueError("The interval columns need the Bayesian VI's alpha (--estimator vb)")
        for col in POSTERIOR_COLUMNS:
            if col == "alpha" and not intervals:
                continue
            results_df[col] = [float(posterior[tid][col]) if tid in posterior else 0.0
                               for tid in results_df.index]

    if identical is not None:
        identical = {str(k): v for k, v in identical.items()}
        results_df[IDENTICAL_COLUMN] = [identical.get(tid, "") for tid in results_df.index]

    if cross_genus_identical is not None:
        cross_genus_identical = {str(k): v for k, v in cross_genus_identical.items()}
        results_df[CROSS_GENUS_IDENTICAL_COLUMN] = [cross_genus_identical.get(tid, "") for tid in results_df.index]

    results_df = label_lineages(results_df, taxonomy_df)
    results_df = unify_species_abundance(results_df, binomial)
    # Below detection, then Unassigned, go last
    is_below = results_df["species"] == BELOW_DETECTION_LABEL
    is_unassigned = results_df["species"] == UNASSIGNED_LABEL
    is_taxon = ~is_below & ~is_unassigned
    results_df = pd.concat([results_df[is_taxon], results_df[is_below], results_df[is_unassigned]],
                           ignore_index=True)

    # Optionally add estimated counts
    if counts:
        # Identify the placeholder rows by label, not by position, since groupby in
        # unify_species_abundance may reorder rows and break positional slicing.
        is_below = results_df["species"] == BELOW_DETECTION_LABEL
        is_unassigned = results_df["species"] == UNASSIGNED_LABEL
        is_taxon = ~is_below & ~is_unassigned
        results_df["estimated_counts"] = 0
        results_df.loc[is_taxon, "estimated_counts"] = largest_remainder(
            results_df.loc[is_taxon, "abundance"].to_numpy(), assigned_count - below_detection_count)
        results_df.loc[is_below, "estimated_counts"] = below_detection_count
        results_df.loc[is_unassigned, "estimated_counts"] = unassigned_count

    if posterior is not None:
        add_shared_read_fraction(results_df)
        if intervals:
            add_interval_columns(results_df)

    # Reorder columns
    column_order = [
        "species", "abundance", "genus", "family", "order", "class", "phylum",
        "superkingdom"
    ]
    if counts:
        column_order.append("estimated_counts")
    if identical is not None:
        column_order.append(IDENTICAL_COLUMN)
    if cross_genus_identical is not None:
        column_order.append(CROSS_GENUS_IDENTICAL_COLUMN)
    if posterior is not None:
        column_order.append(SHARED_COLUMN)
        if intervals:
            column_order += INTERVAL_COLUMNS
    for col in column_order:
        if col not in results_df.columns:
            results_df[col] = ""

    results_df = results_df[column_order]

    # Write the .tsv
    out_file = f"{tsv_output_path}.tsv"
    results_df.to_csv(out_file, sep="\t", index=False)
    print(f"Final taxonomy report saved as {out_file}")

    return results_df

def add_shared_read_fraction(results_df):
    """Add shared_read_fraction = shared_reads / expected_reads (D27).

    The share of a species' expected reads whose responsibility it splits with
    another reported species: a per-species flag of ambiguity. In the Phase 7a
    benchmark it flagged the species whose interval missed the truth (AUC
    0.75-0.84). The Below detection and Unassigned rows are left empty.
    """
    is_taxon = ~results_df["species"].isin([BELOW_DETECTION_LABEL, UNASSIGNED_LABEL])
    expected = results_df.loc[is_taxon, "expected_reads"].to_numpy(dtype=float)
    shared = results_df.loc[is_taxon, "shared_reads"].to_numpy(dtype=float)
    results_df[SHARED_COLUMN] = np.nan
    results_df.loc[is_taxon, SHARED_COLUMN] = np.divide(
        shared, expected, out=np.zeros_like(shared), where=expected > 0)


def add_interval_columns(results_df):
    """Add ci_lower and ci_upper from the summed α of the Bayesian VI.

    A species row whose tax_ids sum to α_g gets the 2.5% and 97.5% quantiles of
    Beta(α_g, A − α_g), A being the sum over the reported species: the
    mean-field marginal of their total abundance, whose mean is the reported
    abundance. These are sampling intervals: they ignore the uncertainty in how
    reads shared by several species are split, and the read-assignment error
    that does not shrink with depth (95% coverage 93% / 81% / 38% at 1k / 10k /
    50k reads in the Phase 7a benchmark; M2, D27). The Below detection and
    Unassigned rows are left empty.
    """
    is_taxon = ~results_df["species"].isin([BELOW_DETECTION_LABEL, UNASSIGNED_LABEL])
    alpha = results_df.loc[is_taxon, "alpha"].to_numpy(dtype=float)
    lower, upper = interval_bounds(alpha, alpha.sum())
    for col in INTERVAL_COLUMNS:
        results_df[col] = np.nan
    results_df.loc[is_taxon, "ci_lower"] = lower
    results_df.loc[is_taxon, "ci_upper"] = upper


def interval_bounds(alpha, total):
    """2.5% and 97.5% quantiles of Beta(α, total − α) for each α (the interval columns).

    A row with all the mass (total − α = 0) is a point at 1.
    """
    from scipy.stats import beta as beta_dist

    rest = total - alpha
    lower, upper = beta_dist.ppf([[0.025], [0.975]], alpha, np.where(rest > 0, rest, 1.0))
    return np.where(rest > 0, lower, 1.0), np.where(rest > 0, upper, 1.0)


def collapse_rank(path, rank):
    """
    Collapses an existing .tsv output to a given taxonomic rank by grouping abundance or counts.
    e.g.: python main.py collapse-taxonomy output_rel-abundance.tsv species
    """
    df_in = pd.read_csv(path, sep='\t')
    if rank not in TAXONOMY_RANKS:
        raise ValueError(f"Specified rank '{rank}' must be in: {TAXONOMY_RANKS}")

    # Determine which columns to keep
    keep_ranks = TAXONOMY_RANKS[TAXONOMY_RANKS.index(rank):]

    # We handle "estimated counts" if present
    has_counts = "estimated_counts" in df_in.columns

    if has_counts:
        # e.g., keep abundance + estimated_counts
        df_cols = ["abundance", "estimated_counts"] + keep_ranks
        df_rank = df_in[df_cols].replace({'-': 0})
        df_rank = df_rank.astype({'abundance': float, 'estimated_counts': float})
    else:
        # just keep abundance
        df_cols = ["abundance"] + keep_ranks
        df_rank = df_in[df_cols].replace({'-': 0})
        df_rank = df_rank.astype({'abundance': float})

    # Group by the kept ranks
    df_rank = df_rank.groupby(keep_ranks, dropna=False).sum()

    # Write new file
    base, ext = os.path.splitext(path)
    output_path = f"{base}-{rank}.tsv"
    df_rank.to_csv(output_path, sep='\t')
    print(f"File generated: {output_path}")

def combine_outputs(dir_path, rank, split_files=False, count_table=False):
    """
    Combines multiple 'rel-abundance' .tsv files at the specified rank into a single table.
    Optionally splits the final output into separate "taxonomy" and "abundance" files,
    or includes 'estimated counts' instead of 'abundance'.
    """
    if rank not in TAXONOMY_RANKS:
        raise ValueError(f"Specified rank '{rank}' must be in: {TAXONOMY_RANKS}")

    # We'll keep columns from 'rank' onward
    keep_ranks = RANKS_ORDER[RANKS_ORDER.index(rank):]
    df_combined_full = pd.DataFrame(columns=keep_ranks, dtype=str)

    metric = 'abundance'
    if count_table:
        metric = 'estimated_counts'

    sample_names = []
    for file in sorted(os.listdir(dir_path)):
        file_path = os.path.join(dir_path, file)
        # Per-sample tables only, not the <sample>_rel-abundance-<rank>.tsv files collapse-taxonomy writes
        if file.endswith('_rel-abundance.tsv'):
            name = file[:-len('_rel-abundance.tsv')]
            df_sample = pd.read_csv(file_path, sep='\t', dtype=str)

            for col in (rank, metric):
                if col not in df_sample.columns:
                    hint = " (was it written with --keep_counts?)" if col == 'estimated_counts' else ""
                    raise ValueError(f"Column '{col}' not found in {file_path}{hint}")

            # Convert metric to numeric
            df_sample[metric] = pd.to_numeric(df_sample[metric], errors='coerce').fillna(0)

            keep_ranks_sample = [r for r in keep_ranks if r in df_sample.columns]
            df_sample[keep_ranks_sample] = df_sample[keep_ranks_sample].fillna('')

            df_sample_reduced = df_sample[keep_ranks_sample + [metric]].rename(columns={metric: name})
            df_sample_reduced = df_sample_reduced.groupby(keep_ranks_sample, dropna=False).sum().reset_index()
            df_combined_full = pd.merge(df_combined_full, df_sample_reduced, how='outer')
            sample_names.append(name)

    if not sample_names:
        raise ValueError(f"No per-sample tables (*_rel-abundance.tsv) in {dir_path}")

    # Taxa absent from a sample are 0, not blank
    df_combined_full[sample_names] = df_combined_full[sample_names].fillna(0)
    if count_table:
        df_combined_full[sample_names] = df_combined_full[sample_names].round().astype(int)

    # Sort the combined table by the rank col
    if rank in df_combined_full.columns:
        df_combined_full = df_combined_full.set_index(rank).sort_index().reset_index()

    filename_suffix = ""
    if count_table:
        filename_suffix = "-counts"

    if split_files:
        # Write a "taxonomy" file with the columns from keep_ranks
        tax_out_path = os.path.join(dir_path, f"vi-combined-taxonomy-{rank}.tsv")
        print(f"Combined taxonomy table generated: {tax_out_path}")
        df_combined_full[keep_ranks].to_csv(tax_out_path, sep='\t', index=False)

        # Then write an "abundance" file with the rank col plus sample columns
        keep_ranks_minus_rank = keep_ranks[:]
        keep_ranks_minus_rank.remove(rank)
        abundance_cols = [rank] + [c for c in df_combined_full.columns if c not in keep_ranks_minus_rank]
        abundance_out_path = os.path.join(dir_path, f"vi-combined-abundance-{rank}{filename_suffix}.tsv")
        df_combined_full[abundance_cols].to_csv(abundance_out_path, sep='\t', index=False)
        print(f"Combined abundance table generated: {abundance_out_path}")
    else:
        # Write one combined file
        out_path = os.path.join(dir_path, f"vi-combined-{rank}{filename_suffix}.tsv")
        df_combined_full.to_csv(out_path, sep='\t', index=False)
        print(f"Combined table generated: {out_path}")

    return df_combined_full
