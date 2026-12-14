#!/usr/bin/env python3
"""Write a sample's abundance table with its lineages (WRITE_OUTPUT).

Joins the abundances from estimate_abundance.py with taxonomy.tsv and writes
<prefix>.tsv: one row per species name (cut to genus and epithet with
--binomial-names, 'Candidatus' names kept whole), then the 'Below detection' and
'Unassigned' rows, with an estimated_counts column when --counts is given,
identical_16s_species when --identical-16s is given (congeneric species sharing
an identical 16S allele; empty when the file is ''), cross_genus_identical_species
when --cross-genus-identical is given (species in other genera sharing an
identical 16S allele; empty when the file is ''), shared_read_fraction, and with
--credible-intervals the ci_lower and ci_upper columns.
"""
import argparse
import json
import sys
from collections import defaultdict

import pandas as pd

from ambiguity_groups import write_groups_table
from copy_numbers import (read_copy_numbers_and_sources, row_cells, tax_id_copy_numbers,
                          write_cell_table)
from identical_16s import strip_gtdb_suffixes
from taxonomy import (CROSS_GENUS_IDENTICAL_COLUMN, IDENTICAL_COLUMN,
                      freq_to_lineage_df, table_row_of_ids)


def read_identical(path):
    """tax_id -> the species it shares an identical 16S with, from identical_16s.tsv ('' gives none)."""
    if not path:
        return {}
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()
    if not {"tax_id", IDENTICAL_COLUMN} <= set(df.columns):
        print(f"Warning: {path} has no tax_id and {IDENTICAL_COLUMN} columns; "
              f"the {IDENTICAL_COLUMN} column is left empty", file=sys.stderr)
        return {}
    return dict(zip(df["tax_id"], df[IDENTICAL_COLUMN]))


def read_cross_genus_identical(path, taxonomy_df):
    """tax_id -> species in other genera sharing an identical 16S, from cross_genus_identical.tsv."""
    if not path:
        return {}
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()
    if df.empty and len(df.columns) == 0:
        return {}
    if {"tax_id", CROSS_GENUS_IDENTICAL_COLUMN} <= set(df.columns) and "tax_ids" not in df.columns:
        return dict(zip(df["tax_id"], df[CROSS_GENUS_IDENTICAL_COLUMN]))
    if "tax_ids" not in df.columns:
        print(f"Warning: {path} has no tax_ids column; "
              f"the {CROSS_GENUS_IDENTICAL_COLUMN} column is left empty", file=sys.stderr)
        return {}
    if df.empty:
        return {}

    dedup_tax = taxonomy_df[~taxonomy_df.index.astype(str).duplicated()]
    tax_info = {}
    for tid, row in dedup_tax.iterrows():
        sp = str(row.get("species", "") or "").strip() if pd.notna(row.get("species")) else ""
        gen = str(row.get("genus", "") or "").strip() if pd.notna(row.get("genus")) else ""
        if sp and gen:
            tax_info[str(tid)] = (sp, strip_gtdb_suffixes(gen))

    partners = defaultdict(set)
    for raw_tids in df["tax_ids"]:
        tids = [t.strip() for t in str(raw_tids).split(";") if t.strip()]
        valid = [(t, *tax_info[t]) for t in tids if t in tax_info]
        for t, _, gen_t in valid:
            partners[t].update(sp_u for _, sp_u, gen_u in valid if gen_u != gen_t)
    return {t: "; ".join(sorted(names)) for t, names in partners.items() if names}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--abundance", required=True, help="abundance JSON from estimate_abundance.py")
    parser.add_argument("--read-counts", required=True,
                        help="assigned and unassigned read counts (JSON) from read_likelihood.py")
    parser.add_argument("--taxonomy", required=True, help="taxonomy.tsv of the database")
    parser.add_argument("--output-prefix", required=True, help="output path without .tsv (<sample>_rel-abundance)")
    parser.add_argument("--counts", action="store_true", help="add the estimated_counts column")
    parser.add_argument("--credible-intervals", action="store_true",
                        help="add ci_lower and ci_upper, 95%% sampling intervals of the mean-field posterior "
                             "(needs abundances from --estimator vb)")
    parser.add_argument("--binomial-names", action="store_true",
                        help="cut species names to genus and epithet ('Candidatus' names keep three words) "
                             "and sum the species that then share a name")
    parser.add_argument("--identical-16s", metavar="FILE",
                        help="identical_16s.tsv of the database: add the identical_16s_species column "
                             "('' writes the column empty)")
    parser.add_argument("--cross-genus-identical", "--cross_genus_identical", metavar="FILE",
                        help="cross_genus_identical.tsv of the database: add the cross_genus_identical_species "
                             "column ('' writes the column empty)")
    parser.add_argument("--groups-output", metavar="PREFIX",
                        help="also write the ambiguity groups to PREFIX.tsv (<sample>_groups; needs abundances "
                             "from estimate_abundance.py --groups)")
    parser.add_argument("--copy-numbers", metavar="FILE",
                        help="copy_numbers.tsv of the database (needs --cell-output)")
    parser.add_argument("--cell-output", metavar="PREFIX",
                        help="also write cell-level abundances to PREFIX.tsv (<sample>_cell-abundance; "
                             "needs --copy-numbers); with --groups-output the group table gets their sums")
    args = parser.parse_args()
    if bool(args.copy_numbers) != bool(args.cell_output):
        parser.error("--copy-numbers and --cell-output go together")

    with open(args.abundance) as f:
        abundance_data = json.load(f)
    read_summary = abundance_data.get("read_summary")
    if args.credible_intervals and not (read_summary is not None
                                        and all("alpha" in v for v in read_summary.values())):
        parser.error("--credible-intervals needs abundances from estimate_abundance.py --estimator vb")
    if args.groups_output and "groups" not in abundance_data:
        parser.error("--groups-output needs abundances from estimate_abundance.py --groups")

    freq = abundance_data["abundance"]
    below_detection_count = abundance_data["below_detection_count"]

    with open(args.read_counts) as f:
        read_counts = json.load(f)

    assigned_count = read_counts["assigned_count"]
    unassigned_count = read_counts["unassigned_count"]

    taxonomy_df = pd.read_csv(args.taxonomy, sep="\t", dtype=str).set_index("tax_id")

    species_df = freq_to_lineage_df(
        freq,
        tsv_output_path=args.output_prefix,
        taxonomy_df=taxonomy_df,
        assigned_count=assigned_count,
        unassigned_count=unassigned_count,
        counts=args.counts,
        below_detection_count=below_detection_count,
        posterior=read_summary,
        intervals=args.credible_intervals,
        identical=read_identical(args.identical_16s) if args.identical_16s is not None else None,
        binomial=args.binomial_names,
        cross_genus_identical=(
            read_cross_genus_identical(args.cross_genus_identical, taxonomy_df)
            if args.cross_genus_identical is not None else None
        ),
    )
    cells = row_of_id = None
    if args.cell_output:
        copy_numbers, sources = read_copy_numbers_and_sources(args.copy_numbers, set(map(str, freq)))
        cn_of_id = tax_id_copy_numbers(freq, copy_numbers, taxonomy_df)
        row_of_id = table_row_of_ids(freq, species_df, taxonomy_df, args.binomial_names)
        cells = row_cells(freq, row_of_id, cn_of_id)
        out_file = f"{args.cell_output}.tsv"
        write_cell_table(species_df, cells, out_file, below_detection_count, unassigned_count, sources)
        print(f"Cell-level abundances saved as {out_file}")
    if args.groups_output:
        out_file = f"{args.groups_output}.tsv"
        write_groups_table(abundance_data["groups"], read_summary, species_df, taxonomy_df, out_file,
                           binomial=args.binomial_names, intervals=args.credible_intervals, cells=cells,
                           row_of_id=row_of_id)
        print(f"Ambiguity groups saved as {out_file}")


if __name__ == "__main__":
    main()
