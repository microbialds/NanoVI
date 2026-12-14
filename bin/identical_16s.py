#!/usr/bin/env python3
"""Species that share an identical 16S sequence in a database.

Reads either a database's allele_species_weights.tsv (with optional alleles.fasta
for sequence MD5 checksums) or a legacy species_taxid.fasta (headers
'taxid:db_name:n') alongside taxonomy.tsv and writes:

  identical_16s.tsv          one row per species that shares at least one
                             identical sequence with another species of its
                             genus: its group (the species of the genus linked
                             through shared sequences) and the species it
                             shares a sequence with. 16S cannot separate them.
  cross_genus_identical.tsv  one row per sequence found in species of more than
                             one genus. In GTDB most are contaminant contigs in
                             an assembly, though real strains carry some of
                             them; such a sequence links only the species of
                             each genus that carry it, never species across
                             genera.

Genera are compared with GTDB's clade suffixes stripped ('Pseudomonas_E' is
'Pseudomonas'), so genera are grouped the same way whether or not a GTDB
database was built with --merge-gtdb-suffixes. Species with no genus in
taxonomy.tsv are left out of both files.
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
from collections import defaultdict

# GTDB clade suffix ('Pseudomonas_E', 'Clostridium_AQ'): one or two capitals that end a
# word, so other databases' names ('Lachnospiraceae_NK4A136_group', 'Family_XIII') stay whole.
GTDB_SUFFIX = re.compile(r"_[A-Z]{1,2}(?=\s|$)")

GROUP_COLUMNS = ["tax_id", "species", "genus", "group", "group_size", "identical_16s_species"]
CROSS_GENUS_COLUMNS = ["md5", "species_count", "sequence_ids", "tax_ids", "species", "genera", "families", "phyla"]
CROSS_GENUS_RULES = ("keep", "remove", "best-genus", "most-copies")
REMOVED_COLUMNS = ["sequence_id", "tax_id", "species", "genus", "md5", "rule", "kept_in"]
EMPTIED_COLUMNS = ["tax_id", "species", "genus", "sequences_removed"]


def strip_gtdb_suffixes(name):
    """A taxon name without GTDB's clade suffixes ('Pseudomonas_E aeruginosa' -> 'Pseudomonas aeruginosa')."""
    return GTDB_SUFFIX.sub("", name).strip()


def open_fasta(path):
    """Open a FASTA file, transparently handling .gz compression."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r", encoding="utf-8")


def fasta_records(path):
    """Yield (header line, sequence) from a FASTA file, gzipped or not (build_gtdb_db.py uses it too)."""
    header, parts = None, []
    with open_fasta(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line, []
            else:
                parts.append(line)
    if header is not None:
        yield header, "".join(parts)


def read_taxonomy(path):
    """tax_id -> {species, genus, family, phylum} from taxonomy.tsv."""
    with open(path, newline="", encoding="utf8") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        return {row["tax_id"]: {rank: (row.get(rank) or "").strip() for rank in ("species", "genus", "family", "phylum")}
                for row in rows}


def sequence_carriers(fasta_path):
    """md5 of each distinct sequence -> (tax IDs carrying it, record IDs), in file order."""
    carriers = defaultdict(lambda: ({}, []))
    for header, seq in fasta_records(fasta_path):
        seq_id = header[1:].split()[0]
        tax_ids, seq_ids = carriers[hashlib.md5(seq.upper().encode()).hexdigest()]
        tax_ids.setdefault(seq_id.split(":")[0], None)
        seq_ids.append(seq_id)
    return carriers


def _connected_groups(links):
    """Connected components (sets) of the items linked by each list in links."""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for members in links:
        for m in members[1:]:
            a, b = find(members[0]), find(m)
            if a != b:
                parent[b] = a
    groups = defaultdict(set)
    for x in parent:
        groups[find(x)].add(x)
    return list(groups.values())


def carriers_items(fasta_path, taxonomy):
    """Sequences carried by more than one species with a genus, as (md5, (tax IDs, record IDs))."""
    for md5, (tax_ids, seq_ids) in sequence_carriers(fasta_path).items():
        tax_ids = [t for t in tax_ids if taxonomy.get(t, {}).get("genus")]
        if len(tax_ids) > 1:
            yield md5, (tax_ids, [s for s in seq_ids if s.split(":")[0] in tax_ids])


def weights_carriers_items(weights_path, taxonomy, fasta_path=None):
    """Alleles in allele_species_weights.tsv carried by more than one species with a genus."""
    allele_md5s = {}
    if fasta_path and os.path.exists(fasta_path):
        for header, seq in fasta_records(fasta_path):
            allele_id = header[1:].split()[0]
            allele_md5s[allele_id] = hashlib.md5(seq.upper().encode()).hexdigest()

    carriers = defaultdict(dict)
    with open(weights_path, newline="", encoding="utf8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            allele_id = (row.get("allele_id") or "").strip()
            tax_id = (row.get("tax_id") or "").strip()
            if allele_id and tax_id:
                carriers[allele_id].setdefault(tax_id, None)

    for allele_id, raw_tax_ids in carriers.items():
        tax_ids = [t for t in raw_tax_ids if taxonomy.get(t, {}).get("genus")]
        if len(tax_ids) > 1:
            md5 = allele_md5s.get(allele_id) or hashlib.md5(allele_id.encode()).hexdigest()
            yield md5, (tax_ids, [f"{t}:{allele_id}" for t in tax_ids])


def reports_from_carrier_items(items, taxonomy):
    """Build identical_16s.tsv rows and cross_genus_identical.tsv rows from carrier items."""
    within, cross = [], []
    for md5, (tax_ids, seq_ids) in items:
        by_genus = defaultdict(list)
        for t in tax_ids:
            by_genus[strip_gtdb_suffixes(taxonomy[t]["genus"])].append(t)
        # Species of one genus that carry the sequence are linked, even when a
        # species of another genus (a contaminant contig) carries it too
        within.extend(members for members in by_genus.values() if len(members) > 1)
        if len(by_genus) > 1:
            cross.append({
                "md5": md5, "species_count": len(tax_ids), "sequence_ids": ";".join(seq_ids),
                "tax_ids": ";".join(tax_ids),
                **{col: ";".join(sorted({taxonomy[t][rank] for t in tax_ids}))
                   for col, rank in (("species", "species"), ("genera", "genus"),
                                     ("families", "family"), ("phyla", "phylum"))},
            })

    shares = defaultdict(set)
    for tax_ids in within:
        for t in tax_ids:
            shares[t].update(u for u in tax_ids if u != t)
    groups = sorted(_connected_groups(within),
                    key=lambda g: (-len(g), min(taxonomy[t]["species"] for t in g)))
    rows = []
    for gi, group in enumerate(groups, 1):
        for t in sorted(group, key=lambda t: (taxonomy[t]["species"], int(t) if t.isdigit() else 0, t)):
            rows.append({
                "tax_id": t, "species": taxonomy[t]["species"], "genus": taxonomy[t]["genus"],
                "group": f"G{gi}", "group_size": len(group),
                "identical_16s_species": "; ".join(sorted({taxonomy[u]["species"] for u in shares[t]})),
            })
    return rows, cross


def identical_reports(fasta_path, taxonomy_path):
    """The rows of identical_16s.tsv and cross_genus_identical.tsv from species_taxid.fasta."""
    taxonomy = read_taxonomy(taxonomy_path)
    return reports_from_carrier_items(carriers_items(fasta_path, taxonomy), taxonomy)


def identical_reports_from_weights(weights_path, taxonomy_path, fasta_path=None):
    """The rows of identical_16s.tsv and cross_genus_identical.tsv from allele_species_weights.tsv."""
    taxonomy = read_taxonomy(taxonomy_path)
    return reports_from_carrier_items(weights_carriers_items(weights_path, taxonomy, fasta_path=fasta_path), taxonomy)


def _unique_best(genera, *scores):
    """The genus with the highest first score, each next score breaking a tie; '' if still tied."""
    best = list(genera)
    for score in scores:
        top = max(score(g) for g in best)
        best = [g for g in best if score(g) == top]
        if len(best) == 1:
            return best[0]
    return ""


def cross_genus_removals(cross, taxonomy, rule, copies=None, genus_entries=None):
    """Entries a cross-genus rule removes: {sequence ID: genus the sequence was kept in, or ''}.

    cross holds the rows of cross_genus_identical.tsv, taxonomy is read_taxonomy's
    dict. Genera are compared with GTDB's suffixes stripped, as in the reports.
    best-genus counts the species of each genus that carry the sequence.
    most-copies needs copies (sequence ID -> input copies; missing IDs count 1)
    and genus_entries (genus -> database entries) for its tie-break.
    """
    if rule not in CROSS_GENUS_RULES:
        raise ValueError(f"unknown cross-genus rule {rule!r}; choose one of {', '.join(CROSS_GENUS_RULES)}")
    removed = {}
    if rule == "keep":
        return removed
    copies, genus_entries = copies or {}, genus_entries or {}
    for row in cross:
        by_genus = defaultdict(list)
        for seq_id in row["sequence_ids"].split(";"):
            by_genus[strip_gtdb_suffixes(taxonomy[seq_id.split(":")[0]]["genus"])].append(seq_id)
        kept = ""
        if rule == "best-genus":
            kept = _unique_best(by_genus, lambda g: len({s.split(":")[0] for s in by_genus[g]}))
        elif rule == "most-copies":
            kept = _unique_best(by_genus, lambda g: sum(copies.get(s, 1) for s in by_genus[g]),
                                lambda g: genus_entries.get(g, 0))
        for genus, seq_ids in by_genus.items():
            if genus != kept:
                removed.update(dict.fromkeys(seq_ids, kept))
    return removed


def remove_rule_reports(out_dir):
    """Delete the rule's reports left in out_dir by an earlier build."""
    for name in ("cross_genus_removed.tsv", "cross_genus_emptied.tsv"):
        path = os.path.join(out_dir, name)
        if os.path.exists(path):
            os.remove(path)


def apply_cross_genus_rule(fasta_path, taxonomy_path, cross, rule, out_dir, copies=None):
    """Remove the entries a rule picks from fasta_path (rewritten in place) and write its two reports.

    Writes cross_genus_removed.tsv and cross_genus_emptied.tsv into out_dir and
    returns (entries removed, species left with no sequence).
    """
    taxonomy = read_taxonomy(taxonomy_path)
    entries = defaultdict(int)
    for header, _ in fasta_records(fasta_path):
        entries[header[1:].split()[0].split(":")[0]] += 1
    genus_entries = defaultdict(int)
    for t, n in entries.items():
        genus_entries[strip_gtdb_suffixes(taxonomy.get(t, {}).get("genus", ""))] += n
    removed = cross_genus_removals(cross, taxonomy, rule, copies, genus_entries)
    md5_of = {s: row["md5"] for row in cross for s in row["sequence_ids"].split(";")}

    tmp = fasta_path + ".tmp"
    lost = defaultdict(int)
    with (gzip.open(tmp, "wt") if fasta_path.endswith(".gz") else open(tmp, "w", encoding="utf8")) as fh:
        for header, seq in fasta_records(fasta_path):
            seq_id = header[1:].split()[0]
            if seq_id in removed:
                lost[seq_id.split(":")[0]] += 1
            else:
                fh.write(f"{header}\n{seq}\n")
    os.replace(tmp, fasta_path)

    write_tsv([{"sequence_id": s, "tax_id": s.split(":")[0], "species": taxonomy[s.split(":")[0]]["species"],
                "genus": taxonomy[s.split(":")[0]]["genus"], "md5": md5_of[s], "rule": rule, "kept_in": kept}
               for s, kept in removed.items()], REMOVED_COLUMNS, os.path.join(out_dir, "cross_genus_removed.tsv"))
    emptied = sorted((t for t, n in lost.items() if n == entries[t]),
                     key=lambda t: (taxonomy[t]["species"], int(t) if t.isdigit() else 0, t))
    write_tsv([{"tax_id": t, "species": taxonomy[t]["species"], "genus": taxonomy[t]["genus"],
                "sequences_removed": lost[t]} for t in emptied],
              EMPTIED_COLUMNS, os.path.join(out_dir, "cross_genus_emptied.tsv"))
    print(f"Cross-genus rule '{rule}': {len(removed):,} entries of {len(lost):,} species removed; "
          f"{len(emptied):,} species left with no sequence (cross_genus_removed.tsv, cross_genus_emptied.tsv)")
    return len(removed), len(emptied)


def write_tsv(rows, columns, path):
    with open(path, "w", newline="", encoding="utf8") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_reports(fasta_path, taxonomy_path, groups_path, cross_genus_path=None, cross_genus_rule="keep",
                  copies=None):
    """Write identical_16s.tsv (and cross_genus_identical.tsv when its path is given); return the rows."""
    rows, cross = identical_reports(fasta_path, taxonomy_path)
    if cross_genus_path:
        write_tsv(cross, CROSS_GENUS_COLUMNS, cross_genus_path)
    if cross_genus_rule != "keep":
        apply_cross_genus_rule(fasta_path, taxonomy_path, cross, cross_genus_rule,
                               os.path.dirname(os.path.abspath(groups_path)), copies)
        rows, _ = identical_reports(fasta_path, taxonomy_path)
    write_tsv(rows, GROUP_COLUMNS, groups_path)
    n_groups = len({r["group"] for r in rows})
    print(f"Species sharing an identical 16S within their genus: {len(rows):,} in {n_groups:,} groups ({groups_path})")
    if cross_genus_path:
        print(f"Sequences identical across genera: {len(cross):,} in {sum(c['species_count'] for c in cross):,} "
              f"species entries ({cross_genus_path})")
    return rows, cross


def write_reports_from_weights(weights_path, taxonomy_path, groups_path, cross_genus_path=None, fasta_path=None):
    """Write identical_16s.tsv (and optional cross_genus_identical.tsv) directly from allele_species_weights.tsv."""
    rows, cross = identical_reports_from_weights(weights_path, taxonomy_path, fasta_path=fasta_path)
    if cross_genus_path:
        write_tsv(cross, CROSS_GENUS_COLUMNS, cross_genus_path)
    write_tsv(rows, GROUP_COLUMNS, groups_path)
    n_groups = len({r["group"] for r in rows})
    print(f"Species sharing an identical 16S within their genus: {len(rows):,} in {n_groups:,} groups ({groups_path})")
    if cross_genus_path:
        print(f"Sequences identical across genera: {len(cross):,} in {sum(c['species_count'] for c in cross):,} "
              f"species entries ({cross_genus_path})")
    return rows, cross


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fasta", help="the database's species_taxid.fasta (or alleles.fasta with --allele-weights)")
    parser.add_argument("--allele-weights", "--allele_weights",
                        help="the database's allele_species_weights.tsv")
    parser.add_argument("--taxonomy", required=True, help="the database's taxonomy.tsv")
    parser.add_argument("--output", required=True, help="output identical_16s.tsv")
    parser.add_argument("--cross-genus", "--cross_genus", help="also write cross_genus_identical.tsv here")
    args = parser.parse_args()
    if not args.fasta and not args.allele_weights:
        parser.error("one of --fasta or --allele-weights is required")
    if args.allele_weights:
        write_reports_from_weights(args.allele_weights, args.taxonomy, args.output,
                                   args.cross_genus, fasta_path=args.fasta)
    else:
        write_reports(args.fasta, args.taxonomy, args.output, args.cross_genus)


if __name__ == "__main__":
    main()
