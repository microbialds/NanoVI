"""Unit tests for Pillar 1 allele-graph database builder (bin/build_gtdb_db.py) and custom DB compatibility."""
import gzip
import math
import os
import subprocess
import sys

import pandas as pd
import pysam
import pytest

from .test_scripts import BIN

sys.path.insert(0, BIN)
import build_gtdb_db  # noqa: E402
import identical_16s  # noqa: E402
import likelihood  # noqa: E402


LIN = "d__Bacteria;p__P;c__C;o__O;f__F;g__{g};s__{s}"


def _distinct_seq(seed_idx: int, length: int) -> str:
    """Deterministic pseudo-random uppercase ACGT sequence with unique k-mers."""
    bases = "ACGT"
    x = (seed_idx + 1) * 1103515245 + 12345
    out = []
    for _ in range(length):
        x = (x * 1664525 + 1013904223) & 0xFFFFFFFF
        out.append(bases[(x >> 16) & 3])
    return "".join(out)


def _write_sample_ssu(path):
    seq_a = _distinct_seq(1, 1500)
    seq_b = _distinct_seq(2, 1500)
    seq_c = _distinct_seq(3, 1500)
    path.write_text(
        f'>RS_GCF_1~c1 {LIN.format(g="Alpha_A", s="Alpha_A one")} [ssu_len=1500]\n{seq_a}\n'
        f'>RS_GCF_2~c2 {LIN.format(g="Alpha", s="Alpha one")} [ssu_len=1500]\n{seq_b}\n'
        f'>RS_GCF_3~c3 {LIN.format(g="Beta", s="Beta two")} [ssu_len=1500]\n{seq_c}\n'
    )


def _read_stats(out_dir) -> dict:
    df = pd.read_csv(out_dir / "db_build_stats.tsv", sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(df["metric"], df["value"]))


def test_build_gtdb_db_merges_suffixes_by_default(tmp_path):
    ssu = tmp_path / "ssu.fna"
    _write_sample_ssu(ssu)
    out = tmp_path / "default_db"
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, "build_gtdb_db.py"), "--ssu", str(ssu), "--output-dir", str(out)],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert (out / "alleles.fasta").exists()
    assert (out / "allele_species_weights.tsv").exists()
    assert (out / "db_build_stats.tsv").exists()
    assert not (out / "species_taxid.fasta").exists()
    tax = pd.read_csv(out / "taxonomy.tsv", sep="\t", dtype=str)
    assert list(tax["species"]) == ["Alpha one", "Beta two"]
    assert (out / "merged_species.tsv").exists()
    merged = pd.read_csv(out / "merged_species.tsv", sep="\t", dtype=str)
    assert list(merged["species"]) == ["Alpha one"]


@pytest.mark.parametrize("flag", ["--no-merge-gtdb-suffixes", "--no_merge_gtdb_suffixes"])
def test_build_gtdb_db_no_merge_flags_keep_suffixes(tmp_path, flag):
    ssu = tmp_path / "ssu.fna"
    _write_sample_ssu(ssu)
    out = tmp_path / "unmerged_db"
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, "build_gtdb_db.py"), "--ssu", str(ssu), "--output-dir", str(out), flag],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    tax = pd.read_csv(out / "taxonomy.tsv", sep="\t", dtype=str)
    assert list(tax["species"]) == ["Alpha one", "Alpha_A one", "Beta two"]
    assert not (out / "merged_species.tsv").exists()


def test_rebuild_without_merging_removes_stale_merged_species_file(tmp_path):
    ssu = tmp_path / "ssu.fna"
    _write_sample_ssu(ssu)
    out = tmp_path / "db"
    build_gtdb_db.build_database(str(ssu), "testdb", str(out))
    assert (out / "merged_species.tsv").exists()
    build_gtdb_db.build_database(str(ssu), "testdb", str(out), merge_suffixes=False)
    assert not (out / "merged_species.tsv").exists()


def test_nonomuraea_4394bp_unextracted_contig_trimming_and_exclusion(tmp_path):
    """
    Verify 4,394 bp unextracted Nonomuraea sp040654455 contigs are trimmed to their
    annotated SSU coordinates when valid (900-2,200 bp), excluded when invalid or
    outside bounds, and r232 already-extracted SSUs are preserved untouched.
    """
    nono_lin = (
        "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Streptosporangiales;"
        "f__Streptosporangiaceae;g__Nonomuraea;s__Nonomuraea sp040654455"
    )
    ssu_core = _distinct_seq(10, 1550)
    flank_5p = _distinct_seq(11, 276)
    flank_3p = _distinct_seq(12, 4394 - 276 - 1550)
    contig_4394 = flank_5p + ssu_core + flank_3p
    assert len(contig_4394) == 4394

    # Reverse-complement contig on another species
    rc_core = _distinct_seq(20, 1520)
    rc_contig = _distinct_seq(21, 300) + build_gtdb_db.reverse_complement(rc_core) + _distinct_seq(22, 2574)
    assert len(rc_contig) == 4394

    # Already-extracted r232-style records where [ssu_len=...] holds contig start coordinate
    r232_seq = _distinct_seq(30, 1539)
    r232_full_contig_mag = _distinct_seq(31, 1241)

    records = [
        # 1. Valid 4,394 bp Nonomuraea contig -> trimmed to 1,550 bp (277..1826, 1-based closed)
        (
            f">RS_GCF_040654455.1~NZ_JBFAIA010000312.1 {nono_lin} "
            "[location=277..1826] [ssu_len=1550] [contig_len=4394]",
            contig_4394,
        ),
        # 2. Valid reverse-complement 4,394 bp contig -> trimmed & reverse-complemented to rc_core
        (
            f'>RS_GCF_2~c2 {LIN.format(g="Beta", s="Beta rev")} '
            "[location=complement(301..1820)] [ssu_len=1520] [contig_len=4394]",
            rc_contig,
        ),
        # 3. Unextracted 4,394 bp contig with short SSU (< 900 bp) -> excluded
        (
            f'>RS_GCF_3~c3 {LIN.format(g="Gamma", s="Gamma shortcontig")} '
            "[location=100..600] [ssu_len=501] [contig_len=4394]",
            _distinct_seq(40, 4394),
        ),
        # 4. Unextracted 4,394 bp contig with overlong SSU (> 2,200 bp) -> excluded
        (
            f'>RS_GCF_4~c4 {LIN.format(g="Gamma", s="Gamma longcontig")} '
            "[location=100..2600] [ssu_len=2501] [contig_len=4394]",
            _distinct_seq(41, 4394),
        ),
        # 5. Unextracted 4,394 bp contig lacking [location=...] -> excluded
        (
            f'>RS_GCF_5~c5 {LIN.format(g="Gamma", s="Gamma noloc")} [contig_len=4394]',
            _distinct_seq(42, 4394),
        ),
        # 6. Extracted > 2,200 bp intron-bearing SSU (r226 Ralstonia style) -> excluded_above_max_length
        (
            f'>GB_GCA_6~c6 {LIN.format(g="Ralstonia", s="Ralstonia nicotianae")} '
            "[location=1214366..1220380] [ssu_len=3000] [contig_len=2008422]",
            _distinct_seq(43, 3000),
        ),
        # 7. Already-extracted r232 SSU with swapped [ssu_len=...] tag -> kept verbatim at 1,539 bp
        (
            f'>RS_GCF_7~c7 {LIN.format(g="Escherichia", s="Escherichia coli")} '
            "[location=3..1530] [ssu_len=4394000] [contig_len=4722312]",
            r232_seq,
        ),
        # 8. Already-extracted r232 MAG contig where seq_len == contig_len <= 2200 and [ssu_len=1] -> kept!
        (
            f'>RS_GCF_8~c8 {LIN.format(g="Escherichia", s="Escherichia fergusonii")} '
            "[location=289..1524] [ssu_len=1] [contig_len=1241]",
            r232_full_contig_mag,
        ),
    ]
    ssu = tmp_path / "ssu.fna"
    ssu.write_text("".join(f"{h}\n{s}\n" for h, s in records))
    out = tmp_path / "db"
    build_gtdb_db.build_database(str(ssu), "testdb", str(out), min_length=900, max_length=2200)

    alleles = dict(build_gtdb_db.fasta_records(str(out / "alleles.fasta")))
    assert list(alleles.keys()) == [">allele_1", ">allele_2", ">allele_3", ">allele_4"]
    assert alleles[">allele_1"] == ssu_core
    assert alleles[">allele_2"] == rc_core
    assert alleles[">allele_3"] == r232_seq
    assert alleles[">allele_4"] == r232_full_contig_mag

    stats = _read_stats(out)
    assert stats["unextracted_contigs_trimmed"] == "2"
    assert stats["unextracted_contigs_excluded"] == "3"
    assert stats["excluded_below_min_length"] == "1"
    assert stats["excluded_above_max_length"] == "3"
    assert stats["unique_global_alleles"] == "4"


def test_within_species_substring_containment_and_unique_genome_union(tmp_path):
    """
    Fragments in 900-1,450 bp that are exact contiguous substrings of longer conspecific
    alleles collapse into all matching parents, unioning unique source genome IDs across
    parents without double-counting; sequences > 1,450 bp are not collapsed as fragments.
    """
    shared_mid = _distinct_seq(100, 1100)
    p1 = _distinct_seq(101, 220) + shared_mid + _distinct_seq(102, 220)  # 1,540 bp
    p2 = _distinct_seq(103, 215) + shared_mid + _distinct_seq(104, 220)  # 1,535 bp
    frag_p1_only = p1[50:1050]  # 1,000 bp substring of p1 only

    # Near-full-length 1,480 bp (> 1,450 bp) substring of a 1,600 bp allele: must NOT collapse
    p_long = _distinct_seq(105, 1600)
    near_full_1480 = p_long[60:1540]  # 1,480 bp > 1,450 bp

    sp_lin = LIN.format(g="Escherichia", s="Escherichia coli")
    other_lin = LIN.format(g="Salmonella", s="Salmonella enterica")
    records = [
        (f">RS_GCF_1~c1 {sp_lin} [ssu_len=1540]", p1),
        (f">RS_GCF_2~c1 {sp_lin} [ssu_len=1540]", p1),
        (f">RS_GCF_3~c1 {sp_lin} [ssu_len=1535]", p2),
        # Fragment carried by RS_GCF_1 (already in p1 -> must not double-count!) and RS_GCF_4 (new)
        (f">RS_GCF_1~c2 {sp_lin} [ssu_len=1100]", shared_mid),
        (f">RS_GCF_4~c1 {sp_lin} [ssu_len=1100]", shared_mid),
        # Fragment unique to p1 carried by RS_GCF_5
        (f">RS_GCF_5~c1 {sp_lin} [ssu_len=1000]", frag_p1_only),
        # >1450 bp sequences stay separate
        (f">RS_GCF_6~c1 {sp_lin} [ssu_len=1600]", p_long),
        (f">RS_GCF_7~c1 {sp_lin} [ssu_len=1480]", near_full_1480),
        # Identical 1,100 bp fragment in a DIFFERENT species has no conspecific parent -> kept for Salmonella!
        (f">RS_GCF_8~c1 {other_lin} [ssu_len=1100]", shared_mid),
    ]
    ssu = tmp_path / "ssu.fna"
    ssu.write_text("".join(f"{h}\n{s}\n" for h, s in records))
    out = tmp_path / "db"
    build_gtdb_db.build_database(str(ssu), "testdb", str(out))

    stats = _read_stats(out)
    assert stats["pre_containment_species_sequences"] == "7"
    assert stats["within_species_contained_fragments_collapsed"] == "2"
    assert stats["post_containment_species_sequences"] == "5"
    assert stats["unique_global_alleles"] == "5"

    tax = pd.read_csv(out / "taxonomy.tsv", sep="\t", dtype=str)
    ecoli_tid = tax.loc[tax["species"] == "Escherichia coli", "tax_id"].iloc[0]
    salm_tid = tax.loc[tax["species"] == "Salmonella enterica", "tax_id"].iloc[0]

    alleles = {h[1:]: s for h, s in build_gtdb_db.fasta_records(str(out / "alleles.fasta"))}
    aid_of_seq = {s: aid for aid, s in alleles.items()}

    weights = pd.read_csv(out / "allele_species_weights.tsv", sep="\t", dtype=str)
    ec_w = weights[weights["tax_id"] == ecoli_tid].set_index("allele_id")
    assert set(ec_w.index) == {aid_of_seq[p1], aid_of_seq[p2], aid_of_seq[p_long], aid_of_seq[near_full_1480]}
    # p1 unions {G1, G2} | {G1, G4} | {G5} = 4 unique genomes; p2 unions {G3} | {G1, G4} = 3 unique genomes
    assert int(ec_w.loc[aid_of_seq[p1], "n_draft"]) == 4
    assert int(ec_w.loc[aid_of_seq[p2], "n_draft"]) == 3
    assert int(ec_w.loc[aid_of_seq[p_long], "n_draft"]) == 1
    assert int(ec_w.loc[aid_of_seq[near_full_1480], "n_draft"]) == 1

    # Salmonella keeps shared_mid because containment is strictly within-species
    sal_w = weights[weights["tax_id"] == salm_tid]
    assert list(sal_w["allele_id"]) == [aid_of_seq[shared_mid]]


def test_pigeonhole_anchor_containment_on_large_species():
    """Exercise the >=48-parent 64-bp pigeonhole anchor index on 65 distinct conspecific parents."""
    entries = {}
    parents = [_distinct_seq(200 + i, 1550) for i in range(65)]
    for i, p in enumerate(parents):
        entries[p] = {"genomes": {f"G_{i}"}, "raw_records": 1, "raw_gtdb_species": {"Sp a"}, "first_seen": i + 1}
    # Fragment embedded at unaligned offset 173 in parent 60 (length 950 bp)
    frag = parents[60][173:173 + 950]
    entries[frag] = {"genomes": {"G_frag"}, "raw_records": 1, "raw_gtdb_species": {"Sp a"}, "first_seen": 999}
    kept, n_collapsed = build_gtdb_db.collapse_species_substrings(entries)
    assert n_collapsed == 1
    assert len(kept) == 65
    kept_dict = dict(kept)
    assert "G_frag" in kept_dict[parents[60]]["genomes"]


def test_global_allele_deduplication_and_w_sm_weights_with_and_without_metadata(tmp_path):
    """
    Verify global alleles.fasta deduplication across species and exact w_sm calculation
    with GTDB assembly metadata (gamma=0.25) and without metadata (gamma=1.0).
    """
    seq_shared = _distinct_seq(301, 1520)
    seq_sp1_alt = _distinct_seq(302, 1520)
    lin1 = LIN.format(g="Alpha", s="Alpha one")
    lin2 = LIN.format(g="Alpha", s="Alpha two")
    lin3 = LIN.format(g="Beta", s="Beta three")

    records = [
        # Alpha one: seq_shared in 2 Complete + 1 Scaffold; seq_sp1_alt in 0 Complete + 2 Contig
        (f">RS_GCF_1~c1 {lin1} [ssu_len=1520]", seq_shared),
        (f">RS_GCF_2~c1 {lin1} [ssu_len=1520]", seq_shared),
        (f">GB_GCA_3~c1 {lin1} [ssu_len=1520]", seq_shared),
        (f">GB_GCA_4~c1 {lin1} [ssu_len=1520]", seq_sp1_alt),
        (f">GB_GCA_5~c1 {lin1} [ssu_len=1520]", seq_sp1_alt),
        # Alpha two (same genus) and Beta three (different genus) also carry seq_shared!
        (f">RS_GCF_6~c1 {lin2} [ssu_len=1520]", seq_shared),
        (f">GB_GCA_7~c1 {lin3} [ssu_len=1520]", seq_shared),
    ]
    ssu = tmp_path / "ssu.fna"
    ssu.write_text("".join(f"{h}\n{s}\n" for h, s in records))

    meta = tmp_path / "bac120_metadata.tsv.gz"
    meta_rows = [
        ("RS_GCF_1", lin1, "Complete Genome", "6"),
        ("RS_GCF_2", lin1, "Complete Genome", "6"),
        ("GB_GCA_3", lin1, "Scaffold", "1"),
        ("GB_GCA_4", lin1, "Contig", "1"),
        ("GB_GCA_5", lin1, "Chromosome", "1"),
        ("RS_GCF_6", lin2, "Complete Genome", "5"),
        ("GB_GCA_7", lin3, "Contig", "1"),
        # An unrepresented MAG-only species in GTDB metadata (ssu_count=0) to test coverage %
        ("GB_GCA_8", LIN.format(g="Delta", s="Delta mag_only"), "Scaffold", "0"),
    ]
    with gzip.open(meta, "wt") as fh:
        fh.write("accession\tgtdb_taxonomy\tncbi_assembly_level\tssu_count\n")
        for r in meta_rows:
            fh.write("\t".join(r) + "\n")

    # 1) Build WITH metadata (gamma = 0.25)
    out_meta = tmp_path / "db_meta"
    build_gtdb_db.build_database(str(ssu), "db_meta", str(out_meta), gtdb_metadata=[str(meta)], draft_weight=0.25)

    fasta_recs = list(build_gtdb_db.fasta_records(str(out_meta / "alleles.fasta")))
    # Only 2 distinct nucleotide sequences globally across 3 species!
    assert [h for h, _ in fasta_recs] == [">allele_1", ">allele_2"]
    assert fasta_recs[0][1] == seq_shared
    assert fasta_recs[1][1] == seq_sp1_alt

    w_df = pd.read_csv(out_meta / "allele_species_weights.tsv", sep="\t")
    assert list(w_df.columns) == ["allele_id", "tax_id", "n_complete", "n_draft", "weight", "log_weight"]
    sp1_w = w_df[w_df["tax_id"] == 1].set_index("allele_id")
    assert int(sp1_w.loc["allele_1", "n_complete"]) == 2
    assert int(sp1_w.loc["allele_1", "n_draft"]) == 1
    assert int(sp1_w.loc["allele_2", "n_complete"]) == 0
    assert int(sp1_w.loc["allele_2", "n_draft"]) == 2

    u1 = 2 + 0.25 * 1 + 1e-3
    u2 = 0 + 0.25 * 2 + 1e-3
    expected_w1 = u1 / (u1 + u2)
    expected_w2 = u2 / (u1 + u2)
    assert sp1_w.loc["allele_1", "weight"] == pytest.approx(expected_w1, rel=1e-9)
    assert sp1_w.loc["allele_2", "weight"] == pytest.approx(expected_w2, rel=1e-9)
    assert sp1_w.loc["allele_1", "log_weight"] == pytest.approx(math.log(expected_w1), rel=1e-9)
    assert sp1_w.loc["allele_2", "log_weight"] == pytest.approx(math.log(expected_w2), rel=1e-9)

    # Identical 16S and cross-genus reports match identical_reports_from_weights
    ident_df = pd.read_csv(out_meta / "identical_16s.tsv", sep="\t", dtype=str)
    assert sorted(ident_df["species"]) == ["Alpha one", "Alpha two"]
    cross_df = pd.read_csv(out_meta / "cross_genus_identical.tsv", sep="\t", dtype=str)
    assert len(cross_df) == 1
    assert cross_df.iloc[0]["species"] == "Alpha one;Alpha two;Beta three"

    # GTDB metadata species coverage: 3 of 4 species in metadata have valid 16S -> 75.0000%
    stats = _read_stats(out_meta)
    assert stats["total_gtdb_species_metadata"] == "4"
    assert stats["species_with_valid_16s"] == "3"
    assert float(stats["gtdb_species_coverage_pct"]) == pytest.approx(75.0)

    # 2) Build WITHOUT metadata -> gamma = 1.0, n_complete = 0, n_draft = unique genomes
    out_nometa = tmp_path / "db_nometa"
    build_gtdb_db.build_database(str(ssu), "db_nometa", str(out_nometa))
    w_nometa = pd.read_csv(out_nometa / "allele_species_weights.tsv", sep="\t")
    sp1_nm = w_nometa[w_nometa["tax_id"] == 1].set_index("allele_id")
    assert int(sp1_nm.loc["allele_1", "n_complete"]) == 0
    assert int(sp1_nm.loc["allele_1", "n_draft"]) == 3
    assert int(sp1_nm.loc["allele_2", "n_draft"]) == 2
    assert sp1_nm.loc["allele_1", "weight"] == pytest.approx((3 + 1e-3) / (5 + 2e-3), rel=1e-9)


def test_export_species_fasta_and_suffix_merge_separability_stats(tmp_path):
    """
    Test --export-species-fasta Emu header generation, removal of stale species_taxid.fasta
    when rebuilt without the flag, and 16S-separable vs 16S-identical suffix-merged pair counts.
    """
    s1 = _distinct_seq(401, 1500)
    s2 = _distinct_seq(402, 1500)
    s3 = _distinct_seq(403, 1500)
    records = [
        # Alpha one merges 3 raw GTDB species: Alpha one (s1), Alpha_A one (s1, identical!), Alpha_B one (s2, separable!)
        # -> 3 pairs total: (Alpha one, Alpha_A one) is 16S-identical (1); the other 2 pairs are 16S-separable (2)!
        (f'>RS_GCF_1~c1 {LIN.format(g="Alpha", s="Alpha one")} [ssu_len=1500]', s1),
        (f'>RS_GCF_2~c1 {LIN.format(g="Alpha_A", s="Alpha_A one")} [ssu_len=1500]', s1),
        (f'>RS_GCF_3~c1 {LIN.format(g="Alpha_B", s="Alpha_B one")} [ssu_len=1500]', s2),
        (f'>RS_GCF_4~c1 {LIN.format(g="Beta", s="Beta two")} [ssu_len=1500]', s3),
    ]
    ssu = tmp_path / "ssu.fna"
    ssu.write_text("".join(f"{h}\n{s}\n" for h, s in records))
    out = tmp_path / "db"

    build_gtdb_db.build_database(str(ssu), "cmpdb", str(out), export_species_fasta=True)
    assert (out / "species_taxid.fasta").exists()
    sp_headers = [h for h, _ in build_gtdb_db.fasta_records(str(out / "species_taxid.fasta"))]
    assert sp_headers == [">1:cmpdb:1", ">1:cmpdb:2", ">2:cmpdb:3"]

    stats = _read_stats(out)
    assert stats["suffix_merged_species_names"] == "1"
    assert stats["suffix_merged_pairs_total"] == "3"
    assert stats["suffix_merged_pairs_16s_identical"] == "1"
    assert stats["suffix_merged_pairs_16s_separable"] == "2"

    # Rebuilding without --export-species-fasta removes the stale species_taxid.fasta
    build_gtdb_db.build_database(str(ssu), "cmpdb", str(out), export_species_fasta=False)
    assert not (out / "species_taxid.fasta").exists()


def test_allele_graph_and_legacy_custom_db_scoring_compatibility(tmp_path):
    """
    Verify likelihood.score_reads works on both:
      1. v2 allele-graph BAMs (alleles.fasta + allele_species_weights.tsv), marginalizing
         multiple alleles of a species via logsumexp(score + log_weight) and expanding shared
         alleles to all carrier species; and
      2. legacy species_taxid.fasta custom DB BAMs (>taxid:db_name:seq_id without weights).
    """
    seq1 = _distinct_seq(501, 100)
    seq2 = _distinct_seq(502, 100)
    weights_tsv = tmp_path / "allele_species_weights.tsv"
    w1, w2 = 0.75, 0.25
    weights_tsv.write_text(
        "allele_id\ttax_id\tn_complete\tn_draft\tweight\tlog_weight\n"
        f"allele_1\t10\t3\t0\t{w1}\t{math.log(w1)}\n"
        f"allele_2\t10\t1\t0\t{w2}\t{math.log(w2)}\n"
        "allele_1\t20\t1\t0\t1.0\t0.0\n"
    )

    # Create a SAM against alleles.fasta where read_1 aligns to allele_1 (1 mismatch) and
    # secondary to allele_2 (2 mismatches)
    sam_allele = tmp_path / "allele.sam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "allele_1", "LN": 100}, {"SN": "allele_2", "LN": 100}]}
    with pysam.AlignmentFile(str(sam_allele), "w", header=header) as outf:
        a1 = pysam.AlignedSegment(outf.header)
        a1.query_name = "read_1"
        a1.query_sequence = seq1
        a1.flag = 0
        a1.reference_id = 0
        a1.reference_start = 0
        a1.cigar = [(0, 100)]
        a1.set_tag("NM", 1)
        outf.write(a1)

        a2 = pysam.AlignedSegment(outf.header)
        a2.query_name = "read_1"
        a2.query_sequence = seq2
        a2.flag = 256  # secondary
        a2.reference_id = 1
        a2.reference_start = 0
        a2.cigar = [(0, 100)]
        a2.set_tag("NM", 2)
        outf.write(a2)

    aw = likelihood.read_allele_species_weights(str(weights_tsv))
    scores_v2, unass_v2, ass_v2 = likelihood.score_reads(str(sam_allele), allele_weights=aw)
    assert (unass_v2, ass_v2) == (0, 1)
    tids, vals = scores_v2["read_1"]
    by_tid = dict(zip(tids, vals))
    # Primary has 1 mismatch only -> log_p_mismatch = log(1.0) = 0.0 -> both allele scores are 0.0;
    # better test with non-zero mismatch + insertion so scores differ!
    assert set(by_tid) == {10, 20}

    # Add a second read with an insertion so log_p_mismatch < 0 and verify exact logsumexp
    sam_allele2 = tmp_path / "allele2.sam"
    with pysam.AlignmentFile(str(sam_allele2), "w", header=header) as outf:
        for qname, ref_id, cigar, nm, flag in [
            ("r1", 0, [(0, 100)], 2, 0),          # primary: 2 mismatches
            ("r1", 1, [(0, 100)], 4, 256),        # secondary: 4 mismatches
            ("r2", 0, [(0, 99), (1, 1)], 3, 0),   # primary: 2 mismatches + 1 insertion
        ]:
            seg = pysam.AlignedSegment(outf.header)
            seg.query_name = qname
            seg.query_sequence = "A" * 100
            seg.flag = flag
            seg.reference_id = ref_id
            seg.reference_start = 0
            seg.cigar = cigar
            seg.set_tag("NM", nm)
            outf.write(seg)

    scores_v2b, _, _ = likelihood.score_reads(str(sam_allele2), allele_weights=aw)
    # Primary error counts across r1+r2: I=1, X=4 -> total=5 -> log_p_X = ln(4/5)
    lp_x = math.log(4.0 / 5.0)
    expected_sp10 = math.log(w1 * math.exp(2 * lp_x) + w2 * math.exp(4 * lp_x))
    expected_sp20 = 2 * lp_x  # w=1.0 on allele_1 only
    r1_map = dict(zip(*scores_v2b["r1"]))
    assert r1_map[10] == pytest.approx(expected_sp10, rel=1e-12)
    assert r1_map[20] == pytest.approx(expected_sp20, rel=1e-12)

    # Legacy custom DB SAM (>10:custom:1, >20:custom:2) without allele_weights
    sam_legacy = tmp_path / "legacy.sam"
    leg_header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "10:custom:1", "LN": 100}, {"SN": "20:custom:2", "LN": 100}]}
    with pysam.AlignmentFile(str(sam_legacy), "w", header=leg_header) as outf:
        for qname, ref_id, cigar, nm in [("r1", 0, [(0, 100)], 2), ("r2", 1, [(0, 99), (1, 1)], 3)]:
            seg = pysam.AlignedSegment(outf.header)
            seg.query_name = qname
            seg.query_sequence = "A" * 100
            seg.flag = 0
            seg.reference_id = ref_id
            seg.reference_start = 0
            seg.cigar = cigar
            seg.set_tag("NM", nm)
            outf.write(seg)
    scores_leg, unass_leg, ass_leg = likelihood.score_reads(str(sam_legacy))
    assert (unass_leg, ass_leg) == (0, 2)
    assert scores_leg["r1"][0] == [10]
    assert scores_leg["r1"][1][0] == pytest.approx(2 * lp_x, rel=1e-12)


def test_main_build_database_rejects_string_tax_ids_before_creating_dir(tmp_path):
    seq = "ACGT" * 300
    (tmp_path / "seqs.fa").write_text(f">s1\n{seq}\n")
    (tmp_path / "seq2tax.tsv").write_text("s1\tsp_001\n")
    (tmp_path / "lineages.tsv").write_text(
        "tax_id\tspecies\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\n"
        "sp_001\tAlpha one\tAlpha\tF\tO\tC\tP\tBacteria\n"
    )
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, "main.py"), "build-database", "bad_db",
         "--sequences", "seqs.fa", "--seq2tax", "seq2tax.tsv", "--taxonomy-list", "lineages.tsv"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "Invalid tax_id" in result.stderr
    assert not (tmp_path / "bad_db").exists()


def test_main_build_database_uppercases_and_deduplicates_mixed_case_fasta(tmp_path):
    seq = "ACGT" * 300
    (tmp_path / "seqs.fa").write_text(f">s1\n{seq.lower()}\n>s2\n{seq}\n")
    (tmp_path / "seq2tax.tsv").write_text("s1\t10\ns2\t10\n")
    (tmp_path / "lineages.tsv").write_text(
        "tax_id\tspecies\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\n"
        "10\tAlpha one\tAlpha\tF\tO\tC\tP\tBacteria\n"
    )
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, "main.py"), "build-database", "upper_db",
         "--sequences", "seqs.fa", "--seq2tax", "seq2tax.tsv", "--taxonomy-list", "lineages.tsv"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "upper_db" / "species_taxid.fasta").read_text().splitlines()
    headers = [line for line in lines if line.startswith(">")]
    seqs = [line for line in lines if not line.startswith(">")]
    assert len(headers) == 1
    assert "".join(seqs) == seq
