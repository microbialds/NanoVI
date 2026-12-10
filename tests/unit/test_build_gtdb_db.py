"""Unit tests for bin/build_gtdb_db.py and custom database build validation."""
import os
import subprocess
import sys

import pandas as pd
import pytest

from .test_scripts import BIN

sys.path.insert(0, BIN)
import build_gtdb_db  # noqa: E402


LIN = "d__Bacteria;p__P;c__C;o__O;f__F;g__{g};s__{s}"


def _write_sample_ssu(path):
    seq_a, seq_b, seq_c = "ACGT" * 300, "TTGCA" * 240, "GGCAT" * 240
    path.write_text(
        f'>RS_GCF_1~c1 {LIN.format(g="Alpha_A", s="Alpha_A one")} [ssu_len=1200]\n{seq_a}\n'
        f'>RS_GCF_2~c2 {LIN.format(g="Alpha", s="Alpha one")} [ssu_len=1200]\n{seq_b}\n'
        f'>RS_GCF_3~c3 {LIN.format(g="Beta", s="Beta two")} [ssu_len=1200]\n{seq_c}\n'
    )


def test_build_gtdb_db_merges_suffixes_by_default(tmp_path):
    ssu = tmp_path / "ssu.fna"
    _write_sample_ssu(ssu)
    out = tmp_path / "default_db"
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, "build_gtdb_db.py"), "--ssu", str(ssu), "--output-dir", str(out)],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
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
