"""Smoke tests for the executables in bin/ that the Nextflow modules call by name (F38).

Nextflow puts bin/ on PATH in every task, so each script must be executable,
start with a python3 shebang and import its sibling modules when run from
another directory.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from .synthetic import synthetic_reads

BIN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

SCRIPTS = {
    'read_likelihood.py': '--alignments',
    'estimate_abundance.py': '--scores',
    'write_abundance_table.py': '--read-counts',
    'generate_phyloseq_tables.py': '--output-dir',
    'main.py': 'build-database',
    'build_gtdb_db.py': '--ssu',
    'identical_16s.py': '--cross-genus',
    'nanovi_report.py': '--results',
}


@pytest.mark.parametrize('script', sorted(SCRIPTS) + ['python_versions.py'])
def test_script_is_executable_with_python3_shebang(script):
    path = os.path.join(BIN, script)
    assert os.access(path, os.X_OK)
    with open(path) as f:
        assert f.readline().strip() == '#!/usr/bin/env python3'


@pytest.mark.parametrize('script,option', sorted(SCRIPTS.items()))
def test_help_runs_from_another_directory(script, option, tmp_path):
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, script), '--help'],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert option in result.stdout


def test_python_versions_prints_a_versions_block(tmp_path):
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'python_versions.py'), 'NANOVI:STEP'],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[0] == '"NANOVI:STEP":'
    assert lines[1].startswith('    python: "3.')


# ─── estimate_abundance.py (F20) ─────────────────────────────────────────────

def run_estimate(tmp_path, *options):
    lp = synthetic_reads({1: 700, 2: 250, 3: 45, 4: 5}, seed=3)
    sys.path.insert(0, BIN)
    from read_scores import read_scores_to_arrays
    offsets, tax_ids, scores = read_scores_to_arrays(lp)
    npz = tmp_path / 'read_scores.npz'
    np.savez_compressed(npz, offsets=offsets, tax_ids=tax_ids, scores=scores)
    out = tmp_path / 'abundance.json'
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', str(npz),
         '--output', str(out), *options],
        cwd=tmp_path, capture_output=True, text=True,
    )
    return result, (json.loads(out.read_text()) if out.exists() else None), lp


def test_estimate_abundance_defaults_match_the_bayesian_wrapper(tmp_path):
    sys.path.insert(0, BIN)
    from variational_inference_bayesian import variational_inference_iterations
    result, data, lp = run_estimate(tmp_path)
    assert result.returncode == 0, result.stderr
    assert set(data) == {'abundance', 'below_detection_count', 'read_summary'}
    lp = json.loads(json.dumps(lp))  # integer IDs as the JSON round trip gives them
    db_ids = list({tid for read in lp.values() for tid in read[0]})
    freq_full, freq_thresh, below = variational_inference_iterations(lp, db_ids, 0.0001, 0.001)
    assert data['abundance'] == {str(k): v for k, v in (freq_thresh or freq_full).items()}
    assert data['below_detection_count'] == below


def test_estimate_abundance_em_and_floor(tmp_path):
    result, data, _ = run_estimate(tmp_path, '--estimator', 'em', '--min-abundance', '0.02')
    assert result.returncode == 0, result.stderr
    # species 4 (5 of 1,000 reads) is below the 2 % floor; its reads go below detection
    assert set(data['abundance']) == {'1', '2', '3'}
    assert sum(data['abundance'].values()) == pytest.approx(1.0)
    assert data['below_detection_count'] > 0


@pytest.mark.parametrize('estimator,keys', [('vb', {'alpha', 'expected_reads', 'shared_reads'}),
                                            ('em', {'expected_reads', 'shared_reads'})])
def test_estimate_abundance_writes_the_read_summary(tmp_path, estimator, keys):
    # Always written, for shared_read_fraction (D27); alpha only from VB, for the intervals
    result, data, _ = run_estimate(tmp_path, '--estimator', estimator)
    assert result.returncode == 0, result.stderr
    assert set(data['read_summary']) == set(data['abundance'])
    assert set(data['read_summary']['1']) == keys


def test_estimate_abundance_no_longer_takes_credible_intervals(tmp_path):
    # The interval columns are chosen in write_abundance_table.py (WRITE_OUTPUT)
    result, data, _ = run_estimate(tmp_path, '--credible-intervals')
    assert result.returncode == 2
    assert 'unrecognized arguments: --credible-intervals' in result.stderr


# ─── Estimator options removed after the Phase 7a benchmark ─────────────────

def write_npz(path, per_read):
    sys.path.insert(0, BIN)
    from read_scores import read_scores_to_arrays
    offsets, tax_ids, scores = read_scores_to_arrays(per_read)
    np.savez_compressed(path, offsets=offsets, tax_ids=tax_ids, scores=scores)
    return str(path)


def estimate(tmp_path, npz, *options):
    out = tmp_path / 'abundance.json'
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', npz, '--output', str(out), *options],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    return json.loads(out.read_text())


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_species_below_the_pruning_threshold_are_pruned(tmp_path, estimator):
    # 2,005 reads: the pruning threshold is 10/2,005; species 2 has 5 reads of its own.
    # --no-pruning, which kept it, lost in the Phase 7a benchmark (D31)
    per_read = {f'a{i}': ([1], [-1.0]) for i in range(2000)}
    per_read.update({f'b{i}': ([2], [-1.0]) for i in range(5)})
    npz = write_npz(tmp_path / 's.npz', per_read)
    data = estimate(tmp_path, npz, '--estimator', estimator, '--min-abundance', '0')
    assert set(data['abundance']) == {'1'} and data['below_detection_count'] == 5
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', npz,
         '--output', str(tmp_path / 'o.json'), '--no-pruning'],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 2
    assert 'unrecognized arguments: --no-pruning' in result.stderr


def test_estimate_abundance_has_no_unknown_component(tmp_path):
    # The unknown-taxon prototype was dropped after the Phase 7a benchmark (D22)
    npz = write_npz(tmp_path / 's.npz', {'a': ([1], [-1.0])})
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', npz,
         '--output', str(tmp_path / 'o.json'), '--unknown-component'],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 2
    assert 'unrecognized arguments: --unknown-component' in result.stderr


# ─── write_abundance_table.py --identical-16s (D24) ─────────────────────────

def test_write_abundance_table_identical_column(tmp_path):
    (tmp_path / 'abundance.json').write_text(json.dumps({'abundance': {'1': 0.7, '2': 0.3}, 'below_detection_count': 0}))
    (tmp_path / 'counts.json').write_text(json.dumps({'assigned_count': 10, 'unassigned_count': 2}))
    (tmp_path / 'taxonomy.tsv').write_text(
        'tax_id\tspecies\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\n'
        '1\tStaphylococcus aureus\tStaphylococcus\tF\tO\tC\tP\tBacteria\n'
        '2\tStaphylococcus argenteus\tStaphylococcus\tF\tO\tC\tP\tBacteria\n')
    (tmp_path / 'identical_16s.tsv').write_text(
        'tax_id\tspecies\tgenus\tgroup\tgroup_size\tidentical_16s_species\n'
        '2\tStaphylococcus argenteus\tStaphylococcus\tG1\t2\tStaphylococcus aureus\n'
        '1\tStaphylococcus aureus\tStaphylococcus\tG1\t2\tStaphylococcus argenteus\n')
    argv = [sys.executable, os.path.join(BIN, 'write_abundance_table.py'), '--abundance', 'abundance.json',
            '--read-counts', 'counts.json', '--taxonomy', 'taxonomy.tsv']
    (tmp_path / 'empty.tsv').write_text('')
    for table, expected in (('identical_16s.tsv', ['Staphylococcus aureus', 'Staphylococcus argenteus']), ('', ['', '']),
                            ('empty.tsv', ['', ''])):
        result = subprocess.run(argv + ['--output-prefix', 'out', '--identical-16s', table],
                                cwd=tmp_path, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        lines = [line.split('\t') for line in (tmp_path / 'out.tsv').read_text().splitlines()]
        assert lines[0][-1] == 'identical_16s_species'
        # rows in name order: S. argenteus, then S. aureus
        assert [line[-1] for line in lines[1:3]] == expected


# ─── shared_read_fraction by default (D27) ──────────────────────────────────

def test_vb_and_em_give_the_same_shared_read_fraction(tmp_path):
    # Species 1 and 2 have 400 reads of their own each and tie on 200 more: each
    # gets about 100 of the tied reads, a shared fraction of 100 / 500
    per_read = {f'a{i}': ([1], [-1.0]) for i in range(400)}
    per_read.update({f'b{i}': ([2], [-1.0]) for i in range(400)})
    per_read.update({f't{i}': ([1, 2], [-1.0, -1.0]) for i in range(200)})
    npz = write_npz(tmp_path / 's.npz', per_read)
    fractions = {}
    for estimator in ('vb', 'em'):
        data = estimate(tmp_path, npz, '--estimator', estimator)
        fractions[estimator] = {t: v['shared_reads'] / v['expected_reads'] for t, v in data['read_summary'].items()}
    assert fractions['vb'] == pytest.approx({'1': 0.2, '2': 0.2}, abs=1e-3)
    assert fractions['em'] == pytest.approx(fractions['vb'], abs=1e-3)


def write_table(tmp_path, data, *options):
    (tmp_path / 'abundance.json').write_text(json.dumps(data))
    (tmp_path / 'counts.json').write_text(json.dumps({'assigned_count': 1000, 'unassigned_count': 0}))
    (tmp_path / 'taxonomy.tsv').write_text(
        'tax_id\tspecies\tgenus\n1\tAlpha one\tAlpha\n2\tAlpha two\tAlpha\n')
    return subprocess.run(
        [sys.executable, os.path.join(BIN, 'write_abundance_table.py'), '--abundance', 'abundance.json',
         '--read-counts', 'counts.json', '--taxonomy', 'taxonomy.tsv', '--output-prefix', 'out', *options],
        cwd=tmp_path, capture_output=True, text=True,
    )


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_write_abundance_table_interval_columns_only_on_request(tmp_path, estimator):
    per_read = {f'a{i}': ([1], [-1.0]) for i in range(600)}
    per_read.update({f't{i}': ([1, 2], [-1.0, -1.0]) for i in range(100)})
    per_read.update({f'b{i}': ([2], [-1.0]) for i in range(300)})
    data = estimate(tmp_path, write_npz(tmp_path / 's.npz', per_read), '--estimator', estimator)
    result = write_table(tmp_path, data)
    assert result.returncode == 0, result.stderr
    header = (tmp_path / 'out.tsv').read_text().splitlines()[0].split('\t')
    assert header[-1] == 'shared_read_fraction' and 'ci_lower' not in header
    result = write_table(tmp_path, data, '--credible-intervals')
    if estimator == 'vb':
        assert result.returncode == 0, result.stderr
        header = (tmp_path / 'out.tsv').read_text().splitlines()[0].split('\t')
        assert header[-3:] == ['shared_read_fraction', 'ci_lower', 'ci_upper']
    else:
        assert result.returncode == 2
        assert '--credible-intervals needs abundances from estimate_abundance.py --estimator vb' in result.stderr


# ─── A sample with no scored read (F45) ─────────────────────────────────────

@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_estimate_abundance_with_no_scored_read(tmp_path, estimator):
    npz = write_npz(tmp_path / 'S1_read_scores.npz', {})
    out = tmp_path / 'abundance.json'
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', npz, '--output', str(out),
         '--estimator', estimator],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert 'S1_read_scores.npz' in result.stderr
    assert json.loads(out.read_text()) == {'abundance': {}, 'below_detection_count': 0, 'read_summary': {}}


@pytest.mark.parametrize('options', [[], ['--counts'], ['--counts', '--credible-intervals', '--binomial-names']])
def test_write_abundance_table_with_no_scored_read(tmp_path, options):
    # Only the Below detection (0) and Unassigned rows; every read is unassigned
    (tmp_path / 'abundance.json').write_text(json.dumps({'abundance': {}, 'below_detection_count': 0, 'read_summary': {}}))
    (tmp_path / 'counts.json').write_text(json.dumps({'assigned_count': 0, 'unassigned_count': 30}))
    (tmp_path / 'taxonomy.tsv').write_text('tax_id\tspecies\tgenus\n1\tAlpha one\tAlpha\n')
    (tmp_path / 'identical_16s.tsv').write_text('tax_id\tspecies\tgenus\tgroup\tgroup_size\tidentical_16s_species\n')
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'write_abundance_table.py'), '--abundance', 'abundance.json',
         '--read-counts', 'counts.json', '--taxonomy', 'taxonomy.tsv', '--output-prefix', 'S1_rel-abundance',
         '--identical-16s', 'identical_16s.tsv', *options],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    import pandas as pd
    table = pd.read_csv(tmp_path / 'S1_rel-abundance.tsv', sep='\t', keep_default_na=False)
    assert table['species'].tolist() == ['Below detection', 'Unassigned']
    assert table['abundance'].tolist() == [0, 0]
    if '--counts' in options:
        assert table['estimated_counts'].tolist() == [0, 30]
    if '--credible-intervals' in options:
        assert table['ci_lower'].tolist() == ['', '']

    # The phyloseq tables keep the sample, with zero counts beside a sample with reads
    other = tmp_path / 'S2_rel-abundance.tsv'
    other.write_text('species\tabundance\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\testimated_counts\n'
                     'Alpha one\t1.0\tAlpha\t\t\t\t\t\t10\n'
                     'Below detection\t0\t\t\t\t\t\t\t0\nUnassigned\t0\t\t\t\t\t\t\t2\n')
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'generate_phyloseq_tables.py'), 'S1_rel-abundance.tsv', 'S2_rel-abundance.tsv',
         '--output-dir', 'phyloseq'],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    abundance = pd.read_csv(tmp_path / 'phyloseq' / 'otu_table_abundance.tsv', sep='\t', index_col=0)
    assert abundance['S1'].tolist() == [0, 0, 0]
    metadata = pd.read_csv(tmp_path / 'phyloseq' / 'sample_metadata.tsv', sep='\t', index_col=0)
    assert metadata.loc['S1', 'n_taxa_detected'] == 0
    if '--counts' in options:
        counts = pd.read_csv(tmp_path / 'phyloseq' / 'otu_table_counts.tsv', sep='\t', index_col=0)
        assert counts.loc['Unassigned', 'S1'] == 30 and counts.loc['Alpha one', 'S1'] == 0
        assert metadata.loc['S1', 'assigned_counts'] == 0 and metadata.loc['S1', 'unassigned_counts'] == 30


# ─── The consolidated tables' sample order (F72) ────────────────────────────

def test_consolidated_tables_list_samples_in_natural_order(tmp_path):
    # Nextflow passes the files in the order the tasks finished; the tables follow the run report's
    # order, and IDs that compare equal in it (S01, S1, s1) by their text, whatever order they came in
    import pandas as pd
    samples = ['S10', 'S1', 'S2', 'B1', 's1', 'S01']
    expected = ['B1', 'S01', 'S1', 's1', 'S2', 'S10']
    for s in samples:
        (tmp_path / f'{s}_rel-abundance.tsv').write_text(
            'species\tabundance\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\testimated_counts\n'
            'Alpha one\t1.0\tAlpha\t\t\t\t\t\t10\nUnassigned\t0\t\t\t\t\t\t\t2\n')
    for order, out in ((samples, 'out'), (samples[::-1], 'rev')):
        result = subprocess.run(
            [sys.executable, os.path.join(BIN, 'generate_phyloseq_tables.py'),
             *[f'{s}_rel-abundance.tsv' for s in order], '--output-dir', out],
            cwd=tmp_path, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        for name in ('otu_table_abundance.tsv', 'otu_table_counts.tsv'):
            assert list(pd.read_csv(tmp_path / out / name, sep='\t', index_col=0).columns) == expected
        assert list(pd.read_csv(tmp_path / out / 'sample_metadata.tsv', sep='\t', index_col=0).index) == expected


# ─── shared_read_fraction per reported row (F46) ────────────────────────────

@pytest.mark.parametrize('estimator', ['vb', 'em'])
@pytest.mark.parametrize('binomial', [False, True])
def test_reads_split_within_one_row_are_not_shared(tmp_path, estimator, binomial):
    # Tax IDs 1 and 2 are strains of one species that split 400 reads 50/50; with
    # --binomial-names (or, without it, because they have the same name) they are one
    # row. Species 3 is a sibling: 200 reads tie between it and both strains and stay shared
    names = ['Alpha one', 'Alpha one str. B' if binomial else 'Alpha one', 'Alpha three']
    (tmp_path / 'taxonomy.tsv').write_text(
        'tax_id\tspecies\tgenus\n' + ''.join(f'{t}\t{n}\tAlpha\n' for t, n in zip([1, 2, 3], names)))
    per_read = {f's{i}': ([1, 2], [-1.0, -1.0]) for i in range(400)}
    per_read.update({f'c{i}': ([3], [-1.0]) for i in range(400)})
    per_read.update({f't{i}': ([1, 2, 3], [-1.0, -1.0, -1.0]) for i in range(200)})
    options = ['--estimator', estimator, '--taxonomy', 'taxonomy.tsv'] + (['--binomial-names'] if binomial else [])
    data = estimate(tmp_path, write_npz(tmp_path / 's.npz', per_read), *options)
    result = write_table_with(tmp_path, data, '--binomial-names' if binomial else None)
    assert result.returncode == 0, result.stderr
    import pandas as pd
    table = pd.read_csv(tmp_path / 'out.tsv', sep='\t').set_index('species')
    # Only the tied reads are shared: about 100 of the merged row's 500 and of species 3's 500
    assert table.loc['Alpha one', 'shared_read_fraction'] == pytest.approx(0.2, abs=0.02)
    assert table.loc['Alpha three', 'shared_read_fraction'] == pytest.approx(0.2, abs=0.02)


def write_table_with(tmp_path, data, option):
    (tmp_path / 'abundance.json').write_text(json.dumps(data))
    (tmp_path / 'counts.json').write_text(json.dumps({'assigned_count': 1000, 'unassigned_count': 0}))
    return subprocess.run(
        [sys.executable, os.path.join(BIN, 'write_abundance_table.py'), '--abundance', 'abundance.json',
         '--read-counts', 'counts.json', '--taxonomy', 'taxonomy.tsv', '--output-prefix', 'out']
        + ([option] if option else []),
        cwd=tmp_path, capture_output=True, text=True,
    )


# ─── Per-read assignments (F55, D37) ────────────────────────────────────────

def write_named_npz(path, per_read, unassigned=()):
    sys.path.insert(0, BIN)
    from read_scores import read_scores_to_arrays, save_read_scores
    offsets, tax_ids, scores = read_scores_to_arrays(per_read)
    save_read_scores(path, offsets, tax_ids, scores, read_names=list(per_read), unassigned_names=list(unassigned))
    return str(path)


def read_assignments(path):
    import pandas as pd
    return pd.read_csv(path, sep='\t', keep_default_na=False, dtype={'read_id': str})


def estimate_with_assignments(tmp_path, npz, name, *options):
    out = tmp_path / f'{name}.json'
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--scores', npz, '--output', str(out),
         '--read-assignments', f'{name}.tsv.gz', *options],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    return json.loads(out.read_text()), read_assignments(tmp_path / f'{name}.tsv.gz')


SPECIES_NAMES = {1: 'Alpha one', 2: 'Alpha two', 3: 'Beta three', 4: 'Beta four'}


def write_taxonomy(tmp_path, names=SPECIES_NAMES):
    (tmp_path / 'taxonomy.tsv').write_text(
        'tax_id\tspecies\tgenus\n' + ''.join(f'{t}\t{n}\t{n.split()[0]}\n' for t, n in names.items()))


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_read_assignments_add_up_to_each_read_and_to_expected_reads(tmp_path, estimator):
    # With a 2 % floor species 4 (5 of 1,000 reads) is not reported: both VB and EM
    # compute their final responsibilities over the reported species set, so reads
    # without a reported candidate go wholly (1.0) to Below detection
    write_taxonomy(tmp_path)
    per_read = synthetic_reads({1: 700, 2: 250, 3: 45, 4: 5}, seed=3)
    npz = write_named_npz(tmp_path / 's.npz', per_read, unassigned=['u1', 'u2'])
    options = ['--estimator', estimator, '--min-abundance', '0.02', '--taxonomy', 'taxonomy.tsv']
    data, every = estimate_with_assignments(tmp_path, npz, 'all', *options,
                                            '--read-assignments-min-probability', '0')
    _, listed = estimate_with_assignments(tmp_path, npz, 'listed', *options)
    assert list(every.columns) == ['read_id', 'species', 'probability']

    # Every read, in the npz order, then the unassigned ones
    assert list(dict.fromkeys(every['read_id'])) == list(per_read) + ['u1', 'u2']
    assert every.groupby('read_id')['probability'].sum().to_numpy() == pytest.approx(1.0, abs=1e-12)
    assert set(every.loc[every['read_id'].isin(['u1', 'u2']), 'species']) == {'Unassigned'}
    # The default lists the rows at or above 0.01: the rest of each read is what it leaves out
    np.testing.assert_array_equal(listed.to_numpy(), every[every['probability'] >= 0.01].to_numpy())
    assert (listed['probability'] < 0.01).sum() == 0

    # The file's sum for each species is its expected_reads in the read summary
    names = {SPECIES_NAMES[int(t)]: v['expected_reads'] for t, v in data['read_summary'].items()}
    sums = every.groupby('species')['probability'].sum()
    assert set(sums.index) == set(names) | {'Below detection', 'Unassigned'}
    for species, expected in names.items():
        assert sums[species] == pytest.approx(expected, abs=1e-9)
    # A read with no responsibility on a reported species is wholly Below detection, as in the table
    below = every[every['species'] == 'Below detection']['probability']
    assert (below == 1.0).sum() == data['below_detection_count'] > 0
    # Apart from rounding (1 - Σφ ≈ 1e-16, never listed at the default threshold)
    assert set(below[below > 1e-12]) == {1.0}
    assert 'Beta four' not in set(every['species'])


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_estimate_abundance_min_abundance_dropping_all_species_never_bypasses_floor(tmp_path, estimator):
    # P-C3: 3 species at ~1/3 each with --min-abundance 0.6 -> all species must be filtered out
    # (for VB, pruning keeps the single argmax survivor at 1.0 >= 0.6; for EM, freq_full has 3 species
    # at 1/3 each and the --min-abundance 0.6 cut leaves {}, which must NOT fall back to freq_full!)
    write_taxonomy(tmp_path)
    per_read = {f'a{i}': ([1], [-1.0]) for i in range(20)}
    per_read.update({f'b{i}': ([2], [-1.0]) for i in range(20)})
    per_read.update({f'c{i}': ([3], [-1.0]) for i in range(20)})
    npz = write_named_npz(tmp_path / 's.npz', per_read, unassigned=['u1'])
    data, assignments = estimate_with_assignments(
        tmp_path, npz, f'floor_{estimator}', '--estimator', estimator,
        '--min-abundance', '0.6', '--taxonomy', 'taxonomy.tsv', '--groups',
    )
    assert all(v >= 0.6 for v in data['abundance'].values())
    if estimator == 'em':
        assert data['abundance'] == {}
        assert data['below_detection_count'] == 60
        assert data['read_summary'] == {}
        assert data['groups'] == []
        assert set(assignments['species']) == {'Below detection', 'Unassigned'}


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_read_assignments_name_and_merge_rows_as_the_table(tmp_path, estimator):
    # Strains 1 and 2 split their reads 50/50; with --binomial-names they are one row
    write_taxonomy(tmp_path, {1: 'Alpha one', 2: 'Alpha one str. B', 3: 'Alpha three'})
    per_read = {f's{i}': ([1, 2], [-1.0, -1.0]) for i in range(400)}
    per_read.update({f'c{i}': ([3], [-1.0]) for i in range(400)})
    npz = write_named_npz(tmp_path / 's.npz', per_read)
    options = ['--estimator', estimator, '--taxonomy', 'taxonomy.tsv']
    _, apart = estimate_with_assignments(tmp_path, npz, 'apart', *options)
    _, merged = estimate_with_assignments(tmp_path, npz, 'merged', *options, '--binomial-names')
    s0 = apart[apart['read_id'] == 's0']
    assert sorted(s0['species']) == ['Alpha one', 'Alpha one str. B']
    assert s0['probability'].to_numpy() == pytest.approx([0.5, 0.5])
    assert set(merged['species']) == {'Alpha one', 'Alpha three'}
    assert len(merged) == 800 and merged['probability'].to_numpy() == pytest.approx(1.0)


def test_read_assignments_leave_the_abundance_unchanged(tmp_path):
    write_taxonomy(tmp_path)
    npz = write_named_npz(tmp_path / 's.npz', synthetic_reads({1: 700, 2: 250, 3: 45, 4: 5}, seed=3))
    without = estimate(tmp_path, npz, '--taxonomy', 'taxonomy.tsv')
    with_file, _ = estimate_with_assignments(tmp_path, npz, 'ra', '--taxonomy', 'taxonomy.tsv')
    assert with_file == without
    # The gzip header has no name or time: the same assignments give the same bytes
    first = (tmp_path / 'ra.tsv.gz').read_bytes()
    estimate_with_assignments(tmp_path, npz, 'ra', '--taxonomy', 'taxonomy.tsv')
    assert (tmp_path / 'ra.tsv.gz').read_bytes() == first


@pytest.mark.parametrize('estimator', ['vb', 'em'])
def test_read_assignments_with_no_scored_read(tmp_path, estimator):
    # Every read is unassigned (F45)
    write_taxonomy(tmp_path)
    npz = write_named_npz(tmp_path / 's.npz', {}, unassigned=['u1', 'u2', 'u3'])
    _, table = estimate_with_assignments(tmp_path, npz, 'ra', '--estimator', estimator, '--taxonomy', 'taxonomy.tsv')
    assert table.values.tolist() == [['u1', 'Unassigned', 1.0], ['u2', 'Unassigned', 1.0], ['u3', 'Unassigned', 1.0]]


def test_read_assignments_need_names_and_taxonomy(tmp_path):
    # An npz written before the names were kept still gives the abundances, but no assignments
    write_taxonomy(tmp_path)
    old = write_npz(tmp_path / 'old.npz', {'r1': ([1], [-1.0])})
    assert estimate(tmp_path, old, '--taxonomy', 'taxonomy.tsv')['abundance'] == {'1': 1.0}
    argv = [sys.executable, os.path.join(BIN, 'estimate_abundance.py'), '--output', 'a.json',
            '--read-assignments', 'ra.tsv.gz']
    result = subprocess.run(argv + ['--scores', old, '--taxonomy', 'taxonomy.tsv'],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1 and 'has no read names' in result.stderr
    named = write_named_npz(tmp_path / 'new.npz', {'r1': ([1], [-1.0])})
    result = subprocess.run(argv + ['--scores', named], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 2 and '--read-assignments needs --taxonomy' in result.stderr
    result = subprocess.run(argv + ['--scores', named, '--taxonomy', 'taxonomy.tsv',
                                    '--read-assignments-min-probability', '1.5'],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 2 and 'must be between 0 and 1' in result.stderr
    assert not (tmp_path / 'ra.tsv.gz').exists()


def test_below_detection_is_1_only_without_a_reported_share():
    # A read with a share too small to change 1 - share still has it on a reported
    # species: it is not one of the table's Below detection reads (review of F55)
    sys.path.insert(0, BIN)
    from read_assignments import read_assignment_rows
    idx = np.array([[0, -1], [-1, -1], [0, 1]])
    phi = np.array([[1e-20, 1.0], [0.0, 0.0], [0.5, 0.5]])
    reads, rows, prob = read_assignment_rows(idx, phi, [0, 0], 1, min_probability=0)
    lines = list(zip(reads.tolist(), rows.tolist(), prob.tolist()))
    assert lines[:2] == [(0, 0, 1e-20), (0, 1, np.nextafter(1.0, 0.0))]
    assert (1, 1, 1.0) in lines and (2, 0, 1.0) in lines


# ─── main.py build-database with a cross-genus rule (F56) ────────────────────

@pytest.mark.parametrize('rule,kept', [
    ('keep', ['10:mydb:1', '20:mydb:2', '20:mydb:3', '30:mydb:4']),
    # seq_a: one Alpha entry from three input copies against one Beta entry from one
    ('most-copies', ['10:mydb:1', '20:mydb:3', '30:mydb:4']),
    ('remove', ['20:mydb:3', '30:mydb:4']),
])
def test_build_database_applies_the_cross_genus_rule(tmp_path, rule, kept):
    seq_a, seq_b, seq_c = 'ACGT' * 300, 'TTGCA' * 240, 'GGCAT' * 240
    (tmp_path / 'seqs.fa').write_text(
        f'>a1\n{seq_a}\n>a2\n{seq_a}\n>a3\n{seq_a}\n>b1\n{seq_a}\n>b2\n{seq_b}\n>c1\n{seq_c}\n')
    (tmp_path / 'seq2tax.tsv').write_text('a1\t10\na2\t10\na3\t10\nb1\t20\nb2\t20\nc1\t30\n')
    (tmp_path / 'lineages.tsv').write_text(
        'tax_id\tspecies\tgenus\tfamily\torder\tclass\tphylum\tsuperkingdom\n'
        '10\tAlpha one\tAlpha\tF1\tO\tC\tP\tBacteria\n'
        '20\tBeta one\tBeta\tF2\tO\tC\tP\tBacteria\n'
        '30\tGamma one\tGamma\tF3\tO\tC\tP\tBacteria\n')
    result = subprocess.run(
        [sys.executable, os.path.join(BIN, 'main.py'), 'build-database', 'mydb', '--sequences', 'seqs.fa',
         '--seq2tax', 'seq2tax.tsv', '--taxonomy-list', 'lineages.tsv', '--cross-genus-rule', rule],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    db = tmp_path / 'mydb'
    ids = [line[1:].split()[0] for line in (db / 'species_taxid.fasta').read_text().splitlines()
           if line.startswith('>')]
    assert ids == kept
    assert (db / 'cross_genus_removed.tsv').exists() == (rule != 'keep')
    if rule == 'remove':
        assert 'Alpha one' in (db / 'cross_genus_emptied.tsv').read_text()


# ─── build_gtdb_db.py (F64) ──────────────────────────────────────────────────

def test_build_gtdb_db_takes_the_pipelines_underscore_spellings(tmp_path):
    lin = 'd__Bacteria;p__P;c__C;o__O;f__F;g__{g};s__{s}'
    seq_a, seq_b = 'ACGT' * 300, 'TTGCA' * 240
    (tmp_path / 'ssu.fna').write_text(
        f'>RS_GCF_1~c1 {lin.format(g="Alpha_A", s="Alpha_A one")} [ssu_len=1200]\n{seq_a}\n'
        f'>RS_GCF_4~c4 {lin.format(g="Alpha", s="Alpha one")} [ssu_len=1200]\n{seq_b}\n'
        f'>RS_GCF_6~c6 {lin.format(g="Beta", s="Beta one")} [ssu_len=950]\n{seq_b[:950]}\n')
    outputs = {}
    for name, opts in [('dash', ['--db-name', 'mydb', '--output-dir', 'dash', '--min-length', '1000',
                                 '--max-length', '2200', '--draft-weight', '0.25', '--export-species-fasta',
                                 '--merge-gtdb-suffixes', '--cross-genus-rule', 'remove']),
                       ('underscore', ['--db_name', 'mydb', '--output_dir', 'underscore', '--min_length', '1000',
                                       '--max_length', '2200', '--draft_weight', '0.25', '--export_species_fasta',
                                       '--merge_gtdb_suffixes', '--cross_genus_rule', 'remove'])]:
        result = subprocess.run([sys.executable, os.path.join(BIN, 'build_gtdb_db.py'), '--ssu', 'ssu.fna'] + opts,
                                cwd=tmp_path, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        outputs[name] = {f.name: f.read_text() for f in sorted((tmp_path / name).iterdir())}
    assert outputs['dash'] == outputs['underscore']
    # --min_length 1000 drops Beta one's 950 bp sequence; merging the suffix puts both others under Alpha one
    allele_headers = [line for line in outputs['dash']['alleles.fasta'].splitlines() if line.startswith('>')]
    assert allele_headers == ['>allele_1', '>allele_2']
    headers = [line for line in outputs['dash']['species_taxid.fasta'].splitlines() if line.startswith('>')]
    assert len(headers) == 2 and len({h.split(':')[0] for h in headers}) == 1
    assert 'Alpha one' in outputs['dash']['merged_species.tsv']
