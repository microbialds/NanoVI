"""Unit tests for taxonomy utility functions (bin/taxonomy.py).

Covers lineage resolution, species-name unification, and rank collapse.
File I/O functions that require NCBI dump files are tested with temporary
files or skipped in favour of integration tests.
"""
import os
import sys
import tempfile

import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))
from taxonomy import (
    TAXONOMY_RANKS,
    collapse_rank,
    create_names_dict,
    create_nodes_dict,
    create_unique_seq_dict,
    get_species_tid,
    freq_to_lineage_df,
    lineage_dict_from_tid,
    species_row_keys,
    unify_species_abundance,
    validate_integer_tax_ids,
)


class TestLineageDictFromTid:
    def test_returns_tuple(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert isinstance(result, tuple)

    def test_length_equals_ranks_plus_taxid(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert len(result) == len(TAXONOMY_RANKS) + 1

    def test_species_name_in_result(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert 'Pseudomonas aeruginosa' in result

    def test_superkingdom_in_result(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert 'Bacteria' in result

    def test_genus_in_result(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert 'Pseudomonas' in result

    def test_taxid_is_first_element(self, mock_nodes_dict, mock_names_dict):
        result = lineage_dict_from_tid('287', mock_nodes_dict, mock_names_dict)
        assert result[0] == '287'

    def test_post2024_domain_rank_maps_to_superkingdom(self):
        # Post-2024 NCBI nodes.dmp uses rank 'domain' instead of 'superkingdom' for Bacteria/Archaea
        nodes = {
            '1': ('1', 'no rank'),
            '131567': ('1', 'no rank'),
            '2': ('131567', 'domain'),
            '1224': ('2', 'phylum'),
            '1236': ('1224', 'class'),
            '91347': ('1236', 'order'),
            '543': ('91347', 'family'),
            '561': ('543', 'genus'),
            '562': ('561', 'species'),
        }
        names = {
            '1': 'root',
            '131567': 'cellular organisms',
            '2': 'Bacteria',
            '1224': 'Pseudomonadota',
            '1236': 'Gammaproteobacteria',
            '91347': 'Enterobacterales',
            '543': 'Enterobacteriaceae',
            '561': 'Escherichia',
            '562': 'Escherichia coli',
        }
        result = lineage_dict_from_tid('562', nodes, names)
        assert result == (
            '562', 'Escherichia coli', 'Escherichia', 'Enterobacteriaceae',
            'Enterobacterales', 'Gammaproteobacteria', 'Pseudomonadota', 'Bacteria',
        )

    def test_superkingdom_not_overwritten_by_domain_when_present(self):
        nodes = {
            '1': ('1', 'no rank'),
            '2': ('1', 'domain'),
            '3': ('2', 'superkingdom'),
            '4': ('3', 'species'),
        }
        names = {'1': 'root', '2': 'Dom', '3': 'SuperK', '4': 'Alpha one'}
        result = lineage_dict_from_tid('4', nodes, names)
        assert result[-1] == 'SuperK'


class TestGetSpeciesTid:
    def test_species_taxid_returns_itself(self, mock_nodes_dict):
        result = get_species_tid('287', mock_nodes_dict)
        assert result == '287'

    def test_genus_taxid_returns_genus(self, mock_nodes_dict):
        result = get_species_tid('286', mock_nodes_dict)
        assert result == '286'

    def test_unknown_taxid_raises_value_error(self, mock_nodes_dict):
        with pytest.raises(ValueError, match="not found"):
            get_species_tid('99999', mock_nodes_dict)

    def test_root_self_loop_raises_instead_of_hanging(self, mock_nodes_dict):
        with pytest.raises(ValueError, match="no recognized taxonomic rank"):
            get_species_tid('1', mock_nodes_dict)

    def test_cellular_organisms_above_domain_raises_instead_of_hanging(self):
        nodes = {
            '1': ('1', 'no rank'),
            '131567': ('1', 'no rank'),
            '2': ('131567', 'domain'),
        }
        with pytest.raises(ValueError, match="no recognized taxonomic rank"):
            get_species_tid('131567', nodes)
        assert get_species_tid('2', nodes) == '2'

    def test_unmapped_parent_raises_value_error(self):
        nodes = {'500': ('99999', 'strain')}
        with pytest.raises(ValueError, match="not found"):
            get_species_tid('500', nodes)

    def test_cycle_in_nodes_raises_value_error(self):
        nodes = {'10': ('20', 'no rank'), '20': ('10', 'clade')}
        with pytest.raises(ValueError, match="no recognized taxonomic rank"):
            get_species_tid('10', nodes)


class TestNodesNamesAndUniqueSeqs:
    def test_create_nodes_and_names_dict_read_full_13_col_ncbi_format(self, tmp_path):
        nodes_dmp = tmp_path / 'nodes.dmp'
        names_dmp = tmp_path / 'names.dmp'
        extra = '\t|\t'.join([''] * 10)
        nodes_dmp.write_text(
            f'1\t|\t1\t|\tno rank\t|\t{extra}\t|\n'
            f'2\t|\t1\t|\tdomain\t|\t{extra}\t|\n'
            f'562\t|\t2\t|\tspecies\t|\t{extra}\t|\n'
        )
        names_dmp.write_text(
            '1\t|\troot\t|\t\t|\tscientific name\t|\n'
            '2\t|\tBacteria\t|\t\t|\tscientific name\t|\n'
            '2\t|\teubacteria\t|\t\t|\tblast name\t|\n'
            '562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n'
        )
        nodes = create_nodes_dict(str(nodes_dmp))
        names = create_names_dict(str(names_dmp))
        assert nodes == {'1': ('1', 'no rank'), '2': ('1', 'domain'), '562': ('2', 'species')}
        assert names == {'1': 'root', '2': 'Bacteria', '562': 'Escherichia coli'}

    @pytest.mark.parametrize('bad', ['sp_001', '-1', '010', '12.5', '', ' 10'])
    def test_validate_integer_tax_ids_rejects_non_canonical_integers(self, bad):
        with pytest.raises(ValueError, match="Invalid tax_id"):
            validate_integer_tax_ids([bad])

    def test_validate_integer_tax_ids_accepts_canonical_integers(self):
        validate_integer_tax_ids(['0', '1', '287', '123456789'])

    def test_create_unique_seq_dict_normalizes_lowercase_and_revcomp(self, tmp_path):
        fasta = tmp_path / 'in.fa'
        # 'acgtgg' and 'ACGTGG' and revcomp('ACGTGG') = 'ccacgt' should all collapse into one uppercase key
        fasta.write_text('>s1 first\nacgtgg\n>s2 second\nACGTGG\n>s3 third\nccacgt\n')
        unique = create_unique_seq_dict(str(fasta), {'s1': '10', 's2': '10', 's3': '10'})
        assert len(unique) == 1
        seq_key = next(iter(unique))
        assert str(seq_key) == 'ACGTGG'
        assert len(unique[seq_key]['10']) == 3


class TestUnifySpeciesAbundance:
    def test_full_names_kept_by_default(self, abundance_df):
        # Species names are no longer cut to two words (F17)
        result = unify_species_abundance(abundance_df.copy())
        assert sorted(result['species']) == sorted(abundance_df['species'].unique())

    def test_strain_names_merged_at_two_words(self, abundance_df):
        result = unify_species_abundance(abundance_df.copy(), binomial=True)
        ecoli = result[result['species'] == 'Escherichia coli']
        assert len(ecoli) == 1

    def test_merged_abundance_is_sum_of_strains(self, abundance_df):
        result = unify_species_abundance(abundance_df.copy(), binomial=True)
        ecoli_abundance = result.loc[result['species'] == 'Escherichia coli', 'abundance'].iloc[0]
        assert abs(ecoli_abundance - 0.5) < 1e-9

    @pytest.mark.parametrize('name,expected', [
        ('Escherichia coli O157', 'Escherichia coli'),
        ('Escherichia coli', 'Escherichia coli'),
        ('Candidatus Pelagibacter ubique', 'Candidatus Pelagibacter ubique'),
        ('Candidatus Pelagibacter ubique HTCC1062', 'Candidatus Pelagibacter ubique'),
        ('Pseudomonas_E aeruginosa', 'Pseudomonas_E aeruginosa'),
    ])
    def test_binomial_name_keeps_candidatus_whole(self, name, expected):
        from taxonomy import binomial_name
        assert binomial_name(name) == expected

    def test_candidatus_species_stay_apart(self):
        df = pd.DataFrame({'species': ['Candidatus Pelagibacter ubique', 'Candidatus Pelagibacter bermudensis'],
                           'abundance': [0.6, 0.4]})
        result = unify_species_abundance(df, binomial=True)
        assert sorted(result['species']) == ['Candidatus Pelagibacter bermudensis', 'Candidatus Pelagibacter ubique']

    def test_unambiguous_species_unchanged(self, abundance_df):
        result = unify_species_abundance(abundance_df.copy())
        pa = result[result['species'] == 'Pseudomonas aeruginosa']
        assert len(pa) == 1
        assert abs(pa.iloc[0]['abundance'] - 0.5) < 1e-9

    def test_all_species_names_at_most_two_words(self, abundance_df):
        result = unify_species_abundance(abundance_df.copy(), binomial=True)
        for name in result['species']:
            assert len(str(name).split()) <= 2

    def test_raises_without_species_column(self):
        df = pd.DataFrame({'genus': ['Escherichia'], 'abundance': [1.0]})
        with pytest.raises(ValueError, match="species"):
            unify_species_abundance(df)

    def test_missing_higher_rank_filled_with_unknown(self):
        df = pd.DataFrame({'species': ['Escherichia coli'], 'abundance': [1.0]})
        result = unify_species_abundance(df)
        assert 'genus' in result.columns


class TestCollapseRank:
    def _write_tmp_tsv(self, df):
        f = tempfile.NamedTemporaryFile(suffix='.tsv', delete=False)
        df.to_csv(f.name, sep='\t', index=False)
        f.close()
        return f.name

    def test_collapse_to_genus_produces_file(self, abundance_df):
        tmp = self._write_tmp_tsv(abundance_df)
        out = tmp.replace('.tsv', '-genus.tsv')
        try:
            collapse_rank(tmp, 'genus')
            assert os.path.exists(out)
        finally:
            for p in [tmp, out]:
                if os.path.exists(p):
                    os.remove(p)

    def test_collapsed_genus_has_abundance_column(self, abundance_df):
        tmp = self._write_tmp_tsv(abundance_df)
        out = tmp.replace('.tsv', '-genus.tsv')
        try:
            collapse_rank(tmp, 'genus')
            result = pd.read_csv(out, sep='\t')
            assert 'abundance' in result.columns
        finally:
            for p in [tmp, out]:
                if os.path.exists(p):
                    os.remove(p)

    def test_invalid_rank_raises_value_error(self, abundance_df):
        tmp = self._write_tmp_tsv(abundance_df)
        try:
            with pytest.raises(ValueError, match="rank"):
                collapse_rank(tmp, 'domain')
        finally:
            os.remove(tmp)

    def test_collapse_reduces_row_count(self, abundance_df):
        # Two E.coli strains → after collapsing to genus, only one Escherichia row
        tmp = self._write_tmp_tsv(abundance_df)
        out = tmp.replace('.tsv', '-genus.tsv')
        try:
            collapse_rank(tmp, 'genus')
            result = pd.read_csv(out, sep='\t')
            n_escherichia = (result.index.get_level_values('genus') == 'Escherichia').sum() \
                if 'genus' in result.index.names \
                else (result.get('genus', pd.Series()) == 'Escherichia').sum()
            assert n_escherichia <= 1
        finally:
            for p in [tmp, out]:
                if os.path.exists(p):
                    os.remove(p)


# ─── species_row_keys (F46) ─────────────────────────────────────────────────

@pytest.mark.parametrize('binomial', [False, True])
def test_species_row_keys_partition_tax_ids_as_the_table_does(tmp_path, binomial):
    # 1 and 2 share name and lineage; 3 has 1's name in another genus; 4 is a strain
    # of 1 (merged only with binomial names); 5 has no species name; 6 is missing
    taxonomy = pd.DataFrame(
        [['1', 'Escherichia coli', 'Escherichia', 'Enterobacteriaceae'],
         ['2', 'Escherichia coli', 'Escherichia', 'Enterobacteriaceae'],
         ['3', 'Escherichia coli', 'Shigella', 'Enterobacteriaceae'],
         ['4', 'Escherichia coli O157', 'Escherichia', 'Enterobacteriaceae'],
         ['5', '', 'Escherichia', 'Enterobacteriaceae']],
        columns=['tax_id', 'species', 'genus', 'family']).set_index('tax_id')
    tax_ids = [1, 2, 3, 4, 5, 6]
    keys = species_row_keys(tax_ids, taxonomy, binomial)
    # Each tax ID's abundance is a distinct power of two, so a row's abundance names its tax IDs
    freq = {t: 2.0 ** -t for t in tax_ids}
    table = freq_to_lineage_df(freq, str(tmp_path / 'out'), taxonomy, 10, 0, binomial=binomial)
    rows = [frozenset(t for t in tax_ids if int(a * 2 ** 6) >> (6 - t) & 1)
            for a in table['abundance'][:-2]]
    by_key = {}
    for t, k in zip(tax_ids, keys):
        by_key.setdefault(k, set()).add(t)
    assert sorted(map(sorted, rows)) == sorted(map(sorted, by_key.values()))
    assert (keys[0] == keys[3]) == binomial and keys[0] == keys[1] and keys[0] != keys[2]


def test_species_row_keys_one_key_per_tax_id_with_a_repeated_tax_id():
    # A tax_id listed twice in taxonomy.tsv must not shift the keys of the tax IDs after it
    taxonomy = pd.DataFrame([['1', 'Alpha one', 'Alpha'], ['1', 'Alpha one', 'Alpha'], ['2', 'Beta two', 'Beta'],
                             ['3', 'Alpha one', 'Alpha']],
                            columns=['tax_id', 'species', 'genus']).set_index('tax_id')
    keys = species_row_keys([1, 2, 3], taxonomy)
    assert len(keys) == 3 and keys[0] == keys[2] != keys[1]


def test_repeated_tax_id_is_one_row_of_the_table(tmp_path, capsys):
    # A tax_id listed twice took one row per lineage, each with its full abundance (F46)
    taxonomy = pd.DataFrame([['1', 'Alpha one', 'Alpha'], ['1', 'Alpha two', 'Alpha'], ['2', 'Beta two', 'Beta']],
                            columns=['tax_id', 'species', 'genus']).set_index('tax_id')
    table = freq_to_lineage_df({1: 0.6, 2: 0.4}, str(tmp_path / 'out'), taxonomy, 100, 0, counts=True)
    taxa = table[~table['species'].isin(['Below detection', 'Unassigned'])]
    assert list(taxa['species']) == ['Alpha one', 'Beta two']
    assert taxa['abundance'].sum() == pytest.approx(1.0)
    assert list(taxa['estimated_counts']) == [60, 40]
    assert "tax_id 1 is listed more than once in taxonomy.tsv; using its first lineage" in capsys.readouterr().err
    keys = species_row_keys([1, 2], taxonomy)
    assert keys[0][0] == 'Alpha one'
