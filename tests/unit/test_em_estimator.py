"""Unit tests for the Emu-style EM estimator (bin/em_estimator.py, --estimator em).

Tests cover update_q_distribution, maximize_elbo, variational_inference and
variational_inference_iterations, and compare the EM and Bayesian VI estimates
on synthetic reads. The SAM-reading functions are tested in test_likelihood_io.py.
"""
import math
import sys
import os

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))
import numpy as np

from em_estimator import (
    read_summary,
    responsibilities,
    update_q_distribution,
    maximize_elbo,
    variational_inference,
    variational_inference_iterations,
)
import variational_inference_bayesian as vb

from .synthetic import synthetic_reads


class TestUpdateQDistribution:
    def test_returns_non_empty_dict(self, simple_log_p_rgs, uniform_freq):
        q_dist, _ = update_q_distribution(simple_log_p_rgs, uniform_freq)
        assert isinstance(q_dist, dict)
        assert len(q_dist) > 0

    def test_per_read_probabilities_sum_to_one(self, ambiguous_log_p_rgs, uniform_freq):
        q_dist, _ = update_q_distribution(ambiguous_log_p_rgs, uniform_freq)
        total = sum(
            q_dist[sp]['read1']
            for sp in q_dist
            if 'read1' in q_dist[sp]
        )
        assert abs(total - 1.0) < 1e-9

    def test_elbo_is_finite(self, simple_log_p_rgs, uniform_freq):
        _, elbo = update_q_distribution(simple_log_p_rgs, uniform_freq)
        assert math.isfinite(elbo)

    def test_species_absent_from_freq_excluded(self, simple_log_p_rgs):
        # Only species 1 in freq → read2 (mapped to species 2) should be excluded
        freq = {1: 1.0}
        q_dist, _ = update_q_distribution(simple_log_p_rgs, freq)
        assert 2 not in q_dist

    def test_zero_frequency_species_excluded(self, ambiguous_log_p_rgs):
        freq = {1: 1.0, 2: 0.0}
        q_dist, _ = update_q_distribution(ambiguous_log_p_rgs, freq)
        assert 2 not in q_dist


class TestMaximizeElbo:
    def test_frequencies_sum_to_one(self, simple_log_p_rgs, uniform_freq):
        q_dist, _ = update_q_distribution(simple_log_p_rgs, uniform_freq)
        freq = maximize_elbo(q_dist)
        assert abs(sum(freq.values()) - 1.0) < 1e-9

    def test_returns_dict(self, simple_log_p_rgs, uniform_freq):
        q_dist, _ = update_q_distribution(simple_log_p_rgs, uniform_freq)
        assert isinstance(maximize_elbo(q_dist), dict)

    def test_equal_assignment_gives_equal_freqs(self):
        q_dist = {1: {'read1': 0.5, 'read2': 0.5}, 2: {'read3': 0.5, 'read4': 0.5}}
        freq = maximize_elbo(q_dist)
        assert abs(freq[1] - freq[2]) < 1e-9

    def test_all_reads_to_one_species(self):
        q_dist = {1: {'read1': 1.0, 'read2': 1.0}}
        freq = maximize_elbo(q_dist)
        assert abs(freq[1] - 1.0) < 1e-9


class TestVariationalInference:
    def test_converges_without_error(self, simple_log_p_rgs, uniform_freq):
        freq, elbo = variational_inference(simple_log_p_rgs, uniform_freq)
        assert isinstance(freq, dict)
        assert math.isfinite(elbo)

    def test_output_frequencies_sum_to_one(self, simple_log_p_rgs, uniform_freq):
        freq, _ = variational_inference(simple_log_p_rgs, uniform_freq)
        assert abs(sum(freq.values()) - 1.0) < 1e-9

    def test_dominant_species_gets_higher_frequency(self, ambiguous_log_p_rgs):
        # read1 maps to species 1 with 9× higher probability → species 1 should dominate
        freq_init = {1: 0.5, 2: 0.5}
        freq, _ = variational_inference(ambiguous_log_p_rgs, freq_init)
        assert freq[1] > freq[2]

    def test_deterministic_with_fixed_input(self, simple_log_p_rgs, uniform_freq):
        freq_a, elbo_a = variational_inference(simple_log_p_rgs, uniform_freq)
        freq_b, elbo_b = variational_inference(simple_log_p_rgs, dict(uniform_freq))
        assert freq_a == freq_b
        assert elbo_a == elbo_b


class TestConvergedFrequencies:
    """The inner loop returns the frequencies of its last update, renormalised (F47)."""

    # 3,000 reads: species 3 (1 read, 3.3e-4) is pruned below 10/3,000. The pruned set
    # moves by less than the inner tolerance (5e-4) on its first update
    log_p = {f'a{i}': ([1], [math.log(0.9)]) for i in range(2000)}
    log_p.update({f'b{i}': ([2], [math.log(0.9)]) for i in range(984)})
    log_p.update({f'c{i}': ([4], [math.log(0.9)]) for i in range(15)})
    log_p['d0'] = ([3], [math.log(0.9)])

    def test_inner_loop_returns_the_update_when_it_converges(self):
        freq, _ = variational_inference(self.log_p, {1: 0.6667, 2: 0.328, 4: 0.005})
        assert sum(freq.values()) == pytest.approx(1.0, abs=1e-12)

    def test_pruned_frequencies_sum_to_one(self):
        freq_full, freq_thresh, _ = variational_inference_iterations(
            self.log_p, db_ids=[1, 2, 3, 4], lli_thresh=1e-4, input_threshold=0.001)
        assert 3 not in freq_full and freq_thresh is None
        assert sum(freq_full.values()) == pytest.approx(1.0, abs=1e-12)

    def test_refitted_frequencies_above_min_abundance_sum_to_one(self):
        # min_abundance 0.01 drops species 4 (15 reads, 0.005) after pruning
        freq_full, freq_thresh, _ = variational_inference_iterations(
            self.log_p, db_ids=[1, 2, 3, 4], lli_thresh=1e-4, input_threshold=0.01)
        assert set(freq_thresh) == {1, 2}
        assert sum(freq_full.values()) == pytest.approx(1.0, abs=1e-12)
        assert sum(freq_thresh.values()) == pytest.approx(1.0, abs=1e-12)


class TestVariationalInferenceIterations:
    def test_raises_on_empty_read_dict(self):
        with pytest.raises(ValueError, match="0 reads"):
            variational_inference_iterations(
                {}, db_ids=[1, 2], lli_thresh=1e-3, input_threshold=0.01
            )

    def test_returns_three_values(self, simple_log_p_rgs):
        result = variational_inference_iterations(
            simple_log_p_rgs, db_ids=[1, 2], lli_thresh=1e-3, input_threshold=0.001
        )
        assert len(result) == 3

    def test_freq_full_sums_to_one(self, simple_log_p_rgs):
        freq_full, _, _ = variational_inference_iterations(
            simple_log_p_rgs, db_ids=[1, 2], lli_thresh=1e-3, input_threshold=0.001
        )
        assert abs(sum(freq_full.values()) - 1.0) < 1e-6

    def test_threshold_removes_rare_species(self):
        # 200 reads for species 1, 1 read for species 2 → species 2 below threshold
        log_p = {f'read{i}': ([1], [math.log(0.95)]) for i in range(200)}
        log_p['read_rare'] = ([2], [math.log(0.05)])
        freq_full, freq_thresh, _ = variational_inference_iterations(
            log_p, db_ids=[1, 2], lli_thresh=1e-3, input_threshold=0.5
        )
        assert 1 in freq_full
        if freq_thresh is not None:
            assert 1 in freq_thresh

    def test_reads_of_pruned_species_are_below_detection(self):
        # 2,000 reads of species 1 and 5 reads that align only to species 2:
        # species 2 (5/2005) falls below the pruning threshold 10/2005
        log_p = {f'read{i}': ([1], [math.log(0.9)]) for i in range(2000)}
        log_p.update({f'rare{i}': ([2], [math.log(0.9)]) for i in range(5)})
        freq_full, freq_thresh, below = variational_inference_iterations(
            log_p, db_ids=[1, 2], lli_thresh=1e-4, input_threshold=0.001
        )
        assert 2 not in (freq_thresh or freq_full)
        assert below == 5

    def test_no_reads_below_detection_when_every_read_keeps_a_species(self, simple_log_p_rgs):
        _, _, below = variational_inference_iterations(
            simple_log_p_rgs, db_ids=[1, 2], lli_thresh=1e-3, input_threshold=0.001
        )
        assert below == 0

    def test_all_species_below_pruning_threshold_keeps_single_argmax_survivor(self):
        # 1,200 reads spread across 300 species (4 reads each, except species 77 with 5 reads):
        # every species is below 10/1201 (~0.0083), so EM keeps species 77 instead of pruning to {}
        log_p = {}
        for s in range(1, 301):
            n = 5 if s == 77 else 4
            for j in range(n):
                log_p[f'r_{s}_{j}'] = ([s], [-1.0])
        freq_full, freq_thresh, below = variational_inference_iterations(
            log_p, db_ids=list(range(1, 301)), lli_thresh=1e-4, input_threshold=0.001
        )
        assert freq_full == {77: pytest.approx(1.0)}
        assert freq_thresh is None
        assert below == len(log_p) - 5

    def test_min_abundance_above_all_species_returns_empty_dict_not_fallback(self):
        # 3 species at ~1/3 each, input_threshold=0.5 -> freq_set_thresh must be {}, never None/fallback
        log_p = {f'a{i}': ([1], [-1.0]) for i in range(10)}
        log_p.update({f'b{i}': ([2], [-1.0]) for i in range(10)})
        log_p.update({f'c{i}': ([3], [-1.0]) for i in range(10)})
        freq_full, freq_thresh, below = variational_inference_iterations(
            log_p, db_ids=[1, 2, 3], lli_thresh=1e-4, input_threshold=0.5
        )
        assert set(freq_full) == {1, 2, 3}
        assert freq_thresh == {}
        assert below == 30
        # Empty species set in responsibilities / read_summary does not crash with IndexError
        idx = np.zeros((30, 1), dtype=np.int32)
        logL = np.full((30, 1), -np.inf, dtype=np.float64)
        idx_rep, phi = responsibilities(idx, logL, [], [], [])
        assert np.all(idx_rep == -1) and np.all(phi == 0.0)
        assert read_summary(idx, logL, [], [], [], resp=(idx_rep, phi)) == {}

    def test_float64_elbo_jitter_tolerated_while_large_drop_raises(self, monkeypatch):
        import em_estimator
        calls = {'n': 0}
        real_update = em_estimator.update_q_distribution

        def jittered_update(lp, freq):
            q, _ = real_update(lp, freq)
            calls['n'] += 1
            # Outer check calls update_q_distribution on iterations 1 and 2 after inner loop
            # Give a tiny -1e-11 float64 jitter on the second outer evaluation
            return q, -10000.0 if calls['n'] <= 21 else -10000.0 - 1e-11

        log_p = {'r1': ([1, 2], [-1.0, -2.0]), 'r2': ([2, 1], [-1.0, -2.0])}
        # Force two outer iterations by returning distinct inner steps first
        outer_elbos = iter([-10000.0, -9999.0, -9999.0 - 1e-11])
        monkeypatch.setattr(em_estimator, 'variational_inference', lambda lp, f: (dict(f), -1.0))
        monkeypatch.setattr(em_estimator, 'update_q_distribution', lambda lp, f: ({}, next(outer_elbos)))
        freq_full, _, _ = variational_inference_iterations(log_p, [1, 2], lli_thresh=1e-4, input_threshold=0.001)
        assert set(freq_full) == {1, 2}

        bad_elbos = iter([-10000.0, -10005.0])
        monkeypatch.setattr(em_estimator, 'update_q_distribution', lambda lp, f: ({}, next(bad_elbos)))
        with pytest.raises(ValueError, match="ELBO decreased"):
            variational_inference_iterations(log_p, [1, 2], lli_thresh=1e-4, input_threshold=0.001)


class TestEmAgainstBayesianVi:
    """The two estimators differ only for species with a handful of expected
    reads (M1); on well-supported species they agree."""

    TRUTH = {1: 0.40, 2: 0.30, 3: 0.15, 4: 0.10, 5: 0.05}

    def test_estimates_agree_on_synthetic_reads(self, monkeypatch, capsys):
        monkeypatch.setattr(vb, 'stdout', sys.stdout)
        lp = synthetic_reads({s: int(p * 2000) for s, p in self.TRUTH.items()}, seed=5)
        em_full, em_thresh, em_below = variational_inference_iterations(
            lp, list(self.TRUTH), lli_thresh=1e-4, input_threshold=0.001)
        vb_full, vb_thresh, _, vb_below = vb.bayesian_vi_iterations(lp, list(self.TRUTH))
        em_freq = em_thresh or em_full
        vb_freq = vb_thresh or vb_full
        assert set(em_freq) == set(vb_freq) == set(self.TRUTH)
        for sid, p in self.TRUTH.items():
            assert em_freq[sid] == pytest.approx(p, abs=0.02)
            assert em_freq[sid] == pytest.approx(vb_freq[sid], abs=0.001)
        assert em_below == vb_below == 0


class TestReadSummary:
    """EM's read summary uses the responsibilities over every species that survived
    pruning, as the Bayesian VI's φ does (D27)."""

    # Read 0 ties species 10 and 30, read 1 aligns to 10 only, read 2 ties 10 and 20
    IDX = np.array([[0, 2], [0, 0], [0, 1]])
    LOGL = np.array([[-1.0, -1.0], [-1.0, -np.inf], [-1.0, -1.0]])
    SPECIES = [10, 20, 30]
    FREQ = [0.6, 0.3, 0.1]

    def test_responsibility_on_a_dropped_species_is_not_counted(self):
        # 30 is below the abundance threshold: read 0 counts 0.6/0.7 for 10, not 1
        summary = read_summary(self.IDX, self.LOGL, self.FREQ, self.SPECIES, [10, 20])
        assert set(summary) == {10, 20}
        assert summary[10]['expected_reads'] == pytest.approx(0.6 / 0.7 + 1 + 0.6 / 0.9)
        assert summary[20]['expected_reads'] == pytest.approx(0.3 / 0.9)
        # Read 0 is not shared among the reported species; read 2 is
        assert summary[10]['shared_reads'] == pytest.approx(0.6 / 0.9)
        assert 'alpha' not in summary[10]

    def test_all_species_reported(self):
        summary = read_summary(self.IDX, self.LOGL, self.FREQ, self.SPECIES, self.SPECIES)
        assert sum(v['expected_reads'] for v in summary.values()) == pytest.approx(3.0)
        assert summary[30]['expected_reads'] == pytest.approx(0.1 / 0.7)
