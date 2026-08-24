"""Unit tests for phaser.py internals."""

import collections
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "phaser"))

import phaser


class TestVectorizedConnectionPvalues:
    def scalar_reference(self, c_supporting, c_total, noise_e):
        # branch logic exactly as test_variant_connection historically computed it
        from scipy.stats import binom
        import math
        if c_supporting == 0:
            return 0
        elif c_total - c_supporting > 0:
            return binom.cdf(c_supporting, c_total, 1 - ((6 * noise_e) + (10 * math.pow(noise_e, 2))))
        else:
            return 1

    def test_matches_scalar_reference_bitwise_and_in_str_form(self):
        noise_e = 0.003172
        supporting = [0, 5, 10, 3, 1, 250, 7, 0, 9999]
        total =      [4, 5, 12, 9, 1, 260, 7, 0, 10000]
        got = phaser.compute_conflicting_config_pvalues(supporting, total, noise_e)
        want = [self.scalar_reference(s, t, noise_e) for s, t in zip(supporting, total)]
        assert list(got) == want
        # output files are written via str(); formatting must be identical too
        assert [str(x) for x in got] == [str(x) for x in want]

    def test_empty_input(self):
        assert list(phaser.compute_conflicting_config_pvalues([], [], 0.01)) == []


class TestMergeReadVars:
    def test_new_chrom_and_reads_are_added(self):
        read_vars = collections.OrderedDict()
        phaser.merge_read_vars(read_vars, "chr1", {"readA": ["var1"], "readB": ["var2"]})
        assert read_vars == {"chr1": {"readA": ["var1"], "readB": ["var2"]}}

    def test_existing_read_extends_variant_list(self):
        # A read seen in two pool outputs for the same chromosome (e.g. two BAMs)
        # must accumulate variants from both, not keep only the last output's list.
        read_vars = collections.OrderedDict()
        phaser.merge_read_vars(read_vars, "chr1", {"readA": ["var1"]})
        phaser.merge_read_vars(read_vars, "chr1", {"readA": ["var2"], "readB": ["var3"]})
        assert read_vars["chr1"]["readA"] == ["var1", "var2"]
        assert read_vars["chr1"]["readB"] == ["var3"]
