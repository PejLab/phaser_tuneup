"""Unit tests for phaser.py internals."""

import collections
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "phaser"))

import phaser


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
