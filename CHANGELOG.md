# Changelog (Beta)

## 2026-08-24 - correctness test harness + targeted speedups

- Added `tests/`: deterministic synthetic BAM/VCF fixture, unit tests, and a
  golden output-parity harness pinning byte-identical outputs across six option
  scenarios (`pytest tests/`; regenerate goldens only from a verified-good tree
  with `python tests/test_parity.py --regenerate`).
- Fixed a latent bug in the read->variants merge across pool outputs (a stale
  loop variable caused overwrites instead of accumulation; single-BAM runs
  unaffected).
- Conflicting-configuration p-values are now computed in one vectorized
  `binom.cdf` call instead of per variant pair (bit-identical results).
- `write_vcf` uses a guarded fast path for unphased records that appends
  phaser tags without splitting/rejoining the sample column (byte-identical
  output; modest gain, bounded by per-line streaming cost).

## 2026-02-03 - phaser_fast_beta_20260203

- Default read-to-variant mapping now uses a fast BAM-stream SNP-only mapper (`phaser/call_read_variant_map_bam_fast.py`) when `--include_indels 0`.
- `--include_indels 1` uses a BAM-stream version of the legacy mapper (`phaser/call_read_variant_map_bam.py`).
- VCF writing path is now streaming (no intermediate uncompressed VCF), with reduced per-record parsing overhead.
- Shell-invoked paths are quoted to support directories with spaces/parentheses (common on macOS).
- `phaser_pop/phaser_expr_matrix.py` and `phaser_pop/phaser_cis_var.py` updated for Python 3 + shell-safe paths.
