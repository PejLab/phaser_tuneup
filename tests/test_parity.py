"""End-to-end output-parity tests for phASER.

These are characterization tests: golden outputs are generated from a known-good
revision (tests/golden/, committed) and every change must reproduce them
byte-for-byte, modulo documented normalizations:

- *.haplotypic_counts.txt: the aReads/bReads read-index list columns are
  order-insensitive (documented in EXECUTIVE_SUMMARY.md), so they are sorted
  before comparison.
- *.vcf.gz is compared on decompressed content.

Run: pytest tests/test_parity.py -v
Regenerate goldens (only from a verified-good tree!):
    python tests/test_parity.py --regenerate
"""

import glob
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

import pytest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(TESTS_DIR)
GOLDEN_DIR = os.path.join(TESTS_DIR, "golden")
PHASER = os.path.join(ROOT, "phaser", "phaser.py")

# Option matrix: name -> extra phaser.py args.
SCENARIOS = {
    "default": [],
    "reint_off": ["--reintegrate_vcf", "0"],
    "prefilter_off": ["--prefilter_hets", "0"],
    "gw_phase_vcf_2": ["--gw_phase_vcf", "2", "--gw_phase_vcf_min_confidence", "0.9"],
    "maf_weighted": ["--gw_phase_method", "1", "--gw_af_field", "AF"],
    "unphased_off": ["--unphased_vars", "0"],
}

OUTPUT_SUFFIXES = [
    "allele_config.txt",
    "allelic_counts.txt",
    "variant_connections.txt",
    "haplotypes.txt",
    "haplotypic_counts.txt",
    "vcf.gz",
]


def build_fixture(dir_):
    subprocess.check_call([sys.executable, os.path.join(TESTS_DIR, "make_fixture.py"), dir_])
    return os.path.join(dir_, "fixture.vcf.gz"), os.path.join(dir_, "fixture.bam")


def run_phaser(vcf, bam, out_prefix, extra_args):
    cmd = [
        sys.executable, PHASER,
        "--vcf", vcf,
        "--bam", bam,
        "--sample", "TARGET",
        "--mapq", "20",
        "--baseq", "10",
        "--paired_end", "1",
        "--threads", "1",
        "--python_string", sys.executable,
        "--o", out_prefix,
    ] + extra_args
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = "0"  # phaser iterates sets; pin hash order for reproducibility
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if res.returncode != 0:
        raise AssertionError(
            "phaser.py failed (%d)\nSTDOUT:\n%s\nSTDERR:\n%s" % (res.returncode, res.stdout, res.stderr)
        )


# Files whose row order is documented as insignificant (see EXECUTIVE_SUMMARY.md);
# rows are sorted before comparison. Content of every row is still compared.
ROW_ORDER_INSENSITIVE = (
    "haplotypes.txt",
    "haplotypic_counts.txt",
    "variant_connections.txt",
    "allele_config.txt",
)


def normalize(path):
    """Return normalized text content of an output file for comparison."""
    if path.endswith(".vcf.gz"):
        with gzip.open(path, "rt") as fh:
            # ##bcftools_* header lines embed temp paths and timestamps
            return "".join(l for l in fh if not l.startswith("##bcftools_"))
    with open(path) as fh:
        text = fh.read()
    if path.endswith("haplotypic_counts.txt"):
        lines = text.rstrip("\n").split("\n")
        header = lines[0].split("\t")
        try:
            a_i, b_i = header.index("aReads"), header.index("bReads")
        except ValueError:
            return text
        out = [lines[0]]
        for line in lines[1:]:
            f = line.split("\t")
            for i in (a_i, b_i):
                if i < len(f):
                    f[i] = ",".join(sorted(f[i].split(",")))
            out.append("\t".join(f))
        text = "\n".join(out) + "\n"
    if path.endswith(ROW_ORDER_INSENSITIVE):
        lines = text.rstrip("\n").split("\n")
        text = "\n".join([lines[0]] + sorted(lines[1:])) + "\n"
    return text


def collect_outputs(prefix):
    found = {}
    for suffix in OUTPUT_SUFFIXES:
        path = prefix + "." + suffix
        if os.path.isfile(path):
            found[suffix] = path
    return found


@pytest.fixture(scope="session")
def fixture_data(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("fixture"))
    vcf, bam = build_fixture(d)
    return vcf, bam


@pytest.mark.parametrize("scenario", sorted(SCENARIOS))
def test_output_parity(fixture_data, tmp_path, scenario):
    vcf, bam = fixture_data
    golden = os.path.join(GOLDEN_DIR, scenario)
    assert os.path.isdir(golden), (
        "Golden outputs missing; generate them from a verified-good revision with "
        "'python tests/test_parity.py --regenerate'"
    )
    prefix = str(tmp_path / "out")
    run_phaser(vcf, bam, prefix, SCENARIOS[scenario])
    outputs = collect_outputs(prefix)
    golden_files = sorted(os.listdir(golden))
    assert sorted(outputs) == [g.replace("out.", "", 1) for g in golden_files], (
        "Output file set differs from golden set"
    )
    for suffix, path in sorted(outputs.items()):
        got = normalize(path)
        want = normalize(os.path.join(golden, "out." + suffix))
        assert got == want, "Mismatch vs golden for %s in scenario %s" % (suffix, scenario)


def regenerate():
    tmp = tempfile.mkdtemp(prefix="phaser_fixture_")
    vcf, bam = build_fixture(tmp)
    if os.path.isdir(GOLDEN_DIR):
        shutil.rmtree(GOLDEN_DIR)
    for scenario, extra in sorted(SCENARIOS.items()):
        outdir = os.path.join(GOLDEN_DIR, scenario)
        os.makedirs(outdir)
        prefix = os.path.join(outdir, "out")
        run_phaser(vcf, bam, prefix, extra)
        # drop non-deterministic / non-compared artifacts
        for path in glob.glob(prefix + "*"):
            suffix = os.path.basename(path).replace("out.", "", 1)
            if suffix not in OUTPUT_SUFFIXES:
                os.remove(path)
        print("regenerated golden:", scenario)
    shutil.rmtree(tmp)


if __name__ == "__main__":
    if "--regenerate" in sys.argv:
        regenerate()
    else:
        sys.exit(pytest.main([__file__, "-v"]))
