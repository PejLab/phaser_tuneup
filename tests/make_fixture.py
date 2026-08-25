"""Generate a deterministic synthetic BAM + VCF fixture for phASER parity tests.

The fixture is small but exercises the code paths that matter for output parity:
- phased and unphased het SNPs, hom-ref/hom-alt sites, multiallelic sites
- non-PASS variants, an indel (excluded by default settings)
- reads: proper pairs, duplicates, low MAPQ, low baseq at the SNP, spliced (N),
  insertions, soft clips, and reads carrying a third allele (noise)
- two chromosomes, two samples in the VCF (target sample is the second column)

Usage: python make_fixture.py <out_dir>
"""

import os
import subprocess
import sys

import pysam

CHROMS = [("chr20", 100000), ("chr21", 100000)]
READ_LEN = 60
HIGH_Q = 35
LOW_Q = 5


def build_vcf(out_dir):
    vcf_path = os.path.join(out_dir, "fixture.vcf")
    lines = []
    lines.append("##fileformat=VCFv4.2")
    for chrom, length in CHROMS:
        lines.append("##contig=<ID=%s,length=%d>" % (chrom, length))
    lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    lines.append('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">')
    lines.append('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">')
    lines.append('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">')
    lines.append('##FILTER=<ID=q10,Description="low qual">')
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOTHER\tTARGET")

    def rec(chrom, pos, rid, ref, alt, filt, info, fmt, other, target):
        lines.append("\t".join([chrom, str(pos), rid, ref, alt, "100", filt, info, fmt, other, target]))

    # chr20: a block of 4 phased hets covered by overlapping reads
    rec("chr20", 1001, "rs20a", "A", "G", "PASS", "AF=0.3", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    rec("chr20", 1031, "rs20b", "C", "T", "PASS", "AF=0.4", "GT:AD:DP", "0|0:9,0:9", "1|0:5,5:10")
    rec("chr20", 1061, "rs20c", "G", "A", "PASS", "AF=0.2", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    rec("chr20", 1091, "rs20d", "T", "C", "PASS", "AF=0.1", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    # unphased het, connected to nothing (singleton coverage)
    rec("chr20", 2001, "rs20e", "A", "C", "PASS", "AF=0.5", "GT:AD:DP", "0|0:9,0:9", "0/1:6,4:10")
    # multiallelic het (target carries alleles 1 and 2)
    rec("chr20", 2501, "rs20f", "A", "G,T", "PASS", "AF=0.2,0.1", "GT:AD:DP", "0|0:9,0,0:9", "1|2:0,5,5:10")
    # non-PASS het (filtered out by --pass_only 1 default)
    rec("chr20", 3001, "rs20g", "G", "C", "q10", "AF=0.3", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    # hom-ref and hom-alt sites (reintegration must carry these through)
    rec("chr20", 3501, "rs20h", "T", "A", "PASS", "AF=0.3", "GT:AD:DP", "0|1:5,5:10", "0|0:9,0:9")
    rec("chr20", 3521, "rs20i", "C", "G", "PASS", "AF=0.6", "GT:AD:DP", "0|0:9,0:9", "1|1:0,9:9")
    # hom with missing genotype styles
    rec("chr20", 3541, "rs20j", "A", "T", "PASS", "AF=0.1", "GT:AD:DP", "0|0:9,0:9", "./.:.:.")
    # indel het (excluded from phasing under --include_indels 0)
    rec("chr20", 4001, "rs20k", "AT", "A", "PASS", "AF=0.2", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    # het with no ID (rsid falls back to unique id) and shorter sample field than FORMAT
    rec("chr20", 4501, ".", "G", "T", "PASS", "AF=0.4", "GT:AD:DP", "0|0:9,0:9", "0/1")

    # chr21: a pair of phased hets plus an unphased het joined to them by reads,
    # with a hom site between them
    rec("chr21", 5001, "rs21a", "T", "G", "PASS", "AF=0.25", "GT:AD:DP", "0|0:9,0:9", "0|1:5,5:10")
    rec("chr21", 5015, "rs21h", "G", "A", "PASS", "AF=0.5", "GT:AD:DP", "0|1:5,5:10", "0|0:9,0:9")
    rec("chr21", 5031, "rs21b", "A", "C", "PASS", "AF=0.35", "GT:AD:DP", "0|0:9,0:9", "0/1:5,5:10")

    with open(vcf_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    subprocess.check_call("bgzip -f %s && tabix -f -p vcf %s.gz" % (vcf_path, vcf_path), shell=True)
    return vcf_path + ".gz"


class ReadBuilder(object):
    def __init__(self, header):
        self.header = header
        self.reads = []
        self.counter = 0

    def pair(self, chrom, name, pos1, seq1, pos2, seq2, cigar1=None, cigar2=None,
             mapq=60, dup=False, proper=True, quals1=None, quals2=None):
        tid = self.header.get_tid(chrom)
        r1 = pysam.AlignedSegment(self.header)
        r2 = pysam.AlignedSegment(self.header)
        for r, pos, seq, cigar, mate_pos, quals, is_r1 in (
            (r1, pos1, seq1, cigar1, pos2, quals1, True),
            (r2, pos2, seq2, cigar2, pos1, quals2, False),
        ):
            r.query_name = name
            r.query_sequence = seq
            r.reference_id = tid
            r.reference_start = pos
            r.mapping_quality = mapq
            r.cigartuples = cigar if cigar else [(0, len(seq))]
            r.next_reference_id = tid
            r.next_reference_start = mate_pos
            r.is_paired = True
            r.is_proper_pair = proper
            r.is_read1 = is_r1
            r.is_read2 = not is_r1
            r.is_reverse = not is_r1
            r.mate_is_reverse = is_r1
            r.is_duplicate = dup
            r.query_qualities = pysam.qualitystring_to_array(
                "".join(chr(q + 33) for q in (quals if quals else [HIGH_Q] * len(seq)))
            )
            tlen = (pos2 + len(seq2)) - pos1
            r.template_length = tlen if is_r1 else -tlen
            r.set_tag("AS", len(seq) - 2)
            self.reads.append(r)


def base_seq(length, fill="A"):
    return fill * length


def seq_with(offsets_bases, length, fill="A"):
    seq = list(fill * length)
    for off, b in offsets_bases.items():
        seq[off] = b
    return "".join(seq)


def build_bam(out_dir):
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": c, "LN": l} for c, l in CHROMS],
        }
    )
    rb = ReadBuilder(header)

    # --- chr20 block: hets at 0-based 1000(A/G),1030(C/T),1060(G/A),1090(T/C)
    # haplotype A carries ref at 1000, alt at 1030, ref at 1060, ref at 1090
    # (matches VCF phase for rs20a 0|1, rs20b 1|0, rs20c 0|1, rs20d 0|1 -> left column
    #  alleles A,T,G,T; right column G,C,A,C)
    hapA = {1000: "A", 1030: "T", 1060: "G", 1090: "T"}
    hapB = {1000: "G", 1030: "C", 1060: "A", 1090: "C"}
    for hap_i, hap in enumerate((hapA, hapB)):
        for k in range(5):
            # pairs tiled so mates jointly cover neighbouring SNPs
            start1 = 980 + 10 * k
            start2 = 1040 + 10 * k
            s1 = seq_with({p - start1: b for p, b in hap.items() if start1 <= p < start1 + READ_LEN}, READ_LEN)
            s2 = seq_with({p - start2: b for p, b in hap.items() if start2 <= p < start2 + READ_LEN}, READ_LEN)
            rb.pair("chr20", "blk20.h%d.%d" % (hap_i, k), start1, s1, start2, s2)

    # one noise read: third allele T at 1000 (matches neither ref A nor alt G)
    rb.pair("chr20", "noise20", 990, seq_with({10: "T"}, READ_LEN), 1200, base_seq(READ_LEN))
    # low-baseq at the SNP: allele masked to N and dropped
    lowq = [HIGH_Q] * READ_LEN
    lowq[10] = LOW_Q
    rb.pair("chr20", "lowq20", 990, seq_with({10: "G"}, READ_LEN), 1200, base_seq(READ_LEN), quals1=lowq)
    # duplicate and low-mapq reads covering the same SNP (excluded by flags/mapq)
    rb.pair("chr20", "dup20", 990, seq_with({10: "G"}, READ_LEN), 1200, base_seq(READ_LEN), dup=True)
    rb.pair("chr20", "badmapq20", 990, seq_with({10: "G"}, READ_LEN), 1200, base_seq(READ_LEN), mapq=5)
    rb.pair("chr20", "improper20", 990, seq_with({10: "G"}, READ_LEN), 1200, base_seq(READ_LEN), proper=False)

    # singleton coverage of unphased het at 0-based 2000 (A/C)
    for k in range(3):
        rb.pair("chr20", "sing20.%d" % k, 1980, seq_with({20: "A"}, READ_LEN), 2100, base_seq(READ_LEN))
    for k in range(2):
        rb.pair("chr20", "sing20c.%d" % k, 1980, seq_with({20: "C"}, READ_LEN), 2100, base_seq(READ_LEN))

    # multiallelic site 0-based 2500 (target 1|2 = G and T)
    for k in range(3):
        rb.pair("chr20", "multi20g.%d" % k, 2480, seq_with({20: "G"}, READ_LEN), 2600, base_seq(READ_LEN))
        rb.pair("chr20", "multi20t.%d" % k, 2480, seq_with({20: "T"}, READ_LEN), 2600, base_seq(READ_LEN))

    # spliced read across chr21 hets 0-based 5000(T/G) and 5030(A/C):
    # cigar 10M 20N 30M starting at 4995 -> covers 5000 in first segment, 5030 in second
    for hap_i, (b1, b2) in enumerate((("T", "A"), ("G", "C"))):
        for k in range(4):
            seq1 = seq_with({5: b1, 10 + (5030 - 5025): b2}, 40)
            r1cigar = [(0, 10), (3, 20), (0, 30)]
            # second-in-pair plain read also covering 5030
            seq2 = seq_with({10: b2}, READ_LEN)
            rb.pair("chr21", "spl21.h%d.%d" % (hap_i, k), 4995, seq1, 5020, seq2, cigar1=r1cigar)

    # read with an insertion just before chr21:5000 and a soft clip at the start
    ins_seq = "CC" + seq_with({8: "T"}, 38)  # 2S 6M 2I 30M starting 4992: covers 5000
    rb.pair(
        "chr21",
        "insclip21",
        4992,
        ins_seq,
        5100,
        base_seq(READ_LEN),
        cigar1=[(4, 2), (0, 6), (1, 2), (0, 30)],
    )

    bam_path = os.path.join(out_dir, "fixture.bam")
    rb.reads.sort(key=lambda r: (r.reference_id, r.reference_start))
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        for r in rb.reads:
            bam.write(r)
    pysam.index(bam_path)
    return bam_path


def main():
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    vcf = build_vcf(out_dir)
    bam = build_bam(out_dir)
    print(vcf)
    print(bam)


if __name__ == "__main__":
    main()
