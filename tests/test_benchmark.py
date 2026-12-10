"""Unit tests for bin/benchmark_vcf.py (no bioinformatics tools needed)."""
import gzip
import importlib.util
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin"
spec = importlib.util.spec_from_file_location("benchmark_vcf", BIN / "benchmark_vcf.py")
bm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bm)

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def write_vcf(path, records):
    with gzip.open(path, "wt") as fh:
        fh.write(HEADER)
        for chrom, pos, ref, alt, gt in records:
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{gt}\n")


def test_norm_gt_unphases_and_sorts():
    assert bm.norm_gt("1|0") == "0/1"
    assert bm.norm_gt("0/1") == "0/1"
    assert bm.norm_gt("./1") is None


def test_metrics(tmp_path):
    truth = tmp_path / "t.vcf.gz"
    query = tmp_path / "q.vcf.gz"
    write_vcf(truth, [("c", 10, "A", "G", "0/1"),   # TP, GT match
                      ("c", 20, "C", "T", "1/1"),   # TP, GT mismatch
                      ("c", 30, "G", "GA", "0/1"),  # FN indel
                      ("c", 40, "T", "C", "0|1")])  # TP, phased in truth
    write_vcf(query, [("c", 10, "A", "G", "0/1"),
                      ("c", 20, "C", "T", "0/1"),
                      ("c", 40, "T", "C", "0/1"),
                      ("c", 50, "A", "T", "0/1")])  # FP
    t, q = bm.read_vcf(str(truth)), bm.read_vcf(str(query))

    snv = bm.metrics(t, q, "SNV")
    assert (snv["TP"], snv["FP"], snv["FN"]) == (3, 1, 0)
    assert snv["precision"] == 0.75 and snv["recall"] == 1.0
    assert abs(snv["genotype_concordance"] - 2 / 3) < 1e-3

    indel = bm.metrics(t, q, "INDEL")
    assert (indel["TP"], indel["FP"], indel["FN"]) == (0, 0, 1)
    assert indel["recall"] == 0.0


def test_bed_size(tmp_path):
    bed = tmp_path / "r.bed"
    bed.write_text("c\t0\t100\nc\t200\t250\n")
    assert bm.bed_size(str(bed)) == 150
