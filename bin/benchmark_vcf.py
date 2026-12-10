#!/usr/bin/env python3
"""
Allele-level benchmark of a query VCF against a truth VCF (e.g. GIAB).

Both inputs must already be normalised the same way (bcftools norm -m -any -f ref)
and restricted to the evaluation BED. A call is a true positive when
CHROM/POS/REF/ALT match exactly; genotype concordance is then reported for TPs.

This mirrors the core numbers hap.py/vcfeval report (precision, recall, F1),
without haplotype-aware matching -- so complex indels represented differently
by caller and truth set can count as FP+FN. That makes the indel numbers a
slight *under*estimate of true performance.
"""
import argparse
import gzip
import sys


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def norm_gt(gt):
    alleles = gt.replace("|", "/").split("/")
    if any(a == "." for a in alleles):
        return None
    return "/".join(sorted(alleles, key=int))


def read_vcf(path):
    calls = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3].upper(), f[4].upper()
            if alt in (".", "*"):
                continue
            gt = None
            if len(f) > 9:
                keys = f[8].split(":")
                vals = f[9].split(":")
                if "GT" in keys:
                    gt = norm_gt(vals[keys.index("GT")])
            vtype = "SNV" if len(ref) == 1 and len(alt) == 1 else "INDEL"
            calls[(chrom, pos, ref, alt)] = (vtype, gt)
    return calls


def bed_size(path):
    total = 0
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                f = line.split("\t")
                total += int(f[2]) - int(f[1])
    return total


def metrics(truth, query, vtype):
    t = {k for k, v in truth.items() if vtype == "ALL" or v[0] == vtype}
    q = {k for k, v in query.items() if vtype == "ALL" or v[0] == vtype}
    tp = t & q
    fp = q - t
    fn = t - q
    gt_match = sum(1 for k in tp if truth[k][1] is not None and truth[k][1] == query[k][1])
    prec = len(tp) / (len(tp) + len(fp)) if (tp or fp) else float("nan")
    rec = len(tp) / (len(tp) + len(fn)) if (tp or fn) else float("nan")
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else float("nan")
    gtc = gt_match / len(tp) if tp else float("nan")
    return {
        "type": vtype,
        "truth_total": len(t),
        "query_total": len(q),
        "TP": len(tp),
        "FP": len(fp),
        "FN": len(fn),
        "precision": round(prec, 4),
        "recall": round(rec, 4),
        "F1": round(f1, 4),
        "genotype_concordance": round(gtc, 4),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--bed", required=True, help="evaluation regions (only used for reporting size)")
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    truth = read_vcf(a.truth)
    query = read_vcf(a.query)
    size = bed_size(a.bed)

    rows = [metrics(truth, query, t) for t in ("SNV", "INDEL", "ALL")]
    cols = ["sample", "type", "truth_total", "query_total", "TP", "FP", "FN",
            "precision", "recall", "F1", "genotype_concordance", "eval_bp"]
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            r.update(sample=a.sample, eval_bp=size)
            out.write("\t".join(str(r[c]) for c in cols) + "\n")

    for r in rows:
        print(f"{r['type']:6s} TP={r['TP']:5d} FP={r['FP']:4d} FN={r['FN']:4d} "
              f"precision={r['precision']:.4f} recall={r['recall']:.4f} F1={r['F1']:.4f}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
