#!/usr/bin/env python3
"""
Turn the VEP-annotated VCF + per-base depth into a compact, human-readable
report: summary metrics (Markdown), an annotated variant table, a ClinVar
table, and four figures (coverage, variant classes, consequences, benchmark).
"""
import argparse
import gzip
import os
import re
from collections import Counter

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

PALETTE = ["#2a6f97", "#e07a5f", "#81b29a", "#f2cc8f", "#6d597a", "#3d405b"]
IMPACT_ORDER = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
COLUMNS = ["CHROM", "POS", "REF", "ALT", "QUAL", "GT", "DP", "GQ", "TYPE", "INDEL_LEN", "ZYGOSITY",
           "Consequence", "IMPACT", "SYMBOL", "BIOTYPE", "EXON", "HGVSc", "HGVSp",
           "ClinVar_ID", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN"]


# ----------------------------------------------------------------------------- parsing
def parse_vcf(path):
    csq_fields, rows = [], []
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = re.search(r"Format: ([^\"]+)", line).group(1).split("|")
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            fmt = dict(zip(f[8].split(":"), f[9].split(":"))) if len(f) > 9 else {}
            rec = {
                "CHROM": f[0], "POS": int(f[1]), "REF": f[3], "ALT": f[4],
                "QUAL": float(f[5]) if f[5] != "." else None,
                "GT": fmt.get("GT", "."),
                "DP": int(fmt["DP"]) if fmt.get("DP", ".") not in (".", "") else None,
                "GQ": int(fmt["GQ"]) if fmt.get("GQ", ".") not in (".", "") else None,
            }
            ref, alt = rec["REF"], rec["ALT"]
            if len(ref) == 1 and len(alt) == 1:
                rec["TYPE"] = "SNV"
            elif len(ref) < len(alt):
                rec["TYPE"] = "Insertion"
            elif len(ref) > len(alt):
                rec["TYPE"] = "Deletion"
            else:
                rec["TYPE"] = "MNV"
            rec["INDEL_LEN"] = len(alt) - len(ref)
            gt = rec["GT"].replace("|", "/")
            rec["ZYGOSITY"] = "hom-alt" if gt in ("1/1",) else ("het" if "1" in gt else "other")

            # first (picked) consequence block for this allele
            csq = {}
            if "CSQ" in info and csq_fields:
                csq = dict(zip(csq_fields, info["CSQ"].split(",")[0].split("|")))
            rec["Consequence"] = csq.get("Consequence", "") or "intergenic_variant"
            rec["IMPACT"] = csq.get("IMPACT", "") or "MODIFIER"
            rec["SYMBOL"] = csq.get("SYMBOL", "")
            rec["BIOTYPE"] = csq.get("BIOTYPE", "")
            rec["EXON"] = csq.get("EXON", "")
            rec["HGVSc"] = csq.get("HGVSc", "")
            rec["HGVSp"] = csq.get("HGVSp", "")
            rec["ClinVar_ID"] = csq.get("ClinVar", "")
            rec["ClinVar_CLNSIG"] = csq.get("ClinVar_CLNSIG", "")
            rec["ClinVar_CLNREVSTAT"] = csq.get("ClinVar_CLNREVSTAT", "")
            rec["ClinVar_CLNDN"] = csq.get("ClinVar_CLNDN", "")
            rows.append(rec)
    return pd.DataFrame(rows, columns=COLUMNS)


def read_depth(path):
    d = pd.read_csv(path, sep="\t", header=None, names=["chrom", "pos", "depth"],
                    compression="gzip" if path.endswith(".gz") else None)
    return d


# ----------------------------------------------------------------------------- figures
def style(ax, title, xlabel=None, ylabel=None):
    ax.set_title(title, fontsize=11, loc="left", fontweight="bold")
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def plot_coverage(depth, out):
    fig, ax = plt.subplots(figsize=(10, 3.2))
    bin_size = max(100, int(len(depth) / 1500))
    b = depth.groupby(depth["pos"] // bin_size * bin_size)["depth"].mean()
    ax.fill_between(b.index / 1e6, b.values, color=PALETTE[0], alpha=0.85, linewidth=0)
    ax.axhline(depth["depth"].median(), color=PALETTE[1], ls="--", lw=1,
               label=f"median {depth['depth'].median():.0f}x")
    ax.axhline(20, color="grey", ls=":", lw=1, label="20x")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    style(ax, f"Read depth across target ({bin_size} bp bins, MAPQ>=20)",
          f"{depth['chrom'].iloc[0]} position (Mb)", "mean depth")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_variant_classes(df, out):
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
    counts = df["TYPE"].value_counts().reindex(["SNV", "Insertion", "Deletion", "MNV"]).dropna()
    axes[0].bar(counts.index, counts.values, color=PALETTE[:len(counts)])
    for i, v in enumerate(counts.values):
        axes[0].text(i, v, f"{int(v):,}", ha="center", va="bottom", fontsize=9)
    style(axes[0], "PASS variants by class", None, "count")

    indels = df.loc[df["TYPE"].isin(["Insertion", "Deletion"]), "INDEL_LEN"].clip(-20, 20)
    if len(indels):
        axes[1].hist(indels, bins=range(-20, 22), color=PALETTE[2], edgecolor="white")
    style(axes[1], "Indel length (clipped at +/-20 bp)", "length (bp, - = deletion)", "count")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_consequences(df, out):
    cons = Counter()
    for c in df["Consequence"]:
        cons[c.split("&")[0]] += 1
    s = pd.Series(cons, dtype=int).sort_values()
    if s.empty:
        s = pd.Series({"no variants": 0})
    fig, ax = plt.subplots(figsize=(8, max(2.5, 0.32 * len(s) + 1)))
    ax.barh([x.replace("_", " ") for x in s.index], s.values, color=PALETTE[0])
    for i, v in enumerate(s.values):
        ax.text(v, i, f" {v:,}", va="center", fontsize=8)
    if s.max() > 0:
        ax.set_xscale("log")
    style(ax, "Most severe predicted consequence (VEP, picked transcript)", "variants (log scale)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_benchmark(bm, out):
    sub = bm[bm["type"].isin(["SNV", "INDEL"])].set_index("type")
    metrics = ["precision", "recall", "F1"]
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    w = 0.25
    for i, m in enumerate(metrics):
        xs = [j + (i - 1) * w for j in range(len(sub))]
        ax.bar(xs, sub[m], width=w, color=PALETTE[i], label=m)
        for x, v in zip(xs, sub[m]):
            ax.text(x, v + 0.005, f"{v:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels([f"{t}\n(truth n={int(sub.loc[t, 'truth_total']):,})" for t in sub.index])
    lo = max(0.0, min(sub[metrics].min().min() - 0.08, 0.9))
    ax.set_ylim(lo, 1.02)
    ax.legend(frameon=False, ncol=3, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    style(ax, "Benchmark vs GIAB HG001 v4.2.1 (high-confidence regions)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------- report
def titv(df):
    snv = df[df["TYPE"] == "SNV"]
    ts = sum((r, a) in TRANSITIONS for r, a in zip(snv["REF"], snv["ALT"]))
    tv = len(snv) - ts
    return ts / tv if tv else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--depth", required=True)
    ap.add_argument("--benchmark")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--outprefix", required=True)
    a = ap.parse_args()
    p = a.outprefix

    df = parse_vcf(a.vcf)
    depth = read_depth(a.depth)

    plot_coverage(depth, f"{p}_coverage.png")
    plot_variant_classes(df, f"{p}_variant_classes.png")
    plot_consequences(df, f"{p}_consequences.png")

    bm = None
    if a.benchmark and os.path.exists(a.benchmark) and os.path.getsize(a.benchmark) > 0:
        bm = pd.read_csv(a.benchmark, sep="\t")
        plot_benchmark(bm, f"{p}_benchmark.png")

    cols = ["CHROM", "POS", "REF", "ALT", "TYPE", "GT", "ZYGOSITY", "QUAL", "DP", "GQ",
            "SYMBOL", "Consequence", "IMPACT", "BIOTYPE", "EXON", "HGVSc", "HGVSp",
            "ClinVar_ID", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN"]
    df[cols].to_csv(f"{p}_annotated_variants.tsv", sep="\t", index=False)

    clin = df[df["ClinVar_CLNSIG"] != ""][cols]
    clin.to_csv(f"{p}_clinvar_matches.tsv", sep="\t", index=False)

    coding = df[df["IMPACT"].isin(["HIGH", "MODERATE"])][cols]
    coding.to_csv(f"{p}_high_moderate_impact.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- markdown
    n = len(df)
    hom = (df["ZYGOSITY"] == "hom-alt").sum()
    het = (df["ZYGOSITY"] == "het").sum()
    L = []
    L.append(f"# Variant calling summary: {a.sample}\n")
    L.append("## Coverage\n")
    L.append("| metric | value |\n|---|---|")
    L.append(f"| bases evaluated | {len(depth):,} |")
    L.append(f"| mean depth | {depth['depth'].mean():.1f}x |")
    L.append(f"| median depth | {depth['depth'].median():.0f}x |")
    L.append(f"| bases >= 10x | {(depth['depth'] >= 10).mean() * 100:.2f}% |")
    L.append(f"| bases >= 20x | {(depth['depth'] >= 20).mean() * 100:.2f}% |")
    L.append("\n## PASS variants\n")
    L.append("| metric | value |\n|---|---|")
    L.append(f"| total | {n:,} |")
    for t in ["SNV", "Insertion", "Deletion", "MNV"]:
        c = (df["TYPE"] == t).sum()
        if c:
            L.append(f"| {t} | {c:,} |")
    L.append(f"| Ts/Tv (SNVs) | {titv(df):.2f} |")
    L.append(f"| het / hom-alt | {het:,} / {hom:,} ({het / max(hom, 1):.2f}) |")
    L.append(f"| genes hit | {df.loc[df['SYMBOL'] != '', 'SYMBOL'].nunique():,} |")

    L.append("\n## Predicted impact (VEP)\n")
    L.append("| impact | variants |\n|---|---|")
    for imp in IMPACT_ORDER:
        L.append(f"| {imp} | {(df['IMPACT'] == imp).sum():,} |")

    if len(coding):
        L.append("\n## HIGH / MODERATE impact variants\n")
        L.append("| gene | HGVSc | HGVSp | consequence | GT | ClinVar |\n|---|---|---|---|---|---|")
        for _, r in coding.sort_values(["SYMBOL", "POS"]).iterrows():
            hgvsc = r["HGVSc"].split(":")[-1] if r["HGVSc"] else ""
            hgvsp = (r["HGVSp"].split(":")[-1] if r["HGVSp"] else "").replace("%3D", "=")
            L.append(f"| {r['SYMBOL']} | {hgvsc} | {hgvsp} | {r['Consequence'].replace('&', ', ')} "
                     f"| {r['GT']} | {r['ClinVar_CLNSIG'].replace('_', ' ') or '-'} |")

    if len(clin):
        L.append("\n## ClinVar significance of matched variants\n")
        L.append("| ClinVar significance | variants |\n|---|---|")
        for sig, c in clin["ClinVar_CLNSIG"].value_counts().items():
            L.append(f"| {sig.replace('_', ' ')} | {c:,} |")

    if bm is not None:
        L.append("\n## Benchmark vs GIAB truth set\n")
        L.append("| type | truth | TP | FP | FN | precision | recall | F1 | GT concordance |")
        L.append("|---|---|---|---|---|---|---|---|---|")
        for _, r in bm.iterrows():
            L.append(f"| {r['type']} | {r['truth_total']:,} | {r['TP']:,} | {r['FP']:,} | {r['FN']:,} | "
                     f"{r['precision']:.4f} | {r['recall']:.4f} | {r['F1']:.4f} | {r['genotype_concordance']:.4f} |")
        L.append(f"\nEvaluated over {int(bm['eval_bp'].iloc[0]):,} bp of GIAB high-confidence sequence.")

    with open(f"{p}_summary.md", "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
