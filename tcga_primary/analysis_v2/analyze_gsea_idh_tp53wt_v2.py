"""Genome-wide IDH effect (TCGA, TP53-wt) -> preranked GSEA. v2.

Same statistics as the original: adjusted OLS with HC3 standard errors on every
expressed gene, the IDH t-statistic as the ranking metric, Hallmark + the two
pre-specified p53 sets, 5000 permutations, seed 7.

THREE CHANGES, ALL OF THEM NECESSARY
------------------------------------
1. SAMPLE IDENTIFIERS ARE NORMALISED ON BOTH SIDES.
   The original matched with `i in R.columns`, an exact string comparison.
   tcga_p53_idh_table_with_clinical.csv is indexed `TCGA.02.0047` (dots), while
   the UCSC Xena matrix is columned `TCGA-02-0047-01` (dashes, plus a
   sample-type suffix). Those never match, so the overlap is zero and the run
   either crashes or silently analyses nothing. Both sides are now reduced to
   the 12-character patient stem, and the expression matrix is filtered to
   primary tumours ('-01') first, as the contract requires.

2. THE PRE-SPECIFIED GENE SETS ARE LOADED FROM gene_sets_v2.json, not typed in.
   Typed copies drift from the contract. The contract hash is printed so this
   run can be checked against Track A and Track B.

3. THE OVERLAP IS REPORTED LOUDLY AND THE RUN STOPS IF IT IS TOO SMALL,
   so a identifier mismatch can never be mistaken for a biological result.

A NOTE ON THE MODEL. The covariates here are IDH + GBM-vs-LGG + age + sex +
proliferation + neuronal. The v2 contract specifies *grade*, not GBM-vs-LGG,
but the clinical table carries only the binary. They are close but not
identical, so say which was used rather than implying the contract's model.

SLC7A11 is deliberately absent from the metabolic set below. GSEA has no way to
carry a per-gene sign, and p53 represses SLC7A11, so including it would put a
gene that moves the other way into a set scored as if it moved with the rest.

USAGE
-----
  python3 analyze_gsea_idh_tp53wt_v2.py \\
      --expression TCGA.GBMLGG.sampleMap_HiSeqV2 \\
      --table      matrices/tcga_p53_idh_table_with_clinical.csv \\
      --genes      milestone2/gene_sets_v2.json \\
      --gmt        resources/h.all.v7.0.symbols.gmt \\
      --outdir     matrices

Needs: pip3 install gseapy
"""

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def patient_stem(ids):
    """TCGA.02.0047 or TCGA-02-0047-01 -> TCGA-02-0047."""
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", s, re.I)
        out.append(m.group(1).upper() if m else s.upper())
    return out


def sample_type(ids):
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(\d{2})", s, re.I)
        out.append(m.group(1) if m else None)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expression", required=True,
                    help="genes x samples log2 expression (Xena HiSeqV2 or RSEM log2)")
    ap.add_argument("--table", required=True,
                    help="tcga_p53_idh_table_with_clinical.csv")
    ap.add_argument("--genes", required=True, help="gene_sets_v2.json")
    ap.add_argument("--gmt", required=True, help="h.all.v7.0.symbols.gmt")
    ap.add_argument("--outdir", default="matrices")
    ap.add_argument("--permutations", type=int, default=5000)
    ap.add_argument("--keep-nonprimary", action="store_true")
    args = ap.parse_args()

    import gseapy as gp

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    contract = json.loads(Path(args.genes).read_text())
    chash = hashlib.sha256(
        json.dumps(contract, indent=2, sort_keys=True).encode()).hexdigest()[:12]
    print("=" * 70)
    print("  GSEA - genome-wide IDH effect, TCGA, TP53-wild-type")
    print(f"  CONTRACT HASH: {chash}")
    print("  Must match Track A and Track B before any result is reported.")
    print("=" * 70)

    # ---- expression -------------------------------------------------
    R = pd.read_csv(args.expression, sep="\t", index_col=0, low_memory=False)
    print(f"\nexpression: {R.shape[0]} genes x {R.shape[1]} columns")
    codes = sample_type(R.columns)
    if not args.keep_nonprimary and any(c is not None for c in codes):
        keep = [c is None or c == "01" for c in codes]
        print(f"  primary tumours only: dropped {sum(not k for k in keep)} "
              f"non-'-01' columns")
        R = R.loc[:, keep]
    R.columns = patient_stem(R.columns)
    R = R.loc[:, ~R.columns.duplicated()]
    R.index = [str(i).split("|")[0].strip() for i in R.index]

    # ---- clinical table ----------------------------------------------
    D = pd.read_csv(args.table, index_col=0)
    D.index = patient_stem(D.index)
    D = D[~D.index.duplicated()]
    print(f"table: {D.shape[0]} tumours x {D.shape[1]} fields")

    ids = [i for i in D.index if i in R.columns]
    print(f"\nIDENTIFIER OVERLAP: {len(ids)} tumours in both files")
    if len(ids) < 50:
        print("\nFATAL: too few identifiers matched. This is almost always a")
        print("format mismatch, not a real shortage of data. Examples:")
        print(f"  table   : {list(D.index[:3])}")
        print(f"  matrix  : {list(R.columns[:3])}")
        return 2

    D = D.loc[ids]
    R = R[ids].apply(pd.to_numeric, errors="coerce")

    def z(g):
        v = R.loc[g].astype(float)
        return (v - v.mean()) / v.std()

    def sc(gs):
        present = [g for g in gs if g in R.index]
        return pd.concat([z(g) for g in present], axis=1).mean(1)

    sets = contract["sets"]
    D["pro"] = sc(list(sets["proliferation"]["genes"]))
    D["neu"] = sc(list(sets["neuronal"]["genes"]))

    wt = D[~D.tp53.astype(bool)].dropna(subset=["age", "male", "gbm"]).copy()
    print(f"\nTP53-wild-type n = {len(wt)}, IDH-mutant = {int(wt.idh.sum())}")
    if int(wt.idh.sum()) < int(contract.get("min_idh_mutant", 5)):
        print("FATAL: below the contract's IDH-mutant floor.")
        return 2
    print("covariates: IDH + GBM-vs-LGG + age + sex + proliferation + neuronal")
    print("  (the contract names grade; this table carries only GBM-vs-LGG)")

    # ---- genome-wide adjusted IDH effect, HC3 -------------------------
    X = np.column_stack([np.ones(len(wt)), wt.idh.astype(float), wt.gbm,
                         wt.age, wt.male, wt.pro, wt.neu])
    Y = R[wt.index].T.values
    keep = ((np.nanstd(Y, 0) > 0.1) & (np.isnan(Y).sum(0) == 0)
            & (np.nanmean(Y, 0) > 1))
    Y = Y[:, keep]
    genes = pd.Index(R.index)[keep]
    print(f"genes tested: {len(genes)} (expressed and non-constant)")

    Yz = (Y - Y.mean(0)) / Y.std(0, ddof=1)
    XtXi = np.linalg.inv(X.T @ X)
    A = XtXi @ X.T
    B = A @ Yz
    E = Yz - X @ B
    h = np.einsum("ij,ji->i", X, A)
    a = A[1]
    var = ((a[:, None] ** 2) * (E ** 2) / (1 - h[:, None]) ** 2).sum(0)
    t = B[1] / np.sqrt(var)

    res = pd.DataFrame({"gene": [str(g).split("|")[0] for g in genes],
                        "beta": B[1], "t": t}).drop_duplicates("gene")
    res = res[~res.gene.str.match(r"^\?|^$")].sort_values("t")
    res.to_csv(out / "genomewide_idh_effect_tp53wt.csv", index=False)
    print(f"\nwrote {out / 'genomewide_idh_effect_tp53wt.csv'}")
    print("  most negative:", list(res.gene.head(8)))
    print("  most positive:", list(res.gene.tail(8))[::-1])

    # ---- preranked GSEA ------------------------------------------------
    custom = {
        "P53_CANONICAL_PRESPEC": list(sets["canonical"]["genes"]),
        "P53_METABOLIC_PRESPEC_INDUCED":
            [g for g, s in sets["metabolic"]["genes"].items() if s == 1]
            + contract.get("gene_aliases", {}).get("TIGAR", []),
    }
    print(f"\npre-specified sets from the contract:")
    for k, v in custom.items():
        print(f"  {k}: {v}")

    if Path(args.gmt).exists():
        gmt = gp.read_gmt(args.gmt)
        print(f"\ngene sets: {len(gmt)} from {args.gmt}")
    else:
        # Not a file - treat it as an Enrichr library name and fetch it.
        # NOTE: Enrichr's 'MSigDB_Hallmark_2020' is NOT h.all.v7.0. The sets
        # differ slightly, so results will not match a v7.0 run exactly. Say
        # which was used.
        print(f"\n'{args.gmt}' is not a file - fetching it from Enrichr as a "
              f"library name.")
        gmt = gp.get_library(name=args.gmt, organism="Human")
        print(f"gene sets: {len(gmt)} fetched from Enrichr ({args.gmt})")
        print("  WARNING: an Enrichr library is not h.all.v7.0. Record which")
        print("  version this run used - the two are not interchangeable.")
    gmt.update(custom)
    rnk = res.set_index("gene")["t"]
    pre = gp.prerank(rnk=rnk, gene_sets=gmt, min_size=1, max_size=1000,
                     permutation_num=args.permutations, seed=7, threads=1,
                     outdir=None, verbose=False)
    T = pre.res2d.copy()
    T["NES"] = T["NES"].astype(float)
    T["FDR q-val"] = T["FDR q-val"].astype(float)
    T = T.sort_values("NES")
    T.to_csv(out / "gsea_hallmark_idh_tp53wt.csv", index=False)
    print()
    print(T[["Term", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]]
          .assign(Lead_genes=lambda d: d.Lead_genes.str.slice(0, 60))
          .to_string(index=False))
    print(f"\nwrote {out / 'gsea_hallmark_idh_tp53wt.csv'}")

    for term in custom:
        row = T[T.Term == term]
        if len(row):
            r = row.iloc[0]
            print(f"\n{term}: NES {r['NES']:+.2f}, FDR q = {r['FDR q-val']:.3g}")
    print("\nThe two pre-specified sets are the comparison that matters. GSEA")
    print("cannot carry SLC7A11's negative sign, so the metabolic set here is")
    print("the induced genes only - it is NOT the contract's metabolic module.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
