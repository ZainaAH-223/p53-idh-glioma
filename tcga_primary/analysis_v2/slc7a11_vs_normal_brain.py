#!/usr/bin/env python3
"""
Is SLC7A11 genuinely LOW in IDH-mutant glioma, or just LESS ELEVATED than in
IDH-wild-type glioma?

WHY THIS EXISTS
---------------
Every comparison in the project so far has been tumour against tumour. The
finding "SLC7A11 is lower in IDH-mutant glioma" therefore says nothing about
where either group sits relative to normal brain: both could be far above it.

The literature disagrees about this, which is what makes it worth an hour.
Jiang et al. found SLC7A11 higher in tumour than in matched normal tissue in
about 70% of 20 cases (colon, liver, kidney - no brain). A 2026 proteomics
study reports xCT protein HIGHER in IDH-mutant glioma than in IDH-wildtype
glioblastoma, the opposite direction to our mRNA result, and states that public
mRNA shows "no clear regulation" by IDH status.

The obstacle is that tumour and normal are usually measured by different studies
with different pipelines, so a difference between them is partly a difference
between laboratories. The UCSC Xena TOIL recompute solves exactly that: TCGA
tumours and GTEx normals processed through ONE pipeline.

THE CONFOUND YOU CANNOT IGNORE
------------------------------
Normal cortex is mostly neurons. Glioma is glial and proliferative. SLC7A11 is
expressed largely in glia. So a raw tumour-versus-normal difference is partly
just the cell mixture, not regulation. This script reports the comparison BOTH
ways - unadjusted, and adjusted for a neuronal-content score built from the
contract's own neuronal gene list - and the difference between those two numbers
is itself part of the answer.

HOW IT GETS THE DATA
--------------------
By default it queries the Xena hub for ~20 genes only, so nothing large is
downloaded. If the hub is unreachable, use --local-expression / --local-phenotype
with files downloaded from the Xena dataset pages instead.

USAGE
-----
  pip3 install xenaPython pandas numpy statsmodels matplotlib

  python3 slc7a11_vs_normal_brain.py \\
      --genes      final_project_v2_for_Asma/gene_sets_v2.json \\
      --mutations  lgggbm_tcga_pub/data_mutations.txt \\
      --samples    lgggbm_tcga_pub/data_clinical_sample.txt \\
      --outdir     results/normal_brain

  # if the dataset names have changed, see what the hub actually has:
  python3 slc7a11_vs_normal_brain.py --list-datasets
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HOST = "https://toil.xenahubs.net"
EXPR_DS = "TcgaTargetGtex_RSEM_Hugo_norm_count"
PHENO_DS = "TcgaTargetGTEX_phenotype.txt"


class Log:
    def __init__(self):
        self.lines = []

    def __call__(self, m=""):
        print(m, flush=True)
        self.lines.append(str(m))

    def save(self, p):
        Path(p).write_text("\n".join(self.lines) + "\n")


def patient_stem(ids):
    out = []
    for s in ids:
        s = str(s).strip().replace(".", "-")
        m = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", s, re.I)
        out.append(m.group(1).upper() if m else s)
    return out


def read_cbio(path):
    n = 0
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                n += 1
            else:
                break
    return pd.read_csv(path, sep="\t", skiprows=n, low_memory=False)


# --------------------------------------------------------------------------
# data acquisition
# --------------------------------------------------------------------------


def fetch_xena(genes, log, host, expr_ds, pheno_ds):
    import xenaPython as xena

    log(f"Querying {host}")
    log(f"  expression dataset: {expr_ds}")
    samples = xena.dataset_samples(host, expr_ds, None)
    log(f"  samples in dataset: {len(samples)}")

    vals = xena.dataset_fetch(host, expr_ds, samples, genes)
    expr = pd.DataFrame(vals, index=genes, columns=samples).astype(float)
    found = [g for g in genes if expr.loc[g].notna().any()]
    log(f"  genes returned with data: {len(found)}/{len(genes)}")
    missing = [g for g in genes if g not in found]
    if missing:
        log(f"  no data for: {missing}")

    log(f"  phenotype dataset: {pheno_ds}")
    fields = xena.dataset_field(host, pheno_ds)
    log(f"  phenotype fields: {fields}")

    def pick(*pats):
        for p in pats:
            for f in fields:
                if re.search(p, str(f), re.I):
                    return f
        return None

    f_study = pick(r"^_?study$")
    f_site = pick(r"primary.?site")
    f_type = pick(r"sample.?type")
    f_cat = pick(r"detailed.?category", r"primary disease")
    chosen = [f for f in (f_study, f_site, f_type, f_cat) if f]
    log(f"  using fields: study={f_study} site={f_site} type={f_type} cat={f_cat}")
    if not (f_study and f_site):
        raise SystemExit(
            "FATAL: could not find study and primary-site fields in the phenotype "
            "dataset. Run with --list-datasets and pass --pheno-dataset explicitly.")

    pvals = xena.dataset_fetch(host, pheno_ds, samples, chosen)
    pheno = pd.DataFrame(pvals, index=chosen, columns=samples).T
    # Xena returns CATEGORICAL fields as numeric codes plus a lookup list, but
    # not every field is coded - some come back as plain strings. Assuming
    # codes for all of them crashes on the first string. Decode what decodes,
    # and leave anything else exactly as it arrived.
    try:
        codes = xena.field_codes(host, pheno_ds, chosen)
    except Exception as ex:
        log(f"  field_codes unavailable ({ex}); using raw values")
        codes = []
    for c in codes or []:
        name = c.get("name")
        lst = c.get("code")
        if name not in pheno.columns or not lst:
            continue
        lut = lst.split("\t") if isinstance(lst, str) else list(lst)
        decoded, n_dec = [], 0
        for v in pheno[name]:
            try:
                i = int(float(v))
            except (TypeError, ValueError):
                decoded.append(v if pd.notna(v) else None)
                continue
            if 0 <= i < len(lut):
                decoded.append(lut[i])
                n_dec += 1
            else:
                decoded.append(None)
        pheno[name] = decoded
        log(f"  decoded {n_dec}/{len(pheno)} values of '{name}' "
            f"({len(lut)} categories)")
    for col in chosen:
        if col in pheno.columns:
            vals = pd.Series(pheno[col]).dropna().astype(str)
            log(f"  '{col}' examples: {sorted(vals.unique())[:6]}")
    pheno = pheno.rename(columns={f_study: "study", f_site: "site",
                                  f_type: "sample_type", f_cat: "category"})
    return expr, pheno


def load_local(expr_path, pheno_path, genes, log):
    log(f"Reading local expression: {expr_path}")
    want = {g.upper() for g in genes}
    rows, header = [], None
    opener = open
    if str(expr_path).endswith(".gz"):
        import gzip
        opener = gzip.open
    with opener(expr_path, "rt", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            name = line.split("\t", 1)[0].strip().strip('"').upper()
            if name in want:
                rows.append(line.rstrip("\n").split("\t"))
    if not rows:
        raise SystemExit("FATAL: none of the genes were found in the local file.")
    expr = pd.DataFrame([r[1:] for r in rows],
                        index=[r[0].strip().strip('"').upper() for r in rows],
                        columns=header[1:]).apply(pd.to_numeric, errors="coerce")
    log(f"  {expr.shape[0]} genes x {expr.shape[1]} samples")

    log(f"Reading local phenotype: {pheno_path}")
    ph = pd.read_csv(pheno_path, sep="\t", low_memory=False)
    ph = ph.set_index(ph.columns[0])

    def pick(*pats):
        for p in pats:
            for f in ph.columns:
                if re.search(p, str(f), re.I):
                    return f
        return None

    ren = {}
    for key, pats in (("study", (r"^_?study$",)),
                      ("site", (r"primary.?site",)),
                      ("sample_type", (r"sample.?type",)),
                      ("category", (r"detailed.?category", r"primary disease"))):
        f = pick(*pats)
        if f:
            ren[f] = key
    ph = ph.rename(columns=ren)
    log(f"  phenotype columns mapped: {ren}")
    return expr, ph


# --------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", help="gene_sets_v2.json (for the neuronal list)")
    ap.add_argument("--mutations", help="data_mutations.txt, to split TCGA by IDH")
    ap.add_argument("--samples", help="data_clinical_sample.txt (curated IDH status)")
    ap.add_argument("--gene", default="SLC7A11", help="gene under test")
    ap.add_argument("--outdir", default="results/normal_brain")
    ap.add_argument("--host", default=HOST)
    ap.add_argument("--expr-dataset", default=EXPR_DS)
    ap.add_argument("--pheno-dataset", default=PHENO_DS)
    ap.add_argument("--local-expression")
    ap.add_argument("--local-phenotype")
    ap.add_argument("--list-datasets", action="store_true")
    args = ap.parse_args()

    if args.list_datasets:
        import xenaPython as xena
        for d in xena.all_datasets(args.host):
            print(d.get("name"), "|", str(d.get("label"))[:70])
        return 0

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = Log()
    log("=" * 72)
    log(f"  {args.gene} in glioma versus normal brain")
    log("  TCGA tumours and GTEx normals, one pipeline (Xena TOIL recompute)")
    log("=" * 72)
    log("")

    neuronal = ["SNAP25", "SYT1", "RBFOX3", "NEFL", "NEFM", "SYN1", "GAD1", "SLC17A7"]
    extra = []
    if args.genes:
        C = json.loads(Path(args.genes).read_text())
        neuronal = list(C["sets"]["neuronal"]["genes"])
        for s in ("canonical", "metabolic"):
            extra += list(C["sets"][s]["genes"])
        extra += C.get("gene_aliases", {}).get("TIGAR", [])
    genes = sorted({args.gene, *neuronal, *extra})
    log(f"genes requested ({len(genes)}): {genes}")
    log("")

    if args.local_expression and args.local_phenotype:
        expr, pheno = load_local(args.local_expression, args.local_phenotype,
                                 genes, log)
    else:
        expr, pheno = fetch_xena(genes, log, args.host,
                                 args.expr_dataset, args.pheno_dataset)
    expr.index = [str(i).upper() for i in expr.index]
    log("")

    G = args.gene.upper()
    if G not in expr.index:
        log(f"FATAL: {G} not in the returned matrix. Rows: {list(expr.index)[:12]}")
        log.save(out / "normal_brain_log.txt")
        return 2

    common = [s for s in expr.columns if s in pheno.index]
    log(f"samples with both expression and phenotype: {len(common)}")
    expr, pheno = expr[common], pheno.loc[common]

    # ---- neuronal content, from the contract's own list ------------------
    present_neu = [g.upper() for g in neuronal if g.upper() in expr.index]
    z = expr.loc[present_neu]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1).replace(0, np.nan), axis=0)
    neu = z.mean(axis=0)
    log(f"neuronal score from {len(present_neu)}/{len(neuronal)} genes: "
        f"{sorted(present_neu)}")
    log("")

    # ---- groups -----------------------------------------------------------
    study = pheno["study"].astype(str).str.upper()
    site = pheno["site"].astype(str)
    stype = (pheno["sample_type"].astype(str)
             if "sample_type" in pheno.columns else pd.Series("", index=pheno.index))
    cat = (pheno["category"].astype(str)
           if "category" in pheno.columns else pd.Series("", index=pheno.index))

    group = pd.Series(index=pheno.index, dtype=object)
    is_gtex_brain = study.str.contains("GTEX") & site.str.contains("Brain", case=False)
    group[is_gtex_brain] = "GTEx normal brain"

    is_tcga_glioma = (study.str.contains("TCGA")
                      & (site.str.contains("Brain", case=False)
                         | cat.str.contains("glioma|glioblastoma", case=False)))
    is_tumour = ~stype.str.contains("Normal", case=False, na=False)
    tcga_ids = pheno.index[is_tcga_glioma & is_tumour]
    log(f"GTEx normal brain samples: {int(is_gtex_brain.sum())}")
    log(f"TCGA glioma tumour samples: {len(tcga_ids)}")

    # ---- split TCGA by IDH and TP53, using OUR OWN calls -------------------
    if args.mutations and args.samples:
        maf = read_cbio(args.mutations)
        gcol = next(c for c in maf.columns if c.lower() in ("hugo_symbol", "gene"))
        scol = next(c for c in maf.columns if "tumor_sample" in c.lower())
        cls = next((c for c in maf.columns
                    if c.lower() == "variant_classification"), None)
        if cls:
            silent = {"silent", "intron", "3'utr", "5'utr", "3'flank", "5'flank",
                      "rna", "igr", "lincrna"}
            maf = maf[~maf[cls].astype(str).str.lower().isin(silent)]
        maf["_p"] = patient_stem(maf[scol])
        tp53_mut = set(maf.loc[maf[gcol].astype(str).str.upper() == "TP53", "_p"])
        # A patient absent from the MAF has NO mutation data - that is not the
        # same as being TP53-wild-type. Treating absence as wild-type silently
        # pulls untested tumours into the analysis population.
        sequenced = set(maf["_p"])
        log(f"  patients with mutation calls: {len(sequenced)}")

        smp = read_cbio(args.samples)
        smp.index = patient_stem(smp["PATIENT_ID"])
        smp = smp[~smp.index.duplicated()]
        idh = smp["IDH_STATUS"].astype(str).str.strip().str.lower()
        idh_mut = set(idh.index[idh == "mutant"])
        idh_wt = set(idh.index[idh == "wt"])
        log(f"our calls: TP53-mutant {len(tp53_mut)}, IDH-mutant {len(idh_mut)}, "
            f"IDH-wild-type {len(idh_wt)}")

        stems = pd.Series(patient_stem(tcga_ids), index=tcga_ids)
        for sid, stem in stems.items():
            if stem not in sequenced:
                continue                      # no mutation data: not classifiable
            if stem in tp53_mut:
                continue                      # contract: TP53-wild-type only
            if stem in idh_mut:
                group[sid] = "Glioma, IDH-mutant"
            elif stem in idh_wt:
                group[sid] = "Glioma, IDH-wild-type"
    else:
        log("no mutation/sample files given - TCGA gliomas kept as one group")
        group[tcga_ids] = "Glioma (all)"

    d = pd.DataFrame({"y": expr.loc[G], "neu": neu, "group": group}).dropna()
    log("")
    log("GROUPS")
    for g, n in d.group.value_counts().items():
        log(f"  {g:<26} n = {n}")
    if d.group.nunique() < 2:
        log("FATAL: fewer than two groups could be formed.")
        log.save(out / "normal_brain_log.txt")
        return 2
    log("")

    # ---- the comparison ----------------------------------------------------
    import statsmodels.api as sm

    ref = "GTEx normal brain"
    if ref not in set(d.group):
        ref = sorted(set(d.group))[0]
    log(f"Reference group: {ref}")
    log(f"Values are log2 units of the Xena matrix. A coefficient of +1 is a")
    log(f"doubling of expression relative to {ref}.")
    log("")

    rows = []
    for adj, label in ((False, "UNADJUSTED"), (True, "ADJUSTED for neuronal content")):
        log(f"--- {label} ---")
        X = pd.get_dummies(d.group, drop_first=False).drop(columns=[ref]).astype(float)
        if adj:
            X["neuronal"] = d.neu
        X = sm.add_constant(X)
        m = sm.OLS(d.y.astype(float), X).fit(cov_type="HC3")
        log(f"  mean in {ref}: {float(m.params['const']):.3f}")
        for term in X.columns:
            if term in ("const", "neuronal"):
                continue
            b, se = float(m.params[term]), float(m.bse[term])
            log(f"  {term:<26} {b:+.3f} [{b-1.96*se:+.3f}, {b+1.96*se:+.3f}]  "
                f"p = {float(m.pvalues[term]):.3g}")
            rows.append(dict(model=label, group=term, beta=b, se=se,
                             lo=b - 1.96 * se, hi=b + 1.96 * se,
                             p=float(m.pvalues[term]),
                             n=int((d.group == term).sum())))
        if adj:
            log(f"  neuronal score coefficient: {float(m.params['neuronal']):+.3f}")
        log("")

    # group means, for the figure and the plain statement
    means = d.groupby("group").y.agg(["mean", "std", "count"])
    log("GROUP MEANS (log2)")
    for g, r in means.iterrows():
        log(f"  {g:<26} {r['mean']:+.3f}  (SD {r['std']:.3f}, n = {int(r['count'])})")
    log("")

    # ---- what it means ------------------------------------------------------
    gm = means["mean"]
    if ref in gm and "Glioma, IDH-mutant" in gm and "Glioma, IDH-wild-type" in gm:
        nb, mu, wt = gm[ref], gm["Glioma, IDH-mutant"], gm["Glioma, IDH-wild-type"]
        log("READING THE ANSWER")
        if mu > nb:
            log(f"  IDH-mutant glioma sits ABOVE normal brain ({mu:+.2f} vs {nb:+.2f}).")
            log("  So it is NOT genuinely low - it is LESS ELEVATED than")
            log("  IDH-wild-type glioma. Both tumour groups raise SLC7A11 relative")
            log("  to brain; they differ in how much. That is consistent with")
            log("  Jiang et al.'s tumour-versus-normal finding AND with our")
            log("  tumour-versus-tumour result, with no contradiction between them.")
        else:
            log(f"  IDH-mutant glioma sits BELOW normal brain ({mu:+.2f} vs {nb:+.2f}).")
            log("  That is a genuine reduction, not merely a smaller elevation,")
            log("  and it runs against the expectation that tumours raise SLC7A11")
            log("  to escape ferroptosis. Report it as the striking result it is.")
        log("")
        log("  BEFORE QUOTING EITHER: compare the unadjusted and adjusted blocks")
        log("  above. Normal cortex is neuron-rich and glioma is glial, and this")
        log("  gene is glial, so part of any tumour-normal gap is cell mixture.")
        log("  If the coefficients shrink a lot once neuronal content is in the")
        log("  model, composition was doing the work - say so.")

    res = pd.DataFrame(rows)
    res.to_csv(out / f"{G}_vs_normal_brain.csv", index=False)
    means.to_csv(out / f"{G}_group_means.csv")

    # ---- figure --------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        order = [g for g in [ref, "Glioma, IDH-mutant", "Glioma, IDH-wild-type",
                             "Glioma (all)"] if g in set(d.group)]
        fig, ax = plt.subplots(figsize=(7.6, 4.6))
        data = [d.loc[d.group == g, "y"].values for g in order]
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False)
        for p, c in zip(bp["boxes"], ["#9c9c9c", "#257de0", "#f47230", "#00b894"]):
            p.set_facecolor(c)
            p.set_alpha(0.75)
            p.set_edgecolor("#191919")
        for m_ in bp["medians"]:
            m_.set_color("#191919")
            m_.set_linewidth(1.6)
        ax.set_xticklabels([f"{g}\nn={int(means.loc[g,'count'])}" for g in order],
                           fontsize=9)
        ax.set_ylabel(f"{G} expression (log2)", fontsize=10)
        ax.set_title(f"{G}: glioma against normal brain, one pipeline",
                     fontsize=12.5, fontweight="bold", loc="left", color="#191919")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="y", color="#d8d8d8", lw=0.8)
        ax.set_axisbelow(True)
        fig.tight_layout()
        fig.savefig(out / f"{G}_vs_normal_brain.png", dpi=200)
        plt.close(fig)
        log(f"figure: {(out / f'{G}_vs_normal_brain.png').resolve()}")
    except Exception as ex:
        log(f"(figure skipped: {ex})")

    log(f"results: {(out / f'{G}_vs_normal_brain.csv').resolve()}")
    log.save(out / "normal_brain_log.txt")
    print(f"\nWritten to {out.resolve()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
