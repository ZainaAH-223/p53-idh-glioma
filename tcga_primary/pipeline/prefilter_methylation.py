#!/usr/bin/env python3
"""
Pre-filter a huge 450k methylation matrix down to something a laptop can load.

WHY THIS EXISTS
---------------
The Xena TCGA methylation file is ~485,000 probes x ~700 samples. Loading it
with pandas needs several gigabytes of RAM; on a laptop it swaps and never
finishes. It also identifies rows by PROBE ID (cg00651829), not by gene, so
nothing in it can be matched to CDKN1A/BBC3/GADD45A without a probe-to-gene map.

This script streams the file ONE LINE AT A TIME - it never holds more than one
row in memory - and writes a small matrix containing:

  * one row per probe belonging to the genes you ask for, and
  * a row named GLOBAL_METHYLATION: each sample's mean across ALL probes.

That global row matters. In a methylator-phenotype tumour, methylation at any
single promoter is dominated by the tumour's overall methylation level, so
without adjusting for it every promoter simply reproduces IDH status and
nothing separates.

USAGE
-----
  python3 prefilter_methylation.py \
      --methylation TCGA.GBMLGG.sampleMap_HumanMethylation450 \
      --probemap    illuminaMethyl450_hg19_GPL16304_TCGAlegacy \
      --out         methylation_small.txt

Then pass methylation_small.txt to part1b's --methylation.

The probemap is a small two-or-more column table from the same Xena dataset
page, mapping each probe id to a gene symbol. If you cannot get one, run with
--probes cg00000029,cg00000108,... to name probes directly.

Takes a few minutes and uses almost no memory. Progress prints as it goes.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

GENES_DEFAULT = "CDKN1A,BBC3,GADD45A,MDM2,BAX,PMAIP1"


def load_probe_set(probemap, genes, log):
    """Return {probe_id: gene} for probes belonging to the wanted genes."""
    want = {g.strip().upper() for g in genes.split(",") if g.strip()}
    log(f"  looking for probes of: {sorted(want)}")
    hits = {}
    sep = None
    with open(probemap, "r", errors="replace") as fh:
        first = fh.readline()
        sep = "," if first.count(",") > first.count("\t") else "\t"
        header = [c.strip().lower() for c in first.rstrip("\n").split(sep)]
        # find the gene column; Xena probeMaps use 'gene', sometimes 'genes'
        gene_col = None
        for i, c in enumerate(header):
            if c in ("gene", "genes", "gene_symbol", "symbol"):
                gene_col = i
                break
        if gene_col is None:
            gene_col = 1 if len(header) > 1 else None
            log(f"  no obvious gene column; using column {gene_col} "
                f"('{header[gene_col] if gene_col is not None else '?'}')")
        else:
            log(f"  gene column: '{header[gene_col]}'")
        if gene_col is None:
            log("  FATAL: probemap has only one column.")
            return {}
        for line in fh:
            p = line.rstrip("\n").split(sep)
            if len(p) <= gene_col:
                continue
            # a probe may list several genes, comma-separated
            for g in p[gene_col].replace(";", ",").split(","):
                if g.strip().upper() in want:
                    hits[p[0].strip()] = g.strip().upper()
                    break
    log(f"  matched {len(hits)} probes across {len(set(hits.values()))} genes")
    for g in sorted(set(hits.values())):
        log(f"     {g}: {sum(1 for v in hits.values() if v == g)} probes")
    missing = want - set(hits.values())
    if missing:
        log(f"  WARNING: no probes found for {sorted(missing)}")
    return hits


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--methylation", required=True, help="the big 450k matrix")
    ap.add_argument("--probemap", help="probe-to-gene table from the Xena page")
    ap.add_argument("--probes", help="comma-separated probe ids, if you have no probemap")
    ap.add_argument("--genes", default=GENES_DEFAULT)
    ap.add_argument("--out", default="methylation_small.txt")
    args = ap.parse_args()

    lines = []

    def log(m=""):
        print(m, flush=True)
        lines.append(str(m))

    log("Pre-filtering the methylation matrix (streaming - low memory)")
    log("=" * 68)

    if args.probes:
        probe_gene = {p.strip(): "GIVEN" for p in args.probes.split(",") if p.strip()}
        log(f"  using {len(probe_gene)} probes named on the command line")
    elif args.probemap:
        probe_gene = load_probe_set(args.probemap, args.genes, log)
        if not probe_gene:
            log("FATAL: no probes matched. Check the probemap's columns.")
            return 2
    else:
        log("FATAL: give either --probemap or --probes.")
        return 2

    path = args.methylation
    t0 = time.time()
    kept, n_rows = [], 0
    sums = None
    counts = None
    header = None

    with open(path, "r", errors="replace") as fh:
        first = fh.readline().rstrip("\n")
        sep = "," if first.count(",") > first.count("\t") else "\t"
        header = first.split(sep)
        n_samples = len(header) - 1
        sums = [0.0] * n_samples
        counts = [0] * n_samples
        log(f"  samples in file: {n_samples}")
        log("  streaming... (a dot per 50,000 probes)")
        for line in fh:
            n_rows += 1
            parts = line.rstrip("\n").split(sep)
            if len(parts) != n_samples + 1:
                continue
            probe = parts[0].strip()
            # running global mean across EVERY probe
            for i in range(n_samples):
                v = parts[i + 1]
                if v and v not in ("NA", "NaN", "nan", "null"):
                    try:
                        sums[i] += float(v)
                        counts[i] += 1
                    except ValueError:
                        pass
            if probe in probe_gene:
                kept.append((probe, probe_gene[probe], parts[1:]))
            if n_rows % 50000 == 0:
                print(".", end="", flush=True)
    print()
    log(f"  read {n_rows:,} probes in {time.time() - t0:.0f}s")
    log(f"  kept {len(kept)} target probes")

    if not kept:
        log("FATAL: none of the target probes appear in this file.")
        return 2

    glob = [(sums[i] / counts[i]) if counts[i] else "" for i in range(n_samples)]
    out = Path(args.out)
    with open(out, "w") as fh:
        fh.write("\t".join(["probe"] + header[1:]) + "\n")
        fh.write("\t".join(["GLOBAL_METHYLATION"]
                           + [f"{g:.6f}" if g != "" else "" for g in glob]) + "\n")
        for probe, gene, vals in kept:
            # name the row so the analysis can match it to a gene
            fh.write("\t".join([f"{gene}_{probe}"] + vals) + "\n")

    log("")
    log(f"wrote {out.resolve()}")
    log(f"  {len(kept) + 1} rows x {n_samples} samples - loads in seconds")
    log("  row 1 is GLOBAL_METHYLATION (each sample's mean over all "
        f"{n_rows:,} probes)")
    log("  the rest are named GENE_probeid so the analysis can match them")
    Path(str(out) + ".log").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
