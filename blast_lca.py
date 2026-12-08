#!/usr/bin/env python3
"""
MEGAN-style LCA taxonomic assignment for BLASTx (nr) tabular output.

Input  : blastx_nr_all.tsv from Roihu (no header, 9 tab-separated columns:
         qseqid, sseqid, pident, length, evalue, bitscore, staxids, sscinames, stitle)
Taxonomy: NCBI taxdump nodes.dmp + names.dmp (taxdump.tar.gz from
          https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/)

Per read:
  - keep hits with bitscore >= MIN_BITSCORE and evalue <= MAX_EVALUE
  - keep hits within TOP_PERCENT of the read's best bitscore
  - assign the read to the LCA of every taxid listed on the kept hits
  - reads with no kept hit are unassigned
Counts are rolled up the NCBI tree (cumulative = self + descendants).

Outputs (in OUT_DIR/<sample>/):
  taxon_counts.tsv   taxid, name, rank, parent, direct, cumulative, pct_of_reads
  summary.json       read totals
  read_assignments.tsv   (optional, --per-read) one row per read

Note: no MEGAN minimum-support filter is applied, so counts can differ slightly
from a MEGAN6 run on the same hits.

Usage:
  python3 -I blast_lca.py --blast blastx_nr_all.tsv --reads reads.fa \
      --nodes nodes.dmp --names names.dmp --out-dir blast-data --sample CT600-007R0002
"""
import argparse
import json
import os
from collections import defaultdict

MIN_BITSCORE = 50.0
MAX_EVALUE = 0.01
TOP_PERCENT = 10.0
UNASSIGNED = -1


def load_nodes(path):
    parent, rank = {}, {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t|\t")
            tid = int(f[0])
            parent[tid] = int(f[1])
            rank[tid] = f[2]
    return parent, rank


def load_names(path):
    names = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t|\t")
            if len(f) < 4 or not f[3].startswith("scientific name"):
                continue
            names[int(f[0])] = f[1]
    return names


class Taxonomy:
    def __init__(self, parent, rank, names):
        self.parent = parent
        self.rank = rank
        self.names = names
        self._lineage = {}

    def lineage(self, tid):
        """Root-to-tid list of taxids (cached)."""
        if tid in self._lineage:
            return self._lineage[tid]
        path, cur, seen = [], tid, set()
        while cur in self.parent and cur not in seen:
            seen.add(cur)
            path.append(cur)
            if self.parent[cur] == cur:  # root
                break
            cur = self.parent[cur]
        path.reverse()
        self._lineage[tid] = path
        return path

    def lca(self, tids):
        tids = [t for t in tids if t in self.parent]
        if not tids:
            return None
        common = None
        for t in tids:
            lin = self.lineage(t)
            if common is None:
                common = list(lin)
                continue
            n = 0
            for a, b in zip(common, lin):
                if a != b:
                    break
                n += 1
            common = common[:n]
        return common[-1] if common else 1


def assign_reads(blast_path, tax):
    """Return dict read_id -> (assigned_taxid, n_hits_used, best_bitscore)."""
    hits = defaultdict(list)  # read -> [(bitscore, [taxids])]
    with open(blast_path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            try:
                evalue, bitscore = float(f[4]), float(f[5])
            except ValueError:
                continue
            if bitscore < MIN_BITSCORE or evalue > MAX_EVALUE:
                continue
            taxids = [int(t) for t in (x.strip() for x in f[6].split(";")) if t.isdigit()]
            if taxids:
                hits[f[0]].append((bitscore, taxids))

    assignments = {}
    for read, hl in hits.items():
        best = max(b for b, _ in hl)
        cutoff = best * (1 - TOP_PERCENT / 100.0)
        kept = [(b, t) for b, t in hl if b >= cutoff]
        lca = tax.lca({t for _, ts in kept for t in ts})
        assignments[read] = (lca if lca is not None else UNASSIGNED, len(kept), best)
    return assignments


def rollup(direct, tax):
    cum = defaultdict(int)
    for tid, n in direct.items():
        cur, seen = tid, set()
        while cur not in seen:
            seen.add(cur)
            cum[cur] += n
            p = tax.parent.get(cur)
            if p is None or p == cur:
                break
            cur = p
    return cum


def count_reads_fasta(path):
    with open(path, encoding="utf-8") as fh:
        return sum(1 for line in fh if line.startswith(">"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--reads", required=True, help="reads.fa for the same sample (sets the read total)")
    ap.add_argument("--nodes", required=True)
    ap.add_argument("--names", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--per-read", action="store_true", help="also write read_assignments.tsv")
    args = ap.parse_args()

    parent, rank = load_nodes(args.nodes)
    tax = Taxonomy(parent, rank, load_names(args.names))
    assignments = assign_reads(args.blast, tax)
    total = count_reads_fasta(args.reads)

    direct = defaultdict(int)
    for tid, _, _ in assignments.values():
        if tid != UNASSIGNED:
            direct[tid] += 1
    cum = rollup(direct, tax)
    assigned = sum(direct.values())

    out = os.path.join(args.out_dir, args.sample)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "taxon_counts.tsv"), "w", encoding="utf-8") as fh:
        fh.write("taxid\tname\trank\tparent\tdirect\tcumulative\tpct_of_reads\n")
        for tid in sorted(cum, key=lambda t: (-cum[t], t)):
            fh.write(
                f"{tid}\t{tax.names.get(tid, '')}\t{tax.rank.get(tid, '')}\t{tax.parent.get(tid, '')}\t"
                f"{direct.get(tid, 0)}\t{cum[tid]}\t{100.0 * cum[tid] / total:.3f}\n"
            )
    summary = {
        "sample": args.sample,
        "total_reads": total,
        "assigned_reads": assigned,
        "unassigned_reads": total - assigned,
        "min_bitscore": MIN_BITSCORE,
        "max_evalue": MAX_EVALUE,
        "top_percent": TOP_PERCENT,
    }
    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    if args.per_read:
        with open(os.path.join(out, "read_assignments.tsv"), "w", encoding="utf-8") as fh:
            fh.write("read_id\ttaxid\tname\trank\thits_used\tbest_bitscore\n")
            for read in sorted(assignments):
                tid, nh, best = assignments[read]
                name = tax.names.get(tid, "") if tid != UNASSIGNED else "No hits"
                rk = tax.rank.get(tid, "") if tid != UNASSIGNED else ""
                fh.write(f"{read}\t{tid}\t{name}\t{rk}\t{nh}\t{best:g}\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
