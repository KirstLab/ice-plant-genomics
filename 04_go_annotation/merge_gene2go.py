#!/usr/bin/env python3
import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

GO_RE = re.compile(r"GO:\d{7}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--groups", required=True)
    ap.add_argument("--eggnog", required=True)
    ap.add_argument("--interpro-tsv")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    rep2genes = defaultdict(set)
    with open(a.groups) as fh:
        next(fh)
        for line in fh:
            rep, _tx, gene = line.rstrip("\n").split("\t")
            rep2genes[rep].add(gene)
    all_genes = set().union(*rep2genes.values())

    terms = defaultdict(lambda: defaultdict(set))
    unmapped = set()

    def add(rep, gos, source):
        if rep not in rep2genes:
            unmapped.add(rep)
            return
        for g in rep2genes[rep]:
            for go in gos:
                terms[g][go].add(source)

    col = None
    with open(a.eggnog) as fh:
        for line in fh:
            if line.startswith("#query"):
                col = line.lstrip("#").rstrip("\n").split("\t").index("GOs")
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if col is not None and f[col] not in ("-", ""):
                add(f[0], GO_RE.findall(f[col]), "eggNOG")

    if a.interpro_tsv:
        with open(a.interpro_tsv) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > 13 and f[13] not in ("-", ""):
                    add(f[0], GO_RE.findall(f[13]), "InterPro")

    with open(out / "gene2go.long.tsv", "w") as lo, open(out / "gene2go.tsv", "w") as wi:
        lo.write("gene_id\tgo_id\tsources\n")
        for g in sorted(terms):
            for go in sorted(terms[g]):
                lo.write(f"{g}\t{go}\t{';'.join(sorted(terms[g][go]))}\n")
            wi.write(f"{g}\t{','.join(sorted(terms[g]))}\n")

    src_genes = {s: {g for g, t in terms.items() if any(s in v for v in t.values())} for s in ("eggNOG", "InterPro")}
    summary = {
        "annotation": "EviAnn_v2",
        "protein_coding_genes": len(all_genes),
        "unique_proteins": len(rep2genes),
        "genes_with_GO_union": len(terms),
        "genes_with_GO_eggNOG": len(src_genes["eggNOG"]),
        "genes_with_GO_InterPro": len(src_genes["InterPro"]),
        "genes_with_GO_both": len(src_genes["eggNOG"] & src_genes["InterPro"]),
        "gene_GO_pairs": sum(len(t) for t in terms.values()),
        "interpro_included": bool(a.interpro_tsv),
        "query_ids_not_in_groups": len(unmapped),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
