#!/usr/bin/env python3
import sys
from collections import OrderedDict

src, out_faa, out_map = sys.argv[1:4]
seqs = OrderedDict()
tid, buf = None, []

def flush():
    if tid is None:
        return
    s = "".join(buf).rstrip("*").replace("*", "X")
    seqs.setdefault(s, []).append(tid)

with open(src) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            flush()
            tid, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
flush()

n_tx = sum(len(v) for v in seqs.values())
with open(out_faa, "w") as fa, open(out_map, "w") as mp:
    mp.write("rep_id\ttranscript_id\tgene_id\n")
    for s, tids in seqs.items():
        rep = tids[0]
        fa.write(f">{rep}\n")
        for i in range(0, len(s), 60):
            fa.write(s[i:i + 60] + "\n")
        for t in tids:
            mp.write(f"{rep}\t{t}\t{t.rsplit('-mRNA-', 1)[0]}\n")
print(f"transcripts: {n_tx}  unique proteins: {len(seqs)}", file=sys.stderr)
