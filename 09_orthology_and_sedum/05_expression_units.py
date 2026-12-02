import os, subprocess, collections
import numpy as np
import pandas as pd

PID, COV = 98.0, 0.90
os.makedirs('results/units', exist_ok=True)


def fasta_len(path):
    L = {}
    n = None
    for l in open(path):
        if l.startswith('>'):
            n = l[1:].split()[0]
            L[n] = 0
        else:
            L[n] += len(l.strip())
    return L


def union_len(iv):
    iv = sorted(iv)
    tot = 0
    cs, ce = None, None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def candidates(sp, cds):
    out = f'results/units/{sp}_cds_selfblast.tsv'
    subprocess.run(['makeblastdb', '-in', cds, '-dbtype', 'nucl', '-out', f'results/units/{sp}_cds'], check=True, capture_output=True)
    subprocess.run(['blastn', '-task', 'megablast', '-query', cds, '-db', f'results/units/{sp}_cds', '-perc_identity', '95', '-evalue', '1e-20',
                    '-dust', 'no', '-max_target_seqs', '200', '-max_hsps', '20', '-num_threads', '1',
                    '-outfmt', '6 qseqid sseqid pident length nident qstart qend sstart send evalue bitscore', '-out', out], check=True)
    L = fasta_len(cds)
    b = pd.read_csv(out, sep='\t', header=None, names='q s pident length nident qs qe ss se ev bits'.split())
    b = b[b.q != b.s]
    rows = []
    for (q, s), g in b.groupby(['q', 's'], sort=False):
        qiv = [(min(a, c), max(a, c)) for a, c in zip(g.qs, g.qe)]
        siv = [(min(a, c), max(a, c)) for a, c in zip(g.ss, g.se)]
        ident = 100 * g.nident.sum() / g.length.sum()
        rows.append((q, s, ident, union_len(qiv) / L[q], union_len(siv) / L[s], L[q], L[s]))
    d = pd.DataFrame(rows, columns=['gene_a', 'gene_b', 'pct_identity', 'cov_a', 'cov_b', 'len_a', 'len_b'])
    d['key'] = [tuple(sorted(x)) for x in zip(d.gene_a, d.gene_b)]
    d['mincov'] = d[['cov_a', 'cov_b']].min(axis=1)
    d = d.sort_values('mincov', ascending=False).drop_duplicates('key')
    a = [k[0] for k in d.key]
    bb = [k[1] for k in d.key]
    sw = d.gene_a != pd.Series(a, index=d.index)
    d.loc[sw, ['cov_a', 'cov_b', 'len_a', 'len_b']] = d.loc[sw, ['cov_b', 'cov_a', 'len_b', 'len_a']].values
    d['gene_a'] = a
    d['gene_b'] = bb
    d['passes_sequence'] = (d.pct_identity >= PID) & (d.cov_a >= COV) & (d.cov_b >= COV)
    return d.drop(columns=['key', 'mincov'])


def components(edges):
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    comp = collections.defaultdict(set)
    for x in list(par):
        comp[f(x)].add(x)
    return [sorted(c) for c in comp.values()]


smp = pd.read_csv('data/iceplant/sample_table.tsv', sep='\t')
libs = smp.loc[smp.in_primary_run, 'sample'].tolist()
cnt = pd.read_csv('data/iceplant/gene_counts.tsv.gz', sep='\t', index_col=0).drop(columns=['gene_name'])
C = cnt[libs]
lib = C.sum(axis=0)
E = np.log2((C + 0.5) / (lib + 1) * 1e6)
M = (C / lib * 1e6).mean(axis=1)

pairs = []
groups = []
units = []
for sp in ['Mcry', 'Salb']:
    d = candidates(sp, f'results/orthologs/cds/{sp}_cds.fa')
    d.insert(0, 'species', sp)
    pairs.append(d)
    seq = d[d.passes_sequence]
    expr_groups = {}
    if sp == 'Mcry':
        def corr(a, b):
            if a in E.index and b in E.index:
                x = E.loc[a].values.astype(float)
                y = E.loc[b].values.astype(float)
                if x.std() == 0 or y.std() == 0:
                    return np.nan
                return float(np.corrcoef(x, y)[0, 1])
            return np.nan
        r = np.array([corr(a, b) for a, b in zip(seq.gene_a, seq.gene_b)])
        low = (seq.gene_a.map(M) < 1) | (seq.gene_b.map(M) < 1)
        conf = seq[(~low).values & (r >= 0.97)]
        confcomps = components(zip(conf.gene_a, conf.gene_b))
        g2conf = {g: i for i, c in enumerate(confcomps) for g in c}
    k = 0
    for comp in sorted(components(zip(seq.gene_a, seq.gene_b)), key=lambda c: c[0]):
        k += 1
        gid = f'{sp}_NIG{k:04d}'
        groups += [(sp, g, gid) for g in comp]
        if sp == 'Mcry':
            subs = sorted({g2conf[g] for g in comp if g in g2conf})
            for j, i in enumerate(subs):
                units += [(g, f'{gid}.E{j + 1}') for g in confcomps[i]]
pd.concat(pairs, ignore_index=True).to_csv('results/units/near_identical_candidate_pairs.tsv', sep='\t', index=False)
pd.DataFrame(groups, columns=['species', 'gene', 'group_id']).to_csv('results/units/near_identical_groups.tsv', sep='\t', index=False)
pd.DataFrame(units, columns=['gene_id', 'group_id']).to_csv('results/units/iceplant_units.tsv', sep='\t', index=False)
