import re, collections
import numpy as np
import pandas as pd

R = 'results/orthologs/orthofinder_input/OrthoFinder/Results_APG8'
W = f'{R}/WorkingDirectory'
SP = ['Atha', 'Brap', 'Bvul', 'Kfed', 'Mcry', 'Salb', 'Sole', 'Vvin']
OUT = 'results/orthologs'


def split(x):
    return [] if (not isinstance(x, str) or x == '') else [g.strip() for g in x.split(',') if g.strip()]


g2og = {}
og_members = {}
for f, kind in [('Orthogroups.tsv', 'OG'), ('Orthogroups_UnassignedGenes.tsv', 'unassigned')]:
    df = pd.read_csv(f'{R}/Orthogroups/{f}', sep='\t', dtype=str)
    for _, r in df.iterrows():
        mem = {s: split(r.get(s)) for s in SP}
        og_members[r.Orthogroup] = mem
        for s in SP:
            for g in mem[s]:
                g2og[g] = (r.Orthogroup, kind)
g2hog = {g: 'N0.' + o for g, (o, k) in g2og.items() if k == 'OG'}
hog_count = collections.Counter()
for g, hh in g2hog.items():
    hog_count[(hh, 'Mcry' if g.startswith('LOC_') else ('Salb' if g.startswith('Sal_') else 'other'))] += 1

nig = pd.read_csv('results/units/near_identical_groups.tsv', sep='\t', dtype=str)
g2nig = dict(zip(nig.gene, nig.group_id))
units = pd.concat([pd.read_csv('results/units/iceplant_units.tsv', sep='\t', dtype=str), pd.read_csv('results/units/sedum_units.tsv', sep='\t', dtype=str)])
g2eg = dict(zip(units.gene_id, units.group_id))

prot = pd.read_csv(f'{OUT}/gene2protein.tsv', sep='\t', dtype=str)
genes = {s: prot.loc[prot.species_code == s, 'gene'].tolist() for s in ['Mcry', 'Salb']}


def ortho_pairs(a, b):
    d = pd.read_csv(f'{R}/Orthologues/Orthologues_{a}/{a}__v__{b}.tsv', sep='\t', dtype=str)
    rows = []
    for i, r in d.iterrows():
        A, B = split(r[a]), split(r[b])
        rel = ('1' if len(A) == 1 else 'many') + ':' + ('1' if len(B) == 1 else 'many')
        for x in A:
            for y in B:
                rows.append((r.Orthogroup, i, x, y, rel, len(A), len(B)))
    return pd.DataFrame(rows, columns=['orthogroup', 'ortholog_row', a, b, 'relation', 'n_' + a + '_in_row', 'n_' + b + '_in_row'])


sid = {}
for l in open(f'{W}/SequenceIDs.txt'):
    k, v = l.rstrip('\n').split(': ', 1)
    sid[k] = v.split()[0]
spid = {}
for l in open(f'{W}/SpeciesIDs.txt'):
    k, v = l.rstrip('\n').split(': ', 1)
    spid[v.replace('.fa', '')] = k
g2mcl = {}
txt = open(f'{W}/clusters_OrthoFinder_I1.2.txt_id_pairs.txt').read().split('begin', 1)[1]
for blk in txt.split('$'):
    t = blk.split()
    if len(t) < 2:
        continue
    cid = 'MCL%05d' % int(t[0])
    for x in t[1:]:
        g2mcl[sid[x]] = cid
mcl_count = collections.Counter((c, 'Mcry' if g.startswith('LOC_') else ('Salb' if g.startswith('Sal_') else 'o')) for g, c in g2mcl.items())
mcl_members = collections.defaultdict(lambda: collections.defaultdict(list))
for g, c in g2mcl.items():
    sp = 'Mcry' if g.startswith('LOC_') else ('Salb' if g.startswith('Sal_') else ('Atha' if re.match(r'AT[1-5CM]G\d{5}$', g) else 'o'))
    mcl_members[c][sp].append(g)

rows = []
for s in ['Mcry', 'Salb']:
    for g in genes[s]:
        o, k = g2og.get(g, ('', ''))
        hh = g2hog.get(g, '')
        mem = og_members.get(o, {})
        rows.append(dict(species=s, gene=g, orthogroup=o if k == 'OG' else '', unassigned=(k != 'OG'),
                         n_iceplant_in_orthogroup=len(mem.get('Mcry', [])) if k == 'OG' else 0, n_sedum_in_orthogroup=len(mem.get('Salb', [])) if k == 'OG' else 0,
                         n_Atha_in_orthogroup=len(mem.get('Atha', [])) if k == 'OG' else 0,
                         HOG_at_MRCA=hh, MRCA_node='N0', n_iceplant_in_HOG=hog_count.get((hh, 'Mcry'), 0) if hh else 0, n_sedum_in_HOG=hog_count.get((hh, 'Salb'), 0) if hh else 0,
                         MCL_cluster=g2mcl.get(g, ''), n_iceplant_in_MCL=mcl_count.get((g2mcl.get(g), 'Mcry'), 0), n_sedum_in_MCL=mcl_count.get((g2mcl.get(g), 'Salb'), 0),
                         near_identical_group=g2nig.get(g, ''), expression_group=g2eg.get(g, '')))
S2 = pd.DataFrame(rows)
S2['HOG_shared_by_both_species'] = (S2.n_iceplant_in_HOG > 0) & (S2.n_sedum_in_HOG > 0)
S2.to_csv(f'{OUT}/S2_gene_HOG_membership.tsv', sep='\t', index=False)


def best_hits(q):
    b = pd.read_csv(f"{W}/Blast{spid[q]}_{spid['Atha']}.txt.gz", sep='\t', header=None, usecols=[0, 1, 2, 10, 11], names=['q', 's', 'pident', 'evalue', 'bits'])
    b['q'] = b.q.map(sid)
    b['s'] = b.s.map(sid)
    return b.sort_values('bits', ascending=False).drop_duplicates(['q', 's'])


at = pd.read_csv(f'{OUT}/arabidopsis_symbols.tsv', sep='\t', dtype=str).fillna('').set_index('AGI')
ice_ann = pd.read_csv('data/iceplant/gene_annotation.tsv.gz', sep='\t', dtype=str).set_index('gene_id')
annot = {}
P = {}
for s in ['Mcry', 'Salb']:
    P[s] = ortho_pairs(s, 'Atha')
    B = best_hits(s)
    bd = {(a, b): (bt, pi) for a, b, bt, pi in zip(B.q, B.s, B.bits, B.pident)}
    Bbest = B.drop_duplicates('q').set_index('q')
    orth = P[s].groupby(s).agg(At=('Atha', lambda x: sorted(set(x))), rel=('relation', 'first'))
    rows = []
    for g in genes[s]:
        o, k = g2og.get(g, ('', ''))
        rec = dict(species=s, gene=g, orthogroup=o if k == 'OG' else '', MCL_orthogroup=g2mcl.get(g, ''))
        if g in orth.index:
            cands = orth.loc[g, 'At']
            sc = sorted(cands, key=lambda a: -bd.get((g, a), (0, 0))[0])
            rel = orth.loc[g, 'rel']
            rec.update(method='OrthoFinder_gene_tree_ortholog', relation_to_At=('ortholog_1:1' if rel == '1:1' else f'co-ortholog_{rel}'),
                       At_orthologs=';'.join(sc), n_At_orthologs=len(sc), At_primary=sc[0])
        else:
            atm = og_members.get(o, {}).get('Atha', []) if k == 'OG' else []
            sc = sorted([a for a in atm if (g, a) in bd], key=lambda a: -bd[(g, a)][0])
            if sc:
                rec.update(method='fallback_best_scoring_At_orthogroup_member', relation_to_At='out-paralog_or_unresolved (same orthogroup, not gene-tree ortholog)', At_orthologs='', n_At_orthologs=0, At_primary=sc[0])
            elif atm:
                rec.update(method='fallback_At_orthogroup_member_no_DIAMOND_score', relation_to_At='same orthogroup, no direct hit', At_orthologs='', n_At_orthologs=0, At_primary=sorted(atm)[0])
            elif [a for a in mcl_members[g2mcl.get(g, '')]['Atha'] if (g, a) in bd]:
                sc2 = sorted([a for a in mcl_members[g2mcl[g]]['Atha'] if (g, a) in bd], key=lambda a: -bd[(g, a)][0])
                rec.update(method='fallback_best_scoring_At_member_of_MCL_orthogroup', relation_to_At='homolog (same MCL orthogroup, outside the At-containing root HOG)', At_orthologs='', n_At_orthologs=0, At_primary=sc2[0])
            elif g in Bbest.index:
                rec.update(method='fallback_best_DIAMOND_hit_no_At_in_orthogroup', relation_to_At='homolog_only (no At gene in orthogroup)', At_orthologs='', n_At_orthologs=0, At_primary=Bbest.loc[g, 's'])
            else:
                rec.update(method='none', relation_to_At='no Arabidopsis homolog detected', At_orthologs='', n_At_orthologs=0, At_primary='')
        p = rec['At_primary']
        if p:
            rec['At_primary_symbol'] = at.At_symbol.get(p, '')
            rec['At_primary_description'] = at.At_description.get(p, '')
            rec['primary_DIAMOND_bitscore'], rec['primary_DIAMOND_pident'] = bd.get((g, p), (np.nan, np.nan))
        if s == 'Mcry' and g in ice_ann.index:
            rec['bundle_symbol'] = ice_ann.symbol.get(g, '')
            rec['bundle_description'] = ice_ann.description.get(g, '')
            rec['bundle_hit_species'] = ice_ann.hit_species.get(g, '')
        rows.append(rec)
    annot[s] = pd.DataFrame(rows)
    annot[s].to_csv(f'{OUT}/{s}_arabidopsis_orthologs.tsv', sep='\t', index=False)

MS = ortho_pairs('Mcry', 'Salb').rename(columns={'Mcry': 'iceplant_gene', 'Salb': 'sedum_gene'})
MSo = MS.groupby('iceplant_gene').agg(sed=('sedum_gene', lambda x: ';'.join(sorted(x))), rel=('relation', 'first'))
SMo = MS.groupby('sedum_gene').agg(ice=('iceplant_gene', lambda x: ';'.join(sorted(x))), rel=('relation', 'first'))
pan = pd.read_csv('data/orthologs/regulator_panel.tsv', sep='\t', dtype=str)
rows = []
for _, p in pan.iterrows():
    agi = p.AGI
    o, k = g2og.get(agi, ('', ''))
    base_rec = dict(category=p.category, symbol=p.symbol, AGI=agi, extension=p.extension, At_symbol_EP63=at.At_symbol.get(agi, ''), orthogroup=o if k == 'OG' else '', At_HOG_at_MRCA=g2hog.get(agi, ''))
    mem = og_members[o] if k == 'OG' else {sp_: [] for sp_ in SP}
    if k != 'OG':
        base_rec['orthogroup'] = '(At gene unassigned by OF3: ' + o + ')'
    for s in ['Mcry', 'Salb']:
        Pa = P[s][P[s].Atha == agi]
        orthset = dict(zip(Pa[s], Pa.relation))
        for g in mem[s]:
            rel = ('ortholog_1:1' if orthset[g] == '1:1' else f'co-ortholog_{orthset[g]}') if g in orthset else 'out-paralog'
            atl = sorted(set(P[s].loc[P[s][s] == g, 'Atha']))
            if s == 'Mcry':
                xs, xr = (MSo.sed.get(g, ''), MSo.rel.get(g, ''))
            else:
                xs, xr = (SMo.ice.get(g, ''), SMo.rel.get(g, ''))
                if xr in ('1:many', 'many:1'):
                    xr = {'1:many': 'many:1', 'many:1': '1:many'}[xr]
            rec = {**base_rec, 'species': s, 'gene': g, 'relation_to_At': rel, 'At_orthologs_of_this_gene': ';'.join(atl),
                   'gene_HOG_at_MRCA': g2hog.get(g, ''), 'cross_species_orthologs': xs, 'cross_species_relation_this_to_other': xr if xs else 'no ortholog in other species (paralog only)',
                   'near_identical_group': g2nig.get(g, '')}
            if s == 'Mcry':
                rec['bundle_symbol'] = ice_ann.symbol.get(g, '') if g in ice_ann.index else ''
            rows.append(rec)
    mc = g2mcl.get(agi, '')
    for s in ['Mcry', 'Salb']:
        for g in mcl_members[mc][s]:
            if g in mem[s]:
                continue
            rows.append({**base_rec, 'species': s, 'gene': g, 'relation_to_At': 'out-paralog_pre-root (same MCL orthogroup, different root HOG)', 'gene_HOG_at_MRCA': g2hog.get(g, ''),
                         'gene_orthogroup_if_different': g2og.get(g, ('', ''))[0], 'near_identical_group': g2nig.get(g, ''),
                         'bundle_symbol': (ice_ann.symbol.get(g, '') if (s == 'Mcry' and g in ice_ann.index) else '')})
PM = pd.DataFrame(rows)
AA = pd.concat([annot['Mcry'], annot['Salb']]).set_index('gene')
PM['gene_primary_At'] = PM.gene.map(AA.At_primary)
PM['gene_primary_At_symbol'] = PM.gene.map(AA.At_primary_symbol)
PM['gene_primary_At_method'] = PM.gene.map(AA.method)
PM['gene_primary_At_is_panel_gene'] = PM.gene_primary_At == PM.AGI
PM.to_csv(f'{OUT}/panel_mapping_long.tsv', sep='\t', index=False)
