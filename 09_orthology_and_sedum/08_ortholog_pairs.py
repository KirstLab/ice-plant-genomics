import pandas as pd

R = 'results/orthologs/orthofinder_input/OrthoFinder/Results_APG8'
SP = ['Atha', 'Brap', 'Bvul', 'Kfed', 'Mcry', 'Salb', 'Sole', 'Vvin']
OUT = 'results/orthologs'


def split(x):
    return [] if (not isinstance(x, str) or x == '') else [g.strip() for g in x.split(',') if g.strip()]


og = pd.read_csv(f'{R}/Orthogroups/Orthogroups.tsv', sep='\t', dtype=str)
g2hog = {g: 'N0.' + r.Orthogroup for _, r in og.iterrows() for s in SP for g in split(r.get(s))}
nig = pd.read_csv('results/units/near_identical_groups.tsv', sep='\t', dtype=str)
g2nig = dict(zip(nig.gene, nig.group_id))
ig = pd.read_csv('results/units/iceplant_units.tsv', sep='\t', dtype=str)
sg = pd.read_csv('results/units/sedum_units.tsv', sep='\t', dtype=str)
imap = dict(zip(ig.gene_id, ig.group_id))
smap = dict(zip(sg.gene_id, sg.group_id))
g2eg = {**imap, **smap}

d = pd.read_csv(f'{R}/Orthologues/Orthologues_Mcry/Mcry__v__Salb.tsv', sep='\t', dtype=str)
rows = []
for i, r in d.iterrows():
    A, B = split(r['Mcry']), split(r['Salb'])
    rel = ('1' if len(A) == 1 else 'many') + ':' + ('1' if len(B) == 1 else 'many')
    for x in A:
        for y in B:
            rows.append((x, y, r.Orthogroup, i, rel, len(A), len(B)))
S3 = pd.DataFrame(rows, columns=['iceplant_gene', 'sedum_gene', 'orthogroup', 'ortholog_group_index', 'relation', 'n_iceplant_in_group', 'n_sedum_in_group'])
S3['iceplant_HOG_N0'] = S3.iceplant_gene.map(g2hog)
S3['sedum_HOG_N0'] = S3.sedum_gene.map(g2hog)
cu = S3.assign(uA=S3.iceplant_gene.map(lambda g: g2eg.get(g) or g), uB=S3.sedum_gene.map(lambda g: g2eg.get(g) or g)).groupby('ortholog_group_index').agg(nA=('uA', 'nunique'), nB=('uB', 'nunique'))
S3['relation_after_collapsing_near_identical'] = S3.ortholog_group_index.map(lambda i: ('1' if cu.loc[i, 'nA'] == 1 else 'many') + ':' + ('1' if cu.loc[i, 'nB'] == 1 else 'many'))
S3['iceplant_near_identical_group'] = S3.iceplant_gene.map(g2nig).fillna('')
S3['sedum_near_identical_group'] = S3.sedum_gene.map(g2nig).fillna('')
S3.to_csv(f'{OUT}/S3_all_pairs.tsv', sep='\t', index=False)
ci = S3.iceplant_gene.value_counts()
cs = S3.sedum_gene.value_counts()
S1 = S3[(S3.relation == '1:1') & S3.iceplant_gene.map(ci).eq(1) & S3.sedum_gene.map(cs).eq(1)].drop(columns=['n_iceplant_in_group', 'n_sedum_in_group', 'relation'])
S1.to_csv(f'{OUT}/S1_gene_pairs.tsv', sep='\t', index=False)

ia = pd.read_csv(f'{OUT}/Mcry_arabidopsis_orthologs.tsv', sep='\t', dtype=str)
sa = pd.read_csv(f'{OUT}/Salb_arabidopsis_orthologs.tsv', sep='\t', dtype=str)
u = S3.copy()
u['ice_unit'] = u.iceplant_gene.map(lambda g: imap.get(g, g))
u['sed_unit'] = u.sedum_gene.map(lambda g: smap.get(g, g))
u = u.drop_duplicates(['ice_unit', 'sed_unit'])
ci, cs = u.ice_unit.value_counts(), u.sed_unit.value_counts()
s1u = u[u.ice_unit.map(ci).eq(1) & u.sed_unit.map(cs).eq(1)].copy()


def gtmap(a):
    x = a[a.method.str.contains('gene_tree', case=False, na=False)]
    return {g: set(str(o).split(';')) for g, o in zip(x.gene, x.At_orthologs) if isinstance(o, str) and o}


iat, sat = gtmap(ia), gtmap(sa)
s1u['shared_AGI'] = [';'.join(sorted(iat.get(a, set()) & sat.get(b, set()))) for a, b in zip(s1u.iceplant_gene, s1u.sedum_gene)]
prim = ia[['gene', 'At_primary', 'At_primary_symbol', 'At_primary_description']].drop_duplicates('gene')
s1u = s1u.merge(prim, left_on='iceplant_gene', right_on='gene', how='left').drop(columns='gene')
old = pd.read_csv('data/orthologs/S1u_pairs_7species.tsv.gz', sep='\t', dtype=str)
old_keys = set(zip(old.ice_unit, old.sed_unit))
s1u['pair_also_in_7species_run'] = [(a, b) in old_keys for a, b in zip(s1u.ice_unit, s1u.sed_unit)]
s1u['pair_source'] = 'OrthoFinder 8-species run'
pyl = old[(old.iceplant_gene == 'LOC_00006874') & (old.sedum_gene == 'Sal_016755')].copy()
pyl['pair_also_in_7species_run'] = True
pyl['pair_source'] = 'curated: retained from the 7-species OrthoFinder run (author decision, PYL4)'
s1u = pd.concat([s1u, pyl[[c for c in s1u.columns if c in pyl.columns]]], ignore_index=True)
s1u.to_csv(f'{OUT}/iceplant_sedum_pairs.tsv', sep='\t', index=False)
strict = s1u[(s1u.ice_unit == s1u.iceplant_gene) & (s1u.sed_unit == s1u.sedum_gene) & (s1u.pair_source == 'OrthoFinder 8-species run')]
strict[['iceplant_gene', 'sedum_gene', 'ice_unit', 'sed_unit', 'orthogroup', 'shared_AGI', 'At_primary', 'At_primary_symbol', 'At_primary_description']].to_csv(f'{OUT}/iceplant_sedum_strict_pairs.tsv', sep='\t', index=False)
