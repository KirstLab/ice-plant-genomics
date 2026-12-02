import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

out = 'results/networks/'
bh = lambda p: multipletests(p, method='fdr_bh')[1]
day = pd.read_csv('results/de/DE_S_vs_C_dayavg.tsv', sep='\t', index_col='gene_id')
interaction = pd.read_csv('results/de/DE_interaction.tsv', sep='\t', index_col='gene_id')
up = set(day.index[(day.FDR < 0.05) & (day.logFC > 0)])
down = set(day.index[(day.FDR < 0.05) & (day.logFC < 0)])
panel = pd.read_csv('06_differential_expression/gene_panel.csv')
go = pd.read_csv(out + 'gene_GO_propagated.tsv.gz', sep='\t')
terms = pd.read_csv(out + 'GO_terms.tsv', sep='\t').set_index('go_id')
go_sets = {k: set(v.gene_id) for k, v in go.groupby('go_id')}
ppck1 = {'LOC_00016861', 'LOC_00016862'}
summary = []
for net in ['combined', 'condition_centered']:
    m = pd.read_csv(out + f'{net}_gene_membership.tsv', sep='\t')
    univ = set(m.gene_id)
    modules = {k: set(v.gene_id) for k, v in m.groupby('module') if k != 'grey'}
    sets = {k: set(v.LOC_id) & univ for k, v in panel.groupby('pathway')}
    sets['interaction_FDR05'] = set(interaction.index[interaction.FDR < 0.05]) & univ
    sets['dayavg_up_FDR05'] = up & univ
    sets['dayavg_down_FDR05'] = down & univ
    rows = []
    for mod, genes in modules.items():
        for s, target in sets.items():
            hit = genes & target
            rows.append(dict(network=net, module=mod, set=s, module_size=len(genes), set_size=len(target), overlap=len(hit),
                             expected=len(genes) * len(target) / len(univ), pvalue=hypergeom.sf(len(hit) - 1, len(univ), len(target), len(genes)),
                             genes=';'.join(sorted(hit))))
    se = pd.DataFrame(rows)
    se['FDR'] = se.groupby('set').pvalue.transform(bh)
    se.to_csv(out + f'{net}_set_enrichment.tsv', sep='\t', index=False)
    rows = []
    for ont in ['BP', 'MF', 'CC']:
        annotated = set(go.gene_id[go.ontology == ont])
        tested_terms = [t for t in terms.index[terms.ontology == ont] if 10 <= len(go_sets[t]) <= 500]
        for universe, U in [('all_expressed', annotated), ('salt_induced', annotated & up)]:
            for mod, genes in modules.items():
                g = genes & U
                if len(g) < 10:
                    continue
                for t in tested_terms:
                    tg = go_sets[t] & U
                    if not tg:
                        continue
                    hit = g & tg
                    rows.append(dict(network=net, universe=universe, module=mod, ontology=ont, go_id=t, term=terms.term[t],
                                     module_annotated=len(g), universe_annotated=len(U), term_size=len(tg), overlap=len(hit),
                                     expected=len(g) * len(tg) / len(U), pvalue=hypergeom.sf(len(hit) - 1, len(U), len(tg), len(g)),
                                     genes=';'.join(sorted(hit))))
    ge = pd.DataFrame(rows)
    ge['FDR'] = ge.groupby(['universe', 'module', 'ontology']).pvalue.transform(bh)
    ge.to_csv(out + f'{net}_GO_enrichment.tsv.gz', sep='\t', index=False)
    assoc = pd.read_csv(out + f'{net}_module_associations.tsv', sep='\t')
    cam = se[se.set == 'CAM'].set_index('module')
    bp = ge[(ge.universe == 'all_expressed') & (ge.ontology == 'BP') & (ge.FDR < 0.05)]
    for mod, genes in modules.items():
        top, chosen = [], []
        for r in bp[bp.module == mod].sort_values('FDR').itertuples():
            gs = set(r.genes.split(';'))
            if all(len(gs & c) / len(gs | c) < 0.7 for c in chosen):
                top.append(r.term)
                chosen.append(gs)
            if len(top) >= 3:
                break
        a = assoc[assoc.module == mod].set_index('contrast')
        summary.append(dict(network=net, module=mod, genes=len(genes), salt_induced=len(genes & up), salt_repressed=len(genes & down),
                            CAM_panel_genes=cam.overlap[mod], CAM_panel_FDR=cam.FDR[mod], contains_PPCK1=bool(genes & ppck1),
                            day_average_FDR=a.FDR['day_average'], interaction_FDR=a.FDR['condition_time_interaction'],
                            panel_genes='; '.join(panel.label[panel.LOC_id.isin(genes)]), top_GO_BP='; '.join(top)))
pd.DataFrame(summary).to_csv(out + 'module_summary.tsv', sep='\t', index=False)
