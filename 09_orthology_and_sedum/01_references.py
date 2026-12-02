import os, re, gzip, subprocess, collections
import pandas as pd
from Bio.Seq import Seq

E = 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta'
N = 'https://ftp.ncbi.nlm.nih.gov/genomes/all'
COGE = 'https://genomevolution.org/coge'
GFF_NAME = 'Sedum_album_annos0-cds0-id_type0-nu0-upa0-add_chr0.gid68787.gff'
downloads = {
    'external/sedum/GCA_006409495.1_Sedum_album_v3_genomic.fna.gz': f'{N}/GCA/006/409/495/GCA_006409495.1_Sedum_album_v3/GCA_006409495.1_Sedum_album_v3_genomic.fna.gz',
    'external/sedum/GCA_006409495.1_Sedum_album_v3_assembly_report.txt': f'{N}/GCA/006/409/495/GCA_006409495.1_Sedum_album_v3/GCA_006409495.1_Sedum_album_v3_assembly_report.txt',
    f'external/sedum/{GFF_NAME}': f'{COGE}/api/v1/downloads/?gid=68787&filename={GFF_NAME}',
    'external/ensembl/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz': f'{E}/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz',
    'external/ensembl/Beta_vulgaris.RefBeet-1.2.2.pep.all.fa.gz': f'{E}/beta_vulgaris/pep/Beta_vulgaris.RefBeet-1.2.2.pep.all.fa.gz',
    'external/ensembl/Vitis_vinifera.ASM3070453v1.pep.all.fa.gz': f'{E}/vitis_vinifera/pep/Vitis_vinifera.ASM3070453v1.pep.all.fa.gz',
    'external/ensembl/Brassica_rapa.Brapa_1.0.pep.all.fa.gz': f'{E}/brassica_rapa/pep/Brassica_rapa.Brapa_1.0.pep.all.fa.gz',
    'external/ensembl/Kalanchoe_fedtschenkoi.K_fedtschenkoi_M2_v1.pep.all.fa.gz': f'{E}/kalanchoe_fedtschenkoi/pep/Kalanchoe_fedtschenkoi.K_fedtschenkoi_M2_v1.pep.all.fa.gz',
    'external/spinach/GCF_020520425.1_BTI_SOV_V1_protein.faa.gz': f'{N}/GCF/020/520/425/GCF_020520425.1_BTI_SOV_V1/GCF_020520425.1_BTI_SOV_V1_protein.faa.gz',
    'external/spinach/GCF_020520425.1_BTI_SOV_V1_feature_table.txt.gz': f'{N}/GCF/020/520/425/GCF_020520425.1_BTI_SOV_V1/GCF_020520425.1_BTI_SOV_V1_feature_table.txt.gz',
}
for out, url in downloads.items():
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if not os.path.exists(out):
        if 'genomevolution' in url:
            subprocess.run(['curl', '-s', '-f', '-L', '-o', '/dev/null', f'{COGE}/GenomeInfo.pl?fname=get_gff&gid=68787'], check=True)
        subprocess.run(['curl', '-s', '-f', '-L', '-o', out, url], check=True)
ICE_GENOME = 'external/iceplant/IcePlantAssembly_Polished.fasta'
SED_GENOME = 'external/sedum/GCA_006409495.1_Sedum_album_v3_genomic.fna.gz'
SED_REPORT = 'external/sedum/GCA_006409495.1_Sedum_album_v3_assembly_report.txt'
SED_GFF = f'external/sedum/{GFF_NAME}'
for d in ['results/sedum/reference', 'results/orthologs/proteomes', 'results/orthologs/cds']:
    os.makedirs(d, exist_ok=True)


def read_fasta(path):
    op = gzip.open if path.endswith('.gz') else open
    name = None
    seq = []
    with op(path, 'rt') as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name = line[1:]
                seq = []
            else:
                seq.append(line.strip())
        if name is not None:
            yield name, ''.join(seq)


def write_fasta(recs, path):
    with open(path, 'w') as f:
        for k, s in recs:
            f.write('>' + k + '\n')
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + '\n')


def attrs(s):
    return dict(kv.split('=', 1) for kv in s.strip().split(';') if '=' in kv)


rep = pd.read_csv(SED_REPORT, sep='\t', comment='#', header=None).iloc[:, [0, 4, 8]]
rep.columns = ['gff_seqid', 'ncbi_accession', 'length']
acc2c = dict(zip(rep.ncbi_accession.str.strip(), rep.gff_seqid.str.strip()))
genome = {}
name = None
buf = []
with gzip.open(SED_GENOME, 'rt') as f:
    for line in f:
        if line.startswith('>'):
            if name:
                genome[name] = ''.join(buf).upper()
            name = acc2c[line[1:].split()[0]]
            buf = []
        else:
            buf.append(line.strip())
genome[name] = ''.join(buf).upper()

genes = {}
mrnas = {}
order = []
exons = collections.defaultdict(list)
cds = collections.defaultdict(list)
for line in open(SED_GFF):
    if line.startswith('#') or not line.strip():
        continue
    c = line.rstrip('\n').split('\t')
    if len(c) < 9:
        continue
    a = attrs(c[8])
    t = c[2]
    s, e = int(c[3]), int(c[4])
    if t == 'gene':
        genes[a['ID']] = a['Name']
    elif t == 'mRNA':
        tid = [x for x in a.get('Alias', '').split(',') if re.fullmatch(r'Sal_\d+-R[A-Z]+', x)][0]
        mrnas[a['ID']] = dict(seqid=c[0], strand=c[6], transcript=tid, parent=a['Parent'])
        order.append(a['ID'])
    elif t == 'exon':
        exons[a['Parent']].append((s, e))
    elif t == 'CDS':
        cds[a['Parent']].append((s, e))


def union(iv):
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


comp = str.maketrans('ACGTNRYKMSWBDHV', 'TGCANYRMKSWVHDB')


def rc(s):
    return s.translate(comp)[::-1]


tx = {}
t2g = []
for k in order:
    m = mrnas[k]
    G = genome[m['seqid']]
    gene = genes.get(m['parent'], m['parent'])
    seq = ''.join(G[s - 1:e] for s, e in union(exons[k]))
    tx[m['transcript']] = rc(seq) if m['strand'] == '-' else seq
    t2g.append((m['transcript'], gene, gene))
pd.DataFrame(t2g, columns=['transcript_id', 'gene_id', 'gene_name']).to_csv('results/sedum/reference/tx2gene.tsv', sep='\t', index=False)
contigs = sorted(genome, key=lambda x: int(x.split('_')[1]))
with gzip.open('results/sedum/reference/gentrome.fa.gz', 'wt', compresslevel=1) as f:
    for t, s in tx.items():
        f.write(f'>{t}\n{s}\n')
    for c in contigs:
        f.write(f'>{c}\n{genome[c]}\n')
open('results/sedum/reference/decoys.txt', 'w').write('\n'.join(contigs) + '\n')

rows = []
cds_seq = {}
for k in order:
    m = mrnas[k]
    segs = sorted(cds.get(k, []))
    if not segs:
        continue
    s = ''.join(genome[m['seqid']][a - 1:b] for a, b in segs)
    if m['strand'] == '-':
        s = str(Seq(s).reverse_complement())
    p = str(Seq(s[:len(s) - len(s) % 3]).translate())
    p = p[:-1] if p.endswith('*') else p
    cds_seq[m['transcript']] = (s, p)
    rows.append(dict(gene=re.sub(r'-R[A-Z]$', '', m['transcript']), transcript=m['transcript'], valid=p.count('*') == 0, protein_length=len(p)))
salb = pd.DataFrame(rows).sort_values(['gene', 'valid', 'protein_length', 'transcript'], ascending=[True, False, False, True]).drop_duplicates('gene')

g2p = []
write_fasta([(r.gene, cds_seq[r.transcript][1]) for r in salb.itertuples()], 'results/orthologs/proteomes/Salb.fa')
write_fasta([(r.gene, cds_seq[r.transcript][0]) for r in salb.itertuples()], 'results/orthologs/cds/Salb_cds.fa')
g2p += [('Salb', r.gene, r.transcript, r.protein_length) for r in salb.itertuples()]

ice = []
for h, s in read_fasta('data/iceplant/proteins.fasta.gz'):
    tid = h.split()[0]
    m = re.match(r'^(LOC_\d{8})-mRNA-(\d+)$', tid)
    p = s.rstrip('*').rstrip('.')
    ice.append(dict(gene=m.group(1), transcript=tid, protein=p, stops=p.count('*'), iso=int(m.group(2))))
ice = pd.DataFrame(ice)
ice['plen'] = ice.protein.str.len()
ice['has_stop'] = ice.stops > 0
ice_order = list(dict.fromkeys(ice.gene))
ice = ice.sort_values(['gene', 'has_stop', 'plen', 'iso'], ascending=[True, True, False, True]).drop_duplicates('gene')
ice = ice.set_index('gene').loc[ice_order].reset_index()
write_fasta([(r.gene, r.protein.replace('*', 'X')) for r in ice.itertuples()], 'results/orthologs/proteomes/Mcry.fa')
g2p += [('Mcry', r.gene, r.transcript, r.plen) for r in ice.itertuples()]

ens = {'Atha': 'Arabidopsis_thaliana.TAIR10', 'Bvul': 'Beta_vulgaris.RefBeet-1.2.2', 'Vvin': 'Vitis_vinifera.ASM3070453v1',
       'Brap': 'Brassica_rapa.Brapa_1.0', 'Kfed': 'Kalanchoe_fedtschenkoi.K_fedtschenkoi_M2_v1'}
for sp, base in ens.items():
    recs = []
    for h, s in read_fasta(f'external/ensembl/{base}.pep.all.fa.gz'):
        f = h.split()
        a = dict(x.split(':', 1) for x in f[1:] if ':' in x and x.split(':', 1)[0] in ('gene', 'transcript_biotype'))
        if a.get('transcript_biotype', 'protein_coding') != 'protein_coding':
            continue
        recs.append(dict(gene=a['gene'], transcript=f[0], protein=s.rstrip('*').rstrip('.')))
    d = pd.DataFrame(recs)
    d['plen'] = d.protein.str.len()
    d = d.sort_values(['gene', 'plen', 'transcript'], ascending=[True, False, True]).drop_duplicates('gene')
    d = d.set_index('gene').loc[list(dict.fromkeys(r['gene'] for r in recs))].reset_index()
    write_fasta(zip(d.gene, d.protein), f'results/orthologs/proteomes/{sp}.fa')
    g2p += [(sp, r.gene, r.transcript, r.plen) for r in d.itertuples()]

sp_prot = dict((h.split()[0], s) for h, s in read_fasta('external/spinach/GCF_020520425.1_BTI_SOV_V1_protein.faa.gz'))
ft = pd.read_csv('external/spinach/GCF_020520425.1_BTI_SOV_V1_feature_table.txt.gz', sep='\t', low_memory=False)
ft.columns = [c.lstrip('# ') for c in ft.columns]
sg = ft[(ft.feature == 'gene') & (ft['class'] == 'protein_coding')]
sc = ft[ft.feature == 'CDS'].copy()
sc['plen'] = sc.product_accession.map(lambda a: len(sp_prot[a].rstrip('*')))
sc['istop'] = sc.product_accession.map(lambda a: '*' in sp_prot[a].rstrip('*'))
sel = sc.sort_values(['GeneID', 'istop', 'plen', 'product_accession'], ascending=[True, True, False, True]).drop_duplicates('GeneID')
sel = sel[['GeneID', 'product_accession', 'plen']].merge(sg[['GeneID', 'symbol', 'assembly_unit']], on='GeneID', how='left')
dup = sel.symbol.duplicated(keep=False) | sel.symbol.isna()
sel['gene'] = sel.symbol
sel.loc[dup, 'gene'] = [f"{s if isinstance(s, str) else 'gene'}_GeneID{g}" for s, g in zip(sel.loc[dup, 'symbol'], sel.loc[dup, 'GeneID'])]
sel = sel[sel.assembly_unit == 'Primary Assembly']
write_fasta([(r.gene, sp_prot[r.product_accession].rstrip('*').replace('*', 'X')) for r in sel.itertuples()], 'results/orthologs/proteomes/Sole.fa')
g2p += [('Sole', r.gene, r.product_accession, r.plen) for r in sel.itertuples()]
pd.DataFrame(g2p, columns=['species_code', 'gene', 'selected_transcript', 'protein_length']).to_csv('results/orthologs/gene2protein.tsv', sep='\t', index=False)

subprocess.run(f'gzip -dc data/iceplant/annotation.gff.gz > results/orthologs/cds/iceplant.gff', shell=True, check=True)
subprocess.run(['gffread', 'results/orthologs/cds/iceplant.gff', '-g', ICE_GENOME, '-x', 'results/orthologs/cds/iceplant_cds_all.fa'], check=True)
ice_cds = dict((h.split()[0], s) for h, s in read_fasta('results/orthologs/cds/iceplant_cds_all.fa'))
write_fasta([(r.gene, ice_cds[r.transcript]) for r in ice.itertuples()], 'results/orthologs/cds/Mcry_cds.fa')
os.remove('results/orthologs/cds/iceplant.gff')
os.remove('results/orthologs/cds/iceplant_cds_all.fa')

sym = {}
for h, s in read_fasta('external/ensembl/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz'):
    g = re.search(r' gene:(\S+)', h).group(1)
    s_ = re.search(r' gene_symbol:(\S+)', h)
    d_ = re.search(r' description:(.*?)(?: \[Source|$)', h.rstrip())
    sym[g] = (g, s_.group(1) if s_ else '', d_.group(1).strip() if d_ else '')
pd.DataFrame(sym.values(), columns=['AGI', 'At_symbol', 'At_description']).to_csv('results/orthologs/arabidopsis_symbols.tsv', sep='\t', index=False)
