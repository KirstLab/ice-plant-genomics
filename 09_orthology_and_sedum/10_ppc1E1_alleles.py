import os, collections
import pandas as pd
import pysam
from scipy import stats

W = 'results/ppc1E1'
CTG = 'QZGG01000076.1'
HP = (170215, 170216)
WIN = (170210, 170221)
SPAN = (170205, 170226)
fa = pysam.FastaFile(f'{W}/sedum_genome.fa')
REFW = fa.fetch(CTG, 170208, 170222).upper()
A_T = REFW[:7] + 'T' + REFW[7:]
A_C = REFW[:7] + 'C' + REFW[7:]
EXONS = [(167301, 167468), (167586, 167974), (168095, 168179), (168307, 168529), (168635, 168738), (168944, 169031), (169111, 169265), (169617, 170614), (170725, 171111), (171225, 171521)]
RNA = ['SRR7753974', 'SRR7754016', 'SRR7754017', 'SRR7753985', 'SRR7754009', 'SRR7753966']
cond = pd.read_csv('data/sedum/sample_table.tsv', sep='\t').set_index('run').condition


def classify_bam(path, region=(170150, 170280)):
    out = []
    for r in pysam.AlignmentFile(path).fetch(CTG, region[0] - 1, region[1]):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        pairs = r.get_aligned_pairs()
        refpos = {rp for qp, rp in pairs if qp is not None and rp is not None}
        if (SPAN[0] - 1) not in refpos or (SPAN[1] - 1) not in refpos:
            continue
        ev = []
        seqwin = []
        last_ref = None
        q = r.query_sequence
        for qp, rp in pairs:
            if rp is not None:
                last_ref = rp
            if rp is None and qp is not None and last_ref is not None and (WIN[0] - 1) <= last_ref <= (WIN[1] - 1):
                ev.append(('I', last_ref + 1, q[qp]))
            if qp is None and rp is not None and (WIN[0] - 1) <= rp <= (WIN[1] - 1):
                ev.append(('D', rp + 1, ''))
            if last_ref is not None and 170208 <= last_ref <= 170221 and qp is not None:
                seqwin.append(q[qp])
        mm = sum(1 for qp, rp in pairs if qp is not None and rp is not None and (WIN[0] - 1) <= rp <= (WIN[1] - 1) and q[qp] != fa.fetch(CTG, rp, rp + 1).upper())
        out.append(dict(read=r.query_name, mate=1 if r.is_read1 else 2, rev=r.is_reverse, mapq=r.mapping_quality,
                        events=';'.join(f'{a}{b}{c}' for a, b, c in ev), allele=''.join(seqwin), mism_in_win=mm))
    return pd.DataFrame(out, columns=['read', 'mate', 'rev', 'mapq', 'events', 'allele', 'mism_in_win'])


def allele_class(a):
    if a == REFW:
        return 'REF_TT'
    if a == A_T:
        return 'INS_T'
    if a == A_C:
        return 'INS_C'
    return 'OTHER_net%+d' % (len(a) - len(REFW))


reads = []
for run, al in [(r, a) for r in RNA for a in ('hisat2', 'mm2')] + [('ERR17223007', 'mm2')]:
    p = f'{W}/bam/{run}.{al}.bam'
    if not os.path.exists(p + '.bai'):
        continue
    d = classify_bam(p)
    d.insert(0, 'run', run)
    d.insert(1, 'aligner', al)
    d.insert(2, 'condition', cond.get(run, 'HiFi'))
    reads.append(d)
reads = pd.concat(reads, ignore_index=True)
reads['allele_class'] = reads.allele.map(allele_class)
reads[['run', 'aligner', 'condition', 'read', 'mate', 'rev', 'mapq', 'events', 'allele', 'allele_class', 'mism_in_win']].to_csv(f'{W}/site_reads_per_read.tsv.gz', sep='\t', index=False)
counts = reads.groupby(['run', 'aligner', 'condition'], sort=False).agg(
    spanning_reads=('allele', 'size'), spanning_mapq_ge10=('mapq', lambda x: int((x >= 10).sum())),
    REF_TT=('allele_class', lambda x: int((x == 'REF_TT').sum())), INS_T=('allele_class', lambda x: int((x == 'INS_T').sum())),
    INS_C=('allele_class', lambda x: int((x == 'INS_C').sum())), other=('allele_class', lambda x: int(x.str.startswith('OTHER').sum())),
    net_plus1=('allele', lambda x: int((x.str.len() - len(REFW) == 1).sum()))).reset_index()
counts.to_csv(f'{W}/site_allele_counts.tsv', sep='\t', index=False)

h = reads[reads.aligner.eq('hisat2') & reads.run.isin(RNA)]
fr = h.groupby(['run', 'read']).agg(condition=('condition', 'first'), acls=('allele_class', lambda s: s.iloc[0] if s.nunique() == 1 else 'discordant'), nmates=('allele_class', 'size')).reset_index()
ct = fr[fr.acls.isin(['INS_T', 'INS_C'])].groupby(['condition', 'acls']).size().unstack()
odds, pval = stats.fisher_exact(ct[['INS_T', 'INS_C']].values)
summ = [('hisat2_spanning_reads', len(h)), ('hisat2_spanning_fragments', len(fr)),
        ('fragments_REF_TT', int((fr.acls == 'REF_TT').sum())), ('fragments_INS_T', int((fr.acls == 'INS_T').sum())),
        ('fragments_INS_C', int((fr.acls == 'INS_C').sum())), ('fragments_other', int(fr.acls.str.startswith('OTHER').sum())),
        ('fragments_discordant', int((fr.acls == 'discordant').sum())),
        ('upper95_assembly_allele_fraction', 1 - 0.05 ** (1 / len(fr))),
        ('C3_INS_T', int(ct.loc['C3', 'INS_T'])), ('C3_INS_C', int(ct.loc['C3', 'INS_C'])),
        ('CAM_INS_T', int(ct.loc['CAM', 'INS_T'])), ('CAM_INS_C', int(ct.loc['CAM', 'INS_C'])),
        ('fisher_odds_ratio', odds), ('fisher_p', pval)]
pd.DataFrame(summ, columns=['statistic', 'value']).to_csv(f'{W}/site_fragment_summary.tsv', sep='\t', index=False)

cds_pos = set(p for a, b in EXONS for p in range(a, b + 1))
ev = collections.Counter()
cov = collections.Counter()
for run in RNA:
    for r in pysam.AlignmentFile(f'{W}/bam/{run}.hisat2.bam').fetch(CTG, 167300, 171525):
        if r.is_secondary or r.is_supplementary or r.mapping_quality < 10:
            continue
        rpos = r.reference_start
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):
                for p in range(rpos + 1, rpos + ln + 1):
                    cov[p] += 1
                rpos += ln
            elif op == 1:
                ev[('I', rpos, ln)] += 1
            elif op == 2:
                ev[('D', rpos + 1, ln)] += 1
                rpos += ln
            elif op == 3:
                rpos += ln
scan = pd.DataFrame([dict(type=t, pos=p, len=ln, reads=n, cov=cov[p], frac=n / cov[p]) for (t, p, ln), n in ev.items() if p in cds_pos and cov[p] > 0])
scan['recurrent'] = scan.frac > 0.05
scan.sort_values('frac', ascending=False).to_csv(f'{W}/cds_indel_scan.tsv', sep='\t', index=False)
