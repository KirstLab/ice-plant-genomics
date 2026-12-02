import os, zlib, subprocess
import pandas as pd

W = 'results/ppc1E1'
for d in [W, f'{W}/raw', f'{W}/bam', f'{W}/hisat2_idx']:
    os.makedirs(d, exist_ok=True)
G = f'{W}/sedum_genome.fa'
subprocess.run(f'gzip -dc external/sedum/GCA_006409495.1_Sedum_album_v3_genomic.fna.gz > {G}', shell=True, check=True)
subprocess.run(['samtools', 'faidx', G], check=True)


def region(r):
    return subprocess.run(['samtools', 'faidx', G, r], capture_output=True, text=True, check=True).stdout.split('\n', 1)[1].replace('\n', '')


def read_fasta(path):
    out = {}
    n = None
    for l in open(path):
        if l.startswith('>'):
            n = l[1:].split()[0]
            out[n] = []
        else:
            out[n].append(l.strip())
    return {k: ''.join(v) for k, v in out.items()}


open(f'{W}/contig76_region.fa', 'w').write('>QZGG01000076.1_155001_180000\n' + region('QZGG01000076.1:155001-180000') + '\n')
mc = read_fasta('results/orthologs/proteomes/Mcry.fa')
sa = read_fasta('results/orthologs/proteomes/Salb.fa')
kf = read_fasta('results/orthologs/proteomes/Kfed.fa')
q = {'McPpc1_LOC_00018290': mc['LOC_00018290'], 'McPpc2_LOC_00018791': mc['LOC_00018791'], 'Salb_Sal_001109': sa['Sal_001109'],
     'Kfed_PEPC2_1E1_Kaladp0048s0578.v1.1': kf['Kaladp0048s0578.v1.1'], 'Kfed_PEPC1_1E2_Kaladp0095s0055.v1.1': kf['Kaladp0095s0055.v1.1']}
open(f'{W}/pepc_queries.faa', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in q.items()))
subprocess.run(f'miniprot -t 2 --gff -P PPCq {W}/contig76_region.fa {W}/pepc_queries.faa > {W}/contig76_miniprot.gff', shell=True, check=True)

subprocess.run(f'minimap2 -t 1 -x splice:sr -d {W}/sedum_splicesr.mmi {G}', shell=True, check=True)
subprocess.run(f'hisat2-build -p 1 {G} {W}/hisat2_idx/sedum', shell=True, check=True)

PROBES = {'REF_TT': 'ATGCTGGCCGTCTTCTGCTGCCTGGC', 'ALT_TTT': 'ATGCTGGCCGTCTTTCTGCTGCCTGGC', 'ALT_TCT': 'ATGCTGGCCGTCTCTCTGCTGCCTGGC',
          'DEL_T': 'ATGCTGGCCGTCTCTGCTGCCTGGC', 'INS2_10': 'GCTGGCCGTCTTTTCTGCTGCCTG'}
comp = str.maketrans('ACGTN', 'TGCAN')


def rcs(s):
    return s.translate(comp)[::-1]


PRC = {k: rcs(v) for k, v in PROBES.items()}
bait = region('QZGG01000076.1:166000-173000').upper()
K = 25
KM = set()
for s in (bait, rcs(bait)):
    for i in range(len(s) - K + 1):
        KM.add(s[i:i + K])


def hit(s):
    for i in range(0, len(s) - K + 1, 5):
        if s[i:i + K] in KM:
            return True
    return False


def records(path):
    d = zlib.decompressobj(zlib.MAX_WBITS | 32)
    buf = b''
    with open(path, 'rb') as f:
        while True:
            chunk = f.read(1 << 22)
            if not chunk:
                break
            try:
                data = d.decompress(chunk)
                while d.eof and d.unused_data:
                    rest = d.unused_data
                    d = zlib.decompressobj(zlib.MAX_WBITS | 32)
                    data += d.decompress(rest)
            except zlib.error:
                break
            buf += data
            lines = buf.split(b'\n')
            buf = lines.pop()
            n = len(lines) // 4 * 4
            for i in range(0, n, 4):
                yield lines[i:i + 4]
            if n < len(lines):
                buf = b'\n'.join(lines[n:] + [buf])


ena = pd.read_csv('data/sedum/ena_filereport.tsv', sep='\t').set_index('run_accession')
MiB = 1024 * 1024
jobs = [(r, [f'https://{u}' for u in ena.loc[r, 'fastq_ftp'].split(';')], (240 if r == 'SRR7753985' else 160) * MiB, 'splice:sr')
        for r in ['SRR7753974', 'SRR7754016', 'SRR7754017', 'SRR7753985', 'SRR7754009', 'SRR7753966']]
jobs.append(('ERR17223007', ['https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR172/007/ERR17223007/ERR17223007.fastq.gz'], 805306368, 'map-hifi'))
summary = []
for run, urls, nbytes, preset in jobs:
    files = []
    for u in urls:
        out = f'{W}/raw/{os.path.basename(u)}'
        subprocess.run(['curl', '-s', '-f', '-L', '-r', f'0-{nbytes - 1}', '-o', out, u], check=True)
        files.append(out)
    pc = {f'{k}_{s}': 0 for k in PROBES for s in ('fwd', 'rc')}
    n = 0
    nb = 0
    stop = 'eof'
    outs = [open(f'{W}/raw/{run}_b{i + 1}.fq', 'wb') for i in range(len(files))]
    for recs in zip(*[records(f) for f in files]):
        if not all(r[0].startswith(b'@') and r[2].startswith(b'+') and len(r[1]) == len(r[3]) for r in recs):
            stop = 'bad_record'
            break
        if len(recs) == 2 and recs[0][0].split()[0].rsplit(b'.', 1)[-1] != recs[1][0].split()[0].rsplit(b'.', 1)[-1]:
            stop = 'name_mismatch'
            break
        n += 1
        seqs = [r[1].decode() for r in recs]
        for s in seqs:
            for k, v in PROBES.items():
                if v in s:
                    pc[k + '_fwd'] += 1
                if PRC[k] in s:
                    pc[k + '_rc'] += 1
        if any(hit(s) for s in seqs):
            for o, r in zip(outs, recs):
                o.write(b'\n'.join(r) + b'\n')
            nb += 1
    for o in outs:
        o.close()
    summary.append(dict(run=run, reads_decoded=n, decode_stop=stop, bait_hits=nb, **{k: pc[k + '_fwd'] + pc[k + '_rc'] for k in PROBES}))
    b = ' '.join(f'{W}/raw/{run}_b{i + 1}.fq' for i in range(len(files)))
    if preset == 'splice:sr':
        subprocess.run(f'hisat2 -p 1 --rna-strandness RF -x {W}/hisat2_idx/sedum -1 {W}/raw/{run}_b1.fq -2 {W}/raw/{run}_b2.fq --no-unal | samtools sort -o {W}/bam/{run}.hisat2.bam - && samtools index {W}/bam/{run}.hisat2.bam', shell=True, check=True)
        subprocess.run(f'minimap2 -t 1 -ax splice:sr {W}/sedum_splicesr.mmi {b} | samtools sort -o {W}/bam/{run}.mm2.bam - && samtools index {W}/bam/{run}.mm2.bam', shell=True, check=True)
    else:
        subprocess.run(f'minimap2 -t 1 -ax map-hifi {G} {b} | samtools sort -o {W}/bam/{run}.mm2.bam - && samtools index {W}/bam/{run}.mm2.bam', shell=True, check=True)
    for f in files + b.split():
        os.remove(f)
pd.DataFrame(summary).to_csv(f'{W}/probe_counts.tsv', sep='\t', index=False)
