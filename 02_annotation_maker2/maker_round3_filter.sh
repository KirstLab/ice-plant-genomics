#!/bin/bash
set -euo pipefail

UNIPROT=/blue/barbazuk/bbarbazuk/UNIPROT/08032022/uniprot_sprot.fasta

ipr_update_gff ICE_V1_MAKER2-RUN3.all.maker.noSeq.gff output.iprscan > ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.gff
ipr_update_gff ICE_V1_MAKER2-RUN3.all.maker.gff output.iprscan > ICE_V1_MAKER2-RUN3.all.maker.IPR.gff

/home/bbarbazuk/bin/quality_filter.pl -d ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.default.gff
/home/bbarbazuk/bin/quality_filter.pl -d ICE_V1_MAKER2-RUN3.all.maker.IPR.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.default.gff

/home/bbarbazuk/bin/quality_filter.pl -s ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.standard.gff
/home/bbarbazuk/bin/quality_filter.pl -s ICE_V1_MAKER2-RUN3.all.maker.IPR.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.gff.standard.gff

maker_functional_gff "$UNIPROT" output.blastp ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.default.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.default.gff
maker_functional_gff "$UNIPROT" output.blastp ICE_V1_MAKER2-RUN3.all.maker.IPR.noSeq.standard.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.standard.gff

maker_functional_fasta "$UNIPROT" output.blastp ICE_V1_MAKER2-RUN3.all.maker.transcripts.fasta > ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.transcripts.fasta
maker_functional_fasta "$UNIPROT" output.blastp ICE_V1_MAKER2-RUN3.all.maker.proteins.fasta > ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.proteins.fasta

maker_map_ids --prefix ICE__ --justify 6 ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.standard.gff > ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTPStandard.all.id.map

map_gff_ids ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTPStandard.all.id.map ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.standard.gff
map_gff_ids ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTPStandard.all.id.map ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.default.gff

grep ICE__ ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.standard.gff > ICE_V1_MAKER2-RUN3.all.maker_AllModels.gff
grep ICE__ ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTP.noSeq.default.gff > ICE_V1_MAKER2_EvidenceOnly.gff

map_fasta_ids ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTPStandard.all.id.map ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.transcripts.fasta
map_fasta_ids ICE_V1_MAKER2-RUN3.all.maker.IPR.BLASTPStandard.all.id.map ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.proteins.fasta

grep '>ICE__' ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.transcripts.fasta | cut -f1 -d ' ' | sed 's/>//' > ICE_MODEL_IDs

xdformat -n -I ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.transcripts.fasta
xdformat -p -I ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.proteins.fasta

xdget -n -f ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.transcripts.fasta ICE_MODEL_IDs > ICE_V1_all.maker_Models.transcripts.fasta
xdget -p -f ICE_V1_MAKER2-RUN3.all.maker_IPR_BLASTP.proteins.fasta ICE_MODEL_IDs > ICE_V1_all.maker_Models.proteins.fasta
