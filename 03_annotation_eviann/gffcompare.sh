#!/usr/bin/env bash
set -euo pipefail

gffcompare -r ICE_V1_polished_MAKER2_AllModels.gff -o EviAnnV2_vs_MAKER2 IcePlantAssembly_Polished.fasta.functional_note.pseudo_label.gff
