# ice-plant-genomics

Code to reproduce the results of *"Shared gene regulatory reprogramming during the C3 to CAM transition in facultative CAM species of independent origin"*.

```text
.
├── 01_genome_assembly/
│   ├── flye_assembly.sbatch
│   ├── pilon_polishing.sbatch
│   └── busco_genome.sbatch
├── 02_annotation_maker2/
│   ├── repeatmodeler.sbatch
│   ├── isoseq_lima.sbatch
│   ├── maker_round1_snap.sh
│   ├── maker_round2_train.sh
│   ├── maker_round3_merge.sh
│   ├── interproscan.sbatch
│   ├── blastp.sbatch
│   └── maker_round3_filter.sh
├── 03_annotation_eviann/
│   ├── fetch_proteins.sh
│   ├── fetch_proteins.sbatch
│   ├── download_manifest.tsv
│   ├── download_ena.sh
│   ├── download_ena.sbatch
│   ├── download_sra_kyushu.sbatch
│   ├── build_rnaseq_list.sh
│   ├── my_rnaseq.txt
│   ├── eviann.sbatch
│   ├── gffcompare.sh
│   ├── run_busco.sbatch
│   └── run_busco_maker2.sbatch
├── 04_go_annotation/
│   ├── prep_proteins.py
│   ├── eggnog.sbatch
│   ├── interpro.sbatch
│   └── merge_gene2go.py
├── 05_rnaseq_quantification/
│   ├── run_nfcore_rnaseq.sbatch
│   ├── hipergator.config
│   ├── samplesheet.csv
│   └── sample_metadata.csv
├── 06_differential_expression/
│   ├── run_de.sbatch
│   ├── go_enrichment.sbatch
│   ├── gene_panel.csv
│   └── scripts/
│       ├── common.R
│       ├── 01_prepare.R
│       ├── 02_qc.R
│       ├── 03_glm_contrasts.R
│       ├── 04_rhythm.R
│       ├── 05_clusters.R
│       ├── 06_gene_panel.R
│       ├── 07_sensitivity.R
│       └── 08_go_enrichment.R
├── 07_rhythm_analysis/
│   ├── shift_models.R
│   ├── 01_iceplant_rhythm.R
│   ├── 02_sedum_rhythm.R
│   ├── 03_download_brapa.sh
│   ├── 04_brapa_rhythm.R
│   ├── 05_signalling_sets.py
│   └── 06_figure2.py
├── 08_wgcna_networks/
│   ├── 01_wgcna_prepare.R
│   ├── 02_wgcna_networks.R
│   ├── 03_wgcna_hub_stability.R
│   ├── 04_go_propagation.R
│   └── 05_module_enrichment.py
├── 09_orthology_and_sedum/
│   ├── 01_references.py
│   ├── 02_sedum_salmon.sh
│   ├── 03_sedum_tximport.R
│   ├── 04_orthofinder.sh
│   ├── 05_expression_units.py
│   ├── 06_sedum_units.R
│   ├── 07_arabidopsis_orthologs.py
│   ├── 08_ortholog_pairs.py
│   ├── 09_ppc1E1_reads.py
│   └── 10_ppc1E1_alleles.py
├── 10_cross_species_analysis/
│   ├── 01_xspecies_concordance.py
│   ├── 02_brapa_overlap.py
│   ├── 03_geneset_tests.py
│   ├── 04_clock_ppck_cophasing.py
│   └── 05_figure3.py
├── data/
│   ├── iceplant/
│   │   ├── core_clock_units.tsv
│   │   ├── gene_groups.tsv
│   │   ├── regulator_candidates.tsv
│   │   └── sample_table.tsv
│   ├── orthologs/
│   │   ├── regulator_panel.tsv
│   │   └── species_tree.nwk
│   └── sedum/
│       ├── ena_filereport.tsv
│       ├── gene_groups.tsv
│       └── sample_table.tsv
└── env/
    ├── orthology.yml
    ├── python.yml
    ├── quant.yml
    ├── r-de.yml
    ├── r-main.yml
    └── readmap.yml
```
