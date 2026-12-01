# ice-plant-genomics

Code to reproduce the results of *"Shared gene regulatory reprogramming during the C3 to CAM transition in facultative CAM species of independent origin"*.

```text
.
├── 01_genome_assembly/
│   ├── flye_assembly.sbatch
│   ├── pilon_polishing.sbatch
│   └── busco_genome.sbatch
├── 02_annotation_maker2/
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
└── 06_differential_expression/
    ├── run_de.sbatch
    ├── go_enrichment.sbatch
    ├── gene_panel.csv
    └── scripts/
        ├── common.R
        ├── 01_prepare.R
        ├── 02_qc.R
        ├── 03_glm_contrasts.R
        ├── 04_rhythm.R
        ├── 05_clusters.R
        ├── 06_gene_panel.R
        ├── 07_sensitivity.R
        └── 08_go_enrichment.R
```
