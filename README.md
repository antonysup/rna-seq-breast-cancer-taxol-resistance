# RNA-Seq Analysis of Paclitaxel-Resistant MCF-7 Breast Cancer Cells
 
## Overview
 
Paclitaxel resistance is a major challenge in breast cancer treatment. This project uses RNA-Seq to investigate the transcriptomic changes associated with paclitaxel resistance in MCF-7 breast cancer cells.
 
## Objectives
 
- Identify differentially expressed genes (DEGs)
- Perform GO and pathway enrichment analysis
- Conduct Gene Set Enrichment Analysis (GSEA) and Gene Set Variation Analysis (GSVA)
- Identify network modules (MCODE) and hub genes (cytoHubba) in Cytoscape
 
## Dataset
 
Public data from the Gene Expression Omnibus (GEO). Accession: **[add GSE accession]**
 
| Sample | SRA run | Group |
|---|---|---|
| RS19 | SRR32240819 | Paclitaxel-resistant |
| RS20 | SRR32240820 | Paclitaxel-resistant |
| RS21 | SRR32240821 | Paclitaxel-resistant |
| SS25 | SRR32240825 | Parental (sensitive) |
| SS26 | SRR32240826 | Parental (sensitive) |
| SS27 | SRR32240827 | Parental (sensitive) |
 
## Workflow
 
```
FastQC → Kallisto → tximport → Filtering and TMM normalisation → PCA
→ limma-voom → GO / GSEA / GSVA → MCODE and cytoHubba
```
 
## Methods
 
- **Quantification:** Kallisto, summarised to gene level with tximport (EnsDb.Hsapiens.v86)
- **Filtering:** genes with CPM > 1 in at least 3 samples
- **Normalisation:** TMM (edgeR)
- **Differential expression:** limma-voom, resistant vs sensitive
- **DEG thresholds:** |log2FC| ≥ 2 and BH-adjusted p < 0.01
- **GO and pathways:** gprofiler2 (GO, KEGG, Reactome), up and down genes tested separately against all tested genes
- **GSEA and GSVA:** clusterProfiler and GSVA with MSigDB C2 canonical pathways (v2023.2)
- **Network analysis:** modules identified with MCODE and hub genes ranked with cytoHubba in Cytoscape
 
## Results
 
**1,250 differentially expressed genes:** 709 upregulated and 541 downregulated in resistant cells.
 
### PCA
![PCA plot](results/figures/03_PCA.png)
 
### Volcano plot
![Volcano plot](results/figures/05_volcano.png)
 
### Heatmap of DEGs
![Heatmap](results/figures/06_heatmap_all_DEGs.png)
 
### GO and pathway enrichment
![GO enrichment](results/figures/09_GO_manhattan.png)
 
### Network modules (MCODE)
**Cluster 1: histone genes**
![Cluster 1](results/figures/13_MCODE_cluster1.png)
 
**Cluster 2: mainly interferon response genes**
![Cluster 2](results/figures/14_MCODE_cluster2.png)
 
All figures are in [`results/figures`](results/figures) and all tables in [`results/tables`](results/tables).
 
## Scripts
 
| Script | Purpose |
|---|---|
| `01_preprocessing.R` | Import Kallisto output |
| `02_DataWrangling.R` | Filtering, normalisation, violin plots |
| `03__PCA.R` | PCA and group averages |
| `04_diffGenes.R` | Differential expression and volcano plot |
| `05_Heatmaps.R` | Clustering and heatmaps |
| `06_FunctionalEnrichment.R` | GO, GSEA and GSVA |
 
Run the scripts in order, in the same R session. You need `studydesign.txt`, one Kallisto `abundance.tsv` per sample and the MSigDB C2 canonical pathways GMT file.
 
## Tools
 
R, Kallisto, FastQC, tximport, edgeR, limma, gprofiler2, clusterProfiler, GSVA, Cytoscape, MCODE, cytoHubba
 
## Skills Demonstrated
 
- RNA-Seq analysis
- Differential expression analysis
- Functional enrichment
- Network biology
- Biological data interpretation
 
