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
PC1 (87.5% of variance) separates resistant from parental samples. PC2 (6.1%) mainly captures variability among the parental replicates and does not separate the groups.
![PCA plot](results/figures/03_PCA.png)

### Volcano plot
The dashed vertical lines mark |log2FC| = 1; the DEG cutoff is |log2FC| > 2.
![Volcano plot](results/figures/05_volcano.png)

### Heatmap of DEGs
![Heatmap](results/figures/06_heatmap_all_DEGs.png)

### Largest expression changes
 
| Upregulated | log2FC | Downregulated | log2FC |
|---|---|---|---|
| RAMP3 | 12.9 | PSAT1 | -11.4 |
| ABCB1 | 12.6 | PRAME | -10.7 |
| CA2 | 11.3 | IL20 | -9.5 |
| SHH | 11.1 | GUCY1A3 | -9.3 |
| CT83 | 10.7 | BGN | -9.2 |
 
*ABCB1* encodes the P-glycoprotein drug efflux pump, a known mechanism of paclitaxel resistance.

### GO and pathway enrichment
Upregulated genes: cell periphery, plasma membrane, cell adhesion, extracellular matrix and development terms.
Downregulated genes: plasma membrane and G protein-coupled receptor signalling terms.
![GO enrichment](results/figures/09_GO_manhattan.png)

### GSEA
13 gene sets were significant (adjusted p < 0.05).

Enriched in resistant cells (10), including interferon α/β signalling, extracellular matrix organisation and degradation, and keratinisation.
Enriched in parental cells (3): monoamine GPCRs, amine ligand-binding receptors and rRNA processing.

![GSEA](results/figures/11_GSEA_bubble.png)

### GSVA
The table lists 50 gene sets ranked by log fold change, of which 36 have adjusted p < 0.05. Interferon-related sets are among the top hits.

![GSVA](results/figures/12_GSVA_heatmap.png)


### Network modules (MCODE)
**Cluster 1: histone genes**
![Cluster 1](results/figures/13_MCODE_cluster1.png)

**Cluster 2: mainly interferon response genes**
![Cluster 2](results/figures/14_MCODE_cluster2.png)

All figures are in [`results/figures`](results/figures) and all tables in [`results/tables`](results/tables).

### Limitations
The analysis uses three samples per group from one cell line, and the findings have not been experimentally validated here.
