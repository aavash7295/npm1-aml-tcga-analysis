# NPM1-mutant vs wildtype AML: expression, pathways and survival (TCGA-LAML)

An end-to-end analysis of public RNA-seq and clinical data from 149 adult acute myeloid leukemia (AML) patients in The Cancer Genome Atlas (TCGA-LAML). It compares patients with and without an **NPM1 mutation**, the most common mutation in AML, to find the genes and pathways that distinguish them, and tests whether NPM1 status is linked to survival.

## Key results

- **3,482 genes** are differentially expressed between NPM1-mutant (n = 36) and wildtype (n = 113) patients (FDR < 0.05): **162 up** and **341 down** with at least a 2-fold change.
- The strongest signal is the **HOX gene program**: HOXA and HOXB genes, MEIS1 and PBX3 are switched on in NPM1-mutant AML (e.g. HOXA9 log2FC = 3.24, p = 1.5e-23).
- Pathway enrichment confirms it: the top pathway is *anterior/posterior pattern specification* (FDR 1.3e-09). Down-regulated genes point to the stem/progenitor markers **CD34, KIT** and **HLA class II** (KEGG *hematopoietic cell lineage*, FDR 0.002), matching the known CD34-negative, HLA-DR-negative profile of NPM1-mutant AML.
- In survival analysis, NPM1 alone showed no benefit (log-rank p = 0.29), but **58% of NPM1-mutant patients also carried a FLT3 mutation** (vs 18% of wildtype). After adjusting for FLT3, age and cytogenetic risk in a Cox model, the NPM1 hazard ratio moved from **1.20 to 0.74**, the favorable direction reported clinically. FLT3 (HR 2.41), age and favorable cytogenetics were independent predictors.

![Volcano plot](figures/volcano_plot.png)

## Data

All data are public. Raw files are not included in this repository (they are large); download them into `data/raw/` as described below.

| Data | Source | File(s) | Used for |
|---|---|---|---|
| Gene expression (STAR counts, log2(count + 1)) | [UCSC Xena](https://xenabrowser.net/), GDC TCGA-LAML hub | `TCGA-LAML.star_counts.tsv.gz` | expression analysis (151 patients) |
| Gene ID → symbol map (GENCODE v36) | UCSC Xena, GDC hub | gene probe map, saved as `gene_map.tsv` | gene names |
| Overall survival | UCSC Xena, GDC TCGA-LAML hub | `TCGA-LAML.survival.tsv.gz` | Kaplan–Meier, Cox |
| Somatic mutations, sample and patient clinical data | [cBioPortal](https://www.cbioportal.org/), study *Acute Myeloid Leukemia (TCGA, NEJM 2013)* (`laml_tcga_pub`) | `data_mutations.txt`, `data_clinical_sample.txt`, `data_clinical_patient.txt` | NPM1 and FLT3 status, age, cytogenetic risk |

cBioPortal was used for mutations because it has calls for all 200 study patients (the Xena mutation file overlapped with only 114 RNA-seq patients).

### Study groups

| Step | Patients |
|---|---|
| Sequenced (cBioPortal) | 200 |
| With RNA-seq | 151 |
| Excluded (NPM1 missense/nonsense only, unclear effect) | 2 |
| **Final** | **149: 36 NPM1-mutant (frameshift insertion) vs 113 wildtype** |
| With survival data | 131 (33 vs 98; 80 deaths) |

## Methods

1. **Preprocessing:** converted Xena's log2(count + 1) values back to raw counts; checked library sizes (20.2–50.5 M reads, no outliers).
2. **Filtering and normalization:** kept genes with CPM ≥ 1 in at least 36 samples (19,908 of 60,660 genes); normalized as log2(CPM + 1).
3. **PCA:** on the 2,000 most variable genes (PC1 15.1%, PC2 10.7%).
4. **Differential expression:** Welch t-test per gene, Benjamini–Hochberg FDR; significant = FDR < 0.05 and |log2FC| ≥ 1.
5. **Visualization:** volcano plot; heatmap of the top 50 genes (z-scored per gene).
6. **Pathway enrichment:** over-representation analysis with Enrichr (via `gseapy`) against GO Biological Process 2023 and KEGG 2021 Human.
7. **Survival:** Kaplan–Meier curves with a log-rank test; Cox proportional hazards models (NPM1 alone, then adjusted for FLT3 mutation, age and cytogenetic risk group) with `lifelines`.

## Results

### Expression differences

| | |
|---|---|
| ![PCA](figures/pca_npm1.png) | ![Heatmap of top 50 genes](figures/heatmap_top50.png) |

NPM1-mutant patients separate along PC2 and share a uniform HOX/MEIS1/PBX3-high signature. The wildtype group is heterogeneous: some wildtype samples are also HOX-high, likely other HOX-driven subtypes such as KMT2A-rearranged AML.

### Pathways

![Pathways enriched in up-regulated genes](figures/enrichment_up.png)

- **Up in NPM1-mutant:** 7 GO terms, all driven by HOX genes (developmental patterning).
- **Down in NPM1-mutant:** no GO term passed FDR < 0.05 (consistent with the heterogeneous wildtype group); 32 KEGG pathways, led biologically by *hematopoietic cell lineage* (CD34, KIT, HLA class II).
- Some KEGG names are misleading: *synapse* pathways reflect shared G-protein/calcium-signaling genes, and *Malaria* reflects red-blood-cell genes (HBB, HBA1/2, GYPA).

### Survival

| | |
|---|---|
| ![Kaplan–Meier curves](figures/km_npm1.png) | ![Cox forest plot](figures/cox_forest.png) |

| Factor | Unadjusted HR (95% CI), p | Adjusted HR (95% CI), p |
|---|---|---|
| NPM1 mutant | 1.20 (0.73–1.98), 0.48 | 0.74 (0.37–1.46), 0.38 |
| FLT3 mutant | – | 2.41 (1.32–4.40), < 0.005 |
| Age (per year) | – | 1.03 (1.02–1.05), < 0.005 |
| Cytogenetics: good vs intermediate | – | 0.34 (0.15–0.74), 0.01 |
| Cytogenetics: poor vs intermediate | – | 1.46 (0.80–2.67), 0.22 |

n = 129 (2 patients with undetermined cytogenetics excluded), 78 deaths. Concordance 0.51 → 0.72.

The unadjusted comparison is confounded by FLT3 co-mutation and by favorable-risk cytogenetics in the wildtype group. After adjustment, NPM1 points in the favorable direction, but the effect is not significant, likely because of the small mutant group.

## Repository structure

```
aml_project/
├── README.md
├── requirements.txt
├── data/
│   ├── raw/              # downloaded data (not tracked; see Data)
│   └── processed/        # patients.csv tracked; large matrices recreated by the notebooks
├── notebooks/
│   ├── 01_*.ipynb        # data exploration and NPM1 study groups
│   ├── 02_*.ipynb        # raw counts, library-size QC, gene filtering
│   ├── 03_*.ipynb        # survival data
│   ├── 04_*.ipynb        # normalization (CPM, log2)
│   ├── 05_*.ipynb        # PCA
│   ├── 06_*.ipynb        # differential expression
│   ├── 07_*.ipynb        # gene annotation and volcano plot
│   ├── 08_*.ipynb        # heatmap
│   ├── 09_*.ipynb        # pathway enrichment
│   └── 10_*.ipynb        # Kaplan–Meier and Cox regression
├── results/              # DE and enrichment tables (CSV)
└── figures/              # all plots (PNG)
```

| Notebooks | Part |
|---|---|
| 01–04 | data preparation |
| 05–08 | expression analysis |
| 09 | pathways |
| 10 | survival |

## How to run

1. Clone the repository and install the packages (Python 3.10+):
   ```bash
git clone https://github.com/aavash7295/npm1-aml-tcga-analysis.git
cd npm1-aml-tcga-analysis
pip install -r requirements.txt
   ```
2. Download the data listed under [Data](#data) into `data/raw/` (extract the cBioPortal archive into `data/raw/laml_tcga_pub/`, and save the GENCODE v36 probe map as `data/raw/gene_map.tsv`).
3. Run the notebooks in order, 01 → 10. Each notebook lists its inputs and outputs at the top.

Note: pathway enrichment (notebook 09) sends gene lists to the Enrichr web service, so it needs an internet connection.

## Tools

Python · pandas · NumPy · SciPy · scikit-learn · matplotlib · seaborn · gseapy (Enrichr) · lifelines · Jupyter · Git

## Limitations

- **Statistical test:** a Welch t-test on log-CPM values is a simple, transparent approach; count-based methods such as DESeq2 or edgeR model RNA-seq data more precisely.
- **Sample size:** only 36 NPM1-mutant patients (33 with survival data), which limits power, especially for survival.
- **FLT3:** any FLT3 mutation was used; FLT3-ITD specifically carries most of the prognostic weight.
- **Treatment:** therapy and transplant were not modeled.
- **Enrichment:** over-representation analysis depends on the significance cutoffs; a ranked method (GSEA) would use all genes.

## Reference

The Cancer Genome Atlas Research Network. Genomic and epigenomic landscapes of adult de novo acute myeloid leukemia. *New England Journal of Medicine* 368, 2059–2074 (2013).

## Author

**Aavash Pant**, MS Bioinformatics student, George Mason University

