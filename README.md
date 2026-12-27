# Integrative multi-omics subtyping of TCGA lung adenocarcinoma

Integrative subtyping of TCGA-LUAD using four omics layers (RNA-seq, DNA methylation,
copy number, RPPA protein) with MOFA+, followed by survival and biological
characterization of the subtypes.

**Contents:** [Key results](#key-results) · [Workflow](#workflow) · [Abstract](#abstract) ·
[Introduction](#introduction) · [Methods](#methods) · [Results](#results) ·
[Discussion](#discussion) · [Conclusion](#conclusion) · [How to run](#how-to-run) ·
[References](#references)

## Key results

317 primary tumours with all four layers were integrated with MOFA+ and clustered into
four stable subtypes (k chosen blind to survival; subsampling stability ARI = 0.82).

| Subtype | n | Defining features | Survival |
|---|---|---|---|
| S1 Differentiated | 103 | Lung-lineage markers high, low proliferation, lowest mutation burden, 66% female | Best |
| S2 Immune-inflamed | 92 | Interferon and inflammatory signalling, highest PD-L1 and CD8A | Intermediate |
| S3 Proliferative | 70 | SMARCA4 (25%) and KEAP1 mutations, NRF2 activation, lineage loss, highest TMB | Worst (adjusted HR 1.79 vs S1) |
| S4 KRAS/STK11 | 52 | KRAS and STK11 co-mutation (46% each), immune-cold | Intermediate |

Subtypes were independent of stage and robust to removal of sex-chromosome features.

## Workflow

```mermaid
flowchart TD
    subgraph S01["01_multiomics_day1to3.R"]
        A["TCGA-LUAD<br/>curatedTCGAData v2.1.1"] --> B["RNA-seq"]
        A --> C["DNA methylation<br/>450K array"]
        A --> D["Copy number<br/>GISTIC"]
        A --> E["RPPA protein"]
        A --> M["Somatic mutations<br/>annotation only"]
        B --> P["Preprocessing<br/>filter missing values, remove X/Y features,<br/>top-variance features per layer"]
        C --> P
        D --> P
        E --> P
        P --> F["317 patients<br/>with all 4 layers"]
        F --> G["MOFA+<br/>15 latent factors"]
    end

    subgraph S02["02_select_factors_and_k.R"]
        H["Factor selection<br/>7 informative factors"] --> I["k-means, k = 2 to 5<br/>silhouette, stability, cluster size"]
    end

    subgraph S03["03_survival_clinical.R"]
        J["4 subtypes<br/>chosen blind to survival"] --> K["Survival and clinical<br/>Kaplan-Meier, adjusted Cox"]
    end

    subgraph S04["04_subtype_biology.R"]
        L["Differential expression<br/>limma: genes and proteins"] --> Q["Hallmark pathways<br/>GSEA"]
        N["Driver mutations<br/>and TMB"]
        O["Factor weights<br/>and marker panel"]
    end

    subgraph S05["05_figures.R"]
        R["Figures<br/>PDF and PNG"]
    end

    G --> H
    I --> J
    J --> L
    J --> N
    J --> O
    M --> N
    K --> R
    Q --> R
    N --> R
    O --> R
```

![Study workflow](figures/Fig1_workflow.png)

---

## Abstract

**Background.** Lung adenocarcinoma (LUAD) is molecularly heterogeneous, and subtypes defined from a single data type capture only part of that variation. We asked whether integrating four omics layers identifies clinically and biologically distinct LUAD subtypes.

**Methods.** We analysed 317 primary tumours from The Cancer Genome Atlas (TCGA-LUAD) with matched RNA-seq, DNA methylation, copy-number and reverse-phase protein array (RPPA) data. After per-layer preprocessing and removal of sex-chromosome features, we integrated the layers with Multi-Omics Factor Analysis (MOFA+). Patients were clustered by k-means on seven informative factors, with k chosen from silhouette width, subsampling stability and cluster size, without reference to survival. Subtypes were characterised by survival analysis, driver mutations, differential expression and Hallmark pathway enrichment.

**Results.** MOFA+ identified factors tracking global methylation, copy-number burden and shared multi-omic programmes. Four subtypes emerged (stability ARI 0.82): a differentiated, low-proliferative subtype (S1, n = 103) with the best survival; an immune-inflamed subtype with high interferon signalling and PD-L1 expression (S2, n = 92); a proliferative subtype enriched for SMARCA4 (25%, FDR = 0.005) and KEAP1 mutations with NRF2 activation and lineage-marker loss (S3, n = 70); and an immune-cold subtype enriched for co-occurring KRAS and STK11 mutations (S4, n = 52). S3 had higher hazard of death than S1 after adjustment for stage, age and sex (HR 1.79, 95% CI 1.05–3.07), although the overall survival difference was not significant (log-rank p = 0.10). Subtypes were independent of stage (p = 0.85) and associated with sex (p = 0.001).

**Conclusion.** Unsupervised multi-omics integration recovers known LUAD biology, including the KRAS/STK11 immune-cold group, and adds protein-level and epigenetic context. These subtypes are candidates for validation in independent cohorts.

## Introduction

Lung adenocarcinoma is the most common histological type of lung cancer and a leading cause of cancer death worldwide. Tumours that look alike under the microscope differ widely in their driver mutations, chromosomal instability, immune infiltration and response to therapy.

The TCGA lung adenocarcinoma study (2014) described three expression subtypes: terminal respiratory unit, proximal-inflammatory and proximal-proliferative. Later work identified mutation-defined groups with distinct behaviour, notably tumours with co-occurring KRAS and STK11 mutations, which tend to be immune-cold and respond poorly to immune checkpoint inhibitors. Each of these classifications draws on one or two data types.

Tumour biology operates across several molecular layers at once. Copy-number changes alter gene dosage, DNA methylation regulates transcription, and protein levels and phosphorylation determine pathway activity. Integrating these layers can reveal programmes that no single layer shows clearly, and can separate technical noise from shared biological signal.

Multi-Omics Factor Analysis (MOFA+) is a Bayesian framework that learns a small set of latent factors shared across data types measured on the same samples. Each factor has a score per patient, a weight per feature and a measure of how much variance it explains in each layer, which makes the model interpretable.

This project had three aims:

1. Integrate RNA-seq, DNA methylation, copy-number and protein data from TCGA-LUAD with MOFA+.
2. Identify integrative molecular subtypes using a cluster-selection procedure blind to clinical outcome.
3. Characterise the subtypes by survival, clinical features, driver mutations, gene and protein expression and pathway activity, and relate them to known LUAD biology.

## Methods

### Data

TCGA-LUAD data were obtained with the curatedTCGAData Bioconductor package (version 2.1.1) as a MultiAssayExperiment and restricted to primary tumours. Five assays were used: normalised RNA-seq (RNASeq2GeneNorm), Illumina 450K DNA methylation, gene-level GISTIC copy-number scores, RPPA protein data and somatic mutations. Clinical variables came from the same object. Mutations were used only to annotate subtypes, not as an integration input.

### Preprocessing

Each layer was processed separately and restricted to the 317 patients with all four integration layers.

| Layer | Processing | Features used |
|---|---|---|
| RNA-seq | Provided on log2 scale; genes with >10% missing values removed | Top 3,000 by variance |
| DNA methylation | Probes on X/Y removed; probes with >10% missing removed; beta values bounded to [0.001, 0.999] and converted to M-values | Top 5,000 by variance |
| Copy number | Continuous gene-level GISTIC scores; gene symbols from row annotation | Top 3,000 by variance |
| RPPA protein | Antibodies with >20% missing values removed | All 195 |

Genes on the X and Y chromosomes (identified from copy-number cytoband annotation), plus XIST and TSIX, were removed from the RNA and copy-number layers to prevent sex from driving the factors. Feature names were suffixed by layer to keep them unique. Per-layer principal component analysis was used to check for outliers.

### Multi-omics integration

MOFA+ (MOFA2 R package with mofapy2 0.7.3) was trained with 15 factors, Gaussian likelihoods, views scaled to unit variance, medium convergence mode and seed 42. Factors were retained for clustering if they explained at least 2% of variance in two or more layers, or at least 5% in any one layer; this kept Factors 1–7.

### Choice of subtypes

Patients were clustered by k-means (50 starts) on the seven retained factors for k = 2 to 5. Each k was assessed by mean silhouette width, stability (mean adjusted Rand index between the full clustering and 50 reclusterings of random 80% subsamples) and smallest cluster size. k was fixed before any survival analysis. Final subtypes used k-means with 100 starts and were labelled S1–S4 by size.

### Survival and clinical analysis

Overall survival was measured from diagnosis to death or last follow-up. Survival was compared with Kaplan–Meier curves, log-rank tests and pairwise log-rank tests with Benjamini–Hochberg correction. A Cox proportional hazards model included subtype (S1 as reference), stage (I, II, III–IV), age and sex; a likelihood-ratio test assessed whether subtype improved a model with the clinical covariates. Associations with stage and sex used Fisher's exact test, and age and pack-years used the Kruskal–Wallis test. A k = 2 solution served as a sensitivity analysis.

### Biological characterisation

- **Mutations.** Non-silent mutations in 16 LUAD driver genes were compared across subtypes with Fisher's exact test (Monte Carlo, 10,000 replicates) and Benjamini–Hochberg correction. The non-silent mutation count served as a tumour mutation burden proxy.
- **Differential expression.** Each subtype was compared with the average of the other three using limma, for all genes passing filters (15,566) and all 195 proteins.
- **Pathways.** Genes were ranked by the limma moderated t-statistic and tested for MSigDB Hallmark gene sets with GSEA (clusterProfiler).
- **Factor interpretation and markers.** Top-weighted genes and proteins on Factors 3 and 4 were inspected, and mean z-scores of marker genes for lung lineage, proliferation, immune infiltration and the NRF2 pathway were compared across subtypes.

### Software and computing

Analyses used R 4.5.2 and Bioconductor 3.22 on the Northeastern University Explorer HPC cluster through RStudio Server (Open OnDemand). Key packages were curatedTCGAData, MultiAssayExperiment, TCGAutils, MOFA2, cluster, survival, survminer, limma, clusterProfiler, msigdbr and ggplot2.

## Results

### Cohort

Of 515 to 516 LUAD tumours with RNA-seq or copy-number data, 317 had all four integration layers; RPPA, available for 365 tumours, was the limiting layer. Survival analysis included 307 patients with follow-up (120 deaths), and the adjusted Cox model 293 patients with complete covariates (113 deaths). Mutation data were available for 149 of the 317 patients.

### MOFA+ factors capture genomic instability and shared programmes

The model explained about 64% of copy-number variance, 44% of methylation, 32% of RNA and 15% of protein variance. The weaker protein fit is expected given the small, noisy RPPA panel.

- **Factor 1 (global methylation)** explained about 24% of methylation variance and correlated with mean methylation per tumour (r = −0.98); high scores indicate global hypomethylation.
- **Factor 2 (copy-number burden)** explained about 17% of copy-number variance and correlated with mean copy-number level (r = 0.84).
- **Factors 3 and 4 (shared programmes)** each explained 2–7% of variance in all four layers. Factor 3 contrasted lung-lineage genes (SFTPB, PGC, ASCL1; TTF1 protein) with squamous-like and stromal genes (KRT16, HMGA2, COL11A1) and with Cyclin B1, Fibronectin and PAI-1 proteins. Factor 4 contrasted alveolar genes (NAPSA, MUC21) and active-signalling proteins (phospho-EGFR Y1068, phospho-AKT S473, TTF1) with SERPINB5, PITX1, Cyclin B1 and ASNS.

MOFA+ flagged Factors 1 and 2 as correlated with overall signal level. Because these factors track global methylation and copy-number burden, this reflects known variation in genomic stability rather than a normalisation artefact.

| | |
|---|---|
| ![Variance explained per factor](figures/Fig2a_variance_per_factor.png) | ![Total variance explained](figures/Fig2b_variance_total.png) |

*Figure 2. Left: percentage of variance explained by each MOFA+ factor in each layer; asterisks mark the seven factors used for clustering. Right: total variance explained per layer.*

### Four stable subtypes

k = 4 gave the best balance of stability and cluster size. Silhouette widths were low for all k (0.15–0.20), indicating subtypes that lie on a continuum rather than form sharply separated groups.

| k | Silhouette | Stability (ARI) | Smallest cluster | Cluster sizes |
|---|---|---|---|---|
| 2 | 0.196 | 0.768 | 115 | 202 / 115 |
| 3 | 0.147 | 0.684 | 85 | 122 / 110 / 85 |
| **4** | **0.170** | **0.822** | **52** | **103 / 92 / 70 / 52** |
| 5 | 0.186 | 0.907 | 29 | 92 / 91 / 71 / 34 / 29 |

![Choice of k](figures/FigS1_k_selection.png)

*Figure S1. Silhouette width, subsampling stability and smallest cluster size for k = 2 to 5; dashed line marks the chosen k = 4.*

k = 5 was more stable but produced a cluster of 29 patients, too small for survival comparisons. In factor space, S4 had the highest copy-number burden, S3 the strongest hypomethylation, S2 the highest global methylation and S1 a quiet copy-number profile with high Factor 3 and 4 scores.

| | |
|---|---|
| ![Factor 1 vs Factor 2](figures/Fig3a_factor1_vs_factor2.png) | ![Factor 3 vs Factor 4](figures/Fig3b_factor3_vs_factor4.png) |

*Figure 3. Patients in MOFA+ factor space coloured by subtype. Left: Factor 1 (global methylation) vs Factor 2 (copy-number burden). Right: Factors 3 and 4, the shared multi-omic programmes.*

### Survival differences and clinical associations

The overall survival difference across subtypes was not significant (log-rank p = 0.10). S1 had fewer deaths than expected (29 observed vs 40.7 expected). In the adjusted Cox model, S3 had a significantly higher hazard than S1, and S2 showed a similar trend.

| Term | Hazard ratio (95% CI) | p |
|---|---|---|
| S2 vs S1 | 1.56 (0.94–2.58) | 0.087 |
| S3 vs S1 | 1.79 (1.05–3.07) | 0.034 |
| S4 vs S1 | 1.52 (0.84–2.76) | 0.17 |
| Stage II vs I | 2.01 (1.24–3.24) | 0.004 |
| Stage III–IV vs I | 2.94 (1.89–4.57) | <0.001 |
| Age (per year) | 1.01 (0.99–1.03) | 0.46 |
| Male vs female | 0.85 (0.58–1.24) | 0.39 |

| | |
|---|---|
| ![Kaplan-Meier overall survival](figures/Fig5_KM_overall_survival.png) | ![Adjusted Cox model](figures/Fig6_cox_forest.png) |

*Figure 5 (left). Kaplan–Meier overall survival by subtype with log-rank p-value and number at risk. Figure 6 (right). Hazard ratios (95% CI, log scale) from the Cox model adjusted for stage, age and sex; S1 is the reference.*

Adding subtype to a model with stage, age and sex did not significantly improve fit (likelihood-ratio p = 0.15; concordance 0.70). The k = 2 split showed no survival difference (p = 1.0), so the prognostic signal lies in the finer four-subtype structure.

Subtypes were independent of stage (p = 0.85) and age (p = 0.13) but associated with sex (p = 0.001): S1 was 66% female and S3 64% male. Median pack-years ranged from 30 (S1) to 40 (S3), a non-significant difference (p = 0.24).

### Driver mutations

Mutation frequencies differed by subtype. Only SMARCA4 remained significant after correction; STK11, KEAP1 and TP53 showed trends.

| Gene | S1 (%) | S2 (%) | S3 (%) | S4 (%) | FDR |
|---|---|---|---|---|---|
| SMARCA4 | 1.9 | 0.0 | 25.0 | 0.0 | 0.005 |
| STK11 | 16.7 | 10.6 | 20.8 | 45.8 | 0.064 |
| KEAP1 | 14.8 | 8.5 | 37.5 | 29.2 | 0.064 |
| TP53 | 38.9 | 53.2 | 66.7 | 25.0 | 0.064 |
| KRAS | 29.6 | 27.7 | 20.8 | 45.8 | 0.60 |
| EGFR | 16.7 | 14.9 | 8.3 | 16.7 | 0.86 |

Median non-silent mutation counts were 93 (S1), 167 (S2), 283 (S3) and 169 (S4) (Kruskal–Wallis p < 0.001). EGFR mutations were not enriched in any subtype.

![Oncoplot](figures/Fig7_oncoplot.png)

*Figure 7. Non-silent mutations in key LUAD driver genes in 149 patients with mutation data, grouped by subtype, with FDR from Fisher's exact test.*

### Expression and pathway programmes

Each subtype had a distinct transcriptional and pathway profile.

| Subtype | Pathways (GSEA, FDR < 0.05) | Marker and protein features |
|---|---|---|
| S1 Differentiated | E2F, G2M, MYC and mTORC1 targets strongly down (NES −3.1 to −4.1) | SFTPC, NAPSA, NKX2-1 high; proliferation genes and Cyclin B1 low; Caveolin-1 high |
| S2 Immune-inflamed | Interferon-γ and -α response, allograft rejection, inflammatory response and EMT up (NES 3.0–3.5); oxidative phosphorylation down | CD274 (PD-L1) and CD8A highest; Annexin-1 and Syk proteins up |
| S3 Proliferative | E2F, G2M, MYC and mTORC1 targets up (NES 2.8–3.5); inflammatory and interferon-α response down | NKX2-1, NAPSA and TTF1 protein lowest; NRF2 targets TXNRD1 and AKR1C1 up; FoxM1 and Cyclin E1 proteins up |
| S4 KRAS/STK11 | MYC targets, oxidative phosphorylation and unfolded protein response up; interferon-γ and -α, allograft rejection and IL6–JAK–STAT3 down (NES −2.5 to −2.9) | PTPRC, CD8A and CD274 lowest; IGFBP2, c-Kit and FASN proteins up |

![Top genes heatmap](figures/Fig4_top_genes_heatmap.png)

*Figure 4. Expression (row z-scores) of the top 10 up-regulated genes per subtype versus all others; patients grouped by subtype.*

| | |
|---|---|
| ![Hallmark pathways](figures/Fig8_hallmark_heatmap.png) | ![Marker panel](figures/Fig9_marker_panel.png) |

*Figure 8 (left). GSEA normalised enrichment scores for Hallmark pathways, each subtype versus all others; asterisks mark FDR < 0.05. Figure 9 (right). Mean z-scored expression of lung-lineage, proliferation, immune and NRF2-pathway marker genes by subtype.*

### Robustness

Removing sex-chromosome features from the RNA and copy-number layers left subtype assignments unchanged for all 317 patients. Factor 4 remained associated with sex after removal (p = 0.0001), indicating that the sex imbalance between S1 and S3 is biological rather than technical.

## Discussion

Integrating four omics layers in 317 TCGA-LUAD tumours produced four stable subtypes that align with established LUAD biology while adding epigenetic and protein-level context. The subtypes were independent of stage, so they capture molecular variation that standard staging does not.

### Relation to known LUAD subtypes

S1 resembles the terminal respiratory unit subtype of the TCGA 2014 study: it retains lung-lineage markers, has low proliferation and mutation burden, and shows the best survival. That subtype was reported to be enriched for EGFR mutations, but S1 was not. Factor 4, which is high in S1, carried phospho-EGFR (Y1068) and phospho-AKT among its top proteins. This suggests EGFR-pathway activity in S1 that is not explained by EGFR mutation, a finding only visible with protein data.

S2 corresponds to the proximal-inflammatory subtype, with strong interferon signalling, T-cell markers and PD-L1 expression. S3 resembles the proximal-proliferative subtype: highly proliferative, with loss of lineage identity, the highest mutation burden and frequent SMARCA4, KEAP1 and TP53 mutations.

S4 recovers the KRAS/STK11 co-mutant group without supervision. STK11 and KRAS were each mutated in 46% of S4 tumours, TP53 in only 25%, and immune and interferon signatures were the lowest of any subtype. This matches the immune-cold phenotype reported for KRAS/STK11 tumours and supports the biological validity of the integration.

### Clinical implications

S3 combined SMARCA4 and KEAP1 mutations, NRF2 activation and the highest adjusted hazard of death. SMARCA4 and KEAP1 alterations are both associated with poor outcomes in LUAD, offering a mechanistic explanation for this survival pattern. S2 and S4 represent opposite ends of the immune spectrum: S2 is the most plausible candidate for checkpoint-inhibitor benefit and S4 the least. These are hypotheses that would need testing in treated cohorts.

### Limitations

- **No external validation.** Subtypes were derived and characterised in one cohort; replication in CPTAC or other cohorts is needed.
- **Modest survival evidence.** The overall log-rank test was not significant, and subtype did not significantly improve the adjusted model. The S3 versus S1 result is one of several comparisons and should be read as suggestive.
- **Limited mutation coverage.** Mutations were available for 149 of 317 patients, reducing power; only SMARCA4 passed multiple-testing correction.
- **Limited proteome.** RPPA measures about 200 proteins, and the protein layer was the least well explained.
- **Continuous structure.** Low silhouette widths indicate subtypes on a continuum, so assignments near cluster boundaries are uncertain.
- **Analysis choices.** Results depend on feature selection, the number of factors, factor filtering and the clustering method; only sex-chromosome removal and a k = 2 solution were tested as sensitivity analyses.
- **Possible confounding.** Tumour purity was not explicitly modelled and may contribute to Factors 1 and 2.

### Future work

- Validate the subtypes in CPTAC LUAD, which provides deep mass-spectrometry proteomics and phosphoproteomics on matched tumours.
- Estimate tumour purity and immune composition (for example ESTIMATE or CIBERSORTx) and test their contribution to the factors.
- Compare MOFA+ with other integration methods such as Similarity Network Fusion and iClusterPlus.
- Build a classifier from the top features to assign subtypes to new tumours, and test subtype associations with treatment response.

## Conclusion

MOFA+ integration of RNA-seq, DNA methylation, copy-number and protein data identified four stable LUAD subtypes: differentiated, immune-inflamed, proliferative SMARCA4/KEAP1-enriched, and immune-cold KRAS/STK11-enriched. The subtypes were independent of stage, recovered known LUAD groups without supervision, and showed a trend toward differential survival, with the proliferative subtype at highest adjusted risk. Protein-level data suggested EGFR-pathway activity in the differentiated subtype beyond EGFR mutation status. Validation in an independent proteogenomic cohort is the key next step.

---

## How to run

### Pipeline

Run the scripts in order from the project folder:

| Script | What it does |
|---|---|
| `00_install_packages.R` | Installs required R and Bioconductor packages |
| `01_multiomics_day1to3.R` | Downloads data, preprocesses the four layers, trains MOFA+ |
| `02_select_factors_and_k.R` | Selects informative factors and compares k = 2 to 5 |
| `03_survival_clinical.R` | Assigns final subtypes; survival, Cox and clinical analyses |
| `04_subtype_biology.R` | Mutations, differential expression, Hallmark GSEA, markers |
| `05_figures.R` | Produces all figures |

```r
source("01_multiomics_day1to3.R")
source("02_select_factors_and_k.R")
source("03_survival_clinical.R")
source("04_subtype_biology.R")
source("05_figures.R")
```

Scripts 02 to 05 read their inputs from disk, so they can be run in a fresh R session
without rerunning 01. All figures are in the [`figures/`](figures/) folder.

### Data

TCGA-LUAD via the `curatedTCGAData` Bioconductor package (v2.1.1). Data are downloaded
at run time and are not stored in this repository.

### Environment notes (Northeastern Explorer HPC)

R 4.5.2, Bioconductor 3.22, RStudio Server via Open OnDemand.

- Request at least 32 GB of memory for script 01 (the methylation matrix is large).
- The ExperimentHub cache is set to `/scratch` inside the scripts.
- Pathway analysis is forced to run on a single core to stay within the RStudio session memory limit.
- If you see `namespace ... is already loaded, but >= ... is required`, quit the R session fully and start a new one before running the script.

## References

1. Cancer Genome Atlas Research Network. Comprehensive molecular profiling of lung adenocarcinoma. *Nature* 2014;511:543–550.
2. Argelaguet R, et al. Multi-Omics Factor Analysis — a framework for unsupervised integration of multi-omics data sets. *Mol Syst Biol* 2018;14:e8124.
3. Argelaguet R, et al. MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol* 2020;21:111.
4. Ramos M, et al. Software for the integration of multiomics experiments in Bioconductor. *Cancer Res* 2017;77:e39–e42.
5. Skoulidis F, et al. STK11/LKB1 mutations and PD-1 inhibitor resistance in KRAS-mutant lung adenocarcinoma. *Cancer Discov* 2018;8:822–835.
6. Ritchie ME, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47.
7. Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proc Natl Acad Sci USA* 2005;102:15545–15550.
8. Liberzon A, et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Syst* 2015;1:417–425.
9. Yu G, et al. clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS* 2012;16:284–287.
