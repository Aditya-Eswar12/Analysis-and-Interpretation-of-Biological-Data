# Single-cell transcriptomics of asthmatic and healthy lung

**BT3041 — Analysis and Interpretation of Biological Data, IIT Madras.**
Term project, Group 5. Author list on the title slide of
`BT3041 - Term Project.pdf`.

Comparing gene expression in individual lung cells from an asthmatic donor
against healthy donors, across 13 annotated cell types: quality filtering,
dimensionality reduction, clustering, per-cell-type classification, and
differential expression testing.

---

## Data

| | |
|---|---|
| Accession | [GSE130148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130148) |
| Source project | Human Cell Atlas — *A cellular census of human lungs identifies novel cell states in health and in asthma* |
| Technology | Drop-seq |
| Cells | 10,360 (10,228 after outlier removal) |
| Genes | 16,327 |
| Donors | 4 — `ASK428`, `ASK440`, `ASK452`, `ASK454`, relabelled `Dropseq_1`…`Dropseq_4` |
| Cell types | 13 (annotations supplied with the dataset, not derived here) |

The count matrix and barcode metadata are not committed here. They are available
from GEO at the accession above, and the specific files used are in
[this Drive folder](https://drive.google.com/drive/folders/1o23aMoNX1Augnrv_16uFDJEnwoXP-ClB?usp=sharing).

Cells per annotated cell type:

| Cell type | Cells | Cell type | Cells |
|---|---|---|---|
| Macrophages | 2,878 | Type 1 | 424 |
| Type 2 (alveolar) | 1,410 | Endothelium | 360 |
| B cell | 1,250 | NK cell | 354 |
| T cell | 827 | Fibroblast | 204 |
| Secretory | 706 | Lymphatic | 195 |
| Mast cell | 660 | | |
| Transformed epithelium | 659 | **Total** | **10,360** |

---

## Important limitation — read this before the results

**One of the four donors is asthmatic.** In the code the disease label is
literally `is patient = 1 if ID == 'Dropseq_1' else 0`, so the disease variable
and the donor variable are the same variable. Every cell labelled "diseased"
comes from one individual, and 2,168 of the 10,228 retained cells are that
donor's.

Any gene that separates the two groups therefore separates **that person** from
three others, and the candidate causes include age, sex, ancestry, smoking
history, medication, tissue handling and sequencing batch — with asthma
somewhere in that list. With n = 1 in the group of interest there is no
statistical way to isolate the disease effect.

So the output of this analysis should be read as a **single-donor comparison**,
not as a disease comparison, and any gene list from it is a candidate list
rather than a set of biomarkers.

A correct analysis of the disease question needs the full multi-donor lung
census and a **pseudobulk** design: aggregate each donor's cells per cell type
into one profile and test across donors with DESeq2 or edgeR, so that the unit
of replication is the donor rather than the cell. Treating 10,360 cells from 4
people as 10,360 independent samples is pseudoreplication, and it is the error
underlying most of what follows.

---

## Pipeline

| Step | File |
|---|---|
| Load the counts, transpose to cells × genes, merge barcode metadata, add the `is patient` column | `cell_code_preprocess_2.py` |
| Outlier removal on `nGene`, `nUMI` and `percent.mito` (Q1 − 5×IQR to Q3 + 5×IQR) | `cell_code_preprocess_2.py` |
| Per-gene filter on the patient/healthy mean-expression ratio | `filterdata.py` |
| Standardisation and a silhouette sweep over k = 2…14 | `clustering.py`, `silhoutte_plott.py` |
| PCA to 8 components, then K-Means with k = 8 | `mainclustering.py` |
| UMAP to 8 components, then K-Means with k = 2 | `umap_cluster.py` |
| One-way ANOVA per gene across the 13 cell types, Benjamini-Hochberg FDR | `hypothesis_testing.ipynb` |
| Mann-Whitney U per gene, patient vs healthy, within one cell type, Benjamini-Hochberg FDR | `DEGs_code_Wilcoxon.py` |
| The same test plotted, significance at adjusted p < 0.05 and \|log2FC\| ≥ 1 | `Volcano_plot_code.py` |

The scripts expect their inputs in the working directory and run independently,
in the order above. `filterdata.py` writes `df_filtered_0.25.csv` and
`df_filtered_0.5.csv`; the clustering scripts read the latter.

---

## Results

- **One-way ANOVA across the 13 cell types:** 12,458 of roughly 16,327 genes are
  significant at FDR < 0.05 after Benjamini-Hochberg correction. Top genes by
  p-value: ADIRF, PTPRCAP, CCDC176, SNTN, ADH1B, TSPAN19, PCYOX1, CCDC19,
  LDLRAD1, WDR54.

  76% of the transcriptome coming out significant is not a biological finding.
  It is what pseudoreplication plus unnormalised counts produces — see
  limitations 1 and 3 below.

- **Silhouette sweep:** peaks at k = 2 and k = 11. The annotated truth is 13
  cell types, so the silhouette criterion is not recovering the annotation.

- **PCA:** 1,000 components explain 40% of the variance; 2,500 explain 67%. The
  variance is spread very thin, which is itself a consequence of not selecting
  variable genes and not normalising.

- **Per-cell-type binary classifiers:** training accuracy near 100%, which the
  term-project deck itself flags as probable overfitting; roughly 85% when a
  classifier trained on one cell type is applied to the others. The deck reads
  that as a cell-type-independent disease signature. A simpler reading is that
  it is a *donor* signature, which is cell-type independent because it is the
  donor. The B-cell classifier performs worst, which the deck attributes to too
  few asthmatic B cells.

---

## Known methodological issues

Documented rather than left to be found.

1. **One asthmatic donor** — see the section above. The disease label is the
   donor label.

2. **The gene pre-filter uses the class labels.** `filterdata.py` computes, per
   gene, mean expression in patient cells divided by mean expression in healthy
   cells, and drops the genes whose ratio lies near 1 — retaining only genes
   that already separate the two groups, using the labels, on all of the data.
   `clustering.py` and `mainclustering.py` then load that filtered matrix. Any
   result of the form "the clusters correspond to disease status", and the
   classification accuracies, are therefore circular: this is selection on the
   dependent variable. A label-free filter (highly variable genes by dispersion)
   is the correct choice, and any supervised step should have its feature
   selection fitted inside a cross-validation fold.

3. **No library-size normalisation and no log transform.** Raw UMI counts go
   straight into `StandardScaler` and then into PCA, UMAP, K-Means, the ANOVA
   and the log-fold-change calculation. The standard pipeline normalises each
   cell to a fixed total count and applies `log1p` first, because sequencing
   depth varies several-fold per cell for purely technical reasons. Without it,
   a dominant axis of variation in the matrix is sequencing depth.

4. **K-Means is run on UMAP coordinates.** `umap_cluster.py` reduces to 8 UMAP
   dimensions and clusters there. UMAP preserves local neighbourhoods and
   explicitly does not preserve the densities and between-cluster distances that
   K-Means minimises. Standard practice is to cluster in PCA space with a
   graph-based method (Leiden or Louvain) and use UMAP for visualisation only.
   Relatedly, `mainclustering.py` keeps only 8 principal components, which
   explain very little of the variance given the figures above.

5. **K-Means is a poor fit for this data regardless.** It assumes roughly
   spherical, similarly sized clusters; the cell types here range from 2,878
   macrophages to 195 lymphatic cells, and real populations form elongated and
   nested shapes in expression space. It also requires k in advance, which is
   the quantity being discovered.

6. **The printed "accuracy" is not a well-defined quantity.** Both clustering
   scripts compute `Is patient == Predicted Cluster` and count the matches. With
   k = 8 in `mainclustering.py`, clusters 2–7 can never match a 0/1 label at
   all; with k = 2 the comparison is possible but K-Means cluster IDs are
   arbitrary, so permuting them changes the number. `linear_sum_assignment` is
   imported in all three clustering scripts and never called — it is exactly the
   fix (Hungarian matching), as are the adjusted Rand index and adjusted mutual
   information, both also imported and unused.

7. **The outlier filter is very lenient.** Q1 − 5×IQR to Q3 + 5×IQR removes 132
   of 10,360 cells, about 1.3%. The conventional multiplier is 1.5, and the
   standard tools use median absolute deviations computed per donor.

8. **The cell-type annotations are the dataset's, not ours.** The clusters were
   cross-tabulated against them as a heatmap, but no permutation-invariant
   agreement score was computed, and the clustering used k = 8 and k = 2 rather
   than 13.

9. **Log-fold changes are computed on raw counts** as `log2(mean_patient /
   mean_healthy)` with a small offset, so they inherit the normalisation problem
   in item 3.

**What was done correctly:** multiple-testing correction. Benjamini-Hochberg FDR
control is applied in both the ANOVA (`multipletests(..., method='fdr_bh')`) and
the differential expression (`fdrcorrection`), and the differential expression
additionally restricts genes to those expressed in at least
`min(10% of cells, 20)` cells and drops genes with zero variance in either
group. Mann-Whitney U is also the right test for zero-inflated, heavily skewed
count data, where a t-test's normality assumption does not hold.

---

## Reproducing

```
pip install pandas numpy scipy scikit-learn statsmodels umap-learn seaborn matplotlib openpyxl
```

Download the GSE130148 count matrix and barcode metadata into this directory,
then run the scripts in the order given in the pipeline table. The differential
expression scripts additionally expect `Separate_data.xlsx`, one sheet per cell
type.

The scripts are committed as they were run for the term project, including the
issues listed above; they have not been retroactively corrected.
