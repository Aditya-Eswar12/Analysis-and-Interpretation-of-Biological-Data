import pandas as pd
from scipy.stats import mannwhitneyu
import numpy as np
from statsmodels.stats.multitest import fdrcorrection

# Load the Excel sheet for B cells
df = pd.read_excel('Separate_data.xlsx', sheet_name='Type 2')

# Drop metadata columns to isolate gene expression matrix
gene_data = df.iloc[:, 3:16326]  # Assuming genes start from 4th column (index 3)

# Filter: Keep genes expressed (>0) in at least min(10% of cells, 20)
min_cells = min(int(0.10 * len(gene_data)), 20)
filtered_genes = gene_data.loc[:, (gene_data > 0).sum(axis=0) >= min_cells]

# Identify patient and healthy cells
df_patient = df[df['ID'] == 'Dropseq_1']
df_healthy = df[df['ID'].isin(['Dropseq_2', 'Dropseq_3', 'Dropseq_4'])]

# Use only filtered genes
genes = filtered_genes.columns
expr_patient = df_patient[genes]
expr_healthy = df_healthy[genes]

# Filter out genes with zero variance in either group
non_constant_genes = [
    gene for gene in genes
    if expr_patient[gene].var() > 0 and expr_healthy[gene].var() > 0
]

# Wilcoxon rank-sum (Mann-Whitney U) test and logFC
p_values = []
logfc_values = []
valid_genes = []

for gene in non_constant_genes:
    try:
        # Mann-Whitney U test
        stat, p = mannwhitneyu(expr_patient[gene], expr_healthy[gene], alternative='two-sided')
    except ValueError:
        p = 1.0
    p_values.append(p)
    
    # Log Fold Change (log2 of mean_patient / mean_healthy)
    mean_patient = expr_patient[gene].mean() + 1e-6  # add small value to avoid division by zero
    mean_healthy = expr_healthy[gene].mean() + 1e-6
    logfc = np.log2(mean_patient / mean_healthy)
    logfc_values.append(logfc)
    valid_genes.append(gene)

# Adjust p-values using Benjamini-Hochberg FDR
_, adj_p_values = fdrcorrection(p_values)

# Compile results
results = pd.DataFrame({
    'gene': valid_genes,
    'logFC': logfc_values,
    'p_value': p_values,
    'adj_p_value': adj_p_values
})

# Sort by adjusted p-value
results = results.sort_values(by='adj_p_value').reset_index(drop=True)

# Display top 10 DEGs in the required format
print("Top 10 DE genes for B cell:")
print(results.head(10))



