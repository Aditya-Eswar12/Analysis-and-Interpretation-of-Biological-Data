import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import fdrcorrection
import matplotlib.pyplot as plt

def differential_expression_and_volcano_plot(file_path, sheet_name, pval_cutoff=0.05, logfc_cutoff=1):
    # Load the Excel sheet for the given cell type
    df = pd.read_excel(file_path, sheet_name=sheet_name)

    # Drop metadata columns to isolate gene expression matrix
    gene_data = df.iloc[:, 3:16326]  # Assuming genes start from 4th column (index 3)

    # Filter genes expressed in at least min(10% of cells, 20)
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

    # Perform Mann-Whitney U test and calculate logFC
    p_values = []
    logfc_values = []
    valid_genes = []

    for gene in non_constant_genes:
        try:
            stat, p = mannwhitneyu(expr_patient[gene], expr_healthy[gene], alternative='two-sided')
        except ValueError:
            p = 1.0
        p_values.append(p)

        mean_patient = expr_patient[gene].mean() + 1e-6
        mean_healthy = expr_healthy[gene].mean() + 1e-6
        logfc = np.log2(mean_patient / mean_healthy)
        logfc_values.append(logfc)
        valid_genes.append(gene)

    # Adjust p-values with Benjamini-Hochberg FDR
    _, adj_p_values = fdrcorrection(p_values)

    # Compile results DataFrame
    results = pd.DataFrame({
        'gene': valid_genes,
        'logFC': logfc_values,
        'p_value': p_values,
        'adj_p_value': adj_p_values
    })

    # Sort by adjusted p-value
    results = results.sort_values(by='adj_p_value').reset_index(drop=True)

    # Volcano plot
    results['significant'] = (results['adj_p_value'] < pval_cutoff) & (abs(results['logFC']) >= logfc_cutoff)

    colors = []
    for _, row in results.iterrows():
        if row['significant']:
            if row['logFC'] > 0:
                colors.append('red')
            else:
                colors.append('blue')
        else:
            colors.append('gray')

    plt.figure(figsize=(10, 7))
    plt.scatter(results['logFC'], -np.log10(results['adj_p_value']), c=colors, alpha=0.6, edgecolor='k', linewidth=0.3)
    plt.axhline(-np.log10(pval_cutoff), color='black', linestyle='--', lw=1)
    plt.axvline(logfc_cutoff, color='black', linestyle='--', lw=1)
    plt.axvline(-logfc_cutoff, color='black', linestyle='--', lw=1)

    plt.xlabel('Log2 Fold Change (logFC)')
    plt.ylabel('-Log10 Adjusted P-value')
    plt.title(f'Volcano Plot - {sheet_name}')

    # Annotate top 10 significant genes
    top_genes = results[results['significant']].nsmallest(10, 'adj_p_value')
    for _, row in top_genes.iterrows():
        plt.text(row['logFC'], -np.log10(row['adj_p_value']), row['gene'], fontsize=8)

    plt.show()



# Example usage:
file_path = 'Separate_data.xlsx'
sheet_name = 'Type 2'  # Replace with your cell type sheet name

differential_expression_and_volcano_plot(file_path, sheet_name)
