
import pandas as pd
import numpy as np

df_grouped=pd.read_csv('df_grouped_fin.csv')
is_pat = df_grouped['ID'] == 'Dropseq_1'

# Slice X based on the masks
pat = df_grouped[is_pat]
Norm= df_grouped[~is_pat]
X1 = pat.drop(columns=["celltype","ID","cell.barcode","nGene","nUMI","orig.ident","percent.mito","location","GEO_Sample","is patient"])
X2 = Norm.drop(columns=["celltype","ID","cell.barcode","nGene","nUMI","orig.ident","percent.mito","location","GEO_Sample","is patient"])

top_sums = X1.sum(axis=0)
bottom_sums = X2.sum(axis=0)

print(len(X1)," " , len(X2))
# Normalize the sums
top_sums_norm = top_sums / 2168
bottom_sums_norm = bottom_sums / (10228-2168)

# Avoid division by zero
bottom_sums_norm = bottom_sums_norm.replace(0, 1e-8)

# Compute the normalized ratio
ratios = top_sums_norm / bottom_sums_norm

bins = [0, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2, float('inf')]
labels = ['0–0.5', '0.5–0.75', '0.75–0.9', '0.9–1.0', '1.0–1.1', '1.1–1.25', '1.25–1.5', '1.5–2', '>2']

# Cut the ratio values into bins
binned = pd.cut(ratios, bins=bins, labels=labels, include_lowest=True)

# Count how many ratios fall into each bin
range_counts = binned.value_counts().sort_index()

print(range_counts)

remove_mask1 = (ratios >= 0.75) & (ratios <= 1.25)
remove_mask2 = (ratios >= 0.5) & (ratios <= 1.5)


# Get the gene names (column names) to remove
genes_to_remove1 = ratios[remove_mask1].index
genes_to_remove2 = ratios[remove_mask2].index

# Remove those columns from X1 and X2
df_grouped_filtered_25 = df_grouped.drop(columns=genes_to_remove1)
df_grouped_filtered_50 = df_grouped.drop(columns=genes_to_remove2)


df_grouped_filtered_25.to_csv('df_filtered_0.25.csv', index=False)
df_grouped_filtered_50.to_csv('df_filtered_0.5.csv', index=False)

