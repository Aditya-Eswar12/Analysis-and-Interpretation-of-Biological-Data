import umap.umap_ as umap
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score, adjusted_rand_score, adjusted_mutual_info_score
from sklearn.preprocessing import LabelEncoder, StandardScaler
from sklearn.metrics import classification_report, accuracy_score
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import rand_score, silhouette_score, silhouette_samples

# Assuming X_scaled is already loaded

X_scaled = np.load('X_scaled_0.5.npy')
print("x scale loaded")

# Use UMAP instead of PCA
reducer = umap.UMAP(n_components=8, random_state=42)
X_umap_scaled = reducer.fit_transform(X_scaled)
print("UMAP done")

kmeans = KMeans(n_clusters=2, random_state=42)
y_pred_scaled = kmeans.fit_predict(X_umap_scaled)
print("clustering done")

unique_labels, counts = np.unique(y_pred_scaled, return_counts=True)
for label, count in zip(unique_labels, counts):
    print(f"Cluster {label}: {count} elements")

plt.figure(figsize=(8, 4))
sns.scatterplot(x=X_umap_scaled[:, 0], y=X_umap_scaled[:, 1], hue=y_pred_scaled, palette='Set1', marker='o')
plt.title("KMeans Clustering (Scaled Data with UMAP)")
plt.xlabel("UMAP Component 1")
plt.ylabel("UMAP Component 2")
plt.legend(title="Cluster")
plt.tight_layout()
plt.savefig('cluster_umap2_0.5.png', dpi=300, bbox_inches='tight')
plt.show()

print("UMAP plot done")

# Continue with rest of your code unchanged
df = pd.read_csv('df_grouped_fin.csv')
comparison_df = pd.DataFrame({
    'Is patient': df['is patient'],
    'Predicted Cluster': y_pred_scaled
})

comparison_df['truth'] = comparison_df['Is patient'] == comparison_df['Predicted Cluster']
correct_count = comparison_df['truth'].sum()
print(f'Total correct predictions: {correct_count}')
print(f'length: {len(comparison_df["truth"])}')

comparison_df['truth_normal'] = (comparison_df['Is patient'] == 0) & (comparison_df['Predicted Cluster'] == 0)
correct_count_normal = comparison_df['truth_normal'].sum()
print(f'Total correct normal predictions: {correct_count_normal}')

comparison_df['patient_true'] = (comparison_df['Is patient'] == 1) & (comparison_df['Predicted Cluster'] == 1)
correct_count_patient = comparison_df['patient_true'].sum()
print(f'Total correct patient predictions: {correct_count_patient}')

print(comparison_df.head(10))
print(comparison_df.tail(10))
print("comparison df done")

plt.figure(figsize=(8, 6))
plt.scatter(comparison_df['Is patient'], comparison_df['Predicted Cluster'], alpha=0.001)
plt.xlabel('Actual: Is patient')
plt.ylabel('Predicted Cluster')
plt.title('Actual vs Predicted Clusters')
plt.grid(True)
plt.savefig('comparison_umap8_0.5.png', dpi=300, bbox_inches='tight')
plt.show()


# After you have predicted y_pred_scaled and loaded df

# Create a cross-tab table of predicted clusters vs Type values
cluster_type_counts = pd.crosstab(y_pred_scaled, df['celltype'], rownames=['Predicted Cluster'], colnames=['Type'])

print(cluster_type_counts)

plt.figure(figsize=(10, 6))
sns.heatmap(cluster_type_counts, annot=True, fmt='d', cmap='Blues')
plt.title('Count of Types in each Predicted Cluster')
plt.ylabel('Predicted Cluster')
plt.xlabel('Type')
plt.tight_layout()
plt.savefig('heatmap_umap8_0.5.png', dpi=300, bbox_inches='tight')
plt.show()

