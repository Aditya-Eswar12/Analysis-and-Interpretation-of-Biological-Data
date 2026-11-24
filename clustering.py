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


df_grouped=pd.read_csv('df_filtered_0.5.csv')

X = df_grouped.drop(columns=["celltype","ID","cell.barcode","nGene","nUMI","orig.ident","percent.mito","location","GEO_Sample","is patient"])
#np.save('X_scaled_0.5.npy', X)

y = df_grouped["celltype"]
print("scaling started")
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)
np.save('X_scaled_0.5.npy', X_scaled)
print("scaling done")
# Perform silhouette analysis
silhouette_scores = []

for k in range(2, 15):
    sample_clusters = KMeans(n_clusters=k, random_state=42).fit_predict(X)
    silhouette_scores.append(
        np.mean(silhouette_samples(X, sample_clusters))
    )

plt.plot(np.arange(2,15), silhouette_scores, marker='o')
plt.xlabel("# Clusters - K")
plt.ylabel("Sillhouette Score")
plt.title("Silhouette Analysis(before scaling)")
plt.savefig('silhouette_analysis_0.5.png', dpi=300, bbox_inches='tight')

# if you want to show it too
plt.show()
