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

X_scaled = np.load('X_scaled_0.5.npy')

silhouette_scores = []

for k in range(2, 15):
    sample_clusters = KMeans(n_clusters=k, random_state=42).fit_predict(X_scaled)
    score = np.mean(silhouette_samples(X_scaled, sample_clusters))
    silhouette_scores.append(score)
    print("k=",k,":score=",score)

plt.plot(np.arange(2,15), silhouette_scores, marker='o')
plt.xlabel("# Clusters - K")
plt.ylabel("Sillhouette Score")
plt.title("Silhouette Analysis(scaled)")
plt.savefig('silhouette_analysis_0.5_scaled.png', dpi=300, bbox_inches='tight')

# if you want to show it too
plt.show()