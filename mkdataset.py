import sklearn.datasets as skdata
import pandas as pd
from sklearn.datasets import make_blobs

X, y = skdata.make_classification(n_features=2, n_redundant=0, random_state=42, n_samples=1000, n_clusters_per_class=1)

n_samples = 100

# Generate 3 blobs with 2 classes where the second blob contains
# half positive samples and half negative samples. Probability in this
# blob is therefore 0.5.
centers = [(-5, -5), (5, 5)]
X, y = make_blobs(n_samples=n_samples, centers=centers, shuffle=True, random_state=42)


df = pd.DataFrame(data=X)

print(df)

df.to_csv('ex2.dat', index=None, header=None, sep=' ')

