import numpy as np
from sklearn.preprocessing import StandardScaler

features = np.load("idp_distances3nd.npy")

scaler = StandardScaler()
X = scaler.fit_transform(features)
np.save("X_scaled.npy", X.astype(np.float32))

print(X.shape)

import joblib
joblib.dump(scaler, "scaler.save")
