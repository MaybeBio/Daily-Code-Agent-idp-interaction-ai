"""
Step 3 - beta-VAE (TensorFlow/Keras) on the normalised distance features.

Network : encoder 512-512-256-128 -> 2D latent space (mu, log_var) -> decoder 128-256-512-512,
          tanh activations, Glorot-uniform initialisation.
Loss    : MSE(mean) + beta * KL(mean).  Set beta in main(); with beta = 1e-12 the KL term is
          practically switched off and the model behaves like a plain autoencoder.

Reads   : data/features/X_scaled.npy
Writes  : results/training_loss/training_loss_beta<beta>.png
          results/latent_scatter/latent_scatter_beta<beta>.png
          results/free_energy/free_energy_landscape_beta<beta>.png
          results/latent_coordinates/latent_coordinates_beta<beta>.npy   (n_frames, 2)

The beta value is part of every output file name, so runs with different beta
do not overwrite each other.
"""

import numpy as np
import tensorflow as tf
from tensorflow.keras import Model
from tensorflow.keras.layers import Input, Dense
from tensorflow.keras.optimizers import Adam
import matplotlib.pyplot as plt
import pyemma.plots as mplt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FEATURES_FILE = ROOT / "data" / "features" / "X_scaled.npy"
RESULTS_DIR = ROOT / "results"
for _sub in ("latent_coordinates", "latent_scatter", "free_energy", "training_loss"):
    (RESULTS_DIR / _sub).mkdir(parents=True, exist_ok=True)

############################################
# Beta-VAE model
############################################

class BetaVAE(Model):

    def __init__(self, input_dim, latent_dim, beta=1.0):

        super(BetaVAE, self).__init__()

        initializer = tf.keras.initializers.GlorotUniform()

        # Encoder
        self.encoder = tf.keras.Sequential([
            Input(shape=(input_dim,)),
            Dense(512, activation='tanh', kernel_initializer=initializer),
            Dense(512, activation='tanh', kernel_initializer=initializer),
            Dense(256, activation='tanh', kernel_initializer=initializer),
            Dense(128, activation='tanh', kernel_initializer=initializer),
        ])

        self.mu = Dense(latent_dim, kernel_initializer=initializer)
        self.log_var = Dense(latent_dim, kernel_initializer=initializer)

        # Decoder
        self.decoder = tf.keras.Sequential([
            Input(shape=(latent_dim,)),
            Dense(128, activation='tanh', kernel_initializer=initializer),
            Dense(256, activation='tanh', kernel_initializer=initializer),
            Dense(512, activation='tanh', kernel_initializer=initializer),
            Dense(512, activation='tanh', kernel_initializer=initializer),
            Dense(input_dim, activation='linear', kernel_initializer=initializer)
        ])

        self.beta = beta

    def sample_latent(self, mu, log_var):

        eps = tf.random.normal(shape=tf.shape(mu))

        return mu + tf.exp(0.5 * log_var) * eps

    def call(self, inputs):

        x_encoded = self.encoder(inputs)

        mu = self.mu(x_encoded)
        log_var = self.log_var(x_encoded)

        z = self.sample_latent(mu, log_var)

        x_decoded = self.decoder(z)

        self.mu_val = mu
        self.log_var_val = log_var

        return x_decoded

    def compute_loss(self, x):

        x_recon = self(x)

        recon_loss = tf.reduce_mean(tf.square(x - x_recon))

        kl_loss = -0.5 * tf.reduce_mean(
            1 + self.log_var_val - tf.square(self.mu_val) - tf.exp(self.log_var_val)
        )

        return recon_loss + self.beta * kl_loss


############################################
# Load numpy feature file
############################################

def load_data(path):

    data = np.load(path).astype(np.float32)

    print("Loaded feature matrix shape:", data.shape)

    return data


############################################
# Training function
############################################

def train(model, data, epochs=200, batch_size=256, learning_rate=1e-4):

    optimizer = Adam(learning_rate)

    dataset = tf.data.Dataset.from_tensor_slices(data)\
        .shuffle(buffer_size=2000)\
        .batch(batch_size)

    loss_history = []

    for epoch in range(epochs):

        epoch_loss = 0

        for batch in dataset:

            with tf.GradientTape() as tape:

                loss = model.compute_loss(batch)

            grads = tape.gradient(loss, model.trainable_variables)

            optimizer.apply_gradients(zip(grads, model.trainable_variables))

            epoch_loss += loss.numpy()

        avg_loss = epoch_loss / len(dataset)

        loss_history.append(avg_loss)

        print(f"Epoch {epoch+1}  Loss: {avg_loss:.5f}")

    # Plot training loss vs epochs
    plt.figure(figsize=(6,5))

    epochs_range = range(1, len(loss_history)+1)

    plt.plot(epochs_range, loss_history)

    plt.xlabel("Epoch")
    plt.ylabel("Loss")
    plt.title("Training Loss vs Epoch")

    plt.grid(True)

    plt.tight_layout()

    loss_file = RESULTS_DIR / "training_loss" / f"training_loss_beta{model.beta:g}.png"
    plt.savefig(loss_file, dpi=300)

    print(f"Saved: {loss_file}")

    return model, loss_history


############################################
# Extract latent space
############################################

def extract_latent(model, data):

    encoded = model.encoder(data)

    mu = model.mu(encoded)

    return mu.numpy()


############################################
# Free energy landscape
############################################

def plot_free_energy(latent_coords, tag):

    lt1 = latent_coords[:,0]
    lt2 = latent_coords[:,1]

    plt.figure(figsize=(6,5))

    mplt.plot_free_energy(
        lt1,
        lt2,
        nbins=300,
        kT=2.479,
        cbar_label="Free Energy (kJ/mol)"
    )

    plt.xlabel("Latent 1")
    plt.ylabel("Latent 2")
    plt.title("Free Energy Landscape")

    plt.tight_layout()

    fe_file = RESULTS_DIR / "free_energy" / f"free_energy_landscape_{tag}.png"
    plt.savefig(fe_file, dpi=300)

    print(f"Saved: {fe_file}")


############################################
# Main
############################################

def main():

    input_path = FEATURES_FILE

    data = load_data(input_path)

    input_dim = data.shape[1]
    latent_dim = 2
    #beta = 0.01 
    beta = 1e-12 

    print("Input dimension:", input_dim)

    # run label used in all output file names
    tag = f"beta{beta:g}"

    vae = BetaVAE(
        input_dim=input_dim,
        latent_dim=latent_dim,
        beta=beta
    )

    trained_model, loss_history = train(vae, data)

    latent_coords = extract_latent(trained_model, data)

    latent_file = RESULTS_DIR / "latent_coordinates" / f"latent_coordinates_{tag}.npy"
    np.save(latent_file, latent_coords)

    print(f"Saved: {latent_file}")

# ---- Plot raw latent space ----
    plt.figure(figsize=(5,5))
    plt.scatter(latent_coords[:,0], latent_coords[:,1], s=1)
    plt.xlabel("Latent 1")
    plt.ylabel("Latent 2")
    plt.title("Latent Space Distribution")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "latent_scatter" / f"latent_scatter_{tag}.png", dpi=300)
    plt.show()

    plot_free_energy(latent_coords, tag)


############################################

if __name__ == "__main__":
    main()
