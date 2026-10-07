"""Fully connected autoencoder as a scikit-learn transformer.

fit() learns on the training data only (inputs are standardised with statistics
from the same data); transform() returns the latent representation. It can sit in
a Pipeline after PrevalenceFilter + CLRTransformer.
"""
import numpy as np
import torch
from sklearn.base import BaseEstimator, TransformerMixin
from torch import nn


def _mlp(sizes, dropout, last_activation):
    layers = []
    for i, (a, b) in enumerate(zip(sizes[:-1], sizes[1:])):
        layers.append(nn.Linear(a, b))
        if i < len(sizes) - 2 or last_activation:
            layers += [nn.ReLU(), nn.Dropout(dropout)]
    return nn.Sequential(*layers)


class _AE(nn.Module):
    def __init__(self, n_in, hidden, latent_dim, dropout):
        super().__init__()
        self.encoder = _mlp([n_in, *hidden, latent_dim], dropout, last_activation=False)
        self.decoder = _mlp([latent_dim, *reversed(hidden), n_in], dropout, last_activation=False)

    def forward(self, x):
        return self.decoder(self.encoder(x))


class AutoencoderEmbedding(BaseEstimator, TransformerMixin):
    """Encoder hidden sizes `hidden`, symmetric decoder, MSE reconstruction loss.

    Early stopping on a random `val_fraction` of the training samples.
    """

    def __init__(self, latent_dim=16, hidden=(128, 64), dropout=0.1, weight_decay=1e-4, lr=1e-3,
                 batch_size=64, max_epochs=500, patience=20, val_fraction=0.1, standardize=True, seed=0):
        self.latent_dim = latent_dim
        self.hidden = hidden
        self.dropout = dropout
        self.weight_decay = weight_decay
        self.lr = lr
        self.batch_size = batch_size
        self.max_epochs = max_epochs
        self.patience = patience
        self.val_fraction = val_fraction
        self.standardize = standardize
        self.seed = seed

    def _scale(self, X):
        X = np.asarray(X, dtype=np.float32)
        return (X - self.mean_) / self.scale_ if self.standardize else X

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=np.float32)
        self.mean_ = X.mean(axis=0)
        sd = X.std(axis=0)
        self.scale_ = np.where(sd > 0, sd, 1.0).astype(np.float32)
        Xs = torch.from_numpy(self._scale(X))

        torch.manual_seed(self.seed)
        rng = np.random.default_rng(self.seed)
        perm = rng.permutation(len(Xs))
        n_val = max(1, int(round(self.val_fraction * len(Xs))))
        val, tr = Xs[perm[:n_val]], Xs[perm[n_val:]]

        self.model_ = _AE(X.shape[1], tuple(self.hidden), self.latent_dim, self.dropout)
        opt = torch.optim.Adam(self.model_.parameters(), lr=self.lr, weight_decay=self.weight_decay)
        loss_fn = nn.MSELoss()
        best, best_state, wait = np.inf, None, 0
        self.history_ = []
        for epoch in range(self.max_epochs):
            self.model_.train()
            order = torch.from_numpy(rng.permutation(len(tr)))
            for i in range(0, len(tr), self.batch_size):
                xb = tr[order[i:i + self.batch_size]]
                opt.zero_grad()
                loss = loss_fn(self.model_(xb), xb)
                loss.backward()
                opt.step()
            self.model_.eval()
            with torch.no_grad():
                v = loss_fn(self.model_(val), val).item()
            self.history_.append(v)
            if v < best - 1e-6:
                best, wait = v, 0
                best_state = {k: t.clone() for k, t in self.model_.state_dict().items()}
            else:
                wait += 1
                if wait >= self.patience:
                    break
        self.model_.load_state_dict(best_state)
        self.model_.eval()
        self.best_val_loss_ = best
        self.n_epochs_ = epoch + 1
        return self

    def transform(self, X):
        with torch.no_grad():
            return self.model_.encoder(torch.from_numpy(self._scale(X))).numpy()

    def reconstruction_error(self, X):
        """Mean squared error per sample, in the standardised input space."""
        Xs = torch.from_numpy(self._scale(X))
        with torch.no_grad():
            return ((self.model_(Xs) - Xs) ** 2).mean(dim=1).numpy()
