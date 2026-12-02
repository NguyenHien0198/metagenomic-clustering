"""Exploratory (not pre-registered): a VAE + K-means pipeline with silhouette-based K selection, tested
against structureless data.

Selection rule as described for Qiao & Ma (2026): K-means on the VAE latent means for K = 2..20, K chosen
by the highest average silhouette among solutions whose smallest cluster holds >= 5% of samples. The rule
cannot return K = 1. The VAE architecture is ours (same encoder/decoder sizes as the registered AE, latent
16, beta = 1); their exact architecture was not available to us, so this is a reimplementation of the
selection logic, not of their model.

For every dataset (simulated E0 datasets at n = 650 and the three real E1 datasets, unadjusted) we report
  K_sel, silhouette at K_sel and a split-half agreement (ARI between K-means fitted on two random halves and
  applied to all samples, median of 20 splits), and the same two statistics on Gaussian data with the
  latent mean and covariance (SigClust principle; 50 null datasets for simulations, 100 for real data).
A solution "exceeds the null" if both observed statistics exceed the null 95th percentile.

Outputs: results/exploratory/vae_silhouette/{sim,real}_units/*.csv,
         results/tables/vae_silhouette_{sim,real}.csv and vae_silhouette_summary.csv
Variants (--variant):
  l2r : as in Qiao & Ma (medRxiv 2026, sections 2.2-2.3): 2-dimensional latent space; CLR followed by robust
        scaling (median / IQR) instead of z-scores. Primary.
  l16 : 16-dimensional latent space, CLR + z-scores (registered AE settings). Sensitivity.
Outputs of l16 keep the original names (sim_units/, vae_silhouette_sim.csv, ...); l2r adds the suffix _l2r.

Run: uv run python scripts/19_vae_silhouette_null.py sim  --variant l2r --reps 50 --jobs 18
     uv run python scripts/19_vae_silhouette_null.py real --variant l2r --jobs 15
     uv run python scripts/19_vae_silhouette_null.py summary --variant l2r
"""
import argparse
import os
import re

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import RobustScaler
from torch import nn

from mgclust.autoencoder import AutoencoderEmbedding, _mlp
from mgclust.clustering import gaussian_null
from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter

SIM = ROOT / "data" / "sim_registered" / "n650"
E1 = ROOT / "data" / "e1"
OUT = ROOT / "results" / "exploratory" / "vae_silhouette"
TABLES = ROOT / "results" / "tables"
SCENARIOS = ("null_plain", "null_gradient", "clusters_k2_s2", "clusters_k3_s1", "clusters_k3_s2", "clusters_k3_s3")
KS = range(2, 21)
MIN_FRAC = 0.05
N_SPLITS = 20


class _VAE(nn.Module):
    def __init__(self, n_in, hidden, latent_dim, dropout):
        super().__init__()
        self.body = _mlp([n_in, *hidden], dropout, last_activation=True)
        self.mu = nn.Linear(hidden[-1], latent_dim)
        self.logvar = nn.Linear(hidden[-1], latent_dim)
        self.decoder = _mlp([latent_dim, *reversed(hidden), n_in], dropout, last_activation=False)

    def encode(self, x):
        h = self.body(x)
        return self.mu(h), self.logvar(h)

    def forward(self, x):
        mu, logvar = self.encode(x)
        z = mu + torch.randn_like(mu) * torch.exp(0.5 * logvar) if self.training else mu
        return self.decoder(z), mu, logvar


class VAEEmbedding(AutoencoderEmbedding):
    """Variational version of the registered AE; transform() returns the latent means. Loss = MSE + beta*KL."""

    def __init__(self, latent_dim=16, hidden=(128, 64), dropout=0.1, weight_decay=1e-4, lr=1e-3, batch_size=64,
                 max_epochs=500, patience=20, val_fraction=0.1, standardize=True, seed=0, beta=1.0):
        super().__init__(latent_dim, hidden, dropout, weight_decay, lr, batch_size, max_epochs, patience,
                         val_fraction, standardize, seed)
        self.beta = beta

    def _loss(self, xb):
        rec, mu, logvar = self.model_(xb)
        kl = -0.5 * torch.mean(torch.sum(1 + logvar - mu ** 2 - logvar.exp(), dim=1)) / xb.shape[1]
        return nn.functional.mse_loss(rec, xb) + self.beta * kl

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
        self.model_ = _VAE(X.shape[1], tuple(self.hidden), self.latent_dim, self.dropout)
        opt = torch.optim.Adam(self.model_.parameters(), lr=self.lr, weight_decay=self.weight_decay)
        best, best_state, wait = np.inf, None, 0
        for epoch in range(self.max_epochs):
            self.model_.train()
            order = torch.from_numpy(rng.permutation(len(tr)))
            for i in range(0, len(tr), self.batch_size):
                opt.zero_grad()
                loss = self._loss(tr[order[i:i + self.batch_size]])
                loss.backward()
                opt.step()
            self.model_.eval()
            with torch.no_grad():
                v = self._loss(val).item()
            if v < best - 1e-6:
                best, wait = v, 0
                best_state = {k: t.clone() for k, t in self.model_.state_dict().items()}
            else:
                wait += 1
                if wait >= self.patience:
                    break
        self.model_.load_state_dict(best_state)
        self.model_.eval()
        self.n_epochs_ = epoch + 1
        return self

    def transform(self, X):
        with torch.no_grad():
            return self.model_.encode(torch.from_numpy(self._scale(X)))[0].numpy()


def select_k(Z, seed):
    """Highest average silhouette over K = 2..20 among solutions with smallest cluster >= 5%."""
    best = (None, -np.inf, None)
    for k in KS:
        lab = KMeans(k, n_init=10, random_state=seed).fit_predict(Z)
        if np.bincount(lab, minlength=k).min() < MIN_FRAC * len(Z):
            continue
        s = silhouette_score(Z, lab)
        if s > best[1]:
            best = (k, s, lab)
    return best


def split_ari(Z, k, seed, n_splits=N_SPLITS):
    """Median ARI between K-means fitted on two random halves, both applied to all samples."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_splits):
        p = rng.permutation(len(Z))
        a, b = p[: len(Z) // 2], p[len(Z) // 2:]
        la = KMeans(k, n_init=10, random_state=seed).fit(Z[a]).predict(Z)
        lb = KMeans(k, n_init=10, random_state=seed).fit(Z[b]).predict(Z)
        out.append(adjusted_rand_score(la, lb))
    return float(np.median(out))


def analyse(Z, seed, n_null):
    k, sil, lab = select_k(Z, seed)
    ari = split_ari(Z, k, seed)
    null_k, null_sil, null_ari = [], [], []
    for j in range(n_null):
        G = gaussian_null(Z, seed=seed * 1000 + j)
        kg, sg, _ = select_k(G, seed)
        null_k.append(kg)
        null_sil.append(sg)
        null_ari.append(split_ari(G, k, seed, n_splits=5))  # agreement at the observed K
    q_sil, q_ari = np.quantile(null_sil, 0.95), np.quantile(null_ari, 0.95)
    return lab, {"k_sel": k, "silhouette": sil, "split_ari": ari, "null_k_median": float(np.median(null_k)),
                 "null_sil_q95": q_sil, "null_sil_median": float(np.median(null_sil)),
                 "null_ari_q95": q_ari, "null_ari_median": float(np.median(null_ari)),
                 "exceeds_null": bool(sil > q_sil and ari > q_ari)}


VARIANTS = {"l16": (16, False), "l2r": (2, True)}  # latent dimension, robust scaling


def suffix(variant):
    return "" if variant == "l16" else f"_{variant}"


def clr():
    return make_pipeline(PrevalenceFilter(0.10), CLRTransformer())


def embed(X, seed, variant):
    dim, robust = VARIANTS[variant]
    C = clr().fit_transform(X)
    if robust:
        C = RobustScaler().fit_transform(C)
    return VAEEmbedding(latent_dim=dim, seed=seed, standardize=not robust).fit_transform(C)


def sim_unit(path, n_null, variant):
    torch.set_num_threads(1)
    name = path.name.replace(".csv.gz", "")
    out = OUT / f"sim_units{suffix(variant)}" / f"{name}.csv"
    if out.exists():
        return pd.read_csv(out).iloc[0].to_dict()
    scenario, rep = re.match(r"(.+)_rep(\d+)", name).groups()
    seed = 2026 + int(rep)
    X = pd.read_csv(path).set_index("sample_id").to_numpy()
    truth = pd.read_csv(path.parent / f"{name}_truth.csv")["truth"].to_numpy()
    Z = embed(X, seed, variant)
    lab, row = analyse(Z, seed, n_null)
    true_k = int(re.search(r"_k(\d)_", scenario).group(1)) if scenario.startswith("clusters") else 1
    row = {"scenario": scenario, "rep": int(rep), "true_k": true_k, **row,
           "ari_truth": adjusted_rand_score(truth, lab) if true_k > 1 else np.nan}
    pd.DataFrame([row]).to_csv(out, index=False)
    return row


def real_unit(name, seed, n_null, variant):
    torch.set_num_threads(1)
    out = OUT / f"real_units{suffix(variant)}" / f"{name}_seed{seed}.csv"
    if out.exists():
        return pd.read_csv(out).iloc[0].to_dict()
    meta = pd.read_csv(E1 / f"{name}_metadata.csv").set_index("sample_id")
    X = pd.read_csv(E1 / f"{name}_unadjusted.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
    Z = embed(X, seed, variant)
    lab, row = analyse(Z, seed, n_null)
    row = {"dataset": name, "seed": seed, **row}
    pd.DataFrame([row]).to_csv(out, index=False)
    return row


def summary(variant):
    sx = suffix(variant)
    sim = pd.concat([pd.read_csv(p) for p in sorted((OUT / f"sim_units{sx}").glob("*.csv"))])
    sim.to_csv(TABLES / f"vae_silhouette_sim{sx}.csv", index=False)
    s = (sim.groupby("scenario")
         .agg(n=("rep", "size"), k_sel_ge2=("k_sel", lambda k: (k >= 2).mean()), k_sel_median=("k_sel", "median"),
              k_correct=("k_sel", lambda k: np.nan), silhouette_median=("silhouette", "median"),
              split_ari_median=("split_ari", "median"), null_sil_q95_median=("null_sil_q95", "median"),
              exceeds_null=("exceeds_null", "mean"), ari_truth_median=("ari_truth", "median"))
         .reset_index())
    s["k_correct"] = sim.assign(c=sim.k_sel == sim.true_k).groupby("scenario")["c"].mean().values
    s.round(3).to_csv(TABLES / f"vae_silhouette_summary{sx}.csv", index=False)
    pd.set_option("display.width", 250)
    print(s.round(3).to_string(index=False))
    real_files = sorted((OUT / f"real_units{sx}").glob("*.csv"))
    if real_files:
        real = pd.concat([pd.read_csv(p) for p in real_files])
        real.round(3).to_csv(TABLES / f"vae_silhouette_real{sx}.csv", index=False)
        print(real.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["sim", "real", "summary"])
    ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--jobs", type=int, default=18)
    ap.add_argument("--scenarios", default=",".join(SCENARIOS))
    ap.add_argument("--variant", choices=list(VARIANTS), default="l2r")
    args = ap.parse_args()
    if args.mode == "summary":
        return summary(args.variant)
    (OUT / f"{args.mode}_units{suffix(args.variant)}").mkdir(parents=True, exist_ok=True)
    if args.mode == "sim":
        files = [SIM / f"{s}_rep{r:02d}.csv.gz" for s in args.scenarios.split(",") for r in range(1, args.reps + 1)]
        files = [f for f in files if f.exists()]
        print(len(files), "simulated datasets", flush=True)
        Parallel(n_jobs=args.jobs, verbose=5)(delayed(sim_unit)(f, 50, args.variant) for f in files)
    else:
        units = [(d, 2026 + s) for d in ("crc_all", "crc_patients", "ibd_patients") for s in range(5)]
        Parallel(n_jobs=args.jobs, verbose=5)(delayed(real_unit)(d, s, 100, args.variant) for d, s in units)
    summary(args.variant)


if __name__ == "__main__":
    main()
