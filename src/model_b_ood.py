"""Model B: Out-of-Distribution (OOD) Natural-Manifold Anomaly Detector.

Trained EXCLUSIVELY on synthetic realizations of the 24 Bus-DeMeo natural asteroid classes
(zero spacecraft templates and zero real Gaia target data used in training).

Combines two independent OOD estimators on the 14 overlapping Gaia bands (462..1034 nm)
and 12 core bands (462..946 nm):
  B1: PCA + Mahalanobis distance + uncertainty-normalized orthogonal reconstruction residual.
  B2: Pure-NumPy deterministic IsolationForest (200 trees, subsample=256).
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .templates import CORE_IDX, GAIA_WAVELENGTHS_NM, OVERLAP_IDX, load_busdemeo_templates


def _c_factor(n: int) -> float:
    """Average path length of unsuccessful search in a BST (Liu et al. 2008)."""
    if n <= 1:
        return 0.0
    if n == 2:
        return 1.0
    h = np.log(n - 1.0) + 0.5772156649
    return 2.0 * h - 2.0 * (n - 1.0) / n


_C_LOOKUP = np.array([_c_factor(i) for i in range(1025)], dtype=np.float64)


class _IsolationTree:
    """Fast deterministic isolation tree stored as flat arrays for vectorized scoring."""

    def __init__(self, max_depth: int):
        self.max_depth = max_depth
        self.feature: list[int] = []
        self.threshold: list[float] = []
        self.left: list[int] = []
        self.right: list[int] = []
        self.size: list[int] = []

    def fit(self, X: np.ndarray, rng: np.random.Generator) -> None:
        self._build(X, 0, rng)
        self.feature_arr = np.array(self.feature, dtype=np.int32)
        self.threshold_arr = np.array(self.threshold, dtype=np.float64)
        self.left_arr = np.array(self.left, dtype=np.int32)
        self.right_arr = np.array(self.right, dtype=np.int32)
        self.size_arr = np.array(self.size, dtype=np.int32)

    def _build(self, X: np.ndarray, depth: int, rng: np.random.Generator) -> int:
        node_id = len(self.feature)
        n_samples, n_features = X.shape
        self.feature.append(-1)
        self.threshold.append(0.0)
        self.left.append(-1)
        self.right.append(-1)
        self.size.append(n_samples)

        if depth >= self.max_depth or n_samples <= 1:
            return node_id

        # Pick a feature with non-zero spread
        feat = int(rng.integers(0, n_features))
        col = X[:, feat]
        lo, hi = float(np.min(col)), float(np.max(col))
        if hi - lo <= 1e-12:
            # Try remaining features
            spreads = np.ptp(X, axis=0)
            valid_feats = np.where(spreads > 1e-12)[0]
            if len(valid_feats) == 0:
                return node_id
            feat = int(rng.choice(valid_feats))
            col = X[:, feat]
            lo, hi = float(np.min(col)), float(np.max(col))

        thresh = float(rng.uniform(lo, hi))
        left_mask = col < thresh
        if not np.any(left_mask) or np.all(left_mask):
            return node_id

        self.feature[node_id] = feat
        self.threshold[node_id] = thresh
        self.left[node_id] = self._build(X[left_mask], depth + 1, rng)
        self.right[node_id] = self._build(X[~left_mask], depth + 1, rng)
        return node_id

    def path_lengths(self, X: np.ndarray) -> np.ndarray:
        """Vectorized path length for batch X (shape [N, D])."""
        N = X.shape[0]
        nodes = np.zeros(N, dtype=np.int32)
        depths = np.zeros(N, dtype=np.float64)
        active = np.ones(N, dtype=bool)

        for _ in range(self.max_depth + 1):
            if not np.any(active):
                break
            idx = np.where(active)[0]
            cur_nodes = nodes[idx]
            feats = self.feature_arr[cur_nodes]
            is_leaf = feats < 0
            if np.any(is_leaf):
                leaf_idx = idx[is_leaf]
                leaf_sizes = self.size_arr[cur_nodes[is_leaf]]
                depths[leaf_idx] += _C_LOOKUP[leaf_sizes]
                active[leaf_idx] = False

            non_leaf = ~is_leaf
            if np.any(non_leaf):
                nl_idx = idx[non_leaf]
                nl_nodes = cur_nodes[non_leaf]
                nl_feats = feats[non_leaf]
                vals = X[nl_idx, nl_feats]
                go_left = vals < self.threshold_arr[nl_nodes]
                nodes[nl_idx] = np.where(go_left, self.left_arr[nl_nodes], self.right_arr[nl_nodes])
                depths[nl_idx] += 1.0
        return depths


class PureNumpyIsolationForest:
    """Deterministic IsolationForest (Liu et al. 2008) in pure NumPy."""

    def __init__(self, n_trees: int = 200, max_samples: int = 256, seed: int = 20261213):
        self.n_trees = int(n_trees)
        self.max_samples = int(max_samples)
        self.seed = int(seed)
        self.trees: list[_IsolationTree] = []
        self._c_psi = _c_factor(self.max_samples)

    def fit(self, X: np.ndarray) -> "PureNumpyIsolationForest":
        rng = np.random.default_rng(self.seed)
        N = X.shape[0]
        psi = min(self.max_samples, N)
        self._c_psi = _c_factor(psi)
        max_depth = int(np.ceil(np.log2(max(psi, 2))))
        self.trees = []
        for _ in range(self.n_trees):
            sub_idx = rng.choice(N, size=psi, replace=False)
            tree = _IsolationTree(max_depth=max_depth)
            tree.fit(X[sub_idx], rng)
            self.trees.append(tree)
        return self

    def anomaly_score(self, X: np.ndarray) -> np.ndarray:
        """Return s(x) in (0, 1); closer to 1 = more anomalous."""
        N = X.shape[0]
        total_depth = np.zeros(N, dtype=np.float64)
        for tree in self.trees:
            total_depth += tree.path_lengths(X)
        mean_depth = total_depth / len(self.trees)
        return np.power(2.0, -mean_depth / max(self._c_psi, 1e-9))


@dataclass
class ModelBResult:
    mahalanobis_14: np.ndarray     # (N,) PCA Mahalanobis distance on 462..1034 nm
    ortho_resid_14: np.ndarray     # (N,) error-weighted orthogonal PCA residual
    z_pca_14: np.ndarray           # (N,) combined PCA OOD score
    iforest_14: np.ndarray         # (N,) IsolationForest anomaly score (462..1034 nm)
    z_pca_core: np.ndarray         # (N,) combined PCA OOD score (462..946 nm)
    iforest_core: np.ndarray       # (N,) IsolationForest anomaly score (462..946 nm)


class NaturalManifoldOOD:
    """Model B: PCA/Mahalanobis + IsolationForest trained strictly on Bus-DeMeo natural classes."""

    def __init__(
        self,
        n_components: int = 5,
        n_per_class: int = 500,
        n_trees: int = 200,
        sigma_sys: float = 0.015,
        seed: int = 20261213,
    ):
        self.n_components = int(n_components)
        self.n_per_class = int(n_per_class)
        self.n_trees = int(n_trees)
        self.sigma_sys = float(sigma_sys)
        self.seed = int(seed)
        self._fitted = False

    def fit(self) -> "NaturalManifoldOOD":
        names, means, stds = load_busdemeo_templates()
        rng = np.random.default_rng(self.seed)
        dl_um = (GAIA_WAVELENGTHS_NM - 550.0) / 1000.0

        # Generate synthetic natural asteroid manifold (24 classes x n_per_class)
        samples = []
        for k in range(len(names)):
            m = means[k]
            s = stds[k]
            # Correlated continuum slope jitter (phase reddening / space weathering) + band scatter
            betas = rng.normal(0.0, 0.12, size=(self.n_per_class, 1))
            noise = rng.normal(0.0, 1.0, size=(self.n_per_class, 16)) * s[None, :]
            # Add modest correlated measurement noise floor (~0.015) so IF doesn't overfit sharp lines
            meas = rng.normal(0.0, self.sigma_sys, size=(self.n_per_class, 16))
            sim = m[None, :] * (1.0 + betas * dl_um[None, :]) + noise + meas
            # Renormalize at 550 nm (index 4)
            sim = sim / np.maximum(sim[:, 4:5], 0.1)
            samples.append(sim)
        X_all = np.vstack(samples)  # (24 * n_per_class, 16)

        self._pca_14 = self._fit_pca(X_all[:, OVERLAP_IDX])
        self._pca_core = self._fit_pca(X_all[:, CORE_IDX])
        # Augment IF feature space with curvature & PCA orthogonal residual (all trained strictly on natural manifold)
        F14_train = self._if_features_14(X_all[:, OVERLAP_IDX])
        F12_train = self._if_features_12(X_all[:, CORE_IDX])
        self._if_14 = PureNumpyIsolationForest(n_trees=self.n_trees, seed=self.seed).fit(F14_train)
        self._if_core = PureNumpyIsolationForest(n_trees=self.n_trees, seed=self.seed + 1).fit(F12_train)
        self._fitted = True
        return self

    def _if_features_14(self, X14: np.ndarray) -> np.ndarray:
        """14-band spectrum + non-mineralogical curvature & PCA residual features."""
        # Indices inside OVERLAP_IDX (462..1034 nm):
        # 0:462, 1:506, 2:550, 4:638, 5:682, 8:814, 11:946, 13:1034
        blue_curv = X14[:, 0] - 2.0 * X14[:, 2] + X14[:, 4]       # 500 nm Kapton/Au edge curvature
        al_dip = X14[:, 8] - 0.5 * (X14[:, 5] + X14[:, 11])       # 814 nm Al interband dip
        nir_jump = X14[:, 13] - X14[:, 8]                         # Solar cell >900 nm rebound
        Xc = X14 - self._pca_14["mu"][None, :]
        scores = np.einsum("nd,kd->nk", Xc, self._pca_14["comps"])
        recon = self._pca_14["mu"][None, :] + np.einsum("nk,kd->nd", scores, self._pca_14["comps"])
        rms_resid = np.sqrt(np.mean((X14 - recon) ** 2, axis=1))
        return np.column_stack([X14, blue_curv, al_dip, nir_jump, rms_resid])

    def _if_features_12(self, X12: np.ndarray) -> np.ndarray:
        blue_curv = X12[:, 0] - 2.0 * X12[:, 2] + X12[:, 4]
        al_dip = X12[:, 8] - 0.5 * (X12[:, 5] + X12[:, 11])
        Xc = X12 - self._pca_core["mu"][None, :]
        scores = np.einsum("nd,kd->nk", Xc, self._pca_core["comps"])
        recon = self._pca_core["mu"][None, :] + np.einsum("nk,kd->nd", scores, self._pca_core["comps"])
        rms_resid = np.sqrt(np.mean((X12 - recon) ** 2, axis=1))
        return np.column_stack([X12, blue_curv, al_dip, rms_resid])

    def _fit_pca(self, X: np.ndarray) -> dict:
        mu = np.mean(X, axis=0)
        Xc = X - mu
        _, svals, vt = np.linalg.svd(Xc, full_matrices=False)
        k = min(self.n_components, vt.shape[0])
        comps = vt[:k]  # (k, D)
        var = (svals[:k] ** 2) / max(len(X) - 1, 1)
        return {"mu": mu, "comps": comps, "var": np.maximum(var, 1e-8)}

    def _score_pca(
        self,
        X: np.ndarray,
        err: np.ndarray,
        mask: np.ndarray,
        pca: dict,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        mu = pca["mu"]
        comps = pca["comps"]
        var = pca["var"]

        # Impute missing bands with natural manifold mean
        X_imp = np.where(mask & np.isfinite(X), X, mu[None, :])
        Xc = X_imp - mu[None, :]
        scores = np.einsum("nd,kd->nk", Xc, comps)  # (N, k)
        mahal = np.sqrt(np.sum((scores ** 2) / var[None, :], axis=1))

        recon = mu[None, :] + np.einsum("nk,kd->nd", scores, comps)
        tot_var = np.where(mask & np.isfinite(err) & (err > 0), err ** 2 + self.sigma_sys ** 2, 1e12)
        resid2 = np.where(mask & np.isfinite(X), ((X_imp - recon) ** 2) / tot_var, 0.0)
        dof = np.maximum(np.sum(mask, axis=1) - comps.shape[0], 1)
        ortho = np.sqrt(np.sum(resid2, axis=1) / dof)

        # Combined OOD score: quadrature of Mahalanobis (scaled by sqrt(k)) and ortho residual
        z_pca = np.sqrt((mahal / np.sqrt(comps.shape[0])) ** 2 + ortho ** 2)
        return mahal, ortho, z_pca

    def score_batch(
        self,
        refl: np.ndarray,
        err: np.ndarray,
        valid_mask: np.ndarray,
    ) -> ModelBResult:
        if not self._fitted:
            raise RuntimeError("Call .fit() before .score_batch()")
        refl = np.asarray(refl, dtype=float)
        err = np.asarray(err, dtype=float)
        valid_mask = np.asarray(valid_mask, dtype=bool)
        if refl.ndim == 1:
            refl = refl[None, :]
            err = err[None, :]
            valid_mask = valid_mask[None, :]

        # Normalize at 550 nm if valid, else median of valid core bands
        norm_val = np.where(
            valid_mask[:, 4] & np.isfinite(refl[:, 4]) & (refl[:, 4] > 0.1),
            refl[:, 4],
            1.0,
        )
        r_norm = refl / norm_val[:, None]
        e_norm = err / norm_val[:, None]

        # 14-band overlap (462..1034 nm)
        X14 = r_norm[:, OVERLAP_IDX]
        E14 = e_norm[:, OVERLAP_IDX]
        M14 = valid_mask[:, OVERLAP_IDX] & np.isfinite(X14)
        mahal14, ortho14, z_pca14 = self._score_pca(X14, E14, M14, self._pca_14)
        X14_imp = np.where(M14, X14, self._pca_14["mu"][None, :])
        if14 = self._if_14.anomaly_score(self._if_features_14(X14_imp))

        # 12-band core (462..946 nm)
        X12 = r_norm[:, CORE_IDX]
        E12 = e_norm[:, CORE_IDX]
        M12 = valid_mask[:, CORE_IDX] & np.isfinite(X12)
        _, _, z_pca12 = self._score_pca(X12, E12, M12, self._pca_core)
        X12_imp = np.where(M12, X12, self._pca_core["mu"][None, :])
        if12 = self._if_core.anomaly_score(self._if_features_12(X12_imp))

        return ModelBResult(
            mahalanobis_14=mahal14,
            ortho_resid_14=ortho14,
            z_pca_14=z_pca14,
            iforest_14=if14,
            z_pca_core=z_pca12,
            iforest_core=if12,
        )
