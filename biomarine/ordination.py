r"""PCoA - analyse en coordonnées principales (MDS classique, Gower 1966 / Torgerson).

But : placer n objets dans un espace de faible dimension (2D, 3D) de sorte que les
distances euclidiennes entre points reproduisent au mieux une matrice de distances D
quelconque (ici des distances évolutives entre séquences).

Étapes :
  1. A = -1/2 · D²              (carré terme à terme)
  2. centrage double : B = J·A·J  avec  J = I - (1/n)·1·1ᵀ
     B est la matrice des produits scalaires entre points centrés (matrice de Gram) :
     si D est euclidienne, B = X·Xᵀ.
  3. décomposition spectrale B = V·Λ·Vᵀ (B symétrique -> valeurs propres réelles)
  4. coordonnées : X = V_k · sqrt(Λ_k) pour les k plus grandes valeurs propres positives
  5. part de variance expliquée par l'axe k : λ_k / somme des λ positives

Des valeurs propres négatives apparaissent si D n'est pas parfaitement euclidienne
(fréquent avec des distances évolutives) : on les ignore et on le signale.
"""
import numpy as np


def pcoa(D, k: int = 3) -> dict:
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    A = -0.5 * D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = J @ A @ J
    vals, vecs = np.linalg.eigh(B)                 # eigh : pour matrices symétriques, trié croissant
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    pos = vals > 1e-10
    kk = min(k, int(pos.sum()))
    coords = vecs[:, :kk] * np.sqrt(vals[:kk])
    if kk < k:                                     # compléter par des zéros si besoin
        coords = np.hstack([coords, np.zeros((n, k - kk))])
    explained = vals[:k].clip(min=0) / vals[pos].sum()
    return {"coords": coords, "eigenvalues": vals, "explained": explained,
            "negative_fraction": float(-vals[~pos].sum() / np.abs(vals).sum())}
