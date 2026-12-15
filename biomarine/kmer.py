"""Profils de k-mers : comparer des séquences SANS les aligner.

Un k-mer est un mot de k lettres. Une séquence de longueur L contient L-k+1 k-mers
(chevauchants). On représente chaque séquence par le vecteur de comptage de ses 4^k
k-mers possibles. Deux séquences proches partagent beaucoup de k-mers.

Utilisé partout en bio-informatique : classifieur naïf bayésien du RDP (k = 8),
Kraken, MinHash/Mash, assemblage (graphes de De Bruijn)...

Indexation : on code A=0, C=1, G=2, T=3 et on lit le k-mer comme un nombre en base 4 :
    index("GAT") = 2·4² + 0·4¹ + 3·4⁰ = 35
"""
import numpy as np

from .align import encode


def kmer_vector(seq: str, k: int = 6) -> np.ndarray:
    x = encode(seq).astype(np.int64)
    if len(x) < k:
        return np.zeros(4 ** k)
    # fenêtres glissantes de taille k (vue numpy, sans copie)
    win = np.lib.stride_tricks.sliding_window_view(x, k)
    valid = (win < 4).all(axis=1)                    # on ignore les k-mers contenant un N
    idx = (win[valid] * (4 ** np.arange(k - 1, -1, -1))).sum(axis=1)
    return np.bincount(idx, minlength=4 ** k).astype(float)


def kmer_distance_matrix(seqs: list[str], k: int = 6) -> np.ndarray:
    """Distance = 1 - similarité cosinus entre profils de k-mers (calcul matriciel)."""
    V = np.array([kmer_vector(s, k) for s in seqs])
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    D = 1.0 - V @ V.T
    np.fill_diagonal(D, 0.0)
    return np.clip(D, 0.0, None)
