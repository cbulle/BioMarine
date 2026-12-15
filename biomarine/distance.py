r"""Distances évolutives entre séquences.

p-distance : proportion de sites différents parmi les sites comparés (hors gaps)
    p = nb de différences / nb de sites alignés

Problème : au fil du temps un même site peut muter plusieurs fois (A->G->A : invisible).
La p-distance sous-estime donc le nombre réel de substitutions.

Modèle de Jukes-Cantor (JC69) : toutes les substitutions ont la même probabilité.
On en déduit le nombre attendu de substitutions par site :

    d = -3/4 · ln(1 - 4/3 · p)

Si p -> 3/4 (séquences aléatoires : 1 chance sur 4 d'être identiques par hasard),
d -> infini : on a perdu toute trace de parenté (saturation).
"""
import numpy as np

from .align import needleman_wunsch


def p_distance(aln_a: str, aln_b: str) -> float:
    sites = [(x, y) for x, y in zip(aln_a, aln_b) if x != "-" and y != "-"
             and x in "ACGT" and y in "ACGT"]
    if not sites:
        return np.nan
    return sum(x != y for x, y in sites) / len(sites)


def jukes_cantor(p: float) -> float:
    if p >= 0.75:
        return np.inf
    return -0.75 * np.log(1.0 - 4.0 * p / 3.0)


def alignment_distance_matrix(seqs: list[str], model: str = "jc69", progress=None,
                              **align_kw) -> np.ndarray:
    """Matrice symétrique n x n par alignement global de toutes les paires : n(n-1)/2 alignements."""
    n = len(seqs)
    D = np.zeros((n, n))
    total, done = n * (n - 1) // 2, 0
    for i in range(n):
        for j in range(i + 1, n):
            aln = needleman_wunsch(seqs[i], seqs[j], **align_kw)
            p = p_distance(aln.a, aln.b)
            D[i, j] = D[j, i] = jukes_cantor(p) if model == "jc69" else p
            done += 1
            if progress and done % 200 == 0:
                progress(done, total)
    return D
