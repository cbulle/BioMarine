r"""Indices de biodiversité (diversité alpha = au sein d'un échantillon).

Notations : S taxons, n_i lectures du taxon i, N = somme des n_i, p_i = n_i / N.

Richesse observée        S
Shannon                  H' = - somme p_i·ln(p_i)
    « incertitude » sur l'identité d'une lecture tirée au hasard. 0 si un seul taxon,
    ln(S) si tous sont également abondants.
Simpson (Gini-Simpson)   1 - D = 1 - somme p_i²
    probabilité que deux lectures tirées au hasard (avec remise) soient de taxons différents.
Équitabilité de Pielou   J = H' / ln(S)        (entre 0 et 1)
Nombres de Hill          D0 = S,  D1 = exp(H'),  D2 = 1 / somme p_i²
    « nombre effectif de taxons » : une communauté de D1 taxons également abondants
    aurait le même Shannon. Plus intuitif que H' lui-même (Jost 2006).

Chao1 (Chao 1984) : estimation de la richesse RÉELLE, espèces non vues comprises.
    Chao1 = S + F1² / (2·F2)        (F1 = singletons, F2 = doubletons)
    version « bias-corrected » si F2 = 0 :  S + F1·(F1-1) / 2
    Intuition : beaucoup de taxons vus une seule fois => il en reste à découvrir.

Couverture de Good :  C = 1 - F1 / N
    probabilité que la prochaine lecture appartienne à un taxon déjà vu.

Raréfaction (Hurlbert 1971) : nombre ATTENDU de taxons si on ne tirait que m lectures
parmi N, sans remise (loi hypergéométrique) :
    E[S_m] = somme_i [ 1 - C(N - n_i, m) / C(N, m) ]
C(N - n_i, m)/C(N, m) est la probabilité que le taxon i ne soit jamais tiré.
Les coefficients binomiaux sont énormes : on calcule en logarithmes avec lgamma.
Si la courbe atteint un plateau, la profondeur de séquençage est suffisante.
"""
import math

import numpy as np
from scipy.special import gammaln


def _counts(counts) -> np.ndarray:
    c = np.asarray(counts, dtype=float)
    return c[c > 0]


def shannon(counts) -> float:
    c = _counts(counts)
    if c.size == 0:
        return 0.0
    p = c / c.sum()
    return float(-(p * np.log(p)).sum())


def simpson(counts) -> float:
    c = _counts(counts)
    if c.size == 0:
        return 0.0
    p = c / c.sum()
    return float(1.0 - (p ** 2).sum())


def pielou(counts) -> float:
    c = _counts(counts)
    return shannon(c) / math.log(c.size) if c.size > 1 else 0.0


def hill_numbers(counts) -> dict:
    c = _counts(counts)
    if c.size == 0:
        return {"D0": 0, "D1": 0.0, "D2": 0.0}
    p = c / c.sum()
    return {"D0": int(c.size), "D1": float(math.exp(shannon(c))), "D2": float(1.0 / (p ** 2).sum())}


def chao1(counts) -> float:
    c = _counts(counts)
    f1, f2 = int((c == 1).sum()), int((c == 2).sum())
    if f2 > 0:
        return float(c.size + f1 ** 2 / (2 * f2))
    return float(c.size + f1 * (f1 - 1) / 2)


def goods_coverage(counts) -> float:
    c = _counts(counts)
    return float(1.0 - (c == 1).sum() / c.sum()) if c.size else 0.0


def diversity_indices(counts) -> dict:
    """Tous les indices d'un coup (clé 'richesse' gardée pour compatibilité)."""
    c = _counts(counts)
    return {"richesse": int(c.size), "shannon": shannon(c), "simpson": simpson(c),
            "pielou": pielou(c), **hill_numbers(c), "chao1": chao1(c),
            "good": goods_coverage(c), "lectures": int(c.sum())}


def rarefaction_curve(counts, depths) -> np.ndarray:
    """E[S_m] pour chaque profondeur m (formule exacte de Hurlbert, vectorisée)."""
    c = _counts(counts)
    N = c.sum()

    def log_comb(n, k):
        return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)

    out = []
    for m in depths:
        m = min(float(m), N)
        prob_absent = np.zeros_like(c)
        ok = (N - c) >= m                         # sinon le taxon est forcément tiré
        prob_absent[ok] = np.exp(log_comb(N - c[ok], m) - log_comb(N, m))
        out.append(float((1.0 - prob_absent).sum()))
    return np.array(out)


def bootstrap_ci(counts, func=shannon, n_boot: int = 500, level: float = 0.95, seed: int = 0):
    """Intervalle de confiance par bootstrap : on re-tire N lectures AVEC remise
    selon les proportions observées (loi multinomiale), on recalcule l'indice, et on
    prend les percentiles 2,5 % et 97,5 % de ces valeurs."""
    c = _counts(counts)
    rng = np.random.default_rng(seed)
    samples = rng.multinomial(int(c.sum()), c / c.sum(), size=n_boot)
    vals = np.array([func(s) for s in samples])
    a = (1 - level) / 2
    return float(np.quantile(vals, a)), float(np.quantile(vals, 1 - a))
