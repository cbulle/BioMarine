"""Contrôle qualité des lectures.

Mêmes règles que pipeline.py (pour retrouver exactement les mêmes séquences) :
  1. coupe de l'extrémité 3' tant que la dernière base a Q < min_quality ;
  2. rejet si longueur < min_length ;
  3. rejet si qualité moyenne < min_mean_quality ;
  4. rejet si proportion de N > max_n_fraction.

En plus, on calcule des statistiques descriptives à la manière de FastQC :
profil de qualité par position, distribution du GC, et « erreurs attendues ».

Erreurs attendues d'une lecture (Edgar & Flyvbjerg 2015) :
    EE = somme sur les bases de 10^(-Q_i/10)
C'est l'espérance du nombre de bases fausses dans la lecture : EE = 0,5 veut dire
« en moyenne une demi-erreur ». C'est un meilleur critère que la qualité moyenne,
car une moyenne peut cacher quelques bases très mauvaises.
"""
from dataclasses import dataclass, field

import numpy as np

from .fastq import Read, error_probability


def trim_3prime(read: Read, min_q: int) -> Read:
    q = read.qual
    bad = q < min_q
    if not bad[-1:].all():          # dernière base correcte : rien à couper
        return read
    good = np.flatnonzero(~bad)
    end = int(good[-1]) + 1 if good.size else 0
    return read[:end]


def expected_errors(qual: np.ndarray) -> float:
    return float(error_probability(qual).sum())


def gc_content(seq: str) -> float:
    """Proportion de G + C (hors N). Les liaisons G-C (3 ponts H) sont plus stables que A-T (2)."""
    acgt = sum(seq.count(b) for b in "ACGT")
    return (seq.count("G") + seq.count("C")) / acgt if acgt else 0.0


@dataclass
class QCReport:
    lectures_brutes: int = 0
    gardees: int = 0
    rejet_longueur: int = 0
    rejet_qualite: int = 0
    rejet_N: int = 0
    # stats sur les lectures BRUTES (avant filtrage), pour les graphiques
    longueurs: list[int] = field(default_factory=list)
    gc: list[float] = field(default_factory=list)
    ee: list[float] = field(default_factory=list)
    qmoy: list[float] = field(default_factory=list)

    def counts(self) -> dict:
        return {k: getattr(self, k) for k in
                ("lectures_brutes", "gardees", "rejet_longueur", "rejet_qualite", "rejet_N")}


class PositionProfile:
    """Accumule les qualités par position sans stocker toutes les lectures.

    Pour chaque position i on garde un histogramme des scores Q (0..60) :
    on peut ensuite en tirer médiane et quartiles exacts, comme une boîte à moustaches.
    """

    def __init__(self, max_len: int = 400, max_q: int = 60):
        self.hist = np.zeros((max_len, max_q + 1), dtype=np.int64)
        self.max_q = max_q

    def add(self, qual: np.ndarray) -> None:
        q = np.minimum(qual, self.max_q)
        self.hist[np.arange(len(q)), q] += 1

    def summary(self) -> dict:
        h = self.hist[self.hist.sum(axis=1) > 0]
        cdf = h.cumsum(axis=1) / h.sum(axis=1, keepdims=True)

        def pct(p):        # premier score Q où la fonction de répartition atteint p
            return (cdf >= p).argmax(axis=1).tolist()

        qs = np.arange(h.shape[1])
        mean = (h * qs).sum(axis=1) / h.sum(axis=1)
        return {"position": list(range(1, len(h) + 1)), "p10": pct(0.10), "q1": pct(0.25),
                "median": pct(0.50), "q3": pct(0.75), "p90": pct(0.90),
                "mean": mean.round(2).tolist(), "n": h.sum(axis=1).tolist()}


def quality_control(reads, min_quality=20, min_length=150, min_mean_quality=25,
                    max_n_fraction=0.02):
    """Filtre les lectures. Renvoie (lectures gardées, rapport, profil par position)."""
    report, profile, kept = QCReport(), PositionProfile(), []
    for r in reads:
        report.lectures_brutes += 1
        profile.add(r.qual)
        report.longueurs.append(len(r))
        report.gc.append(gc_content(r.seq))
        report.ee.append(expected_errors(r.qual))
        report.qmoy.append(float(r.qual.mean()))

        r = trim_3prime(r, min_quality)
        if len(r) < min_length:
            report.rejet_longueur += 1
            continue
        if r.qual.mean() < min_mean_quality:
            report.rejet_qualite += 1
            continue
        if r.seq.count("N") / len(r) > max_n_fraction:
            report.rejet_N += 1
            continue
        kept.append(r)
    report.gardees = len(kept)
    return kept, report, profile
