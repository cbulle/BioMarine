"""Déréplication : regrouper les lectures strictement identiques.

20 000 lectures d'un même gène contiennent beaucoup de copies exactes : chaque séquence
unique devient une « unité » (ici on parle d'ASV approximatif) dont l'abondance est le
nombre de lectures identiques. Une vraie méthode ASV (DADA2) corrige en plus les erreurs
de séquençage ; ici, une erreur de lecture crée une fausse séquence unique, presque
toujours vue une seule fois (singleton). D'où le seuil d'abondance minimale.
"""
import hashlib
from collections import Counter


def dereplicate(seqs, min_abundance: int = 1, top: int | None = None) -> list[tuple[str, int]]:
    """[(séquence, nb de lectures)] triées par abondance décroissante (ordre stable)."""
    counts = Counter(seqs)
    out = [(s, n) for s, n in counts.most_common() if n >= min_abundance]
    return out[:top] if top else out


def seq_hash(seq: str) -> str:
    """Même clé que le cache BLAST de pipeline.py (md5 de la séquence)."""
    return hashlib.md5(seq.encode()).hexdigest()
