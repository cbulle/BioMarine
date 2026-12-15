r"""Alignement de deux séquences par programmation dynamique.

Problème : on veut mettre deux séquences en correspondance base à base, en autorisant
des substitutions (mutations ponctuelles) et des trous (« gaps », insertions/délétions).
Chaque alignement reçoit un score ; on cherche le meilleur parmi un nombre astronomique
de possibilités. La programmation dynamique le trouve en O(n·m).

Needleman-Wunsch (1970), alignement GLOBAL, de bout en bout. Avec s(a,b) le score
d'une paire de bases et g < 0 la pénalité d'un gap :

    H[0][j] = j·g        H[i][0] = i·g
    H[i][j] = max( H[i-1][j-1] + s(a_i, b_j),     diagonale : (mis)match
                   H[i-1][j]   + g,               trou dans b
                   H[i][j-1]   + g )              trou dans a

Smith-Waterman (1981), alignement LOCAL (meilleure sous-région commune) : même formule,
mais avec un 0 dans le max (on peut « recommencer » à zéro) et H[0][·] = H[·][0] = 0.
La traceback part de la case maximale et s'arrête au premier 0.

Astuce de vectorisation (numpy) : sur une ligne i, les deux premiers termes ne dépendent
que de la ligne i-1, ils se calculent d'un coup -> vecteur c. Le 3e terme dépend de la case
de gauche, mais avec un gap linéaire :
    H[i][j] = max_{k<=j} ( c[k] + g·(j-k) ) = g·j + max_{k<=j} ( c[k] - g·k )
ce qui est un maximum cumulé : np.maximum.accumulate. Une ligne = quelques opérations numpy.
"""
from dataclasses import dataclass

import numpy as np

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i


def encode(seq: str) -> np.ndarray:
    """'ACGTN' -> [0,1,2,3,4] (N et autres codes IUPAC -> 4)."""
    return _CODE[np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8)]


@dataclass
class Alignment:
    a: str                  # séquence 1 alignée (avec '-')
    b: str                  # séquence 2 alignée
    score: float
    start_a: int = 0        # début dans la séquence d'origine (utile en local)
    start_b: int = 0

    @property
    def length(self) -> int:
        return len(self.a)

    @property
    def matches(self) -> int:
        return sum(x == y and x != "-" for x, y in zip(self.a, self.b))

    @property
    def mismatches(self) -> int:
        return sum(x != y and x != "-" and y != "-" for x, y in zip(self.a, self.b))

    @property
    def gaps(self) -> int:
        return self.a.count("-") + self.b.count("-")

    @property
    def identity(self) -> float:
        """% identité = correspondances / longueur de l'alignement (convention BLAST)."""
        return 100.0 * self.matches / self.length if self.length else 0.0

    def midline(self) -> str:
        return "".join("|" if x == y and x != "-" else (" " if "-" in (x, y) else ".")
                       for x, y in zip(self.a, self.b))

    def path(self) -> list[tuple[int, int]]:
        """Cases (i, j) de la matrice H visitées par l'alignement (pour le dessiner)."""
        i, j = self.start_a, self.start_b
        out = [(i, j)]
        for x, y in zip(self.a, self.b):
            i += x != "-"
            j += y != "-"
            out.append((i, j))
        return out

    def pretty(self, width: int = 60) -> str:
        mid, out = self.midline(), []
        for i in range(0, self.length, width):
            out += [self.a[i:i + width], mid[i:i + width], self.b[i:i + width], ""]
        return "\n".join(out)


def score_matrix(a: str, b: str, match=1.0, mismatch=-1.0, gap=-2.0, local=False) -> np.ndarray:
    """Remplit la matrice H ((n+1) x (m+1)) ligne par ligne, chaque ligne vectorisée."""
    if gap >= 0:
        raise ValueError("la pénalité de gap doit être négative")
    x, y = encode(a), encode(b)
    n, m = len(x), len(y)
    H = np.zeros((n + 1, m + 1))
    j = np.arange(m + 1)
    if not local:
        H[0] = gap * j
        H[:, 0] = gap * np.arange(n + 1)
    for i in range(1, n + 1):
        s = np.where((y == x[i - 1]) & (y < 4), match, mismatch)    # N ne compte jamais comme match
        c = np.empty(m + 1)
        c[0] = H[i, 0]
        c[1:] = np.maximum(H[i - 1, :-1] + s, H[i - 1, 1:] + gap)
        if local:
            c = np.maximum(c, 0.0)
        H[i] = gap * j + np.maximum.accumulate(c - gap * j)
        if local:
            H[i, 0] = 0.0
    return H


def _traceback(H, a, b, i, j, match, mismatch, gap, local):
    """Remonte depuis (i, j) : à chaque case on cherche d'où vient la valeur."""
    ra, rb = [], []
    eps = 1e-9
    while i > 0 or j > 0:
        if local and H[i, j] <= eps:
            break
        if i > 0 and j > 0:
            s = match if (a[i - 1] == b[j - 1] and a[i - 1] in "ACGT") else mismatch
            if abs(H[i, j] - (H[i - 1, j - 1] + s)) < eps:
                ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
                continue
        if i > 0 and abs(H[i, j] - (H[i - 1, j] + gap)) < eps:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
    return "".join(reversed(ra)), "".join(reversed(rb)), i, j


def needleman_wunsch(a: str, b: str, match=1.0, mismatch=-1.0, gap=-2.0,
                     return_matrix=False):
    a, b = a.upper(), b.upper()
    H = score_matrix(a, b, match, mismatch, gap, local=False)
    sa, sb, _, _ = _traceback(H, a, b, len(a), len(b), match, mismatch, gap, False)
    aln = Alignment(sa, sb, float(H[-1, -1]))
    return (aln, H) if return_matrix else aln


def smith_waterman(a: str, b: str, match=2.0, mismatch=-1.0, gap=-2.0, return_matrix=False):
    a, b = a.upper(), b.upper()
    H = score_matrix(a, b, match, mismatch, gap, local=True)
    i, j = np.unravel_index(int(H.argmax()), H.shape)
    sa, sb, i0, j0 = _traceback(H, a, b, int(i), int(j), match, mismatch, gap, True)
    aln = Alignment(sa, sb, float(H.max()), i0, j0)
    return (aln, H) if return_matrix else aln


def reverse_complement(seq: str) -> str:
    """Brin complémentaire lu à l'envers (A<->T, C<->G) : l'ADN est antiparallèle."""
    return seq.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
