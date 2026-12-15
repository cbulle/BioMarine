"""Lecture de fichiers FASTQ, sans dépendance externe.

Un enregistrement FASTQ fait 4 lignes :

    @identifiant           nom de la lecture
    ACGT...                séquence (bases lues par le séquenceur)
    +                      séparateur
    GGGF...                qualité : un caractère ASCII par base

Le caractère de qualité code un score Phred Q (encodage « Phred+33 », Illumina >= 1.8) :

    Q = ord(caractère) - 33
    P(erreur) = 10 ** (-Q / 10)

Q = 20 -> 1 erreur sur 100 ; Q = 30 -> 1 sur 1 000 ; Q = 40 -> 1 sur 10 000.
"""
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import numpy as np

PHRED_OFFSET = 33


@dataclass(frozen=True, slots=True)
class Read:
    """Une lecture de séquençage : identifiant, séquence et scores Phred (numpy uint8)."""
    id: str
    seq: str
    qual: np.ndarray

    def __len__(self) -> int:
        return len(self.seq)

    def __getitem__(self, s: slice) -> "Read":
        return Read(self.id, self.seq[s], self.qual[s])


def decode_phred(line: str, offset: int = PHRED_OFFSET) -> np.ndarray:
    """'GGF,' -> array([38, 38, 37, 11]). Vectorisé : on lit les octets directement."""
    return np.frombuffer(line.encode("ascii"), dtype=np.uint8) - offset


def error_probability(q: np.ndarray | int) -> np.ndarray | float:
    """P(erreur) = 10^(-Q/10)."""
    return np.power(10.0, -np.asarray(q, dtype=float) / 10.0)


def read_fastq(path: str | Path) -> Iterator[Read]:
    """Générateur : lit le fichier 4 lignes par 4 sans tout charger en mémoire."""
    with open(path, encoding="ascii") as f:
        while True:
            header = f.readline()
            if not header:
                return
            seq = f.readline().rstrip()
            plus = f.readline()
            qual = f.readline().rstrip()
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"FASTQ mal formé près de : {header.strip()!r}")
            if len(seq) != len(qual):
                raise ValueError(f"{header.strip()} : séquence et qualité de longueurs différentes")
            yield Read(header[1:].split()[0], seq.upper(), decode_phred(qual))


def write_fasta(records: list[tuple[str, str]], path: str | Path, width: int = 80) -> None:
    """Écrit [(nom, séquence)] au format FASTA (lignes de `width` caractères)."""
    with open(path, "w", encoding="ascii") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + "\n")


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    out, name, chunks = [], None, []
    with open(path, encoding="ascii") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(chunks)))
                name, chunks = line[1:], []
            elif line:
                chunks.append(line)
    if name is not None:
        out.append((name, "".join(chunks)))
    return out
