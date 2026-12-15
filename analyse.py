"""Étape 4 (hors-ligne, sans réseau) : analyses avancées à partir du FASTQ et des résultats BLAST.

Usage : python analyse.py [data/DRR028668.fastq]

Lit     data/*.fastq, results/abundance.csv (produit par pipeline.py), config.yaml
Écrit   results/asv.fasta            les 100 séquences étudiées
        results/analysis.json        tout ce qu'affiche l'application
        results/tree_nj.nwk          arbre Neighbor-Joining (format Newick)
        results/tree_upgma.nwk       arbre UPGMA
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from biomarine import diversity as div
from biomarine.derep import dereplicate, seq_hash
from biomarine.distance import alignment_distance_matrix
from biomarine.fastq import read_fastq, write_fasta
from biomarine.kmer import kmer_distance_matrix
from biomarine.ordination import pcoa
from biomarine.phylo import layout, neighbor_joining, upgma
from biomarine.qc import quality_control

ROOT = Path(__file__).parent
RESULTS = ROOT / "results"

# Seuils d'identité 16S pour les rangs taxonomiques (Yarza et al. 2014, Nat Rev Microbiol)
YARZA = [(98.7, "espèce"), (94.5, "genre"), (86.5, "famille"), (82.0, "ordre"),
         (78.5, "classe"), (75.0, "phylum")]


def load_settings():
    """Seulement les réglages QC/BLAST : on n'a besoin d'aucune clé NCBI ici."""
    for name in ("config.yaml", "config.example.yaml"):
        p = ROOT / name
        if p.exists():
            cfg = yaml.safe_load(p.read_text(encoding="utf-8"))
            return cfg["qc"], cfg["blast"]
    raise SystemExit("config.yaml introuvable")


def rank_from_identity(identity):
    for seuil, rang in YARZA:
        if identity >= seuil:
            return rang
    return "au-delà du phylum"


def step(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def main(fastq):
    qc_cfg, blast_cfg = load_settings()

    step("1. Contrôle qualité (parseur maison)")
    kept, report, profile = quality_control(
        read_fastq(fastq), qc_cfg["min_quality"], qc_cfg["min_length"],
        qc_cfg["min_mean_quality"], qc_cfg["max_n_fraction"])
    print("  ", report.counts())

    step("2. Déréplication")
    all_uniques = dereplicate(r.seq for r in kept)                 # toutes, même les singletons
    top = dereplicate((r.seq for r in kept), blast_cfg["min_abundance"],
                      blast_cfg["top_sequences"])
    print(f"   {len(all_uniques)} séquences uniques, {len(top)} retenues (>= "
          f"{blast_cfg['min_abundance']} lectures)")

    step("3. Jointure avec les résultats BLAST de pipeline.py")
    tax = pd.read_csv(RESULTS / "abundance.csv")
    seqs_df = pd.DataFrame({"md5": [seq_hash(s) for s, _ in top], "sequence": [s for s, _ in top],
                            "lectures_fastq": [n for _, n in top]})
    if "md5" not in tax.columns:
        # ancien CSV sans identifiant : on retrouve le md5 grâce au même ordre (seq1 = la plus abondante)
        if len(tax) != len(top) or (tax["lectures"].to_numpy() != seqs_df["lectures_fastq"]).any():
            raise SystemExit("abundance.csv ne correspond pas à ce FASTQ : relance pipeline.py")
        tax["md5"] = seqs_df["md5"]
    # jointure par identifiant (et non par position) : robuste si les lignes sont triées/filtrées
    tax = tax.merge(seqs_df, on="md5", how="inner", validate="one_to_one")
    if len(tax) == 0 or (tax["lectures"] != tax["lectures_fastq"]).any():
        raise SystemExit("abundance.csv ne correspond pas à ce FASTQ / ces réglages : relance pipeline.py")
    tax = tax.drop(columns="lectures_fastq")
    tax["longueur"] = tax["sequence"].str.len()
    tax["gc"] = [(s.count("G") + s.count("C")) / len(s) for s in tax["sequence"]]
    tax = tax.fillna({"phylum": "Inconnu", "classe": "Inconnu", "genre": ""})
    write_fasta(list(zip(tax["sequence_id"], tax["sequence"])), RESULTS / "asv.fasta")

    step(f"4. Matrice de distances : {len(top) * (len(top) - 1) // 2} alignements Needleman-Wunsch")
    seqs = tax["sequence"].tolist()
    D = alignment_distance_matrix(
        seqs, model="jc69",
        progress=lambda d, t: print(f"\r   {d}/{t}", end="", flush=True))
    print()
    Dk = kmer_distance_matrix(seqs, k=6)
    iu = np.triu_indices(len(seqs), 1)
    r_kmer = float(np.corrcoef(D[iu], Dk[iu])[0, 1])
    print(f"   corrélation distances alignement / k-mers : r = {r_kmer:.3f}")

    step("5. Arbres phylogénétiques (NJ et UPGMA)")
    ids = tax["sequence_id"].tolist()
    nj, up = neighbor_joining(D, ids), upgma(D, ids)
    (RESULTS / "tree_nj.nwk").write_text(nj.to_newick() + "\n")
    (RESULTS / "tree_upgma.nwk").write_text(up.to_newick() + "\n")

    step("6. PCoA 3D")
    pc = pcoa(D, k=3)

    step("7. Plus proche voisin classé pour chaque séquence non classée")
    classified = tax["niveau"].isin(["espèce", "genre"]).to_numpy()
    voisins = []
    for i in range(len(tax)):
        if classified[i]:
            voisins.append(None)
            continue
        d = np.where(classified, D[i], np.inf)
        j = int(np.argmin(d))
        p = 0.75 * (1 - np.exp(-4 * d[j] / 3))          # inverse de Jukes-Cantor -> p-distance
        ident = 100 * (1 - p)
        voisins.append({"voisin": ids[j], "taxon": tax["espece"][j], "phylum": tax["phylum"][j],
                        "classe": tax["classe"][j], "identite": round(ident, 2),
                        "rang_partage": rank_from_identity(ident)})

    step("8. Diversité, raréfaction, bootstrap")
    counts_all = np.array([n for _, n in all_uniques])
    counts_top = tax["lectures"].to_numpy()
    depths = np.unique(np.linspace(1, counts_all.sum(), 60).astype(int))
    analysis = {
        "fastq": Path(fastq).name,
        "qc": {**report.counts(), "profil": profile.summary(),
               "longueurs": report.longueurs, "gc": [round(x, 4) for x in report.gc],
               "ee": [round(x, 4) for x in report.ee], "qmoy": [round(x, 2) for x in report.qmoy],
               "reglages": qc_cfg},
        "derep": {"uniques": len(all_uniques), "singletons": int((counts_all == 1).sum()),
                  "lectures_top": int(counts_top.sum()), "min_abundance": blast_cfg["min_abundance"],
                  "rang_abondance": counts_all[:2000].tolist()},
        "diversite": {
            "toutes_uniques": div.diversity_indices(counts_all),
            "top": div.diversity_indices(counts_top),
            "shannon_ic95_top": div.bootstrap_ci(counts_top),
            "rarefaction": {"profondeurs": depths.tolist(),
                            "toutes_uniques": div.rarefaction_curve(counts_all, depths).round(3).tolist(),
                            "top": div.rarefaction_curve(
                                counts_top, depths[depths <= counts_top.sum()]).round(3).tolist()},
        },
        "asv": tax.assign(voisin=voisins).replace({np.nan: None}).to_dict(orient="records"),
        "distances": {"jc69": D.round(5).tolist(), "kmer6": Dk.round(5).tolist(),
                      "r_kmer_alignement": r_kmer},
        "arbres": {
            "nj": {"newick": nj.to_newick(), "layout": layout(nj)},
            "upgma": {"newick": up.to_newick(), "layout": layout(up)},
        },
        "pcoa": {"coords": pc["coords"].round(5).tolist(), "explained": pc["explained"].tolist(),
                 "negative_fraction": pc["negative_fraction"],
                 "eigenvalues": pc["eigenvalues"][:20].tolist()},
    }
    (RESULTS / "analysis.json").write_text(json.dumps(analysis, ensure_ascii=False))
    step("Terminé -> results/analysis.json. Lance : streamlit run app.py")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "DRR028668.fastq")
