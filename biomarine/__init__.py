"""biomarine : briques de bio-informatique écrites à la main (numpy uniquement).

Chaque module correspond à une étape classique d'une analyse de métabarcoding 16S :

    fastq       lecture des fichiers FASTQ et décodage des scores Phred
    qc          contrôle qualité (profil par position, erreurs attendues, filtrage)
    derep       regroupement des séquences identiques
    align       alignement global (Needleman-Wunsch) et local (Smith-Waterman)
    kmer        profils de k-mers (comparaison sans alignement)
    distance    distances évolutives (p-distance, Jukes-Cantor)
    phylo       arbres UPGMA et Neighbor-Joining, export Newick
    diversity   indices alpha, Chao1, couverture de Good, raréfaction
    ordination  PCoA (analyse en coordonnées principales)
    viz3d       pages Three.js (nuage PCoA 3D, double hélice d'ADN)
"""

__version__ = "1.0.0"
