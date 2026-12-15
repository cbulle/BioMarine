cd files
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest          # 66 tests
.venv/bin/streamlit run app.py



# BioMarine Explorer : biodiversité microbienne marine par ADN environnemental

Application Python complète, de la donnée brute de séquençage à une exploration interactive en 3D :
contrôle qualité, identification taxonomique par BLAST, alignements, phylogénie, ordination et
indices de biodiversité. Elle s'appuie sur des **données publiques réelles** (ENA, projet PRJDB3419).

> Projet personnel réalisé pendant mon BUT Informatique pour m'initier à la bio-informatique.
> Les algorithmes classiques du domaine (Needleman-Wunsch, Smith-Waterman, Jukes-Cantor, UPGMA,
> Neighbor-Joining, PCoA, raréfaction, Chao1) sont **réimplémentés à la main** avec numpy, puis
> **testés** contre des exemples de référence.

## Ce que fait l'application

| Page | Biologie | Informatique / maths |
|---|---|---|
| 1 · Qualité | scores Phred, erreurs de séquençage Illumina | parseur FASTQ maison, profil par position en mémoire constante, erreurs attendues `EE = Σ 10^(−Q/10)` |
| 2 · Séquences & ADN 3D | déréplication, singletons, géométrie de l'ADN B | `Counter`, scène **Three.js** construite en Python (hélice, raycasting) |
| 3 · Alignement | mutations, insertions/délétions | programmation dynamique **vectorisée** (`np.maximum.accumulate`), traceback visualisé |
| 4 · Taxonomie | BLAST, *matière noire microbienne*, chloroplastes | API NCBI, cache, inférence par plus proche voisin (seuils de Yarza 2014) |
| 5 · Phylogénie | évolution, saturation | 4 950 alignements, distance de Jukes-Cantor, UPGMA, **Neighbor-Joining**, Newick, k-mers |
| 6 · Espace 3D | proximité évolutive | **PCoA** (double centrage + décomposition spectrale), nuage 3D **Three.js** |
| 7 · Biodiversité | richesse, équitabilité | Shannon, Simpson, Hill, Chao1, Good, **raréfaction de Hurlbert** (log-gamma), bootstrap |

Chaque page contient des encadrés « Théorie » avec les formules et un renvoi vers le code.
Le guide [docs/GUIDE.md](docs/GUIDE.md) détaille la biologie, les mathématiques et le code.

## Résultats (DRR028668, 20 000 premières lectures)

- **Qualité** : 19 928 lectures sur 20 000 passent le filtre. Mais d'après les scores Phred,
  environ **22 % des lectures contiennent au moins une erreur** (moyenne de `e^(−EE)`).
- **Déréplication** : 11 585 séquences uniques, dont **10 550 singletons**, surtout des erreurs de
  séquençage. Les **100 séquences** vues au moins 5 fois couvrent 6 118 lectures (31 %).
- **Identification (BLAST)** : en lectures, 9 % au niveau espèce, 16 % au niveau genre et **74 %
  non classées** (identiques à des clones « *uncultured bacterium* »). Groupes dominants :
  *Synechococcus* (cyanobactérie photosynthétique), Gammaproteobacteria (*Alteromonas*,
  *Halieaceae*), SAR11 (*Pelagibacter*), archées *Nitrosopumilus*, et des **chloroplastes** de
  diatomées et d'algues vertes.
- **Phylogénie / PCoA** : les séquences se regroupent par grands groupes taxonomiques. Les 3 premiers
  axes de la PCoA expliquent 49 % de la variance. Les distances par k-mers sont fortement
  corrélées aux distances d'alignement (r = 0,89).
- **Diversité (100 séquences)** : Shannon H' = **3,71** [IC 95 % bootstrap : 3,66 à 3,73],
  Simpson 1−D = 0,935, Pielou J = 0,80, soit 41 « taxons effectifs » (e^H').
- **Limite mise en évidence** : appliqué à toutes les séquences uniques, Chao1 estime
  **125 624 espèces**, une valeur absurde causée par les erreurs de séquençage. La courbe de
  raréfaction de toutes les séquences uniques ne plafonne jamais, alors que celle des 100 retenues
  atteint un plateau. C'est exactement le problème que résolvent les méthodes de débruitage (DADA2).

## Installation et utilisation

```bash
python3 -m venv .venv-linux && source .venv-linux/bin/activate
pip install -r requirements.txt
cp config.example.yaml config.yaml        # puis renseigner son email NCBI (et sa clé API)

python download_data.py get DRR028668     # 1. télécharger 20 000 lectures (ENA)
python pipeline.py data/DRR028668.fastq   # 2. QC + BLAST NCBI (lent, mis en cache)
python analyse.py                         # 3. alignements, arbres, PCoA, diversité (~15 s, hors-ligne)
streamlit run app.py                      # 4. application
pytest                                    # 66 tests
```

Les vues 3D chargent Three.js depuis un CDN : le navigateur doit avoir accès à internet.

## Structure

```
biomarine/            paquet Python, algorithmes écrits à la main (numpy)
  fastq.py            lecture FASTQ/FASTA, décodage Phred
  qc.py               filtrage, profil de qualité par position, erreurs attendues
  derep.py            déréplication
  align.py            Needleman-Wunsch, Smith-Waterman (vectorisés), traceback
  kmer.py             profils de k-mers, distance cosinus
  distance.py         p-distance, Jukes-Cantor, matrice de distances
  phylo.py            UPGMA, Neighbor-Joining, enracinement au point milieu, Newick
  diversity.py        Shannon, Simpson, Pielou, Hill, Chao1, Good, raréfaction, bootstrap
  ordination.py       PCoA
  viz3d.py            scènes Three.js (PCoA 3D, double hélice)
download_data.py      recherche et téléchargement des données (API ENA)
pipeline.py           QC + BLAST + taxonomie NCBI (Biopython, Entrez)
analyse.py            analyses hors-ligne -> results/analysis.json, arbres Newick, FASTA
app.py, appkit.py     application Streamlit (navigation, outils communs)
views/                les 8 pages de l'application
tests/                tests unitaires, tests sur données réelles, tests de l'interface
docs/GUIDE.md         guide : biologie, formules, explication du code
```

## Validation

- Alignement : exemples de Wikipédia (NW, SW), comparaison avec une version naïve en triple boucle
  sur 20 paires aléatoires, recalcul du score depuis l'alignement rendu.
- Neighbor-Joining : retrouve **exactement** un arbre aléatoire de 12 feuilles à partir de ses
  distances additives.
- PCoA : retrouve exactement les distances de points 3D. Raréfaction : comparée à une simulation
  Monte-Carlo.
- Données réelles : mon parseur redonne exactement les sorties de Biopython, et mon QC retrouve
  **exactement** les 100 séquences envoyées à BLAST par `pipeline.py`.

## Limites

- Un seul échantillon et 20 000 lectures : pas de comparaison entre sites (diversité bêta).
- Déréplication exacte au lieu d'un débruitage ASV (DADA2) : les indices sont donc sensibles aux
  erreurs, comme le montre la page 7.
- Fragment de 253 pb : le genre est souvent identifiable, l'espèce rarement. BLAST sur `core_nt`
  plutôt qu'une base 16S curée (SILVA, GTDB).
- Arbre construit à partir de distances sous un modèle simple (JC69), sans alignement multiple ni
  bootstrap phylogénétique. Les méthodes de référence sont le maximum de vraisemblance (IQ-TREE,
  RAxML) sur un alignement multiple (MAFFT).

## Pistes d'amélioration

- DADA2 / QIIME 2, classification avec SILVA, et lectures appariées.
- Plusieurs échantillons de PRJDB3419 : diversité bêta (Bray-Curtis, UniFrac) et PCoA des échantillons.
- Gaps affines (algorithme de Gotoh), alignement multiple, bootstrap sur l'arbre.

## Références

- Needleman & Wunsch (1970) *J Mol Biol* 48:443. Smith & Waterman (1981) *J Mol Biol* 147:195.
- Jukes & Cantor (1969) *Evolution of protein molecules*. Saitou & Nei (1987) *Mol Biol Evol* 4:406.
- Gower (1966) *Biometrika* 53:325. Hurlbert (1971) *Ecology* 52:577. Chao (1984) *Scand J Stat* 11:265.
- Jost (2006) *Oikos* 113:363. Edgar & Flyvbjerg (2015) *Bioinformatics* 31:3476.
- Yarza et al. (2014) *Nat Rev Microbiol* 12:635. Callahan et al. (2016) *Nat Methods* 13:581.
- Cock et al. (2009) *Biopython*, *Bioinformatics* 25:1422. Camacho et al. (2009) *BLAST+*.

## Auteure

[Ton nom], BUT Informatique, [établissement]. Contact : [email ou LinkedIn].
