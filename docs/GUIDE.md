# Guide d'apprentissage : comprendre tout le projet

Ce guide est fait pour **apprendre** : la biologie nécessaire, chaque formule expliquée pas à pas,
le code ligne à ligne pour les parties clés, et ce qu'il faut savoir dire à l'oral.
Lis-le dans l'ordre, l'application ouverte à côté.

---

## Partie 1 · La biologie de base

### 1.1 ADN, gènes, protéines
- L'**ADN** est une longue chaîne de **nucléotides**. Chaque nucléotide = un sucre (désoxyribose)
  + un phosphate + une **base** : A (adénine), T (thymine), G (guanine), C (cytosine).
- Deux brins s'enroulent en **double hélice** (Watson & Crick, 1953, d'après les clichés de Rosalind
  Franklin). Les bases s'apparient : **A–T (2 liaisons hydrogène)** et **G–C (3 liaisons)**.
  Un brin suffit donc à déduire l'autre : c'est la **complémentarité**.
- Les brins sont **antiparallèles** : l'un va de 5' vers 3', l'autre de 3' vers 5' (numéros des
  carbones du sucre). Une séquence s'écrit toujours 5'→3'. Le *reverse complement* (page 2) est
  l'autre brin, lu dans son propre sens 5'→3'.
- Un **gène** est une portion d'ADN transcrite en **ARN**. Les ARN messagers sont traduits en
  protéines par les **ribosomes**. Certains ARN ne codent pas de protéine mais font partie de la
  machinerie, par exemple l'**ARN ribosomique (ARNr)**.

### 1.2 Pourquoi le 16S
- Le ribosome des bactéries et des archées contient un ARNr de ~1 500 nt, le **16S**. Toutes en ont
  un, et sa fonction est si vitale qu'il évolue lentement.
- Son gène alterne des **zones conservées** (où s'accrochent des amorces PCR « universelles ») et
  **9 régions variables V1–V9** (qui servent de code-barres de la lignée).
- **Carl Woese** a comparé ces gènes en 1977 et découvert les **archées**, le 3ᵉ domaine du vivant
  (Bactéries, Archées, Eucaryotes).
- Chez les eucaryotes, l'équivalent est le **18S**. Mais les **chloroplastes** (anciennes
  cyanobactéries) et les **mitochondries** (anciennes alpha-protéobactéries) ont gardé un 16S de
  type bactérien : c'est la **théorie endosymbiotique**. D'où les diatomées dans nos résultats.

### 1.3 La classification (taxonomie)
Domaine › Phylum › Classe › Ordre › Famille › **Genre** › **espèce**.
Ex. *Synechococcus* : Bacteria › Cyanobacteriota › Cyanophyceae › Synechococcales › ... › *Synechococcus*.
Le nom d'espèce s'écrit en italique : *Genre espèce* (*Alteromonas macleodii*). « sp. » = espèce non déterminée.

### 1.4 Qui as-tu trouvé dans l'océan ?
| Organisme | Rôle écologique |
|---|---|
| ***Synechococcus*** (cyanobactérie) | photosynthèse, un des producteurs primaires les plus abondants de l'océan |
| ***Pelagibacter*** (clade SAR11) | probablement l'organisme le plus abondant de la planète, recycle la matière organique dissoute |
| ***Alteromonas macleodii*** | bactérie « opportuniste » qui se multiplie vite quand il y a des nutriments |
| ***Nitrosopumilus*** (archée, Nitrososphaerota) | oxyde l'ammoniac, étape clé du **cycle de l'azote** |
| ***Conticribra weissflogii*** (diatomée) | algue unicellulaire à coque de silice, vue via son chloroplaste |
| ***Tetraselmis*** (algue verte, Chlorophyta) | phytoplancton, vu via son chloroplaste |

### 1.5 Du flacon d'eau au fichier
Filtration de l'eau, puis extraction de l'ADN, **PCR** (amplification d'une région du 16S par deux
amorces, ~30 cycles), et enfin **séquençage Illumina** : les fragments sont lus base par base grâce
à des nucléotides fluorescents, et une caméra photographie chaque cycle. La netteté du signal donne
le **score de qualité**. Le résultat est le fichier **FASTQ**.

**Biais à connaître** : le nombre de copies du gène 16S varie de 1 à 15 selon les génomes, les
amorces n'accrochent pas tout le monde aussi bien, et la PCR amplifie certaines séquences plus que
d'autres. Les abondances relatives de lectures **ne sont donc pas** des abondances de cellules.

---

## Partie 2 · Chaque étape : formule, code, résultat

### 2.1 FASTQ et score Phred · `biomarine/fastq.py`
```
@DRR028668.1 HWI-M01865:9:...        <- identifiant
AACCAGCACCTCAAGTGGTCAGG...           <- séquence
+
GGGGFGGGGG,CFGGGGCGGG...             <- qualité, 1 caractère par base
```
**Formule** : `Q = −10·log10(P)` ⇔ `P = 10^(−Q/10)`. Un caractère code `Q + 33` en ASCII.

**Le code clé** :
```python
np.frombuffer(line.encode("ascii"), dtype=np.uint8) - 33
```
`frombuffer` voit la chaîne comme un tableau d'octets sans boucle Python : toute la ligne est
décodée d'un coup. `read_fastq` est un **générateur** (`yield`) : il lit 4 lignes à la fois et ne
charge jamais tout le fichier en mémoire. C'est indispensable quand un FASTQ fait des dizaines de Go.

### 2.2 Contrôle qualité · `biomarine/qc.py`
- **Coupe en 3'** : on retire la fin tant que Q < 20, car la qualité Illumina baisse en fin de lecture
  (les molécules d'une grappe se désynchronisent : c'est le *phasing*).
- **Erreurs attendues** : `EE = Σ 10^(−Qᵢ/10)`, la somme des probabilités d'erreur, donc
  l'**espérance** du nombre d'erreurs (par linéarité de l'espérance).
- **Probabilité de zéro erreur** : `Π(1 − pᵢ) ≈ e^(−EE)` car `ln(1 − p) ≈ −p` quand p est petit.
  Résultat : 78 % des lectures sont sans erreur, **22 % en ont au moins une**.
- **Profil par position sans tout stocker** : `PositionProfile` garde un tableau
  `hist[position, Q]` de compteurs. Les quantiles se lisent sur la **fonction de répartition**
  cumulée (`cumsum`) : le premier Q où elle dépasse 0,5 est la médiane. La mémoire reste constante
  quel que soit le nombre de lectures.
  ```python
  self.hist[np.arange(len(q)), q] += 1        # indexation avancée numpy : 1 ligne, toutes les positions
  ```

### 2.3 Déréplication · `biomarine/derep.py`
`collections.Counter(seqs).most_common()` compte les séquences identiques. Le md5 de chaque
séquence sert de clé de cache pour BLAST. **Le test sur données réelles** vérifie que mes 100
séquences ont exactement les mêmes md5 que celles du pipeline Biopython : les deux implémentations
sont donc équivalentes.

**Interprétation** : 10 550 singletons sur 11 585 séquences uniques. Ce n'est pas de la
biodiversité, ce sont des erreurs de séquençage. Retiens la phrase : *« une erreur de lecture crée
une fausse séquence unique »*.

### 2.4 Alignement · `biomarine/align.py`
**Récurrence de Needleman-Wunsch** :
```
H[i][j] = max( H[i-1][j-1] + s(aᵢ, bⱼ),   # face à face
               H[i-1][j] + g,              # gap dans b
               H[i][j-1] + g )             # gap dans a
```
**Pourquoi la programmation dynamique fonctionne** : le meilleur alignement de `a[:i]` avec `b[:j]`
se termine forcément par l'un de ces 3 cas, et le reste est lui-même un meilleur alignement plus
petit (*sous-structure optimale*). On remplit donc la table une seule fois : O(n·m) au lieu d'un
nombre exponentiel de combinaisons.

**L'astuce de vectorisation** (à savoir expliquer, c'est la partie la plus originale) :
1. `c[j] = max(diagonale, haut)` ne dépend que de la ligne précédente : un calcul vectoriel.
2. Le terme « gauche » crée une dépendance en chaîne. En le déroulant :
   `H[j] = max_k≤j (c[k] + g·(j−k)) = g·j + max_k≤j (c[k] − g·k)`.
3. `max_k≤j` est un **maximum cumulé** : `np.maximum.accumulate`.
```python
H[i] = gap * j + np.maximum.accumulate(c - gap * j)
```
Résultat : 4 950 alignements de 253 × 253 en ~10 s au lieu de plusieurs minutes en Python pur.
Un test compare cette version à la version naïve sur 20 paires aléatoires.

**Smith-Waterman** : même chose avec `max(..., 0)`. Le traceback part de la case maximale et
s'arrête au premier 0. **BLAST** est une heuristique qui évite de remplir toute la matrice : il
cherche des graines (mots exacts) puis étend l'alignement autour.

**Traceback** : depuis la case finale, on teste de quelle voisine vient la valeur
(`H[i][j] == H[i-1][j-1] + s` ? …) et on recule.

### 2.5 Distances évolutives · `biomarine/distance.py`
- **p-distance** = différences / sites comparés (hors gaps).
- **Jukes-Cantor** : `d = −¾·ln(1 − 4p/3)`.
  *D'où vient la formule ?* Si chaque base mute vers chacune des 3 autres au taux α, un site reste
  identique à lui-même après un temps t avec la probabilité `¼ + ¾·e^(−4αt)`. Deux séquences qui
  ont divergé il y a t ont 2t d'évolution entre elles, donc `1 − p = ¼ + ¾·e^(−8αt)`. Le nombre
  attendu de substitutions par site est `d = 3α · 2t = 6αt`, donc `8αt = 4d/3` et
  `p = ¾·(1 − e^(−4d/3))`. En inversant : `d = −¾·ln(1 − 4p/3)`. Le ¾ vient de ce que deux
  séquences aléatoires sont identiques 1 fois sur 4.
- **Saturation** : quand p → 0,75, d → ∞. On ne peut plus rien dire.

### 2.6 Arbres · `biomarine/phylo.py`
- **UPGMA** : on fusionne la paire la plus proche, puis on fait la moyenne pondérée des distances.
  Hypothèse d'**horloge moléculaire** : l'arbre est ultramétrique.
- **Neighbor-Joining** : `Q(i,j) = (n−2)·d(i,j) − rᵢ − rⱼ`. On ne fusionne pas les plus
  proches, mais la paire qui minimise Q. Retrancher `rᵢ` et `rⱼ` corrige l'effet des lignées qui
  évoluent vite (longues branches). Propriété : si les distances sont **additives** (issues d'un
  arbre), NJ retrouve l'arbre exact. C'est **testé** sur un arbre aléatoire de 12 feuilles.
- **Midpoint rooting** : NJ ne donne pas de racine. On prend les 2 feuilles les plus éloignées et on
  place la racine au milieu du chemin qui les relie (parcours de graphe `_farthest`, deux fois).
- **Newick** : `((A:0.1,B:0.2):0.05,C:0.3);`, le format texte standard, écrit récursivement.
- **Layout** : parcours en profondeur. Une feuille reçoit y = son rang, un nœud interne
  y = la moyenne de ses enfants, et x = la distance cumulée depuis la racine.

### 2.7 k-mers · `biomarine/kmer.py`
Un k-mer est lu comme un nombre en base 4 : `GAT → 2·16 + 0·4 + 3 = 35`. `sliding_window_view`
produit toutes les fenêtres sans copie. Une séquence devient un vecteur de 4⁶ = 4 096 comptages.
Avec des vecteurs normalisés, la **matrice de similarité cosinus est un simple produit matriciel**
`V @ V.T`. Corrélation avec les distances d'alignement : **r = 0,89**. C'est la base des outils
rapides (Kraken, Mash, classifieur RDP).

### 2.8 PCoA · `biomarine/ordination.py`
1. `A = −½·D²`
2. `B = J·A·J`, avec `J = I − 1/n` : c'est le **double centrage**. Pourquoi ? Car
   `‖xᵢ − xⱼ‖² = ‖xᵢ‖² + ‖xⱼ‖² − 2·xᵢ·xⱼ`. Centrer les lignes et les colonnes supprime les termes de
   norme, il reste les produits scalaires : `B = X·Xᵀ`.
3. `eigh(B)` : décomposition d'une matrice **symétrique**, valeurs propres réelles.
4. `X = V·√Λ` pour les 3 plus grandes valeurs propres.
5. % de variance = `λₖ / Σλ>0`. Ici 25 % + 13 % + 11 % = 49 %.
Des valeurs propres **négatives** (16 % ici) signalent une distance non euclidienne.

### 2.9 Diversité · `biomarine/diversity.py`
| Indice | Formule | Sens |
|---|---|---|
| Richesse | S | nombre de taxons |
| Shannon | `−Σ pᵢ ln pᵢ` | entropie (vient de la théorie de l'information de Shannon, 1948) |
| Simpson | `1 − Σ pᵢ²` | P(2 lectures au hasard de taxons différents) |
| Pielou | `H' / ln S` | équitabilité, 0 à 1 |
| Hill | `e^H'`, `1/Σpᵢ²` | « nombre effectif » de taxons |
| Chao1 | `S + F1²/(2F2)` | richesse estimée, non-vus compris |
| Good | `1 − F1/N` | couverture de l'échantillonnage |

**Raréfaction (Hurlbert)** : `E[Sₘ] = Σ [1 − C(N−nᵢ, m) / C(N, m)]`. Chaque terme est la
probabilité que le taxon i soit tiré au moins une fois (loi hypergéométrique), et l'espérance d'une
somme est la somme des espérances. Les coefficients binomiaux débordent les flottants, donc on passe
en log : `ln C(n,k) = lnΓ(n+1) − lnΓ(k+1) − lnΓ(n−k+1)` (`scipy.special.gammaln`). Le test compare
le résultat à 4 000 tirages Monte-Carlo.

**Bootstrap** : `rng.multinomial(N, p, size=500)` génère 500 échantillons d'un coup, puis on prend
les percentiles 2,5 et 97,5 de H'. L'intervalle obtenu (3,66 à 3,73) est étroit : avec 6 118 lectures,
l'erreur d'échantillonnage est faible. **Mais** cet intervalle ne tient pas compte des biais de
PCR ni des erreurs de séquençage.

**Le message le plus important du projet** : Chao1 = 125 624 sur les séquences brutes. Un indice
appliqué sans comprendre la production des données donne n'importe quoi. Savoir le détecter et
l'expliquer, c'est exactement ce qu'on attend d'un·e bio-informaticien·ne.

---

## Partie 3 · Three.js · `biomarine/viz3d.py`

Python **génère une page HTML** avec les données en JSON. Streamlit l'affiche dans une iframe
(`components.html`). Three.js dessine ensuite en WebGL :
- `Scene`, `PerspectiveCamera`, `WebGLRenderer` : la base de toute scène.
- `OrbitControls` : rotation, zoom et déplacement à la souris.
- `Raycaster` : on lance un rayon depuis la caméra à travers le pixel survolé, et le premier objet
  touché est celui sous la souris (ce qui affiche l'infobulle).
- **Hélice** : `CatmullRomCurve3` (une courbe lisse qui passe par tous les points) et `TubeGeometry`
  pour le squelette. Chaque demi-paire de bases est un cylindre orienté avec un **quaternion**
  (`setFromUnitVectors`), qui fait tourner l'axe y du cylindre vers la direction voulue.
- Les étiquettes (axes, 5'/3') sont des `div` HTML repositionnés à chaque image par `project()`,
  qui convertit une position 3D en coordonnées écran.
- Géométrie de l'ADN B : 3,4 Å par paire, 10,5 paires par tour, rayon ~10 Å, brins décalés de ~140°
  (ce décalage crée les **petit et grand sillons**).

---

## Partie 4 · Les compétences Python démontrées
- **numpy avancé** : vectorisation, `frombuffer`, indexation avancée, `maximum.accumulate`,
  `sliding_window_view`, `bincount`, algèbre linéaire (`eigh`), générateur aléatoire `default_rng`.
- **Algorithmique** : programmation dynamique, parcours d'arbres récursifs, parcours de graphe,
  clustering hiérarchique.
- **Python propre** : `dataclass(slots=True, frozen=True)`, annotations de type, générateurs,
  propriétés, séparation bibliothèque / script / interface.
- **Tests** : `pytest` paramétrés, tests contre des oracles (version naïve, Biopython, Monte-Carlo,
  exemples publiés), tests d'interface (`streamlit.testing.AppTest`).
- **Données réelles et API** : ENA, NCBI BLAST et Entrez, cache sur disque, reprise après erreur réseau.
- **Visualisation** : Plotly (interactif) et Three.js (3D WebGL).

---

## Partie 5 · Questions probables en entretien (et pistes de réponse)

1. **Pourquoi le 16S ?** Il est universel chez les procaryotes, contient des régions conservées
   pour les amorces et des régions variables pour l'identification, et des bases de référence
   existent (SILVA).
2. **Différence OTU / ASV ?** Une OTU regroupe les séquences à 97 % de similarité, alors qu'un ASV
   est une séquence exacte après correction des erreurs (DADA2). Les ASV sont reproductibles d'une
   étude à l'autre. Mon projet fait une déréplication exacte avec un seuil d'abondance : c'est
   entre les deux, et j'en montre les limites.
3. **Que signifie Q30 ?** 1 erreur sur 1 000, soit 99,9 % de fiabilité.
4. **Global ou local ?** On aligne globalement deux séquences de même région (nos amplicons) et
   localement pour chercher un motif ou un domaine dans une séquence plus longue (le principe de BLAST).
5. **Complexité de NW ?** O(nm) en temps et en mémoire (Hirschberg permet O(n+m) en mémoire).
6. **Pourquoi corriger la p-distance ?** À cause des substitutions multiples sur un même site.
   JC69 est le modèle le plus simple ; K80 distingue transitions et transversions, GTR est le plus
   général.
7. **UPGMA ou NJ ?** NJ, car il ne suppose pas d'horloge moléculaire. Les deux restent des méthodes
   de distance ; la référence est le maximum de vraisemblance (IQ-TREE) avec bootstrap.
8. **Shannon ou Simpson ?** Shannon est plus sensible aux taxons rares, Simpson aux dominants. Les
   nombres de Hill les unifient sur une même échelle.
9. **Pourquoi Chao1 explose ici ?** Les erreurs de séquençage créent de faux singletons, et Chao1
   les interprète comme des espèces rares non échantillonnées.
10. **Que ferais-tu ensuite ?** DADA2 + SILVA, plusieurs échantillons, diversité bêta
    (Bray-Curtis/UniFrac), PERMANOVA, et métagénomique *shotgun* pour accéder aux fonctions.

---

## Partie 6 · Glossaire express
**Amplicon** : fragment d'ADN produit par PCR. **Amorce** : court ADN qui délimite la région
amplifiée. **ASV** : variant de séquence exact. **BLAST** : recherche de séquences similaires.
**Clade** : groupe formé d'un ancêtre et de tous ses descendants. **eDNA** : ADN environnemental.
**e-value** : nombre de hits attendus par hasard. **FASTQ** : séquences et qualités. **Indel** :
insertion ou délétion. **Métabarcoding** : identifier une communauté par un gène marqueur.
**Métagénomique** : séquencer tout l'ADN d'un échantillon. **Phred** : échelle logarithmique de
qualité. **Singleton** : séquence vue une seule fois. **Ultramétrique** : arbre dont toutes les
feuilles sont à la même distance de la racine.

## Partie 7 · Pour aller plus loin avant le master
- Cours : *Rosalind.info* (exercices d'algorithmique bio, en Python), cours de bio-informatique
  de l'Institut Pasteur / IFB, MOOC « Bioinformatique : algorithmes et génomes » (FUN).
- Outils à essayer : QIIME 2 ou DADA2 (R), MAFFT, IQ-TREE, iTOL (pour ouvrir `results/tree_nj.nwk`).
- Livre : *Bioinformatics Algorithms* (Compeau & Pevzner), dont les chapitres sur l'alignement
  et la phylogénie recouvrent ce projet.
