import streamlit as st

from appkit import require_analysis, theory

a = require_analysis()
qc, dr = a["qc"], a["derep"]

st.title("BioMarine Explorer")
st.markdown(
    "**Qui vit dans un échantillon d'eau de mer ?** On ne voit pas les bactéries, mais on peut lire "
    "l'ADN qu'elles laissent dans l'eau (*ADN environnemental*). Cette application suit toute la "
    "chaîne d'analyse, des lectures brutes d'un séquenceur Illumina jusqu'à l'arbre de parenté et aux "
    "indices de biodiversité. Les algorithmes sont **codés à la main en Python/numpy** (alignement, "
    "phylogénie, PCoA, raréfaction) et testés.")

c = st.columns(5)
c[0].metric("Lectures brutes", f"{qc['lectures_brutes']:,}".replace(",", " "))
c[1].metric("Après contrôle qualité", f"{qc['gardees']:,}".replace(",", " "))
c[2].metric("Séquences uniques", f"{dr['uniques']:,}".replace(",", " "))
c[3].metric("Séquences étudiées", len(a["asv"]), help=f"≥ {dr['min_abundance']} lectures chacune")
c[4].metric("Identifiées par BLAST", sum(x["niveau"] in ("espèce", "genre") for x in a["asv"]))

st.subheader("La chaîne d'analyse")
st.graphviz_chart("""
digraph {
  rankdir=LR; bgcolor="transparent";
  node [shape=box, style="rounded,filled", fillcolor="#cce3fd", color="#84b9f3",
        fontname="Helvetica", fontsize=11];
  edge [color="#8a8a8a"];
  eau [label="Eau de mer\\nfiltrée", fillcolor="#efefef", color="#c2c2c2"];
  pcr [label="Extraction ADN\\n+ PCR du gène 16S", fillcolor="#efefef", color="#c2c2c2"];
  seq [label="Séquençage\\nIllumina", fillcolor="#efefef", color="#c2c2c2"];
  fq [label="FASTQ\\n20 000 lectures"];
  qc [label="1 · Contrôle\\nqualité"];
  der [label="2 · Déréplication"];
  bl [label="4 · BLAST\\n(NCBI)"];
  al [label="3 · Alignements\\nNeedleman-Wunsch"];
  ph [label="5 · Arbre NJ"];
  pc [label="6 · PCoA 3D"];
  bd [label="7 · Indices de\\nbiodiversité"];
  eau -> pcr -> seq -> fq -> qc -> der;
  der -> bl; der -> al; al -> ph; al -> pc; der -> bd; bl -> bd;
}
""")
st.caption("En gris : étapes de laboratoire (faites par les auteurs de l'étude). En bleu : ce projet.")

left, right = st.columns(2)
with left:
    st.subheader("Les données")
    st.markdown(f"""
| | |
|---|---|
| Source | ENA / DDBJ, projet **PRJDB3419** (*marine metagenome*) |
| Run | **{a['fastq'].removesuffix('.fastq')}** (Illumina MiSeq, lectures simples) |
| Cible | amplicon du gène de l'**ARNr 16S** (~253 pb) |
| Extrait analysé | {qc['lectures_brutes']:,} premières lectures |
""".replace(",", " "))
with right:
    st.subheader("Ce que montre chaque page")
    st.markdown("""
1. **Qualité** : scores Phred, erreurs attendues, filtrage.
2. **Séquences** : erreurs de séquençage, double hélice 3D.
3. **Alignement** : programmation dynamique pas à pas.
4. **Taxonomie** : BLAST et inférence par voisinage.
5. **Phylogénie** : Jukes-Cantor et Neighbor-Joining.
6. **Espace 3D** : PCoA dans Three.js.
7. **Biodiversité** : Shannon, Simpson, Chao1, raréfaction.
""")

with theory("Biologie : pourquoi le gène de l'ARNr 16S ?", expanded=True):
    st.markdown("""
- Toute bactérie et toute archée possède des **ribosomes**, les machines qui fabriquent les
  protéines. La petite sous-unité contient un ARN ribosomique de ~1 500 nucléotides : l'**ARNr 16S**
  (le « S » est une unité de vitesse de sédimentation, le *Svedberg*).
- Son gène alterne des **régions conservées** (presque identiques chez toutes les bactéries,
  car vitales pour le ribosome) et **9 régions variables** V1 à V9 (qui changent d'une lignée à
  l'autre).
- Les régions conservées servent d'accroche aux **amorces PCR** : on amplifie le même fragment chez
  toutes les bactéries de l'échantillon. Les régions variables servent de **code-barres** pour
  savoir à qui appartient chaque séquence. C'est le **métabarcoding**.
- Carl Woese a utilisé ce gène en 1977 pour découvrir les **archées**, le 3ᵉ domaine du vivant.
- Les **chloroplastes** des algues descendent d'une cyanobactérie avalée il y a plus d'un milliard
  d'années (*endosymbiose*) : ils ont gardé leur propre 16S. C'est pourquoi des **diatomées** et des
  **algues vertes** apparaissent dans les résultats (page 4).
""")

with theory("Biologie : du flacon d'eau au fichier FASTQ"):
    st.markdown("""
1. **Filtration** de quelques litres d'eau sur une membrane (pores ~0,2 µm) qui retient les cellules.
2. **Extraction** de l'ADN de toutes les cellules mélangées.
3. **PCR** : deux amorces encadrent une région du 16S ; ~30 cycles de copie produisent des milliards
   de copies (les *amplicons*). Chaque organisme contribue au prorata de son ADN, avec des biais
   (nombre de copies du gène par génome, affinité des amorces).
4. **Séquençage Illumina** (*sequencing by synthesis*) : les fragments sont fixés sur une lame,
   amplifiés en grappes, puis lus base par base grâce à des nucléotides fluorescents. Une caméra
   photographie chaque cycle. La netteté du signal donne un **score de qualité** par base.
5. Le résultat est un fichier **FASTQ** : séquence + qualité de chaque lecture.
""")
