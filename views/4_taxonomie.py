import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from appkit import NIVEAU_COLORS, SERIES, asv_table, code_ref, phylum_colors, theory
from biomarine.diversity import diversity_indices

df = asv_table()
colors = phylum_colors()

st.title("4 · Qui est là ? Identification par BLAST")

with theory("Comment BLAST identifie une séquence", expanded=False):
    st.markdown("""
**BLAST** (*Basic Local Alignment Search Tool*, Altschul 1990) compare une séquence à des
centaines de millions de séquences connues (base NCBI `core_nt`). Aligner contre chacune avec
Smith-Waterman serait beaucoup trop lent : BLAST cherche d'abord de **courts mots identiques**
(*seeds*, 28 bases en mode megablast), puis n'étend l'alignement qu'autour de ces graines.

Pour chaque correspondance (*hit*) :
- **identité** = % de bases identiques sur l'alignement ;
- **couverture** = part de notre séquence qui est alignée ;
- **e-value** = nombre de hits au moins aussi bons attendus **par hasard** dans une base de cette
  taille (`E = K·m·n·e^(−λS)`) : plus elle est petite, plus le hit est significatif.

**Règle de décision du pipeline** (seuils inspirés de *Yarza et al. 2014*) :
identité ≥ 97 % et couverture ≥ 80 % → nom d'**espèce** ; ≥ 95 % → **genre** ;
sinon, si le meilleur hit est « *uncultured bacterium* » → **non classé**.
""")
    code_ref("pipeline.py", "blast_one(), parse_taxon(), choisir_hit(), get_lineage() (API NCBI)")

# ---------- Filtres ----------
f1, f2 = st.columns([1, 2])
min_id = f1.slider("Identité BLAST minimale (%)", 95, 100, 97)
niveaux = f2.multiselect("Niveau d'identification", ["espèce", "genre", "non classé", "aucun"],
                         default=["espèce", "genre"])
d = df[(df["identite"] >= min_id) & (df["niveau"].isin(niveaux))]
taxons = (d.groupby(["espece", "phylum", "classe", "niveau"], as_index=False)["lectures"].sum()
          .sort_values("lectures", ascending=False))

idx = diversity_indices(taxons["lectures"])
c = st.columns(4)
c[0].metric("Taxons", idx["richesse"])
c[1].metric("Lectures prises en compte", f"{d['lectures'].sum():,}".replace(",", " "),
            f"{100 * d['lectures'].sum() / df['lectures'].sum():.0f} % des 100 séquences",
            delta_color="off", delta_arrow="off")
c[2].metric("Shannon H'", f"{idx['shannon']:.2f}")
c[3].metric("Simpson 1−D", f"{idx['simpson']:.2f}")

if taxons.empty:
    st.warning("Rien à afficher : ajoute « non classé » dans les niveaux.")
    st.stop()

left, right = st.columns(2)
with left:
    st.subheader("Taxons les plus abondants")
    top = taxons.head(15).iloc[::-1]
    fig = go.Figure()
    for ph in [p for p in colors if p in set(top["phylum"])]:
        s = top[top["phylum"] == ph]
        fig.add_trace(go.Bar(x=s["lectures"], y=s["espece"], orientation="h", name=ph,
                             marker=dict(color=colors[ph], line=dict(color="white", width=1)),
                             hovertemplate="%{y}<br>%{x} lectures<extra>" + ph + "</extra>"))
    fig.update_layout(height=460, xaxis_title="Lectures", margin=dict(t=10, l=10),
                      yaxis=dict(categoryorder="array", categoryarray=top["espece"].tolist()),
                      legend=dict(title="Phylum", orientation="h", y=-0.15))
    st.plotly_chart(fig)
with right:
    st.subheader("Répartition hiérarchique")
    fig = px.treemap(taxons, path=["phylum", "classe", "espece"], values="lectures",
                     color="phylum", color_discrete_map={**colors, "(?)": "#efefef"})
    fig.update_traces(marker=dict(line=dict(color="white", width=2)),
                      hovertemplate="%{label}<br>%{value} lectures<extra></extra>")
    fig.update_layout(height=460, margin=dict(t=10, l=0, r=0, b=0))
    st.plotly_chart(fig)

# ---------- Niveaux ----------
st.subheader("Une grande partie de la diversité marine n'a pas de nom")
lv = df.groupby("niveau")["lectures"].sum().reindex(["espèce", "genre", "non classé", "aucun"]).dropna()
fig = go.Figure()
for niv, v in lv.items():
    fig.add_trace(go.Bar(x=[v], y=[""], orientation="h", name=niv,
                         marker=dict(color=NIVEAU_COLORS[niv], line=dict(color="white", width=2)),
                         text=[f"{niv} · {100 * v / lv.sum():.0f} %"], textposition="inside", textangle=0, constraintext="none",
                         insidetextfont=dict(color="#0b0b0b" if niv == "non classé" else "white"),
                         hovertemplate=f"{niv} : %{{x}} lectures<extra></extra>"))
fig.update_layout(barmode="stack", height=110, showlegend=False, margin=dict(t=0, b=0, l=0, r=0),
                  xaxis=dict(visible=False, range=[0, lv.sum()]))
st.plotly_chart(fig, config={"displayModeBar": False})
st.markdown("""
Les séquences « non classées » ont souvent **100 % d'identité** avec une séquence de la base…
mais cette séquence s'appelle *uncultured bacterium clone XYZ* : elle a déjà été lue dans
l'environnement, mais l'organisme n'a jamais été cultivé ni nommé. On estime que **plus de 99 %
des microbes marins ne sont pas cultivables** au laboratoire (*la « matière noire microbienne »*).
""")

# ---------- Inférence par voisinage ----------
st.subheader("Rattacher les non-classés à leurs plus proches voisins")
st.markdown("Idée : si une séquence non classée est presque identique à une séquence classée de "
            "l'échantillon, elle appartient probablement au même groupe. On utilise les distances "
            "d'alignement (page 5) et les **seuils d'identité 16S de Yarza et al. (2014)** :")
st.markdown("| Espèce | Genre | Famille | Ordre | Classe | Phylum |\n|---|---|---|---|---|---|\n"
            "| ≥ 98,7 % | ≥ 94,5 % | ≥ 86,5 % | ≥ 82,0 % | ≥ 78,5 % | ≥ 75,0 % |")
rows = []
for _, r in df[df["voisin"].notna()].iterrows():
    v = r["voisin"]
    rows.append({"séquence": r["sequence_id"], "lectures": r["lectures"],
                 "plus proche voisin classé": f"{v['voisin']} · {v['taxon']}",
                 "identité (%)": v["identite"], "rang partagé (Yarza)": v["rang_partage"],
                 "phylum du voisin": v["phylum"], "classe du voisin": v["classe"]})
nb = pd.DataFrame(rows)
order = ["espèce", "genre", "famille", "ordre", "classe", "phylum", "au-delà du phylum"]
summary = nb.groupby("rang partagé (Yarza)")["lectures"].agg(["count", "sum"]).reindex(order).dropna()
c1, c2 = st.columns([2, 3])
with c1:
    fig = go.Figure(go.Bar(x=summary.index, y=summary["count"], marker=dict(color=SERIES[0]),
                           hovertemplate="%{x} : %{y} séquences<extra></extra>"))
    fig.update_layout(height=300, yaxis_title="Séquences non classées", margin=dict(t=10))
    st.plotly_chart(fig)
with c2:
    st.dataframe(nb, hide_index=True, height=300)
st.caption("Prudence : ce n'est qu'une indication. Le voisin peut lui-même être mal nommé, et ces "
           "seuils sont des moyennes pour un 16S complet, pas pour un fragment de 253 pb.")

with theory("Pourquoi trouve-t-on des diatomées et des algues vertes dans un gène bactérien ?"):
    st.markdown("""
*Conticribra weissflogii* (diatomée, **Bacillariophyta**) et des **Chlorophyta** sont des
eucaryotes, qui n'ont normalement pas de 16S dans leur noyau. Mais leurs **chloroplastes**
descendent d'une **cyanobactérie** avalée par un ancêtre il y a plus d'un milliard d'années
(*théorie endosymbiotique*, Lynn Margulis). Le chloroplaste a gardé son propre petit génome,
dont un gène 16S de type bactérien, que les amorces amplifient. Les mitochondries, issues
d'une alpha-protéobactérie, peuvent aussi apparaître pour la même raison.
""")
