from collections import Counter

import numpy as np
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components

from appkit import SERIES, asv_table, code_ref, require_analysis, theory
from biomarine.align import reverse_complement
from biomarine.viz3d import BASE_COLORS, helix_scene

a = require_analysis()
dr = a["derep"]
df = asv_table()

st.title("2 · Séquences uniques & ADN en 3D")

# ---------- Rang-abondance ----------
st.subheader("Combien de fois voit-on chaque séquence ?")
counts = np.array(dr["rang_abondance"])
rank = np.arange(1, len(counts) + 1)
fig = go.Figure(go.Scatter(x=rank, y=counts, mode="lines", line=dict(color=SERIES[0], width=2),
                           hovertemplate="Rang %{x} : %{y} lectures<extra></extra>"))
fig.add_hline(y=dr["min_abundance"] - 0.5, line=dict(color="#8a8a8a", width=1, dash="dot"),
              annotation_text=f"seuil : {dr['min_abundance']} lectures", annotation_position="bottom left")
fig.update_layout(height=340, xaxis_type="log", yaxis_type="log", xaxis_title="Rang de la séquence",
                  yaxis_title="Nombre de lectures identiques", margin=dict(t=10))
c1, c2 = st.columns([3, 2])
with c1:
    st.plotly_chart(fig)
with c2:
    st.metric("Séquences uniques", f"{dr['uniques']:,}".replace(",", " "))
    st.metric("…vues une seule fois (singletons)", f"{dr['singletons']:,}".replace(",", " "),
              f"{100 * dr['singletons'] / dr['uniques']:.0f} % des uniques", delta_color="off", delta_arrow="off")
    st.metric("Lectures couvertes par les 100 retenues", f"{dr['lectures_top']:,}".replace(",", " "),
              f"{100 * dr['lectures_top'] / a['qc']['gardees']:.0f} % des lectures", delta_color="off", delta_arrow="off")
st.markdown("""
**Lecture du graphique** : quelques séquences sont très abondantes (les vrais organismes dominants),
puis une **longue traîne** de séquences vues une seule fois. La plupart de ces singletons ne sont pas
de nouvelles bactéries mais des **copies avec une erreur de séquençage** : la page 1 estime qu'une
grande partie des lectures contient au moins une erreur. D'où le seuil d'abondance minimale.
Les méthodes modernes (**DADA2**, *Callahan et al. 2016*) vont plus loin : elles modélisent les
erreurs pour rattacher chaque lecture fautive à sa séquence d'origine (les **ASV**).
""")
code_ref("biomarine/derep.py", "dereplicate() : un collections.Counter sur les séquences")

# ---------- Explorateur ----------
st.subheader("Explorer une séquence")
choix = st.selectbox("Séquence", df["label"], index=1)
row = df[df["label"] == choix].iloc[0]
seq = row["sequence"]

c = st.columns(4)
c[0].metric("Lectures", int(row["lectures"]))
c[1].metric("Longueur", f"{row['longueur']} pb")
c[2].metric("GC", f"{100 * row['gc']:.1f} %")
c[3].metric("BLAST", f"{row['identite']:.1f} %", help="Identité du meilleur hit BLAST")
st.markdown(f"**{row['espece']}** · identification au niveau *{row['niveau']}* · "
            f"phylum {row['phylum']} · classe {row['classe']} · accession NCBI `{row['accession']}`")

comp = Counter(seq)
fig = go.Figure()
for b in "ATGC":
    fig.add_trace(go.Bar(y=[""], x=[comp[b]], name=b, orientation="h",
                         marker=dict(color=BASE_COLORS[b], line=dict(color="white", width=2)),
                         hovertemplate=f"{b} : %{{x}} bases<extra></extra>", text=[b],
                         textposition="inside", insidetextfont=dict(
                             color="#0b0b0b" if b == "C" else "white")))
fig.update_layout(barmode="stack", height=90, showlegend=False, margin=dict(t=0, b=0, l=0, r=0),
                  xaxis=dict(visible=False, range=[0, len(seq)]))
st.plotly_chart(fig, config={"displayModeBar": False})

t1, t2 = st.tabs(["Séquence 5'→3'", "Brin complémentaire (reverse complement)"])
t1.code(seq, language=None, wrap_lines=True)
t2.code(reverse_complement(seq), language=None, wrap_lines=True)

# ---------- Double hélice 3D ----------
st.subheader("La même séquence en double hélice (Three.js)")
c1, c2 = st.columns(2)
start = c1.slider("Début (base n°)", 1, len(seq) - 10, 1)
length = c2.slider("Nombre de paires de bases", 10, 60, 30)
window = seq[start - 1:start - 1 + length]
components.html(helix_scene(window, f"{row['sequence_id']} · bases {start}–{start + len(window) - 1}"),
                height=560)
with theory("Géométrie de l'ADN B, utilisée pour construire la scène"):
    st.markdown("""
| Paramètre | Valeur | Dans le code |
|---|---|---|
| Montée par paire de bases | 3,4 Å | `z = k · 3.4` |
| Paires de bases par tour | ~10,5 | `θ = k · 2π / 10.5` (≈ 34,3°) |
| Rayon (squelette phosphate) | ~10 Å | `x = 10·cos θ, y = 10·sin θ` |
| Décalage entre les 2 brins | ~140° | crée le **petit** et le **grand sillon** |

- Les deux brins sont **antiparallèles** : l'un se lit 5'→3' vers le haut, l'autre vers le bas.
- **A s'apparie avec T** (2 liaisons hydrogène) et **G avec C** (3 liaisons) : c'est la complémentarité
  qui permet la PCR et le séquençage.
- Le **grand sillon** laisse voir les bords des bases : c'est là que les protéines (facteurs de
  transcription) lisent la séquence sans ouvrir l'ADN.

Python calcule les coordonnées (`helix_geometry`), Three.js dessine : un tube lisse
(`CatmullRomCurve3` + `TubeGeometry`) pour chaque squelette, un cylindre orienté par quaternion
pour chaque demi-paire, et un *raycaster* pour savoir quelle base est sous la souris.
""")
    code_ref("biomarine/viz3d.py", "helix_geometry() et helix_scene()")
