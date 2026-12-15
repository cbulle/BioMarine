import numpy as np
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components

from appkit import SERIES, asv_table, code_ref, phylum_colors, require_analysis, theory
from biomarine.ordination import pcoa
from biomarine.viz3d import GREY_OTHER, GREY_UNKNOWN, pcoa_scene

a = require_analysis()
df = asv_table()

st.title("6 · Les séquences dans l'espace (PCoA 3D)")
st.markdown("Une matrice 100 × 100 de distances est illisible. La **PCoA** place chaque séquence "
            "comme un point dans l'espace, de façon à ce que les distances entre points ressemblent "
            "le plus possible aux distances évolutives. Chaque sphère = une séquence, sa taille ∝ √"
            "nombre de lectures.")

c1, c2 = st.columns(2)
dist = c1.radio("Distance", ["Alignement (Jukes-Cantor)", "k-mers (k = 6)"], horizontal=True)
color_by = c2.radio("Couleur", ["Phylum", "Niveau d'identification"], horizontal=True)

D = np.array(a["distances"]["jc69" if dist.startswith("Align") else "kmer6"])
res = pcoa(D, k=3)                                   # recalcul en direct : < 10 ms
X = res["coords"]
ev = res["explained"]

# Nuage de points : au plus 3 couleurs vives + gris, pour rester lisible (et daltonien-compatible)
if color_by == "Phylum":
    named = [p for p in phylum_colors() if p != "Inconnu"][:3]
    groups = [(p, SERIES[i], True) for i, p in enumerate(named)]
    groups += [("Autres phylums", GREY_OTHER, True), ("Phylum inconnu", GREY_UNKNOWN, False)]
    group_of = lambda r: r["phylum"] if r["phylum"] in named else (
        "Phylum inconnu" if r["phylum"] == "Inconnu" else "Autres phylums")
else:
    groups = [("espèce", SERIES[0], True), ("genre", SERIES[1], True),
              ("non classé", GREY_UNKNOWN, False), ("aucun", GREY_OTHER, True)]
    group_of = lambda r: r["niveau"]

size = np.sqrt(df["lectures"].to_numpy())
size = 1.2 + 4.0 * (size - size.min()) / (size.max() - size.min())
points = [{"x": float(X[i, 0]), "y": float(X[i, 1]), "z": float(X[i, 2]), "size": float(size[i]),
           "group": group_of(r),
           "html": f"<b>{r['sequence_id']}</b> · {r['espece']}<br>{r['lectures']} lectures · "
                   f"{r['niveau']}<br>{r['phylum']} / {r['classe']}"}
          for i, r in df.iterrows()]
used = {p["group"] for p in points}
groups = [g for g in groups if g[0] in used]
labels = [f"PC{k + 1} ({100 * ev[k]:.0f} %)" for k in range(3)]
components.html(pcoa_scene(points, groups, labels), height=620)
st.caption(f"Les 3 axes résument {100 * ev.sum():.0f} % de la variabilité totale. "
           f"Part des valeurs propres négatives : {100 * res['negative_fraction']:.0f} % "
           "(la distance n'est pas parfaitement euclidienne).")

c1, c2 = st.columns([2, 3])
with c1:
    st.subheader("Part de variance par axe")
    pos = np.clip(res["eigenvalues"][:10], 0, None)
    pct = 100 * pos / res["eigenvalues"][res["eigenvalues"] > 0].sum()
    fig = go.Figure(go.Bar(x=[f"PC{k + 1}" for k in range(10)], y=pct,
                           marker=dict(color=[SERIES[0]] * 3 + ["#c2c2c2"] * 7),
                           hovertemplate="%{x} : %{y:.1f} %<extra></extra>"))
    fig.update_layout(height=280, yaxis_title="% de variance", margin=dict(t=10))
    st.plotly_chart(fig)
    st.caption("En bleu : les 3 axes affichés en 3D (*scree plot*).")
with c2:
    st.subheader("Ce qu'on observe")
    st.markdown("""
- Les séquences forment des **paquets** qui correspondent aux grands groupes bactériens : la
  distance évolutive « voit » la taxonomie sans avoir consulté BLAST.
- Beaucoup de sphères grises (non classées) tombent **dans** un paquet coloré : elles appartiennent
  probablement au même groupe (voir l'inférence par voisinage, page 4).
- Le premier axe sépare souvent les **groupes les plus éloignés** (ex. archées *Nitrososphaerota*,
  chloroplastes) du reste.
""")

with theory("Les mathématiques de la PCoA (MDS classique)", expanded=True):
    st.markdown("On cherche des points $x_1, …, x_n$ tels que $\\lVert x_i - x_j\\rVert \\approx d_{ij}$.")
    st.latex(r"A = -\tfrac{1}{2}\,D^{\circ 2} \qquad J = I_n - \tfrac{1}{n}\mathbf{1}\mathbf{1}^\top"
             r"\qquad B = J\,A\,J")
    st.markdown("Le **double centrage** transforme les distances en **produits scalaires** entre "
                "points centrés : si $D$ est euclidienne, $B = XX^\\top$. Comme $B$ est symétrique, "
                "on la diagonalise ($B = V\\Lambda V^\\top$) et on garde les 3 plus grandes valeurs "
                "propres :")
    st.latex(r"X_{(3)} = V_{(3)}\,\Lambda_{(3)}^{1/2} \qquad "
             r"\text{variance expliquée par l'axe }k = \frac{\lambda_k}{\sum_{\lambda>0}\lambda}")
    st.markdown("C'est l'équivalent de l'ACP quand on ne dispose que de distances. En écologie "
                "microbienne, on l'utilise surtout pour comparer des **échantillons** (distances "
                "Bray-Curtis ou UniFrac) ; ici on l'applique aux séquences.")
    code_ref("biomarine/ordination.py", "pcoa() en 10 lignes avec numpy.linalg.eigh ; "
             "testée : sur des points 3D, elle retrouve exactement les distances")
    code_ref("biomarine/viz3d.py", "pcoa_scene() : sphères Three.js, OrbitControls, Raycaster")
