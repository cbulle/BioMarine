import numpy as np
import plotly.graph_objects as go
import streamlit as st

from appkit import SERIES, asv_table, code_ref, phylum_colors, require_analysis, theory

a = require_analysis()
df = asv_table().set_index("sequence_id")
colors = phylum_colors()

st.title("5 · Arbre de parenté (phylogénie)")
st.markdown("En comparant toutes les séquences deux à deux, on peut reconstruire **qui est "
            "apparenté à qui** : un arbre phylogénétique. Ici 100 séquences → "
            "**4 950 alignements** Needleman-Wunsch, puis un arbre construit à partir des distances.")

with theory("De la différence observée à la distance évolutive : Jukes-Cantor", expanded=True):
    st.markdown("La **p-distance** est la proportion de sites différents. Elle sous-estime "
                "l'évolution réelle : un site peut muter deux fois (A→G→A) sans laisser de trace. "
                "Le modèle **JC69** suppose que les 4 bases mutent les unes vers les autres au même "
                "taux, et corrige :")
    st.latex(r"d = -\frac{3}{4}\,\ln\!\left(1 - \frac{4}{3}\,p\right)")
    st.markdown("Quand p approche 0,75 (séquences aléatoires : 1 chance sur 4 d'être identiques "
                "par hasard), d tend vers l'infini : c'est la **saturation**.")
    pp = np.linspace(0, 0.7, 100)
    fig = go.Figure([go.Scatter(x=pp, y=pp, name="sans correction (d = p)",
                                line=dict(color="#8a8a8a", dash="dot", width=2)),
                     go.Scatter(x=pp, y=-0.75 * np.log(1 - 4 * pp / 3), name="Jukes-Cantor",
                                line=dict(color=SERIES[0], width=2))])
    fig.update_layout(height=260, xaxis_title="p (différences observées)", margin=dict(t=10),
                      yaxis_title="d (substitutions estimées)", legend=dict(x=0.02, y=0.98))
    st.plotly_chart(fig)
    code_ref("biomarine/distance.py", "p_distance(), jukes_cantor(), alignment_distance_matrix()")

with theory("Construire l'arbre : UPGMA et Neighbor-Joining"):
    st.markdown("**UPGMA** fusionne à chaque étape les deux groupes les plus proches ; la distance "
                "au nouveau groupe est la moyenne pondérée :")
    st.latex(r"d(A\cup B,\,C) = \frac{|A|\,d(A,C) + |B|\,d(B,C)}{|A|+|B|}")
    st.markdown("Il suppose une **horloge moléculaire** (même vitesse d'évolution partout), ce qui est "
                "rarement vrai entre bactéries éloignées. **Neighbor-Joining** (Saitou & Nei 1987) "
                "n'a pas cette hypothèse. Avec n groupes et $r_i = \\sum_k d(i,k)$, il relie la paire "
                "qui minimise :")
    st.latex(r"Q(i,j) = (n-2)\,d(i,j) - r_i - r_j")
    st.latex(r"\delta(i,u) = \tfrac{1}{2}d(i,j) + \frac{r_i - r_j}{2(n-2)} \qquad "
             r"d(u,k) = \tfrac{1}{2}\left[d(i,k) + d(j,k) - d(i,j)\right]")
    st.markdown("NJ retrouve exactement l'arbre si les distances sont *additives* (testé dans "
                "`tests/test_algorithms.py` sur un arbre aléatoire). L'arbre NJ n'a pas de racine : "
                "on le place au **milieu du plus long chemin** (*midpoint rooting*).")
    code_ref("biomarine/phylo.py", "upgma(), neighbor_joining(), midpoint_root(), layout()")

meth = st.radio("Méthode", ["Neighbor-Joining", "UPGMA"], horizontal=True)
tree = a["arbres"]["nj" if meth == "Neighbor-Joining" else "upgma"]
leaves, segs = tree["layout"]

xs, ys = [], []
for x0, y0, x1, y1 in segs:
    xs += [x0, x1, None]; ys += [y0, y1, None]
fig = go.Figure(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#8a8a8a", width=1),
                           hoverinfo="skip", showlegend=False))
xmax = max(x for _, x, _ in leaves)
for ph in colors:
    pts = [(n, x, y) for n, x, y in leaves if df.loc[n, "phylum"] == ph]
    if not pts:
        continue
    names = [n for n, _, _ in pts]
    fig.add_trace(go.Scatter(
        x=[x for _, x, _ in pts], y=[y for _, _, y in pts], mode="markers+text", name=ph,
        marker=dict(color=colors[ph], size=9, line=dict(color="white", width=1)),
        text=[f"  {n} · {df.loc[n, 'espece']}" for n in names], textposition="middle right",
        textfont=dict(size=10),
        customdata=[[df.loc[n, "lectures"], df.loc[n, "niveau"], df.loc[n, "classe"]] for n in names],
        hovertemplate="<b>%{text}</b><br>%{customdata[0]} lectures · %{customdata[1]}<br>"
                      "classe : %{customdata[2]}<extra>" + ph + "</extra>"))
fig.update_layout(height=max(600, 15 * len(leaves)), margin=dict(t=10, l=10, r=10),
                  xaxis=dict(title="Distance depuis la racine (substitutions / site)",
                             range=[-0.01, xmax * 1.45], showgrid=True),
                  yaxis=dict(visible=False, autorange="reversed"),
                  legend=dict(title="Phylum (BLAST)", orientation="h", y=1.02, yanchor="bottom"))
st.plotly_chart(fig)
st.markdown("""
**Comment lire l'arbre** : la longueur horizontale des branches = quantité d'évolution. Deux
feuilles qui se rejoignent tôt (à gauche) sont éloignées ; deux feuilles reliées tout à droite sont
presque identiques. Les points gris (« Inconnu ») se regroupent souvent avec des séquences classées :
c'est l'idée de l'inférence par voisinage de la page 4.
""")
st.download_button("Télécharger l'arbre (Newick)", tree["newick"], f"arbre_{meth}.nwk",
                   icon=":material/download:")
st.caption("Le format Newick s'ouvre dans iTOL, FigTree ou Bio.Phylo : `((A:0.1,B:0.2):0.05,C:0.3);`")

# ---------- k-mers ----------
st.subheader("Comparer sans aligner : les k-mers")
D, Dk = np.array(a["distances"]["jc69"]), np.array(a["distances"]["kmer6"])
iu = np.triu_indices(len(D), 1)
fig = go.Figure(go.Scattergl(x=D[iu], y=Dk[iu], mode="markers",
                             marker=dict(color=SERIES[0], size=4, opacity=0.35),
                             hovertemplate="JC69 %{x:.3f}<br>k-mers %{y:.3f}<extra></extra>"))
fig.update_layout(height=340, xaxis_title="Distance d'alignement (Jukes-Cantor)",
                  yaxis_title="Distance k-mers (1 − cosinus, k = 6)", margin=dict(t=10))
c1, c2 = st.columns([3, 2])
c1.plotly_chart(fig)
with c2:
    st.metric("Corrélation de Pearson r", f"{a['distances']['r_kmer_alignement']:.3f}")
    st.markdown("Chaque séquence devient un vecteur des comptages de ses 4⁶ = 4 096 mots de 6 "
                "lettres. Calculer toutes les distances revient alors à un **produit matriciel** : "
                "beaucoup plus rapide que 4 950 alignements, et assez fidèle (r élevé). C'est le "
                "principe du classifieur RDP, de Kraken ou de Mash.")
    st.latex(r"\cos(u,v) = \frac{u\cdot v}{\lVert u\rVert\,\lVert v\rVert}")
    code_ref("biomarine/kmer.py", "kmer_vector() avec sliding_window_view")
