import numpy as np
import plotly.graph_objects as go
import streamlit as st

from appkit import asv_table, code_ref, theory
from biomarine.align import needleman_wunsch, smith_waterman
from biomarine.distance import jukes_cantor, p_distance

df = asv_table()

st.title("3 · Aligner deux séquences")
st.markdown("Pour comparer deux séquences, il faut d'abord décider **quelle base correspond à "
            "quelle base**, en autorisant des mutations et des trous (insertions/délétions). "
            "C'est le problème de l'alignement, résolu par **programmation dynamique**.")

with theory("L'algorithme de Needleman-Wunsch (1970)", expanded=True):
    st.markdown("On remplit une matrice H où **H[i][j] = meilleur score pour aligner les i "
                "premières bases de A avec les j premières bases de B** :")
    st.latex(r"""H_{i,j} = \max\begin{cases}
      H_{i-1,j-1} + s(a_i, b_j) & \text{diagonale : les 2 bases face à face}\\
      H_{i-1,j} + g & \text{trou dans B}\\
      H_{i,j-1} + g & \text{trou dans A}\end{cases}
      \qquad H_{i,0} = i\,g,\;\; H_{0,j} = j\,g""")
    st.markdown("""
- `s(a, b)` = bonus si les bases sont identiques, pénalité sinon ; `g` = pénalité d'un trou (gap).
- La case en bas à droite contient le **score optimal**. Pour retrouver l'alignement, on
  **remonte** (*traceback*) en se demandant à chaque case de quelle voisine vient la valeur.
- Coût : O(n·m) au lieu d'un nombre exponentiel d'alignements possibles.
- **Smith-Waterman** (alignement *local*) ajoute un 0 dans le max : on peut « repartir de zéro »,
  ce qui trouve la meilleure **sous-région commune** (c'est le principe de BLAST, en plus rapide).

**Optimisation numpy** : sur une ligne, les termes « diagonale » et « haut » se calculent pour
toutes les colonnes d'un coup. Le terme « gauche » dépend de la case voisine, mais avec un gap
constant il devient un **maximum cumulé** :
""")
    st.latex(r"H_{i,j} = g\,j + \max_{k \le j}\left(c_k - g\,k\right)"
             r"\quad\Rightarrow\quad \texttt{np.maximum.accumulate}")
    code_ref("biomarine/align.py", "score_matrix() ; testé contre une version naïve en triple boucle")

# ---------- Choix des séquences ----------
src = st.radio("Séquences", ["Exemple de cours", "Séquences de l'échantillon", "Saisie libre"],
               horizontal=True)
if src == "Exemple de cours":
    A, B, nameA, nameB = "GATTACA", "GCATGCG", "A", "B"
elif src == "Séquences de l'échantillon":
    c1, c2 = st.columns(2)
    la = c1.selectbox("Séquence A", df["label"], index=0)
    lb = c2.selectbox("Séquence B", df["label"], index=3)
    A = df.loc[df["label"] == la, "sequence"].iloc[0]
    B = df.loc[df["label"] == lb, "sequence"].iloc[0]
    nameA, nameB = la.split(" · ")[0], lb.split(" · ")[0]
else:
    c1, c2 = st.columns(2)
    A = "".join(c1.text_area("Séquence A", "ACGTTGCAAGTCCTAG").upper().split())
    B = "".join(c2.text_area("Séquence B", "ACGTGCAAGTCATAG").upper().split())
    nameA, nameB = "A", "B"
    if not A or not B or set(A + B) - set("ACGTN"):
        st.error("Utilise uniquement les lettres A, C, G, T (et N).")
        st.stop()

c = st.columns(4)
mode = c[0].selectbox("Type", ["Global (Needleman-Wunsch)", "Local (Smith-Waterman)"])
match = c[1].number_input("Bonus identité", 1, 5, 1)
mismatch = c[2].number_input("Pénalité substitution", -5, 0, -1)
gap = c[3].number_input("Pénalité gap", -10, -1, -2 if src != "Exemple de cours" else -1)

fn = needleman_wunsch if mode.startswith("Global") else smith_waterman
aln, H = fn(A, B, match=match, mismatch=mismatch, gap=gap, return_matrix=True)

p = p_distance(aln.a, aln.b)
d = jukes_cantor(p) if not np.isnan(p) else np.nan
m = st.columns(5)
m[0].metric("Score", f"{aln.score:g}")
m[1].metric("Identité", f"{aln.identity:.1f} %")
m[2].metric("Substitutions", aln.mismatches)
m[3].metric("Gaps", aln.gaps)
m[4].metric("Distance Jukes-Cantor", f"{d:.4f}" if np.isfinite(d) else "∞",
            help="Substitutions estimées par site (voir page 5)")

st.code(aln.pretty(80).replace("\n\n", "\n \n"), language=None)
st.caption("`|` identité · `.` substitution · espace = gap")

# ---------- Matrice ----------
st.subheader("La matrice de programmation dynamique")
path = np.array(aln.path())
small = H.size <= 400
fig = go.Figure(go.Heatmap(          # x, y = indices j, i (0 = ligne/colonne d'initialisation)
    z=H, colorscale=[[0, "#f7fbff"], [0.5, "#84b9f3"], [1, "#0e3d7e"]],
    text=H.astype(int) if small else None, texttemplate="%{text}" if small else None,
    hovertemplate="i=%{y}, j=%{x}<br>H = %{z}<extra></extra>", colorbar=dict(title="score")))
if small:                           # on affiche les bases au lieu des numéros
    fig.update_xaxes(tickvals=list(range(len(B) + 1)), ticktext=["·"] + list(B))
    fig.update_yaxes(tickvals=list(range(len(A) + 1)), ticktext=["·"] + list(A))
fig.add_trace(go.Scatter(x=path[:, 1], y=path[:, 0], mode="lines+markers", name="traceback",
                         line=dict(color="#f47230", width=2), marker=dict(size=8 if small else 3),
                         hoverinfo="skip"))
fig.update_layout(height=520 if small else 620, yaxis_autorange="reversed",
                  xaxis_title=f"Séquence B ({nameB})", yaxis_title=f"Séquence A ({nameA})",
                  xaxis_side="top", margin=dict(t=60), showlegend=False)
st.plotly_chart(fig)
st.caption("Trait orange : chemin de traceback. Un pas en diagonale = deux bases face à face ; "
           "un pas horizontal ou vertical = un gap. Avec deux séquences proches, le chemin suit la "
           "diagonale et les scores y sont les plus élevés.")
