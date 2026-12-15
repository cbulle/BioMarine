import numpy as np
import plotly.graph_objects as go
import streamlit as st

from appkit import BLUE, SERIES, code_ref, require_analysis, theory

a = require_analysis()
qc = a["qc"]
# on n'affiche que les positions atteintes par >= 1 % des lectures (au-delà, trop peu de données)
_p = qc["profil"]
_keep = [i for i, n in enumerate(_p["n"]) if n >= 0.01 * qc["lectures_brutes"]]
prof = {k: [v[i] for i in _keep] for k, v in _p.items()}
ee = np.array(qc["ee"])

st.title("1 · Qualité des lectures")
st.markdown("Le séquenceur n'est pas parfait : chaque base lue est accompagnée d'un **score de "
            "qualité** qui dit à quel point elle est fiable. Avant toute analyse, on regarde ces "
            "scores et on écarte les lectures douteuses.")

with theory("Le score Phred : une échelle logarithmique de l'erreur", expanded=True):
    st.latex(r"Q = -10\,\log_{10} P_{\text{erreur}} \quad\Longleftrightarrow\quad "
             r"P_{\text{erreur}} = 10^{-Q/10}")
    st.markdown("""
| Q | Probabilité d'erreur | Fiabilité |
|---|---|---|
| 10 | 1 sur 10 | 90 % |
| 20 | 1 sur 100 | 99 % |
| 30 | 1 sur 1 000 | 99,9 % |
| 40 | 1 sur 10 000 | 99,99 % |

Dans le fichier, Q est codé par **un caractère ASCII** : `Q = code_ASCII − 33`.
Ex. `G` = 71 → Q = 38 ; `,` = 44 → Q = 11 (base douteuse).
""")
    code_ref("biomarine/fastq.py", "decode_phred() lit toute une ligne d'un coup avec numpy.frombuffer")

# ---------- Profil par position ----------
st.subheader("Qualité par position dans la lecture")
x = prof["position"]
fig = go.Figure()
fig.add_trace(go.Scatter(x=x + x[::-1], y=prof["p90"] + prof["p10"][::-1], fill="toself",
                         fillcolor=BLUE["100"], line=dict(width=0), name="10ᵉ–90ᵉ centile",
                         hoverinfo="skip"))
fig.add_trace(go.Scatter(x=x + x[::-1], y=prof["q3"] + prof["q1"][::-1], fill="toself",
                         fillcolor=BLUE["250"], line=dict(width=0), name="Quartiles (25–75 %)",
                         hoverinfo="skip"))
fig.add_trace(go.Scatter(x=x, y=prof["median"], line=dict(color=BLUE["700"], width=2),
                         name="Médiane", customdata=np.stack([prof["q1"], prof["q3"], prof["n"]], -1),
                         hovertemplate="Position %{x}<br>Médiane Q%{y}<br>Quartiles Q%{customdata[0]}–"
                                       "Q%{customdata[1]}<br>%{customdata[2]} lectures<extra></extra>"))
for q, txt in [(30, "Q30 : 1 erreur / 1 000"), (20, "Q20 : 1 erreur / 100")]:
    fig.add_hline(y=q, line=dict(color="#8a8a8a", width=1, dash="dot"),
                  annotation_text=txt, annotation_position="bottom right")
fig.update_layout(height=380, xaxis_title="Position (base n°)", yaxis_title="Score Phred Q",
                  yaxis_range=[0, 42], legend=dict(orientation="h", y=1.1), hovermode="x unified",
                  margin=dict(t=30))
st.plotly_chart(fig)
st.caption(f"Profil calculé sur les {qc['lectures_brutes']:,} lectures brutes, sans stocker toutes "
           "les valeurs : un histogramme des scores par position suffit pour retrouver médiane et "
           "quartiles exacts (`PositionProfile` dans biomarine/qc.py).".replace(",", " "))

# ---------- Erreurs attendues ----------
st.subheader("Erreurs attendues par lecture")
c1, c2 = st.columns([3, 2])
with c1:
    logee = np.log10(np.clip(ee, 1e-3, None))
    fig = go.Figure(go.Histogram(x=logee, nbinsx=60, marker=dict(color=SERIES[0], line=dict(
        color="white", width=1)), hovertemplate="log₁₀ EE ≈ %{x}<br>%{y} lectures<extra></extra>"))
    fig.add_vline(x=0, line=dict(color="#191919", width=1, dash="dot"),
                  annotation_text="EE = 1", annotation_position="top right")
    fig.update_layout(height=320, xaxis_title="log₁₀(erreurs attendues)",
                      yaxis_title="Nombre de lectures", margin=dict(t=20), bargap=0)
    st.plotly_chart(fig)
with c2:
    st.latex(r"EE = \sum_{i=1}^{L} 10^{-Q_i/10}")
    st.latex(r"P(\text{lecture sans erreur}) = \prod_{i=1}^{L}(1-p_i) \approx e^{-EE}")
    p_ok = float(np.mean(np.exp(-ee)))
    st.metric("EE médiane", f"{np.median(ee):.3f}")
    st.metric("Lectures attendues sans aucune erreur", f"{100 * p_ok:.0f} %",
              help="Moyenne de e^(−EE) sur toutes les lectures")
st.markdown(f"""
La moyenne d'un score cache les bases isolées très mauvaises ; les **erreurs attendues**
(Edgar & Flyvbjerg, 2015) les additionnent. Résultat important : environ **{100 * (1 - p_ok):.0f} %**
des lectures contiennent probablement au moins une erreur. Chacune de ces erreurs crée une
séquence « unique » qui n'existe pas dans la nature (voir page 2).
""")

# ---------- Simulateur de filtrage ----------
st.subheader("Essayer un filtre par erreurs attendues")
seuil = st.select_slider("Garder les lectures dont EE ≤", [0.1, 0.25, 0.5, 1.0, 2.0, 5.0], value=1.0)
kept = int((ee <= seuil).sum())
c = st.columns(3)
c[0].metric("Lectures gardées", f"{kept:,}".replace(",", " "), f"{100 * kept / len(ee):.1f} %")
c[1].metric("Erreurs attendues restantes", f"{ee[ee <= seuil].sum():.0f}",
            f"{ee[ee <= seuil].sum() - ee.sum():.0f}", delta_color="inverse")
c[2].metric("Filtre utilisé par le pipeline", "Q moyenne ≥ 25",
            f"{qc['gardees']:,} gardées".replace(",", " "), delta_color="off", delta_arrow="off")
st.caption("Compromis classique : un filtre strict élimine plus d'erreurs mais perd des lectures "
           "(donc de la sensibilité pour les organismes rares). USEARCH recommande EE ≤ 1.")

# ---------- Longueur et GC ----------
c1, c2 = st.columns(2)
with c1:
    st.subheader("Longueur des lectures")
    fig = go.Figure(go.Histogram(x=qc["longueurs"], marker=dict(color=SERIES[0]),
                                 hovertemplate="%{x} pb : %{y} lectures<extra></extra>"))
    fig.update_layout(height=280, xaxis_title="Longueur (pb)", yaxis_title="Lectures",
                      yaxis_type="log", margin=dict(t=10))
    st.plotly_chart(fig)
    st.caption("Échelle log : presque toutes les lectures ont la longueur de l'amplicon.")
with c2:
    st.subheader("Contenu en GC")
    fig = go.Figure(go.Histogram(x=np.array(qc["gc"]) * 100, nbinsx=50, marker=dict(color=SERIES[0]),
                                 hovertemplate="GC ≈ %{x} % : %{y} lectures<extra></extra>"))
    fig.update_layout(height=280, xaxis_title="% de G + C", yaxis_title="Lectures", margin=dict(t=10))
    st.plotly_chart(fig)
    st.caption("Plusieurs pics = un mélange d'organismes. Le GC varie selon les lignées "
               "(une paire G≡C a 3 liaisons hydrogène, A=T seulement 2).")

with theory("Les règles de filtrage appliquées"):
    r = qc["reglages"]
    st.markdown(f"""
1. **Coupe en 3'** : on retire les dernières bases tant que Q < {r['min_quality']}
   (la qualité Illumina baisse en fin de lecture car les grappes se désynchronisent).
2. Rejet si la lecture fait **moins de {r['min_length']} pb** → {qc['rejet_longueur']} rejetées.
3. Rejet si la **qualité moyenne < {r['min_mean_quality']}** → {qc['rejet_qualite']} rejetées.
4. Rejet si plus de **{100 * r['max_n_fraction']:.0f} % de N** (base illisible) → {qc['rejet_N']} rejetées.
""")
    code_ref("biomarine/qc.py", "quality_control() ; un test vérifie qu'il donne exactement le même "
             "résultat que la version Biopython de pipeline.py")
