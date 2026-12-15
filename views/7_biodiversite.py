import numpy as np
import plotly.graph_objects as go
import streamlit as st

from appkit import SERIES, code_ref, require_analysis, theory
from biomarine import diversity as div

a = require_analysis()
dv = a["diversite"]

st.title("7 · Mesurer la biodiversité")
st.markdown("Deux communautés de 10 espèces ne sont pas « aussi diverses » si l'une est dominée à "
            "99 % par une seule espèce. Les indices de diversité combinent **richesse** (combien de "
            "taxons) et **équitabilité** (sont-ils également abondants ?).")

# ---------- Indices ----------
t = dv["top"]
lo, hi = dv["shannon_ic95_top"]
st.subheader("Les 100 séquences retenues")
c = st.columns(5)
c[0].metric("Richesse S", t["richesse"])
c[1].metric("Shannon H'", f"{t['shannon']:.2f}", f"IC 95 % : {lo:.2f}–{hi:.2f}", delta_color="off", delta_arrow="off")
c[2].metric("Simpson 1−D", f"{t['simpson']:.3f}")
c[3].metric("Pielou J", f"{t['pielou']:.2f}")
c[4].metric("Taxons effectifs e^H'", f"{t['D1']:.0f}")

with theory("Les formules", expanded=True):
    st.markdown("Avec $n_i$ lectures pour le taxon $i$, $N = \\sum n_i$ et $p_i = n_i / N$ :")
    c1, c2 = st.columns(2)
    with c1:
        st.latex(r"H' = -\sum_{i=1}^{S} p_i \ln p_i")
        st.caption("Shannon : incertitude sur l'identité d'une lecture tirée au hasard. "
                   "0 si un seul taxon, ln S si tous sont égaux.")
        st.latex(r"1 - D = 1 - \sum_{i=1}^{S} p_i^2")
        st.caption("Gini-Simpson : probabilité que 2 lectures tirées au hasard soient de taxons "
                   "différents.")
    with c2:
        st.latex(r"J = \frac{H'}{\ln S}")
        st.caption("Pielou : Shannon rapporté à son maximum possible (0 à 1).")
        st.latex(r"{}^{q}D = \Big(\sum p_i^{\,q}\Big)^{1/(1-q)}")
        st.latex(r"{}^0D = S \qquad {}^1D = e^{H'} \qquad {}^2D = 1 / \textstyle\sum p_i^2")
        st.caption("Nombres de Hill (Jost 2006) : le nombre de taxons également abondants qui "
                   "donnerait la même diversité. Unité intuitive : des « espèces ».")
    st.markdown("**Intervalle de confiance par bootstrap** : on simule 500 échantillons de N "
                "lectures tirées *avec remise* selon les $p_i$ observés (loi multinomiale), on "
                "recalcule H' à chaque fois, et on garde les centiles 2,5 % et 97,5 %.")
    code_ref("biomarine/diversity.py", "toutes les formules, testées sur des cas connus")

# ---------- Bac à sable ----------
st.subheader("Bac à sable : faire varier une communauté")
c1, c2 = st.columns(2)
S = c1.slider("Nombre d'espèces S", 2, 50, 10)
k = c2.slider("Dominance (0 = toutes égales)", 0.0, 0.9, 0.3, 0.05,
              help="Modèle géométrique : chaque espèce est (1−dominance) fois moins abondante "
                   "que la précédente")
ab = 1000 * (1 - k) ** np.arange(S)
ab = np.maximum(np.round(ab), 1)
idx = div.diversity_indices(ab)
c1, c2 = st.columns([3, 2])
with c1:
    fig = go.Figure(go.Bar(x=[f"sp{i + 1}" for i in range(S)], y=ab, marker=dict(color=SERIES[0]),
                           hovertemplate="%{x} : %{y:.0f} individus<extra></extra>"))
    fig.update_layout(height=260, yaxis_title="Abondance", margin=dict(t=10), bargap=0.15)
    st.plotly_chart(fig)
with c2:
    st.metric("Shannon H'", f"{idx['shannon']:.2f}", f"max possible : ln S = {np.log(S):.2f}",
              delta_color="off", delta_arrow="off")
    st.metric("Simpson 1−D", f"{idx['simpson']:.3f}")
    st.metric("Pielou J", f"{idx['pielou']:.2f}")
    st.metric("Espèces effectives e^H'", f"{idx['D1']:.1f}", f"sur {S}", delta_color="off", delta_arrow="off")

# ---------- Raréfaction ----------
st.subheader("A-t-on séquencé assez ? La courbe de raréfaction")
rf = dv["rarefaction"]
depths = np.array(rf["profondeurs"])
fig = go.Figure()
fig.add_trace(go.Scatter(x=depths, y=rf["toutes_uniques"], name="Toutes les séquences uniques",
                         line=dict(color=SERIES[1], width=2),
                         hovertemplate="%{x} lectures → %{y:.0f} séquences attendues<extra></extra>"))
fig.add_trace(go.Scatter(x=depths[:len(rf["top"])], y=rf["top"],
                         name=f"Séquences ≥ {a['derep']['min_abundance']} lectures",
                         line=dict(color=SERIES[0], width=2),
                         hovertemplate="%{x} lectures → %{y:.1f} séquences attendues<extra></extra>"))
fig.update_layout(height=380, xaxis_title="Nombre de lectures tirées (m)",
                  yaxis_title="Nombre attendu de séquences distinctes E[Sₘ]", yaxis_type="log",
                  legend=dict(x=0.02, y=0.98), margin=dict(t=10))
st.plotly_chart(fig)
st.latex(r"E[S_m] = \sum_{i=1}^{S}\left[1 - \frac{\binom{N-n_i}{m}}{\binom{N}{m}}\right]")
st.markdown("""
**Formule de Hurlbert (1971)** : la fraction est la probabilité de ne **jamais** tirer le taxon *i*
en prenant *m* lectures sans remise (loi hypergéométrique). Les coefficients binomiaux sont
gigantesques ($\\binom{19928}{5000}$ a des milliers de chiffres) : on calcule leurs **logarithmes**
avec la fonction gamma ($\\ln n! = \\ln\\Gamma(n+1)$), puis on soustrait.

- **Courbe bleue** (séquences fréquentes) : un **plateau** est atteint, la profondeur suffit.
- **Courbe orange** (toutes les uniques) : elle **ne s'arrête jamais de monter**. Chaque nouvelle
  lecture apporte une nouvelle « séquence », parce que chaque erreur de séquençage en crée une.
""")
code_ref("biomarine/diversity.py", "rarefaction_curve() avec scipy.special.gammaln ; testée contre "
         "une simulation de Monte-Carlo")

# ---------- Chao1 ----------
st.subheader("Combien d'espèces n'a-t-on pas vues ? Chao1, et son piège")
u = dv["toutes_uniques"]
c = st.columns(4)
c[0].metric("Chao1 (100 retenues)", f"{t['chao1']:.0f}", help="Aucun singleton : Chao1 = S")
c[1].metric("Chao1 (toutes uniques)", f"{u['chao1']:,.0f}".replace(",", " "))
c[2].metric("Couverture de Good (toutes)", f"{100 * u['good']:.0f} %")
c[3].metric("Singletons", f"{a['derep']['singletons']:,}".replace(",", " "))
st.latex(r"\text{Chao1} = S_{obs} + \frac{F_1^2}{2F_2} \qquad\qquad C_{Good} = 1 - \frac{F_1}{N}")
st.markdown(f"""
$F_1$ = taxons vus **une** fois, $F_2$ = vus **deux** fois. L'idée (Chao 1984) : si beaucoup de
taxons ne sont vus qu'une fois, il en reste sûrement d'autres jamais vus.

Sur toutes les séquences uniques, Chao1 prédit **{u['chao1']:,.0f} espèces** dans un extrait de
{a['qc']['gardees']:,} lectures : c'est absurde. Les singletons sont surtout des **erreurs de
séquençage**, et Chao1 les prend pour de vraies espèces rares. Cet indice suppose des données sans
erreur : c'est une raison majeure d'utiliser un débruitage (DADA2) **avant** de calculer la
diversité, et de ne jamais interpréter un indice sans comprendre comment les données ont été
produites.
""".replace(",", " "))
