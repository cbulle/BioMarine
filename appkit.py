"""Outils partagés par les pages Streamlit : chargement des résultats, couleurs, encadrés théoriques."""
import json
from pathlib import Path

import pandas as pd
import streamlit as st

from biomarine.viz3d import GREY_OTHER, GREY_UNKNOWN

ROOT = Path(__file__).parent
RESULTS = ROOT / "results"

# Palette catégorielle à ordre fixe (validée pour le daltonisme) : la couleur suit l'entité
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUE = {"100": "#cce3fd", "250": "#84b9f3", "400": "#338ced", "550": "#1b64be", "700": "#0e3d7e"}
NIVEAU_COLORS = {"espèce": SERIES[0], "genre": SERIES[1], "non classé": GREY_UNKNOWN,
                 "aucun": GREY_OTHER}


@st.cache_data
def load_analysis() -> dict | None:
    f = RESULTS / "analysis.json"
    return json.loads(f.read_text()) if f.exists() else None


def require_analysis() -> dict:
    a = load_analysis()
    if a is None:
        st.error("Résultats absents. Lance d'abord `python pipeline.py data/DRR028668.fastq` "
                 "puis `python analyse.py`.")
        st.stop()
    return a


@st.cache_data
def asv_table() -> pd.DataFrame:
    df = pd.DataFrame(require_analysis()["asv"])
    df["label"] = df["sequence_id"] + " · " + df["espece"]
    return df


@st.cache_data
def phylum_colors() -> dict:
    """Chaque phylum garde la même couleur sur toutes les pages (ordre : nb de lectures)."""
    df = asv_table()
    order = (df[df["phylum"] != "Inconnu"].groupby("phylum")["lectures"].sum()
             .sort_values(ascending=False, kind="stable").index.tolist())
    colors = {p: SERIES[i] if i < len(SERIES) else GREY_OTHER for i, p in enumerate(order)}
    colors["Inconnu"] = GREY_UNKNOWN
    return colors


def theory(title: str, expanded: bool = False):
    """Encadré « Théorie » repliable : biologie, formule, code."""
    return st.expander(f":material/school: {title}", expanded=expanded)


def code_ref(path: str, what: str):
    st.caption(f":material/code: Code : `{path}` — {what}")
