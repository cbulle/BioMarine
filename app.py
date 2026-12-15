"""BioMarine Explorer - application Streamlit multi-pages.

Lancer :  streamlit run app.py
"""
import streamlit as st

st.set_page_config(page_title="BioMarine Explorer", page_icon=":material/biotech:", layout="wide")

pages = {
    "Projet": [st.Page("views/0_accueil.py", title="Accueil", icon=":material/home:", default=True)],
    "Du séquenceur aux séquences": [
        st.Page("views/1_qualite.py", title="1 · Qualité des lectures", icon=":material/insights:"),
        st.Page("views/2_sequences.py", title="2 · Séquences & ADN 3D", icon=":material/genetics:"),
        st.Page("views/3_alignement.py", title="3 · Alignement", icon=":material/compare_arrows:"),
    ],
    "Qui est là ?": [
        st.Page("views/4_taxonomie.py", title="4 · Taxonomie (BLAST)", icon=":material/category:"),
        st.Page("views/5_phylogenie.py", title="5 · Phylogénie", icon=":material/account_tree:"),
        st.Page("views/6_espace3d.py", title="6 · Espace 3D (PCoA)", icon=":material/3d_rotation:"),
        st.Page("views/7_biodiversite.py", title="7 · Biodiversité", icon=":material/forest:"),
    ],
}
st.navigation(pages).run()
