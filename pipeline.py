"""Étapes 2-3 : contrôle qualité FASTQ -> BLAST -> espèces.

Usage : python pipeline.py data/DRRxxxxxxx.fastq
Sorties : results/abundance.csv et results/qc_stats.json
Si ça s'arrête (Ctrl+C, panne réseau), relance la même commande : le cache reprend où ça s'est arrêté.
"""
import hashlib
import json
import socket
import sys
import time
from collections import Counter

import pandas as pd
from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

from config import load_config, RESULTS

CACHE_FILE = RESULTS / "blast_cache_v2.json"
socket.setdefaulttimeout(180)   # évite de rester bloqué à l'infini sur NCBI
ESSAIS_BLAST = 3


# ---------- 1. Contrôle qualité ----------
def trim_3prime(rec, min_q):
    q = rec.letter_annotations["phred_quality"]
    end = len(q)
    while end > 0 and q[end - 1] < min_q:
        end -= 1
    return rec[:end]


def quality_control(fastq, qc):
    kept, stats = [], {"lectures_brutes": 0, "gardees": 0, "rejet_longueur": 0,
                       "rejet_qualite": 0, "rejet_N": 0}
    for rec in SeqIO.parse(fastq, "fastq"):
        stats["lectures_brutes"] += 1
        rec = trim_3prime(rec, qc["min_quality"])
        if len(rec) < qc["min_length"]:
            stats["rejet_longueur"] += 1
            continue
        q = rec.letter_annotations["phred_quality"]
        if sum(q) / len(q) < qc["min_mean_quality"]:
            stats["rejet_qualite"] += 1
            continue
        if str(rec.seq).upper().count("N") / len(rec) > qc["max_n_fraction"]:
            stats["rejet_N"] += 1
            continue
        kept.append(rec)
    stats["gardees"] = len(kept)
    return kept, stats


# ---------- 2. Séquences uniques ----------
def dereplicate(records, top, min_abundance):
    counts = Counter(str(r.seq).upper() for r in records)
    return [(s, n) for s, n in counts.most_common() if n >= min_abundance][:top]


# ---------- 3. BLAST ----------
def load_cache():
    return json.loads(CACHE_FILE.read_text()) if CACHE_FILE.exists() else {}


def save_cache(cache):
    CACHE_FILE.write_text(json.dumps(cache, indent=1))


def blast_one(seq, cfg):
    """Renvoie la liste des meilleurs hits ([] si aucun), ou None si NCBI a échoué."""
    for essai in range(1, ESSAIS_BLAST + 1):
        try:
            handle = NCBIWWW.qblast("blastn", cfg["ncbi"]["blast_database"], seq,
                                    megablast=True, hitlist_size=10)
            rec = NCBIXML.read(handle)
            hits = []
            for aln in rec.alignments:
                hsp = aln.hsps[0]
                hits.append({
                    "accession": aln.accession,
                    "titre": aln.hit_def,
                    "identite": 100 * hsp.identities / hsp.align_length,
                    "couverture": 100 * hsp.align_length / len(seq),
                    "evalue": hsp.expect,
                })
            return hits
        except Exception as e:
            print(f"      essai {essai}/{ESSAIS_BLAST} raté ({type(e).__name__}: {str(e)[:150]})")
            if essai < ESSAIS_BLAST:
                time.sleep(30 * essai)
    return None


# Mots qui ne sont PAS un vrai nom de genre ("uncultured bacterium", "Bacterium strain"...)
PAS_UN_GENRE = {"uncultured", "unidentified", "unclassified", "bacterium", "bacteria",
                "synthetic", "environmental", "marine", "metagenome", "archaeon", "clone"}
PAS_UNE_ESPECE = {"bacterium", "clone", "strain", "isolate", "bacteria", "archaeon", "uncultured"}


def parse_taxon(title):
    """Titre NCBI -> (genre, espèce ou None). None si le titre n'est pas informatif."""
    words = title.replace("PREDICTED:", "").split()
    if not words:
        return None
    i = 1 if (words[0] == "Candidatus" and len(words) > 1) else 0
    mot = words[i]
    if mot.lower() in PAS_UN_GENRE or not mot[0].isupper():
        return None
    genre = " ".join(words[:i + 1])
    sp = words[i + 1] if len(words) > i + 1 else ""
    if sp.isalpha() and sp.islower() and sp not in PAS_UNE_ESPECE:
        return genre, f"{genre} {sp}"
    return genre, None


def choisir_hit(hits, blast_cfg):
    """Premier hit utile parmi les 10 (on saute les 'uncultured bacterium')."""
    for h in hits:
        if h["identite"] < blast_cfg.get("genus_identity", 95.0) or \
           h["couverture"] < blast_cfg["min_coverage"]:
            continue
        taxon = parse_taxon(h["titre"])
        if not taxon:
            continue
        genre, espece = taxon
        if espece and h["identite"] >= blast_cfg["species_identity"]:
            return h, espece, genre, "espèce"
        return h, f"{genre} sp.", genre, "genre"
    return None


def get_lineage(accession, cache):
    """Phylum / classe via la taxonomie NCBI (gardé en cache seulement si ça a marché)."""
    key = "lin_" + accession
    if key in cache and cache[key]["phylum"] != "Inconnu":
        return cache[key]
    out = {"phylum": "Inconnu", "classe": "Inconnu"}
    for essai in range(1, 4):
        etape = "recherche du dossier (esearch)"
        try:
            time.sleep(0.4)   # NCBI limite le nombre de requêtes par seconde
            # on passe d'abord par une recherche pour obtenir le numéro interne (UID) du dossier,
            # car certains identifiants (ex. génomes complets) sont refusés par esummary
            found = Entrez.read(Entrez.esearch(db="nuccore", term=f"{accession}[Accession]"))
            if not found["IdList"]:
                raise ValueError("identifiant introuvable")
            time.sleep(0.4)
            etape = "lecture du dossier (esummary)"
            summ = Entrez.read(Entrez.esummary(db="nuccore", id=found["IdList"][0]))
            taxid = str(summ[0]["TaxId"])
            etape = "lecture de la taxonomie (efetch)"
            time.sleep(0.4)
            tax = Entrez.read(Entrez.efetch(db="taxonomy", id=taxid))[0]
            for node in tax.get("LineageEx", []):
                if node["Rank"] == "phylum":
                    out["phylum"] = node["ScientificName"]
                elif node["Rank"] == "class":
                    out["classe"] = node["ScientificName"]
            cache[key] = out
            return out
        except Exception as e:
            code = getattr(e, "code", "")
            corps = ""
            if hasattr(e, "read"):          # le serveur explique parfois l'erreur dans sa réponse
                try:
                    corps = e.read().decode("utf-8", "ignore")[:250].replace("\n", " ")
                except Exception:
                    pass
            print(f"      (lignée de {accession}, étape '{etape}' : essai {essai}/3 raté, "
                  f"{type(e).__name__} {code} {str(e)[:100]} | réponse NCBI : {corps})")
            if code in (400, 404):      # erreur définitive : inutile de réessayer
                break
            time.sleep(2 * essai)
    return out   # échec : pas mis en cache, sera réessayé au prochain lancement


def lineage_du_genre(hits, genre, cache):
    """Essaie la lignée sur plusieurs résultats du même genre (max 3) : le groupe est le même."""
    essais = 0
    for h in hits:
        taxon = parse_taxon(h["titre"])
        if taxon and taxon[0] == genre:
            lin = get_lineage(h["accession"], cache)
            if lin["phylum"] != "Inconnu":
                return lin
            essais += 1
            if essais >= 3:
                break
    return {"phylum": "Inconnu", "classe": "Inconnu"}


# ---------- Vérification de config.yaml ----------
CLES_REQUISES = {
    "ncbi": ["email", "blast_database"],
    "qc": ["min_quality", "min_mean_quality", "min_length", "max_n_fraction"],
    "blast": ["top_sequences", "min_abundance", "species_identity", "min_coverage", "pause_seconds"],
}


def check_config(cfg):
    manque = []
    for section, cles in CLES_REQUISES.items():
        if not isinstance(cfg.get(section), dict):
            manque.append(f"la section '{section}:'")
            continue
        for c in cles:
            if cfg[section].get(c) in (None, ""):
                manque.append(f"{section} -> {c}")
    if manque:
        raise SystemExit("config.yaml : il manque ces réglages (ou ils sont vides) :\n  - "
                         + "\n  - ".join(manque)
                         + "\nCompare avec config.example.yaml.")
    if "exemple" in str(cfg["ncbi"]["email"]):
        raise SystemExit("config.yaml : remplace l'email d'exemple par ton vrai email (NCBI l'exige).")

# ---------- Programme principal ----------
def main(fastq):
    cfg = load_config()
    check_config(cfg)
    Entrez.email = cfg["ncbi"]["email"]
    cle = str(cfg["ncbi"].get("api_key") or "").strip()   # strip : enlève les espaces parasites
    if cle:
        Entrez.api_key = cle

    print("1/3 Contrôle qualité...")
    records, stats = quality_control(fastq, cfg["qc"])
    (RESULTS / "qc_stats.json").write_text(json.dumps(stats, indent=1))
    print("   ", stats)

    print("2/3 Séquences uniques...")
    uniques = dereplicate(records, cfg["blast"]["top_sequences"], cfg["blast"]["min_abundance"])
    print(f"    {len(uniques)} séquences à identifier")
    for i, (seq, n) in enumerate(uniques[:3], 1):
        print(f"    exemple {i} : {n} lectures, {len(seq)} bases, début = {seq[:50]}")

    print("3/3 BLAST (lent : NCBI traite les requêtes une par une)...")
    print("    Tu peux faire Ctrl+C et relancer : le travail déjà fait est gardé.")
    print(f"    base utilisée : {cfg['ncbi']['blast_database']}")
    cache = load_cache()
    rows = []
    echecs = 0
    for i, (seq, n) in enumerate(uniques, 1):
        key = hashlib.md5(seq.encode()).hexdigest()
        if not cache.get(key):          # pas de cache, ou ancien résultat vide -> on réessaie
            print(f"    [{i}/{len(uniques)}] envoi à NCBI...")
            res = blast_one(seq, cfg)
            if res is None:
                print("      -> NCBI ne répond pas, je passe à la suivante")
                echecs += 1
            elif not res:
                print("      -> NCBI répond, mais ne trouve aucune correspondance dans cette base")
                echecs += 1
            else:
                cache[key] = res
                save_cache(cache)
                print(f"      -> {len(res)} correspondances trouvées")
            time.sleep(cfg["blast"]["pause_seconds"])
        else:
            print(f"    [{i}/{len(uniques)}] déjà en cache ({len(cache[key])} correspondances)")
        hits = cache.get(key) or []
        # md5 = identifiant stable de la séquence : permet de relier ce CSV à la séquence
        # sans dépendre de l'ordre des lignes (même clé que le cache BLAST)
        row = {"sequence_id": f"seq{i}", "md5": key, "lectures": n, "espece": "Non assigné", "genre": "",
               "niveau": "aucun", "accession": "", "identite": 0.0, "couverture": 0.0,
               "evalue": None, "phylum": "Inconnu", "classe": "Inconnu"}
        if hits:
            first = hits[0]
            row.update(accession=first["accession"], identite=first["identite"],
                       couverture=first["couverture"], evalue=first["evalue"])
            choix = choisir_hit(hits, cfg["blast"])
            if choix:
                h, espece, genre, niveau = choix
                lin = lineage_du_genre(hits, genre, cache)
                row.update(espece=espece, genre=genre, niveau=niveau, accession=h["accession"],
                           identite=h["identite"], couverture=h["couverture"], evalue=h["evalue"],
                           phylum=lin["phylum"], classe=lin["classe"])
                save_cache(cache)
            elif first["identite"] >= cfg["blast"].get("genus_identity", 95.0):
                row.update(espece="Non classé", niveau="non classé")
        rows.append(row)

    if uniques and echecs == len(uniques):
        raise SystemExit("\nAucune séquence n'a pu être identifiée. Je n'écris pas de CSV vide.\n"
                         "- Si tu vois 'essai ... raté' : NCBI ne répond pas, copie ce message.\n"
                         "- Si tu vois 'aucune correspondance' : mets blast_database: \"core_nt\" "
                         "dans config.yaml et relance.")
    if echecs:
        print(f"    Attention : {echecs} séquence(s) sans réponse de NCBI. Relance pour réessayer.")

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "abundance.csv", index=False)
    print("Terminé -> results/abundance.csv. Lance maintenant : streamlit run app.py")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])