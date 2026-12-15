"""Étape 1 : chercher puis télécharger un vrai jeu de données marin (via ENA, miroir de NCBI SRA).

Usage :
    python download_data.py search          -> liste des runs candidats (metabarcoding marin)
    python download_data.py get             -> télécharge le run mis dans config.yaml
    python download_data.py get DRRxxxxxxx  -> télécharge un run précis
"""
import gzip
import sys
import time
import requests
from config import load_config, DATA

ENA = "https://www.ebi.ac.uk/ena/portal/api"
MARINE_METAGENOME_TAXID = 408172
TIMEOUT = (15, 180)   # (connexion, lecture) : ENA peut être lent
ESSAIS = 4


def get_with_retry(url, **kwargs):
    """Refait la requête plusieurs fois si le serveur est lent."""
    for essai in range(1, ESSAIS + 1):
        try:
            r = requests.get(url, timeout=TIMEOUT, **kwargs)
            r.raise_for_status()
            return r
        except requests.exceptions.RequestException as e:
            print(f"  essai {essai}/{ESSAIS} raté ({type(e).__name__})")
            if essai == ESSAIS:
                raise
            time.sleep(5 * essai)


def search(limit=25):
    query = (
        f'tax_tree({MARINE_METAGENOME_TAXID}) AND library_strategy="AMPLICON" '
        'AND instrument_platform="ILLUMINA"'
    )
    params = {
        "result": "read_run",
        "query": query,
        "fields": "run_accession,study_accession,scientific_name,read_count,library_layout",
        "format": "tsv",
        "limit": limit,
    }
    print(get_with_retry(f"{ENA}/search", params=params).text)


def url_directe(run):
    """Adresse directe ENA (sans passer par l'API), pour un run en lecture simple."""
    if len(run) == 9:                       # ex. DRR028668
        dossier = f"{run[:6]}/{run}"
    else:                                   # ex. SRR1234567 (7 chiffres)
        dossier = f"{run[:6]}/00{run[-1]}/{run}"
    return f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{dossier}/{run}.fastq.gz"


def pick_url(run):
    params = {"accession": run, "result": "read_run", "fields": "fastq_ftp", "format": "tsv"}
    try:
        r = get_with_retry(f"{ENA}/filereport", params=params)
        lines = r.text.strip().splitlines()
        if len(lines) >= 2 and lines[1].strip():
            urls = lines[1].split("\t")[-1].split(";")
            # lectures appariées : on garde seulement la lecture 1
            chosen = next((u for u in urls if u.endswith("_1.fastq.gz")), urls[0])
            return "https://" + chosen
    except requests.exceptions.RequestException:
        print("L'API ENA ne répond pas, j'essaie l'adresse directe...")
    return url_directe(run)


def get(run, max_reads):
    url = pick_url(run)
    out = DATA / f"{run}.fastq"
    print(f"Téléchargement de {max_reads} lectures depuis {url}")
    n = 0
    with requests.get(url, stream=True, timeout=TIMEOUT) as r:
        r.raise_for_status()
        with gzip.GzipFile(fileobj=r.raw) as gz, open(out, "wb") as f:
            for line in gz:
                f.write(line)
                n += 1
                if n >= max_reads * 4:
                    break
    print(f"OK -> {out} ({n // 4} lectures)")


if __name__ == "__main__":
    cfg = load_config()
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    if sys.argv[1] == "search":
        search()
    elif sys.argv[1] == "get":
        run = sys.argv[2] if len(sys.argv) > 2 else cfg["download"]["run_accession"]
        get(run, cfg["download"]["max_reads"])
    else:
        raise SystemExit(__doc__)