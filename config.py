from pathlib import Path
import yaml

ROOT = Path(__file__).parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
DATA.mkdir(exist_ok=True)
RESULTS.mkdir(exist_ok=True)


def load_config():
    """Lit config.yaml (jamais de clé écrite en dur dans le code)."""
    path = ROOT / "config.yaml"
    if not path.exists():
        raise SystemExit("config.yaml introuvable : copie config.example.yaml en config.yaml puis remplis-le.")
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f)
