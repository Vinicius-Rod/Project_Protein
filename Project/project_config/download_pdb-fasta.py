#!/usr/bin/env python3
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import sys
import urllib.request

# Prevent creating __pycache__ / .pyc files while running this script
sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent


def resolve_project_root() -> Path:
    env_base = os.environ.get("BASE_PROJECT", "").strip()
    if env_base:
        base = Path(env_base).expanduser().resolve()
    elif SCRIPT_DIR.name == "project_config":
        base = SCRIPT_DIR.parent.resolve()
    else:
        base = SCRIPT_DIR.resolve()

    if base.name != "Project" and (base / "Project").is_dir():
        base = (base / "Project").resolve()
    return base


PROJECT_ROOT = resolve_project_root()
DEFAULT_UNIPROT = "Q9BRK3"
USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) chikv-ppi-pipeline/1.0"


def clean_pycache(folder: Path) -> None:
    pycache_dir = folder / "__pycache__"
    if pycache_dir.exists() and pycache_dir.is_dir():
        shutil.rmtree(pycache_dir, ignore_errors=True)


def get_env_path(env_name: str, default: Path) -> Path:
    raw = os.environ.get(env_name, "").strip().strip('"').strip("'")
    if not raw:
        return default.resolve()
    path = Path(raw).expanduser()
    if not path.is_absolute():
        path = PROJECT_ROOT / path
    return path.resolve()


def resolve_path(path_str: str | Path, default: Path) -> Path:
    text = str(path_str).strip().strip('"').strip("'")
    if not text:
        return default.resolve()
    path = Path(text).expanduser()
    if not path.is_absolute():
        path = PROJECT_ROOT / path
    return path.resolve()


def sanitize_name(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_-]+", "_", text.strip())
    return cleaned.strip("_")


def parse_ids(raw_text: str) -> list[str]:
    ids: list[str] = []
    seen: set[str] = set()

    for line in raw_text.splitlines():
        without_comment = line.split("#", 1)[0].strip()
        if not without_comment:
            continue
        for token in re.split(r"[\s,;]+", without_comment):
            uid = token.strip().upper()
            if uid and uid not in seen:
                seen.add(uid)
                ids.append(uid)
    return ids


def load_protein_list(list_file: Path) -> list[str]:
    if not list_file.exists():
        print(f"Warning: '{list_file}' not found. Using default [{DEFAULT_UNIPROT}].")
        return [DEFAULT_UNIPROT]
    ids = parse_ids(list_file.read_text(encoding="utf-8"))
    if not ids:
        print(f"Warning: '{list_file}' is empty. Using default [{DEFAULT_UNIPROT}].")
        return [DEFAULT_UNIPROT]
    return ids


def fetch_json(url: str, timeout: int = 15) -> object:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def get_protein_symbol(uniprot_id: str) -> str:
    uid = uniprot_id.strip().upper()
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.json"
    try:
        data = fetch_json(url, timeout=15)
        if isinstance(data, dict):
            genes = data.get("genes") or []
            if genes and isinstance(genes, list):
                gene_name = (genes[0].get("geneName") or {}).get("value")
                if gene_name:
                    symbol = sanitize_name(gene_name)
                    if symbol:
                        return symbol

            entry_id = data.get("uniProtkbId")
            if entry_id and isinstance(entry_id, str):
                symbol = sanitize_name(entry_id.split("_")[0])
                if symbol:
                    return symbol
    except Exception as exc:
        print(f"Warning while fetching gene symbol for {uid}: {exc}")

    return uid


def get_pdb_url(uniprot_id: str) -> str:
    uid = uniprot_id.strip().upper()
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
    try:
        data = fetch_json(api_url, timeout=15)
        if isinstance(data, list) and data and data[0].get("pdbUrl"):
            return data[0]["pdbUrl"]
    except Exception:
        pass
    return f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v4.pdb"


def download_file(url: str, dest: Path, label: str) -> None:
    print(f"Downloading {label} from {url}...")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=30) as resp:
            dest.write_bytes(resp.read())
        print(f"{label} saved to: {dest}")
    except Exception as exc:
        print(f"Error downloading {label}: {exc}")


def process_protein(uniprot_id: str, base_dir: Path) -> None:
    uid = uniprot_id.strip().upper()
    symbol = get_protein_symbol(uid)
    prefix = f"{symbol}_{uid}"
    protein_dir = base_dir / prefix
    protein_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n--- Processing target: {symbol} ({uid}) -> {protein_dir} ---")
    download_file(get_pdb_url(uid), protein_dir / f"{prefix}.pdb", "PDB model")
    download_file(
        f"https://rest.uniprot.org/uniprotkb/{uid}.fasta",
        protein_dir / f"{prefix}.fasta",
        "FASTA sequence",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download AlphaFold PDB models and UniProt FASTA sequences per protein."
    )
    parser.add_argument(
        "proteins",
        nargs="*",
        help="Optional standalone or comma-separated UniProt IDs.",
    )
    parser.add_argument(
        "--arquivo",
        type=Path,
        default=None,
        help="Path to a .txt file with UniProt IDs (default: PROTEINS_LIST_FILE from environment).",
    )
    args = parser.parse_args()

    try:
        base_dir = get_env_path("PROT_ARCHIVES", PROJECT_ROOT / "prot_archives")
        default_list_file = get_env_path(
            "PROTEINS_LIST_FILE", PROJECT_ROOT / "project_config" / "proteins_list.txt"
        )
        base_dir.mkdir(parents=True, exist_ok=True)

        cli_text = "\n".join(args.proteins).strip()
        if args.arquivo is not None:
            ids = load_protein_list(
                resolve_path(args.arquivo, default_list_file)
            )
        elif cli_text:
            ids = parse_ids(cli_text) or [DEFAULT_UNIPROT]
        else:
            ids = load_protein_list(default_list_file)

        for uniprot_id in ids:
            process_protein(uniprot_id, base_dir)
    finally:
        clean_pycache(SCRIPT_DIR)
        clean_pycache(PROJECT_ROOT)


if __name__ == "__main__":
    main()
