#!/usr/bin/env python3
import argparse
import csv
import json
import os
from pathlib import Path
import re
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent
USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) chikv-ppi-pipeline/1.0"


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


def _env_path(env_name: str, fallback: Path) -> Path:
    raw = os.environ.get(env_name, "").strip()
    p = Path(raw).expanduser() if raw else fallback
    if not p.is_absolute():
        p = (PROJECT_ROOT / p).resolve()
    else:
        p = p.resolve()
    return p


def load_path_config() -> dict[str, Path]:
    return {
        "ARCHIVES_DIR": _env_path("FOLDSEEK_ARCHIVES", PROJECT_ROOT / "foldseek_archives"),
        "RESULTS_DIR": _env_path("RESULTS_DIR", PROJECT_ROOT / "results"),
        "DEFAULT_LIST": _env_path("PROTEINS_LIST_FILE", PROJECT_ROOT / "project_config" / "proteins_list.txt"),
    }


def resolve_input_path(path_str: str) -> Path:
    p = Path(path_str).expanduser()
    if not p.is_absolute():
        p = (PROJECT_ROOT / p).resolve()
    else:
        p = p.resolve()
    return p


def parse_targets_from_text(raw_text: str) -> list[str]:
    targets: list[str] = []
    seen: set[str] = set()
    for line in raw_text.splitlines():
        clean = line.split("#", 1)[0].strip()
        if not clean:
            continue
        for tok in re.split(r"[\s,;]+", clean):
            item = tok.strip().upper()
            if item and item not in seen:
                seen.add(item)
                targets.append(item)
    return targets


def parse_targets_from_cli(items: list[str]) -> list[str]:
    targets: list[str] = []
    seen: set[str] = set()
    for arg in items:
        for tok in re.split(r"[\s,;]+", arg.strip()):
            item = tok.strip().upper()
            if item and item not in seen:
                seen.add(item)
                targets.append(item)
    return targets


def extract_protein_folder(tsv_path: Path, archives_dir: Path) -> str:
    m = re.match(r"^(.+)_foldseek_swissprot\.tsv$", tsv_path.name)
    if m:
        return m.group(1)
    if tsv_path.parent != archives_dir and tsv_path.parent.name:
        return tsv_path.parent.name
    return tsv_path.name.replace("_foldseek_swissprot.tsv", "")


def extract_uniprot_acc(target: str) -> str | None:
    m = re.search(r"AF-([A-Z0-9]+)-", target.upper())
    if m:
        return m.group(1)
    clean = target.strip().upper()
    if re.fullmatch(
        r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}",
        clean,
    ):
        return clean
    return None


def fetch_uniprot_info(acc: str, cache: dict) -> dict:
    if acc in cache:
        return cache[acc]

    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    info = {"gene_symbol": "", "protein_name": "", "organism": ""}

    try:
        req = Request(url, headers={"User-Agent": USER_AGENT})
        with urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))

        genes = data.get("genes") or []
        if genes:
            gene_name = (genes[0].get("geneName") or {}).get("value")
            if gene_name:
                info["gene_symbol"] = gene_name

        prot_desc = data.get("proteinDescription") or {}
        rec_name = prot_desc.get("recommendedName") or {}
        full_name = (rec_name.get("fullName") or {}).get("value")
        if not full_name:
            sub_names = prot_desc.get("submissionNames") or []
            if sub_names:
                full_name = (sub_names[0].get("fullName") or {}).get("value")
        info["protein_name"] = full_name or ""
        info["organism"] = (data.get("organism") or {}).get("scientificName") or ""
    except (HTTPError, URLError, TimeoutError, json.JSONDecodeError):
        pass

    cache[acc] = info
    return info


def annotate_tsv(
    in_tsv: Path, out_tsv: Path, cache: dict, only_human: bool = True
) -> tuple[int, int]:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "query", "target", "uniprot_acc", "gene_symbol", "protein_name", "organism",
        "fident", "alnlen", "mismatch", "gapopen", "qstart", "qend",
        "tstart", "tend", "evalue", "bits", "prob",
    ]

    total_rows = 0
    kept_rows = 0

    with in_tsv.open("r", encoding="utf-8", newline="") as fin, out_tsv.open(
        "w", encoding="utf-8", newline=""
    ) as fout:
        reader = csv.reader(fin, delimiter="\t")
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)

        for row in reader:
            if not row or len(row) < 13:
                continue
            total_rows += 1
            target = row[1].strip()
            acc = extract_uniprot_acc(target) or ""

            if acc:
                prev_len = len(cache)
                meta = fetch_uniprot_info(acc, cache)
                if len(cache) > prev_len:
                    time.sleep(0.05)
            else:
                meta = {"gene_symbol": "", "protein_name": "", "organism": ""}

            organism = meta["organism"].strip()
            if only_human and organism.lower() != "homo sapiens":
                continue

            writer.writerow([
                row[0], target, acc,
                meta["gene_symbol"], meta["protein_name"], organism,
                row[2], row[3], row[4], row[5], row[6], row[7],
                row[8], row[9], row[10], row[11], row[12],
            ])
            kept_rows += 1

    return kept_rows, total_rows


def matches_target(protein_id: str, targets: list[str]) -> bool:
    pid_upper = protein_id.upper()
    for t in targets:
        if pid_upper == t or pid_upper.startswith(f"{t}_") or pid_upper.endswith(f"_{t}"):
            return True
    return False


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Annotate Foldseek Swiss-Prot TSV files and save outputs under results/<PROTEIN>/."
    )
    parser.add_argument(
        "proteins",
        nargs="*",
        help="Optional target names, IDs, or gene symbols to filter which TSVs to annotate.",
    )
    parser.add_argument(
        "--arquivo",
        type=str,
        default=None,
        help="Path to a .txt file containing target IDs (optional).",
    )
    parser.add_argument(
        "--keep-all-species",
        action="store_true",
        help="Keep all species instead of filtering for Homo sapiens only.",
    )
    args = parser.parse_args()
    only_human = not args.keep_all_species

    paths = load_path_config()
    archives_dir = paths["ARCHIVES_DIR"]
    results_dir = paths["RESULTS_DIR"]
    default_list = paths["DEFAULT_LIST"]
    cache_path = results_dir / "annotation_cache.json"

    if not archives_dir.is_dir():
        print(f"[ERROR] Archives directory not found: {archives_dir}", file=sys.stderr)
        sys.exit(1)

    results_dir.mkdir(parents=True, exist_ok=True)
    all_tsv_files = sorted(archives_dir.glob("*/*_foldseek_swissprot.tsv"))

    if not all_tsv_files:
        print(f"[WARNING] No *_foldseek_swissprot.tsv files found in {archives_dir}")
        sys.exit(0)

    filter_active = False
    targets: list[str] = []

    if args.arquivo is not None:
        filter_active = True
        arquivo_path = resolve_input_path(args.arquivo)
        if arquivo_path.is_file():
            targets = parse_targets_from_text(arquivo_path.read_text(encoding="utf-8"))
    elif args.proteins:
        filter_active = True
        targets = parse_targets_from_cli(args.proteins)
    elif default_list.is_file():
        filter_active = True
        targets = parse_targets_from_text(default_list.read_text(encoding="utf-8"))

    if filter_active and targets:
        tsv_files = [
            f for f in all_tsv_files
            if matches_target(extract_protein_folder(f, archives_dir), targets)
        ]
    else:
        tsv_files = all_tsv_files

    if not tsv_files:
        if filter_active and targets:
            print(
                f"[WARNING] No *_foldseek_swissprot.tsv matching targets "
                f"({', '.join(targets)}) found in {archives_dir}"
            )
        else:
            print(f"[WARNING] No *_foldseek_swissprot.tsv files found in {archives_dir}")
        sys.exit(0)

    cache = {}
    if cache_path.exists():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    suffix = "homo_sapiens.tsv" if only_human else "annotated.tsv"

    for in_tsv in tsv_files:
        protein_id = extract_protein_folder(in_tsv, archives_dir)
        out_tsv = results_dir / protein_id / f"{protein_id}_foldseek_swissprot_{suffix}"
        kept, total = annotate_tsv(in_tsv, out_tsv, cache, only_human=only_human)
        print(f"[OK] {protein_id} -> {out_tsv} ({kept}/{total} rows kept)")

    cache_path.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
