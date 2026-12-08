#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# SELECT DOMAIN
# Crop extracellular regions with PyMOL
# Outputs preserved for use by Foldseek.
# ============================================================

export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolve_project_root() {
  local base_cand=""

  if [ -n "${BASE_PROJECT:-}" ]; then
    base_cand="$BASE_PROJECT"
  elif [ "$(basename "$SCRIPT_DIR")" = "project_config" ]; then
    base_cand="$(cd "$SCRIPT_DIR/.." && pwd)"
  else
    base_cand="$SCRIPT_DIR"
  fi

  base_cand="$(cd "$base_cand" && pwd)"

  if [ "$(basename "$base_cand")" != "Project" ] && [ -d "$base_cand/Project" ]; then
    base_cand="$(cd "$base_cand/Project" && pwd)"
  fi

  printf '%s\n' "$base_cand"
}

PROJECT_ROOT="$(resolve_project_root)"

OUTPUT_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"

case "$OUTPUT_DIR" in
  /*) ;;
  *) OUTPUT_DIR="$PROJECT_ROOT/$OUTPUT_DIR" ;;
esac

export BASE_PROJECT="${BASE_PROJECT:-$PROJECT_ROOT}"
export PROJECT_CONFIG="${PROJECT_CONFIG:-$BASE_PROJECT/project_config}"
export PROT_ARCHIVES="${PROT_ARCHIVES:-$BASE_PROJECT/prot_archives}"
export SIGNALP_ARCHIVES="${SIGNALP_ARCHIVES:-$BASE_PROJECT/signalp_archives}"
export SIGNALP_OUTPUT="${SIGNALP_OUTPUT:-$SIGNALP_ARCHIVES/signalp6_output}"
export DEEPTMHMM_ARCHIVES="${DEEPTMHMM_ARCHIVES:-$BASE_PROJECT/deeptmhmm_archives}"
export SELECT_DOMAIN_DIR="$OUTPUT_DIR"
export PROTEINS_LIST_FILE="${PROTEINS_LIST_FILE:-$PROJECT_CONFIG/proteins_list.txt}"
export SELECT_DOMAIN_TOLERANCIA="${SELECT_DOMAIN_TOLERANCIA:-2}"

# ============================================================
# LOCATE PYMOL
# ============================================================

PYMOL_BIN="${PYMOL_BIN:-}"

if [ -z "$PYMOL_BIN" ]; then
  if command -v pymol >/dev/null 2>&1; then
    PYMOL_BIN="$(command -v pymol)"
  else
    for candidate in \
      "$HOME/pymol/pymol" \
      "$HOME/miniconda3/envs"/*/bin/pymol \
      "$HOME/miniconda3/bin/pymol"; do

      if [ -x "$candidate" ]; then
        PYMOL_BIN="$candidate"
        break
      fi
    done
  fi
fi

if [ -z "$PYMOL_BIN" ] || [ ! -x "$PYMOL_BIN" ]; then
  echo "[ERROR] PyMOL not found." >&2
  exit 1
fi

export PATH="$(dirname "$PYMOL_BIN"):$PATH"

# ============================================================
# ARGUMENTS
# ============================================================

SELECT_DOMAIN_ARGS=""

if [ "$#" -gt 0 ]; then
  SELECT_DOMAIN_ARGS="$(printf '%s\n' "$@")"
fi

export SELECT_DOMAIN_ARGS

# ============================================================
# CREATE OUTPUT DIRECTORY
# ============================================================

mkdir -p "$OUTPUT_DIR"

echo
echo "============================================================"
echo "                 SELECT DOMAIN"
echo "============================================================"
echo "[INFO] Project: $PROJECT_ROOT"
echo "[INFO] Config: environment / path_config.sh"
echo "[INFO] PyMOL: $PYMOL_BIN"
echo "[INFO] Tolerance: $SELECT_DOMAIN_TOLERANCIA"
echo "============================================================"
echo

# ============================================================
# TEMPORARY FILES
# ============================================================

TMP_RUN="$(mktemp "${TMPDIR:-/tmp}/select_domain_XXXXXX.py")"
STATUS_FILE="$(mktemp "${TMPDIR:-/tmp}/select_domain_status_XXXXXX")"

echo "1" > "$STATUS_FILE"

# ============================================================
# AUTOMATIC CLEANUP
# Preserves OUTPUT_DIR for Foldseek.
# ============================================================

cleanup_temp() {
  echo
  echo "[INFO] Removing temporary files..."

  rm -f -- "$TMP_RUN" "$STATUS_FILE"

  # Remove Python caches in the specified locations.
  rm -rf -- "$SCRIPT_DIR/__pycache__"
  rm -rf -- "$PROJECT_ROOT/__pycache__"

  echo "[INFO] Temporary files removed."
  echo "[INFO] Outputs preserved in: $OUTPUT_DIR"
}

trap 'cleanup_temp' EXIT

# ============================================================
# PYTHON / PYMOL SCRIPT
# ============================================================

cat << 'PYTHON' > "$TMP_RUN"

import json
import os
from pathlib import Path
import re
import sys
import traceback

sys.dont_write_bytecode = True

from pymol import cmd

project_root = Path(os.environ["BASE_PROJECT"]).resolve()
prot_dir = Path(os.environ["PROT_ARCHIVES"]).resolve()
sp_dir = Path(os.environ["SIGNALP_OUTPUT"]).resolve()
dtm_dir = Path(os.environ["DEEPTMHMM_ARCHIVES"]).resolve()
out_dir = Path(os.environ["SELECT_DOMAIN_DIR"]).resolve()
default_list = Path(os.environ["PROTEINS_LIST_FILE"]).resolve()
tolerance = int(os.environ.get("SELECT_DOMAIN_TOLERANCIA", "2"))
status_file = Path(os.environ["SELECT_DOMAIN_STATUS_FILE"])


def parse_tokens(text: str) -> list[str]:
    tokens = []
    seen = set()

    for line in text.splitlines():
        clean = line.split("#", 1)[0].strip()

        if not clean:
            continue

        for tok in re.split(r"[\s,;]+", clean):
            t = tok.strip().upper()

            if t and t not in seen:
                seen.add(t)
                tokens.append(t)

    return tokens


def resolve_filters() -> tuple[bool, list[str]]:
    raw_args = os.environ.get("SELECT_DOMAIN_ARGS", "")
    items = [ln.strip() for ln in raw_args.splitlines() if ln.strip()]

    list_file = ""
    positional = []
    i = 0

    while i < len(items):
        if items[i] == "--arquivo" and i + 1 < len(items):
            list_file = items[i + 1]
            i += 2

        elif items[i].startswith("--arquivo="):
            list_file = items[i].split("=", 1)[1]
            i += 1

        else:
            positional.append(items[i])
            i += 1

    if list_file:
        p = Path(list_file).expanduser()

        if not p.is_absolute():
            p = (project_root / p).resolve()

        return True, parse_tokens(
            p.read_text(encoding="utf-8")
        ) if p.is_file() else []

    if positional:
        return True, parse_tokens("\n".join(positional))

    if default_list.is_file():
        return True, parse_tokens(
            default_list.read_text(encoding="utf-8")
        )

    return False, []


def matches_target(folder_name: str, filters: list[str]) -> bool:
    up = folder_name.upper()

    return any(
        up == f or
        up.startswith(f + "_") or
        up.endswith("_" + f)
        for f in filters
    )


def find_file(folder: Path, patterns: list[str]) -> Path | None:
    if not folder.is_dir():
        return None

    for pat in patterns:
        matches = sorted(folder.glob(pat))

        if matches:
            return matches[0]

    return None


def read_signalp(file_path: Path | None) -> dict:
    res = {
        "prediction": None,
        "cs_left": None,
        "cs_right": None,
        "mature_start": None
    }

    if not file_path or not file_path.is_file():
        return res

    for line in file_path.read_text(
        encoding="utf-8",
        errors="ignore"
    ).splitlines():

        if not line.strip() or line.startswith("#"):
            continue

        cols = line.split("\t")

        if len(cols) >= 2:
            res["prediction"] = cols[1].strip()

        m = re.search(
            r"CS pos:\s*(\d+)\s*-\s*(\d+)",
            line
        )

        if m:
            res["cs_left"] = int(m.group(1))
            res["cs_right"] = int(m.group(2))
            res["mature_start"] = int(m.group(2))

        break

    return res


def read_deeptmhmm(file_path: Path | None) -> dict:
    res = {
        "signal": None,
        "extracellular": []
    }

    if not file_path or not file_path.is_file():
        return res

    for line in file_path.read_text(
        encoding="utf-8",
        errors="ignore"
    ).splitlines():

        s = line.strip()

        if not s or s.startswith("#") or s.startswith("//"):
            continue

        cols = s.split("\t")

        if len(cols) >= 5:
            feat = cols[2].strip().lower()
            a = int(cols[3].strip())
            b = int(cols[4].strip())

            if feat == "signal":
                res["signal"] = (a, b)

            elif feat == "extracellular":
                res["extracellular"].append((a, b))

    return res


def compute_interval(sp: dict, dtm: dict):
    warnings = []

    ec_list = dtm.get("extracellular") or []

    if not ec_list:
        warnings.append(
            "No Extracellular region found in TMRs.gff3."
        )
        return None, None, warnings

    ec_start, ec_end = max(
        ec_list,
        key=lambda r: r[1] - r[0]
    )

    start, end = ec_start, ec_end

    if (
        (sp.get("prediction") or "").upper() == "SP"
        and sp.get("mature_start") is not None
    ):

        sp_mat = int(sp["mature_start"])

        if dtm.get("signal") is not None:
            dtm_mat = int(dtm["signal"][1]) + 1

            if abs(sp_mat - dtm_mat) > tolerance:
                warnings.append(
                    f"Divergence between SignalP ({sp_mat}) "
                    f"and DeepTMHMM ({dtm_mat})."
                )

        start = max(ec_start, sp_mat)

    if start > end:
        warnings.append(
            f"Invalid interval ({start}-{end})."
        )
        return None, None, warnings

    return start, end, warnings


def crop_pdb(
    pdb_in: Path,
    pdb_out: Path,
    start: int,
    end: int
) -> int:

    obj = f"crop_{start}_{end}"

    pdb_out.parent.mkdir(parents=True, exist_ok=True)

    cmd.reinitialize()
    cmd.load(str(pdb_in), "model_af")

    cmd.create(
        obj,
        f"model_af and resi {start}-{end}"
    )

    cmd.delete("model_af")

    cmd.remove(
        f"{obj} and not resi {start}-{end}"
    )

    cmd.show("cartoon", obj)

    cmd.spectrum(
        "count",
        "rainbow",
        selection=f"{obj} and name CA"
    )

    cmd.zoom(obj)
    cmd.save(str(pdb_out), obj)

    ca_atoms = cmd.get_model(
        f"{obj} and name CA"
    )

    return len({
        (a.chain, a.resi)
        for a in ca_atoms.atom
    })


try:

    all_samples = []
    seen = set()

    for base in (prot_dir, dtm_dir, sp_dir):

        if base.is_dir():

            for sub in sorted(base.iterdir()):

                if sub.is_dir() and sub.name not in seen:
                    seen.add(sub.name)
                    all_samples.append(sub.name)

    filter_active, filters = resolve_filters()

    samples = (
        [
            s for s in all_samples
            if matches_target(s, filters)
        ]
        if filter_active and filters
        else all_samples
    )

    print(
        f"[INFO] Detected samples: {samples}",
        flush=True
    )

    for sample in samples:

        pdb_in = find_file(
            prot_dir / sample,
            [f"{sample}.pdb", "*.pdb"]
        )

        sp_txt = find_file(
            sp_dir / sample,
            ["*prediction_results.txt", "*.txt"]
        )

        dtm_gff = find_file(
            dtm_dir / sample,
            ["*TMRs.gff3", "*.gff3"]
        )

        sp = read_signalp(sp_txt)
        dtm = read_deeptmhmm(dtm_gff)

        start, end, warnings = compute_interval(sp, dtm)

        print(f"\n=== {sample} ===", flush=True)

        for warn in warnings:
            print(f"  [WARNING] {warn}", flush=True)

        if (
            start is None
            or end is None
            or not pdb_in
            or not pdb_in.is_file()
        ):

            print(
                f"  [SKIPPED] Incomplete data for {sample}.",
                flush=True
            )

            continue

        sample_out_dir = out_dir / sample

        pdb_out = (
            sample_out_dir /
            f"{sample}_extracellular_{start}-{end}.pdb"
        )

        n_res = crop_pdb(
            pdb_in,
            pdb_out,
            start,
            end
        )

        print(
            f"  Cropped extracellular interval: "
            f"{start}-{end} ({n_res} CA residues)",
            flush=True
        )

        info = {
            "amostra": sample,
            "pdb_entrada": str(pdb_in),
            "intervalo_extracelular": {
                "inicio": start,
                "fim": end
            },
            "signalp": sp,
            "deeptmhmm": dtm,
            "avisos": warnings,
            "pdb_saida": str(pdb_out),
            "residuos_pdb": n_res
        }

        (
            sample_out_dir /
            f"{sample}_extracellular_info.json"
        ).write_text(
            json.dumps(
                info,
                indent=2,
                ensure_ascii=False
            ),
            encoding="utf-8"
        )

    status_file.write_text("0\n", encoding="utf-8")

except BaseException:

    traceback.print_exc()

    status_file.write_text("1\n", encoding="utf-8")

PYTHON

# ============================================================
# RUN PYMOL
# ============================================================

export SELECT_DOMAIN_STATUS_FILE="$STATUS_FILE"

"$PYMOL_BIN" -cq "$TMP_RUN"

STATUS="$(cat "$STATUS_FILE" 2>/dev/null || echo "1")"

if [ "$STATUS" -eq 0 ]; then
  echo "[SUCCESS] Domain cropping completed."
  echo "[INFO] PDBs ready for the Foldseek stage."
else
  echo "[ERROR] Domain cropping failed."
fi

exit "$STATUS"
Do you want to translate `signalp_run.sh` next, or move on to another section of `README.md` (such as usage examples)?
