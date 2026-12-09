#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# RUN PIPELINE (1/6 to 6/6)
# 1. Download PDB and FASTA
# 2. SignalP 6.0
# 3. DeepTMHMM (dtm2_batch.sh)
# 4. Extracellular domain cropping with PyMOL (select_domain.sh)
# 5. Batch structural search with Foldseek (run_foldseek.sh)
# 6. Swiss-Prot results annotation in results/ (annotate_all_swissprot.py)
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

PATH_CONFIG_SH="${PATH_CONFIG_SH:-}"
if [[ -z "$PATH_CONFIG_SH" ]]; then
  for config_candidate in \
    "$PROJECT_ROOT/project_config/path_config.sh" \
    "$SCRIPT_DIR/path_config.sh"; do
    if [[ -f "$config_candidate" ]]; then
      PATH_CONFIG_SH="$config_candidate"
      break
    fi
  done
fi

if [[ -n "$PATH_CONFIG_SH" && -f "$PATH_CONFIG_SH" ]]; then
  # shellcheck source=/dev/null
  source "$PATH_CONFIG_SH" "$PROJECT_ROOT"
else
  export BASE_PROJECT="${BASE_PROJECT:-$PROJECT_ROOT}"
fi

export PYTHONDONTWRITEBYTECODE=1

LOG_DIR="${LOG_DIR:-$BASE_PROJECT/log}"
mkdir -p "$LOG_DIR"

SIGNALP_ENV_BIN="${SIGNALP_ENV_BIN:-$HOME/miniconda3/envs/signalp6/bin}"
DTM2_ENV_BIN="${DTM2_ENV_BIN:-$HOME/miniconda3/envs/dtm2_env/bin}"

export SIGNALP_BIN="${SIGNALP_BIN:-$SIGNALP_ENV_BIN/signalp6}"
export DTM2_BIN="${DTM2_BIN:-$DTM2_ENV_BIN/dtm2}"
export DTM2_ENV_BIN

if [[ -x "$DTM2_ENV_BIN/python3" ]]; then
  PYTHON_BIN="$DTM2_ENV_BIN/python3"
elif [[ -x /usr/bin/python3 ]]; then
  PYTHON_BIN="/usr/bin/python3"
else
  PYTHON_BIN="$(command -v python3)"
fi

if [[ -d "$DTM2_ENV_BIN" ]]; then
  export PATH="$DTM2_ENV_BIN:$PATH"
fi

collect_recent_proteins() {
  local start_epoch="$1"
  shift
  local -a target_dirs=("$@")

  "$PYTHON_BIN" - "$start_epoch" "${target_dirs[@]}" << 'EOF'
from pathlib import Path
import sys

start = float(sys.argv[1])
dirs = [Path(p) for p in sys.argv[2:]]
found = []
seen = set()

for base in dirs:
    if not base.exists():
        continue
    for sub in sorted(base.iterdir()):
        if not sub.is_dir():
            continue
        name = sub.name
        if name.startswith(("tmp_", "afdb_", "pdb_")) or name == "signalp6_output":
            continue
        recent = False
        try:
            if sub.stat().st_mtime >= start:
                recent = True
        except OSError:
            pass
        if not recent:
            for item in sub.rglob("*"):
                try:
                    if item.is_file() and item.stat().st_mtime >= start:
                        recent = True
                        break
                except OSError:
                    continue
        if recent and name not in seen:
            seen.add(name)
            found.append(name)

for p in found:
    print(p)
EOF
}

append_protein_stage() {
  local protein="$1"
  local stage_title="$2"
  local start_epoch="$3"
  shift 3
  local -a target_dirs=("$@")
  local protein_log="$LOG_DIR/${protein}.txt"

  {
    echo "$stage_title"
    local found=0
    local base_dir
    for base_dir in "${target_dirs[@]}"; do
      if [[ -d "$base_dir" ]]; then
        while IFS= read -r -d '' file_path; do
          echo "- $file_path"
          found=1
        done < <(
          find "$base_dir" -type f -newermt "@$start_epoch" \
            -path "*/${protein}/*" \
            -print0 2>/dev/null | sort -z
        )
      fi
    done
    if [[ "$found" -eq 0 ]]; then
      echo "- (no new files created)"
    fi
    echo ""
  } >> "$protein_log"
}

append_protein_topology_summary() {
  local protein="$1"
  local protein_log="$LOG_DIR/${protein}.txt"

  "$PYTHON_BIN" - "$BASE_PROJECT" "$protein" >> "$protein_log" << 'EOF'
import json
from pathlib import Path
import re
import sys

project_root = Path(sys.argv[1])
protein = sys.argv[2]

pdb_candidates = sorted((project_root / "prot_archives" / protein).glob("*.pdb"))
sp_candidates = sorted((project_root / "signalp_archives" / "signalp6_output" / protein).glob("*prediction_results.txt"))
dtm_candidates = sorted((project_root / "deeptmhmm_archives" / protein).glob("*TMRs.gff3"))
info_candidates = sorted((project_root / "select_domain" / protein).glob("*_extracellular_info.json"))

pdb_in = pdb_candidates[0] if pdb_candidates else None
sp_txt = sp_candidates[0] if sp_candidates else None
dtm_gff = dtm_candidates[0] if dtm_candidates else None
info_json = info_candidates[0] if info_candidates else None

sp_pred = "N/A"
sp_cs = "N/A"
sp_mature = "N/A"
if sp_txt and sp_txt.exists():
    for line in sp_txt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) >= 2:
            sp_pred = cols[1].strip()
        m = re.search(r"CS pos:\s*(\d+)\s*-\s*(\d+)", line)
        if m:
            sp_cs = f"{m.group(1)}-{m.group(2)}"
            sp_mature = m.group(2)
        break

dtm_signal = None
dtm_ec = []
if dtm_gff and dtm_gff.exists():
    for line in dtm_gff.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("//"):
            continue
        cols = line.split("\t")
        if len(cols) >= 5:
            feat = cols[2].strip().lower()
            s = int(cols[3].strip())
            e = int(cols[4].strip())
            if feat == "signal":
                dtm_signal = (s, e)
            elif feat == "extracellular":
                dtm_ec.append((s, e))

range_str = "N/A"
if info_json and info_json.exists():
    try:
        data = json.loads(info_json.read_text(encoding="utf-8"))
        iv = data.get("intervalo_extracelular") or {}
        if iv.get("inicio") is not None and iv.get("fim") is not None:
            range_str = f"{iv['inicio']}-{iv['fim']}"
    except Exception:
        pass

if range_str == "N/A" and dtm_ec:
    ec_s, ec_e = max(dtm_ec, key=lambda r: r[1] - r[0])
    start = ec_s
    if sp_pred.upper() == "SP" and sp_mature.isdigit():
        start = max(ec_s, int(sp_mature))
    range_str = f"{start}-{ec_e}"

print(f"=== {protein} ===")
print(f"  Input PDB:   {pdb_in if pdb_in else 'N/A'}")
print(f"  SignalP txt: {sp_txt if sp_txt else 'N/A'}")
print(f"  DeepTMHMM:   {dtm_gff if dtm_gff else 'N/A'}")
print(f"  SignalP:     {sp_pred} | CS: {sp_cs} (mature: {sp_mature})")
print(f"  DeepTMHMM:   signal={dtm_signal} | extracellular={dtm_ec}")
print(f"  Cropped extracellular interval: {range_str}")
EOF
}

append_protein_foldseek_params() {
  local protein="$1"
  local protein_log="$LOG_DIR/${protein}.txt"
  local fs_sample_dir="$FOLDSEEK_ARCHIVES/$protein"

  {
    echo ""
    echo "=== Foldseek Parameters ($protein) ==="
    local found_params=0
    local pf
    for pf in "$fs_sample_dir"/.foldseek_params*.txt; do
      if [[ -f "$pf" ]]; then
        found_params=1
        echo "--- $(basename "$pf") ---"
        cat "$pf"
      fi
    done
    if [[ "$found_params" -eq 0 ]]; then
      echo "- (no Foldseek parameters file found)"
    fi
  } >> "$protein_log"
}

register_stage_all() {
  local stage_title="$1"
  local start_epoch="$2"
  shift 2
  local -a target_dirs=("$@")

  mapfile -t prots < <(collect_recent_proteins "$start_epoch" "${target_dirs[@]}")
  for prot in "${prots[@]}"; do
    append_protein_stage "$prot" "$stage_title" "$start_epoch" "${target_dirs[@]}"
  done
}

DOWNLOAD_PY="$SCRIPT_DIR/download_pdb-fasta.py"
SIGNALP_SH="$SCRIPT_DIR/signalp_run.sh"
DTM2_SH="$SCRIPT_DIR/dtm2_batch.sh"
SELECT_DOMAIN_SH="$SCRIPT_DIR/select_domain.sh"
FOLDSEEK_SH="$SCRIPT_DIR/run_foldseek.sh"
ANNOTATE_SWISSPROT_PY="$SCRIPT_DIR/annotate_all_swissprot.py"

for script in \
  "$DOWNLOAD_PY" \
  "$SIGNALP_SH" \
  "$DTM2_SH" \
  "$SELECT_DOMAIN_SH" \
  "$FOLDSEEK_SH" \
  "$ANNOTATE_SWISSPROT_PY"; do
  if [[ ! -f "$script" ]]; then
    echo "Error: script not found at $script" >&2
    exit 1
  fi
done

PIPELINE_START=$(date +%s)

echo "=== [1/6] Downloading PDB and FASTA files ==="
t1=$(date +%s)
"$PYTHON_BIN" "$DOWNLOAD_PY" "$@"
register_stage_all "[1/6] Download PDB and FASTA" "$t1" "$PROT_ARCHIVES"

echo ""
echo "=== [2/6] Running SignalP 6.0 ==="
t2=$(date +%s)
bash "$SIGNALP_SH" "$@"
register_stage_all "[2/6] SignalP 6.0" "$t2" "$SIGNALP_OUTPUT"

echo ""
echo "=== [3/6] Running DeepTMHMM (dtm2_batch.sh) ==="
t3=$(date +%s)
bash "$DTM2_SH" "$@"
register_stage_all "[3/6] DeepTMHMM" "$t3" "$DEEPTMHMM_ARCHIVES"

echo ""
echo "=== [4/6] Cropping extracellular domain with PyMOL (select_domain.sh) ==="
t4=$(date +%s)
bash "$SELECT_DOMAIN_SH" "$@"
register_stage_all "[4/6] Extracellular domain cropping (PyMOL)" "$t4" "$SELECT_DOMAIN_DIR"

echo ""
echo "=== [5/6] Running structural search with Foldseek (run_foldseek.sh) ==="
t5=$(date +%s)
bash "$FOLDSEEK_SH" "$@"
register_stage_all "[5/6] Foldseek" "$t5" "$FOLDSEEK_ARCHIVES" "$RESULTS_DIR"

echo ""
echo "=== [6/6] Annotating Swiss-Prot results in results/ (annotate_all_swissprot.py) ==="
t6=$(date +%s)
"$PYTHON_BIN" "$ANNOTATE_SWISSPROT_PY" "$@"
register_stage_all "[6/6] Swiss-Prot Annotation" "$t6" "$RESULTS_DIR"

mapfile -t PROCESSED_PROTEINS < <(
  collect_recent_proteins "$PIPELINE_START" \
    "$PROT_ARCHIVES" \
    "$SIGNALP_OUTPUT" \
    "$DEEPTMHMM_ARCHIVES" \
    "$SELECT_DOMAIN_DIR" \
    "$FOLDSEEK_ARCHIVES" \
    "$RESULTS_DIR"
)

for prot in "${PROCESSED_PROTEINS[@]}"; do
  : > "$LOG_DIR/${prot}.txt"
done

for prot in "${PROCESSED_PROTEINS[@]}"; do
  append_protein_stage "$prot" "[1/6] Download PDB and FASTA" "$PIPELINE_START" "$PROT_ARCHIVES"
  append_protein_stage "$prot" "[2/6] SignalP 6.0" "$PIPELINE_START" "$SIGNALP_OUTPUT"
  append_protein_stage "$prot" "[3/6] DeepTMHMM" "$PIPELINE_START" "$DEEPTMHMM_ARCHIVES"
  append_protein_stage "$prot" "[4/6] Extracellular domain cropping (PyMOL)" "$PIPELINE_START" "$SELECT_DOMAIN_DIR"
  append_protein_stage "$prot" "[5/6] Foldseek" "$PIPELINE_START" "$FOLDSEEK_ARCHIVES"
  append_protein_stage "$prot" "[6/6] Swiss-Prot Annotation" "$PIPELINE_START" "$RESULTS_DIR"
  append_protein_topology_summary "$prot"
  append_protein_foldseek_params "$prot"
done

echo ""
echo "Pipeline completed successfully (stages 1/6 to 6/6)."
echo "Logs (.txt) saved to: $LOG_DIR"