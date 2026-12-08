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

SCRIPT_DIR="\$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

PATH_CONFIG_SH="\${PATH_CONFIG_SH:-}"
if [[ -z "\$PATH_CONFIG_SH" ]]; then
  for config_candidate in \
    "\$PROJECT_ROOT/project_config/path_config.sh" \
    "\$SCRIPT_DIR/path_config.sh"; do
    if [[ -f "\$config_candidate" ]]; then
      PATH_CONFIG_SH="\$config_candidate"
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
mkdir -p "\$LOG_DIR"

collect_recent_proteins() {
  local start_epoch="\$1"
  shift
  local -a target_dirs=("\$@")

  python3 - "$start_epoch" "${target_dirs[@]}" << 'EOF'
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
  local protein="\$1"
  local stage_title="\$2"
  local start_epoch="\$3"
  shift 3
  local -a target_dirs=("\$@")
  local protein_log="$LOG_DIR/${protein}.txt"

  {
    echo "\$stage_title"
    local found=0
    local base_dir
    for base_dir in "\${target_dirs[@]}"; do
      if [[ -d "\$base_dir" ]]; then
        while IFS= read -r -d '' file_path; do
          echo "- \$file_path"
          found=1
        done < <(
          find "\$base_dir" -type f -newermt "@\$start_epoch" \
            -path "*/\${protein}/*" \
            -print0 2>/dev/null | sort -z
        )
      fi
    done
    if [[ "\$found" -eq 0 ]]; then
      echo "- (no new files created)"
    fi
    echo ""
  } >> "\$protein_log"
}

append_protein_topology_summary() {
  local protein="\$1"
  local protein_log="$LOG_DIR/${protein}.txt"

  python3 - "\$BASE_PROJECT" "$protein" >> "$protein_log" << 'EOF'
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
