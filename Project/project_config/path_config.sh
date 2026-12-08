#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# PATH CONFIG (SH ONLY)
# Centralizes project paths and creates missing directories.
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_BASE_PROJECT="/home/vinicius/Documentos/Project"

if [[ $# -gt 0 && -n "${1:-}" ]]; then
  BASE_PROJECT="$1"
elif [[ -n "${BASE_PROJECT:-}" ]]; then
  BASE_PROJECT="$BASE_PROJECT"
elif [[ -d "$DEFAULT_BASE_PROJECT" ]]; then
  BASE_PROJECT="$DEFAULT_BASE_PROJECT"
elif [[ "$(basename "$SCRIPT_DIR")" == "Project" ]]; then
  BASE_PROJECT="$SCRIPT_DIR"
else
  BASE_PROJECT="$(cd "$SCRIPT_DIR/.." && pwd)"
fi

BASE_PROJECT="$(cd "$BASE_PROJECT" && pwd)"

if [[ "$(basename "$BASE_PROJECT")" != "Project" && -d "$BASE_PROJECT/Project" ]]; then
  BASE_PROJECT="$(cd "$BASE_PROJECT/Project" && pwd)"
fi

export BASE_PROJECT
export PROJECT_CONFIG="$BASE_PROJECT/project_config"

# Input files and outputs per pipeline stage
export PROT_ARCHIVES="$BASE_PROJECT/prot_archives"
export SIGNALP_ARCHIVES="$BASE_PROJECT/signalp_archives"
export DEEPTMHMM_ARCHIVES="$BASE_PROJECT/deeptmhmm_archives"
export SELECT_DOMAIN_DIR="$BASE_PROJECT/select_domain"
export FOLDSEEK_ARCHIVES="$BASE_PROJECT/foldseek_archives"
export RESULTS_DIR="$BASE_PROJECT/results"
export LOG_DIR="$BASE_PROJECT/log"

# SignalP 6 outputs
export SIGNALP_OUTPUT="$SIGNALP_ARCHIVES/signalp6_output"

# Local resources and Foldseek databases
export FOLDSEEK_PDB_DIR="$FOLDSEEK_ARCHIVES/pdb_db"
export FOLDSEEK_PDB_DB="$FOLDSEEK_PDB_DIR/pdb"
export FOLDSEEK_SWISSPROT_DIR="$FOLDSEEK_ARCHIVES/afdb_swissprot_db"
export FOLDSEEK_SWISSPROT_DB="$FOLDSEEK_SWISSPROT_DIR/afdb_swissprot"
export PROSTT5_WEIGHTS="$FOLDSEEK_ARCHIVES/prostt5_weights/prostt5-f16.gguf"
export FOLDSEEK_TMP_DIR="$FOLDSEEK_ARCHIVES/tmp"

# Annotation cache and default protein list (UniProt IDs)
export ANNOTATION_CACHE_FILE="$RESULTS_DIR/annotation_cache.json"
export PROTEINS_LIST_FILE="$PROJECT_CONFIG/proteins_list.txt"

create_if_missing() {
  local target_dir="$1"
  if [[ ! -d "$target_dir" ]]; then
    mkdir -p "$target_dir"
  fi
}

for project_dir in \
  "$PROJECT_CONFIG" \
  "$PROT_ARCHIVES" \
  "$SIGNALP_ARCHIVES" \
  "$DEEPTMHMM_ARCHIVES" \
  "$SELECT_DOMAIN_DIR" \
  "$FOLDSEEK_ARCHIVES" \
  "$RESULTS_DIR" \
  "$LOG_DIR" \
  "$SIGNALP_OUTPUT" \
  "$FOLDSEEK_PDB_DIR" \
  "$FOLDSEEK_SWISSPROT_DIR" \
  "$(dirname "$PROSTT5_WEIGHTS")" \
  "$FOLDSEEK_TMP_DIR"; do
  create_if_missing "$project_dir"
done
```[cite: 5]

Which script or `README` section would you like to work on next?
