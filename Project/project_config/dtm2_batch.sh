#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolve_project_root() {
  local base_cand=""
  if [[ -n "${BASE_PROJECT:-}" ]]; then
    base_cand="$BASE_PROJECT"
  elif [[ "$(basename "$SCRIPT_DIR")" == "project_config" ]]; then
    base_cand="$(cd "$SCRIPT_DIR/.." && pwd)"
  else
    base_cand="$SCRIPT_DIR"
  fi

  base_cand="$(cd "$base_cand" && pwd)"
  if [[ "$(basename "$base_cand")" != "Project" && -d "$base_cand/Project" ]]; then
    base_cand="$(cd "$base_cand/Project" && pwd)"
  fi
  printf '%s\n' "$base_cand"
}

PROJECT_ROOT="$(resolve_project_root)"

LIST_FILE=""
CLI_TARGETS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --arquivo)
      LIST_FILE="${2:-}"
      shift 2
      ;;
    --arquivo=*)
      LIST_FILE="${1#*=}"
      shift
      ;;
    *)
      CLI_TARGETS+=("$1")
      shift
      ;;
  esac
done

INPUT_DIR="${PROT_ARCHIVES:-$PROJECT_ROOT/prot_archives}"
OUTPUT_ROOT="${DEEPTMHMM_ARCHIVES:-$PROJECT_ROOT/deeptmhmm_archives}"
DEFAULT_LIST="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

[[ "$INPUT_DIR" != /* ]] && INPUT_DIR="$PROJECT_ROOT/$INPUT_DIR"
[[ "$OUTPUT_ROOT" != /* ]] && OUTPUT_ROOT="$PROJECT_ROOT/$OUTPUT_ROOT"
[[ "$DEFAULT_LIST" != /* ]] && DEFAULT_LIST="$PROJECT_ROOT/$DEFAULT_LIST"

FILTER_ACTIVE=0
FILTER_TARGETS=()

if [[ -n "$LIST_FILE" ]]; then
  FILTER_ACTIVE=1
  if [[ "$LIST_FILE" != /* ]]; then
    LIST_FILE="$PROJECT_ROOT/$LIST_FILE"
  fi
  if [[ -f "$LIST_FILE" ]]; then
    mapfile -t FILTER_TARGETS < <(
      python3 - "$LIST_FILE" << 'EOF'
import re, sys
from pathlib import Path

text = Path(sys.argv[1]).read_text(encoding="utf-8")
seen = set()
for line in text.splitlines():
    clean = line.split("#", 1)[0].strip()
    if not clean:
        continue
    for tok in re.split(r"[\s,;]+", clean):
        t = tok.strip().upper()
        if t and t not in seen:
            seen.add(t)
            print(t)
EOF
    )
  fi
elif [[ ${#CLI_TARGETS[@]} -gt 0 ]]; then
  FILTER_ACTIVE=1
  mapfile -t FILTER_TARGETS < <(
    python3 - "${CLI_TARGETS[@]}" << 'EOF'
import re, sys

seen = set()
for arg in sys.argv[1:]:
    for tok in re.split(r"[\s,;]+", arg.strip()):
        t = tok.strip().upper()
        if t and t not in seen:
            seen.add(t)
            print(t)
EOF
  )
elif [[ -f "$DEFAULT_LIST" ]]; then
  FILTER_ACTIVE=1
  mapfile -t FILTER_TARGETS < <(
    python3 - "$DEFAULT_LIST" << 'EOF'
import re, sys
from pathlib import Path

text = Path(sys.argv[1]).read_text(encoding="utf-8")
seen = set()
for line in text.splitlines():
    clean = line.split("#", 1)[0].strip()
    if not clean:
        continue
    for tok in re.split(r"[\s,;]+", clean):
        t = tok.strip().upper()
        if t and t not in seen:
            seen.add(t)
            print(t)
EOF
  )
fi

mkdir -p "$OUTPUT_ROOT"

shopt -s nullglob
fasta_candidates=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*/*.fasta)
fasta_files=()

if [[ "$FILTER_ACTIVE" -eq 1 && ${#FILTER_TARGETS[@]} -gt 0 ]]; then
  for fasta_path in "${fasta_candidates[@]}"; do
    base_no_ext="$(basename "${fasta_path%.fasta}")"
    base_upper="${base_no_ext^^}"
    for target in "${FILTER_TARGETS[@]}"; do
      if [[ "$base_upper" == "$target" || "$base_upper" == *"_${target}" || "$base_upper" == "${target}_"* ]]; then
        fasta_files+=("$fasta_path")
        break
      fi
    done
  done
else
  fasta_files=("${fasta_candidates[@]}")
fi

if [[ ${#fasta_files[@]} -eq 0 ]]; then
  if [[ "$FILTER_ACTIVE" -eq 1 ]]; then
    echo "No .fasta file matching targets (${FILTER_TARGETS[*]:-none}) found in: $INPUT_DIR" >&2
    exit 1
  else
    echo "No .fasta file found in: $INPUT_DIR"
    exit 0
  fi
fi

for fasta_path in "${fasta_files[@]}"; do
  filename="$(basename "$fasta_path")"
  sample_name="${filename%.fasta}"
  sample_out_dir="$OUTPUT_ROOT/$sample_name"

  mkdir -p "$sample_out_dir"
  echo "Processing: $filename -> $sample_out_dir"

  dtm2 "$fasta_path" "$sample_out_dir"

  for out_file in "$sample_out_dir"/*; do
    [ -e "$out_file" ] || continue
    out_name="$(basename "$out_file")"

    # Avoid renaming twice if the file already has the sample prefix
    if [[ "$out_name" != "${sample_name}_"* ]]; then
      mv "$out_file" "$sample_out_dir/${sample_name}_${out_name}"
    fi
  done
done

echo "Done."
