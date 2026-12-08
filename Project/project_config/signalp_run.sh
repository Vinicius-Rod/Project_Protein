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

FASTA_DIR="${PROT_ARCHIVES:-$PROJECT_ROOT/prot_archives}"
OUTPUT_BASE="${SIGNALP_OUTPUT:-$PROJECT_ROOT/signalp_archives/signalp6_output}"
DEFAULT_LIST="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

[[ "$FASTA_DIR" != /* ]] && FASTA_DIR="$PROJECT_ROOT/$FASTA_DIR"
[[ "$OUTPUT_BASE" != /* ]] && OUTPUT_BASE="$PROJECT_ROOT/$OUTPUT_BASE"
[[ "$DEFAULT_LIST" != /* ]] && DEFAULT_LIST="$PROJECT_ROOT/$DEFAULT_LIST"

# Resolve target list (if --arquivo or arguments are passed, filter strictly by them)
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

SIGNALP_BIN="${SIGNALP_BIN:-$HOME/miniconda3/envs/signalp6/bin/signalp6}"

# Use signalp6 from PATH if the environment binary does not exist at the default path
if [[ ! -x "$SIGNALP_BIN" ]]; then
  SIGNALP_BIN="signalp6"
fi

shopt -s nullglob
fasta_candidates=("$FASTA_DIR"/*.fasta "$FASTA_DIR"/*/*.fasta)
fasta_files=()

if [[ "$FILTER_ACTIVE" -eq 1 && ${#FILTER_TARGETS[@]} -gt 0 ]]; then
  for fasta in "${fasta_candidates[@]}"; do
    base_no_ext="$(basename "${fasta%.fasta}")"
    base_upper="${base_no_ext^^}"
    for target in "${FILTER_TARGETS[@]}"; do
      if [[ "$base_upper" == "$target" || "$base_upper" == *"_${target}" || "$base_upper" == "${target}_"* ]]; then
        fasta_files+=("$fasta")
        break
      fi
    done
  done
else
  fasta_files=("${fasta_candidates[@]}")
fi

if [[ ${#fasta_files[@]} -eq 0 ]]; then
  if [[ "$FILTER_ACTIVE" -eq 1 ]]; then
    echo "No .fasta file matching targets (${FILTER_TARGETS[*]:-none}) found in: $FASTA_DIR" >&2
  else
    echo "No .fasta file found in: $FASTA_DIR" >&2
  fi
  exit 1
fi

for fasta in "${fasta_files[@]}"; do
  filename="$(basename "$fasta")"
  prot="${filename%.fasta}"

  prot_dir="$OUTPUT_BASE/$prot"
  temp_dir="$prot_dir/.tmp_signalp"

  rm -rf "$temp_dir"
  mkdir -p "$prot_dir" "$temp_dir"

  echo "=== Processing $prot ($filename) ==="
  "$SIGNALP_BIN" \
    --fastafile "$fasta" \
    --output_dir "$temp_dir" \
    --organism other \
    --format txt \
    --mode fast

  # Move and rename all generated files and subdirectories with "<prot>_" prefix
  for item in "$temp_dir"/* "$temp_dir"/.*; do
    base_item="$(basename "$item")"
    if [[ "$base_item" == "." || "$base_item" == ".." || ! -e "$item" ]]; then
      continue
    fi

    if [[ "$base_item" == "${prot}_"* ]]; then
      new_name="$base_item"
    else
      new_name="${prot}_${base_item}"
    fi

    mv "$item" "$prot_dir/$new_name"
  done

  rmdir "$temp_dir"
  echo "Results saved in: $prot_dir"
done
