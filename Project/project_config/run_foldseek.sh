#!/usr/bin/env bash
set -Eeuo pipefail

export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="\$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolve_project_root() {
  local base_cand=""
  if [ -n "\${BASE_PROJECT:-}" ]; then
    base_cand="\$BASE_PROJECT"
  elif [ "$(basename "$SCRIPT_DIR")" = "project_config" ]; then
    base_cand="$(cd "$SCRIPT_DIR/.." && pwd)"
  else
    base_cand="\$SCRIPT_DIR"
  fi

  base_cand="$(cd "$base_cand" && pwd)"
  if [ "\$(basename "$base_cand")" != "Project" ] && [ -d "$base_cand/Project" ]; then
    base_cand="$(cd "$base_cand/Project" && pwd)"
  fi
  printf '%s\n' "\$base_cand"
}

PROJECT_ROOT="\$(resolve_project_root)"

LIST_FILE=""
CLI_TARGETS=()

while [ "\$#" -gt 0 ]; do
  case "\$1" in
    --arquivo)
      LIST_FILE="\${2:-}"
      shift 2
      ;;
    --arquivo=*)
      LIST_FILE="\${1#*=}"
      shift
      ;;
    *)
      CLI_TARGETS+=("\$1")
      shift
      ;;
  esac
done

if [ -z "\${FOLDSEEK_BIN:-}" ]; then
  if [ -x "\$HOME/foldseek/bin/foldseek" ]; then
    FOLDSEEK_BIN="\$HOME/foldseek/bin/foldseek"
  elif command -v foldseek >/dev/null 2>&1; then
    FOLDSEEK_BIN="\$(command -v foldseek)"
  else
    for candidate in \
      "\$HOME/miniconda3/envs"/*/bin/foldseek \
      "\$HOME/miniconda3/bin/foldseek" \
      /usr/local/bin/foldseek \
      /usr/bin/foldseek; do
      if [ -x "\$candidate" ]; then
        FOLDSEEK_BIN="\$candidate"
        break
      fi
    done
  fi
fi

FOLDSEEK_BIN="${FOLDSEEK_BIN:-$HOME/foldseek/bin/foldseek}"
SELECT_DOMAIN_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"
FOLDSEEK_ARCHIVES="${FOLDSEEK_ARCHIVES:-$PROJECT_ROOT/foldseek_archives}"
DEFAULT_LIST="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

case "\$SELECT_DOMAIN_DIR" in /*) ;; *) SELECT_DOMAIN_DIR="$PROJECT_ROOT/$SELECT_DOMAIN_DIR" ;; esac
case "\$FOLDSEEK_ARCHIVES" in /*) ;; *) FOLDSEEK_ARCHIVES="$PROJECT_ROOT/$FOLDSEEK_ARCHIVES" ;; esac
case "\$DEFAULT_LIST" in /*) ;; *) DEFAULT_LIST="$PROJECT_ROOT/$DEFAULT_LIST" ;; esac

SWISSPROT_DB="${FOLDSEEK_SWISSPROT_DB:-$FOLDSEEK_ARCHIVES/afdb_swissprot_db/afdb_swissprot}"
PDB_DB="${FOLDSEEK_PDB_DB:-$FOLDSEEK_ARCHIVES/pdb_db/pdb}"

EVALUE_CUTOFF="\${FOLDSEEK_EVALUE:-1e-1}"
COV_CUTOFF="\${FOLDSEEK_COV:-0.0}"
COV_MODE="\${FOLDSEEK_COV_MODE:-0}"
MAX_SEQS="\${FOLDSEEK_MAX_SEQS:-2000}"
THREADS="\${FOLDSEEK_THREADS:-4}"
SENSITIVITY="\${FOLDSEEK_SENSITIVITY:-9.5}"
OUT_SUFFIX="\${FOLDSEEK_OUT_SUFFIX:-}"

FORMAT_COLS="query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,prob"

if [ ! -x "\$FOLDSEEK_BIN" ]; then
  echo "[ERROR] Foldseek binary not found at: \$FOLDSEEK_BIN" >&2
  exit 1
fi

if [ ! -d "\$SELECT_DOMAIN_DIR" ]; then
  echo "[ERROR] select_domain directory not found at: \$SELECT_DOMAIN_DIR" >&2
  exit 1
fi

DATABASES=()
if [ -f "${SWISSPROT_DB}.dbtype" ] \vert{}\vert{} [ -f "${SWISSPROT_DB}" ]; then
  DATABASES+=("swissprot:\${SWISSPROT_DB}")
fi
if [ -f "${PDB_DB}.dbtype" ] \vert{}\vert{} [ -f "${PDB_DB}" ]; then
  DATABASES+=("pdb:\${PDB_DB}")
fi

if [ "\${#DATABASES[@]}" -eq 0 ]; then
  echo "[ERROR] No valid Foldseek database found in \$FOLDSEEK_ARCHIVES" >&2
  exit 1
fi

FILTER_ACTIVE=0
FILTER_TARGETS=()
TARGET_SOURCE=""

if [ -n "\$LIST_FILE" ]; then
  FILTER_ACTIVE=1
  case "\$LIST_FILE" in /*) ;; *) LIST_FILE="$PROJECT_ROOT/$LIST_FILE" ;; esac
  if [ -f "\$LIST_FILE" ]; then
    TARGET_SOURCE="$(cat "$LIST_FILE")"
  fi
elif [ "\${#CLI_TARGETS[@]}" -gt 0 ]; then
  FILTER_ACTIVE=1
  TARGET_SOURCE="$(printf '\%s\n' "${CLI_TARGETS[@]}")"
elif [ -f "\$DEFAULT_LIST" ]; then
  FILTER_ACTIVE=1
  TARGET_SOURCE="$(cat "$DEFAULT_LIST")"
fi

if [ -n "\$TARGET_SOURCE" ]; then
  CLEAN_TOKENS="$(FOLDSEEK_RAW_TARGETS="$TARGET_SOURCE" python3 - << 'EOF'
import os, re

raw = os.environ.get("FOLDSEEK_RAW_TARGETS", "")
seen = set()
for line in raw.splitlines():
    clean = line.split("#", 1)[0].strip()
    if not clean:
        continue
    for tok in re.split(r"[\s,;]+", clean):
        t = tok.strip().upper()
        if t and t not in seen:
            seen.add(t)
            print(t)
EOF
)"
  while IFS= read -r token; do
    if [ -n "\$token" ]; then
      FILTER_TARGETS+=("\$token")
    fi
  done <<< "\$CLEAN_TOKENS"
fi

shopt -s nullglob
candidate_dirs=("\$SELECT_DOMAIN_DIR"/*)
SAMPLES=()

if [ "$FILTER_ACTIVE" -eq 1 ] && [ "${#FILTER_TARGETS[@]}" -gt 0 ]; then
  for d in "\${candidate_dirs[@]}"; do
    [ -d "\$d" ] || continue
    folder_name="$(basename "$d")"
    folder_upper="\${folder_name^^}"
    for target in "\${FILTER_TARGETS[@]}"; do
      if [[ "$folder_upper" == "$target" || "$folder_upper" == *"_${target}" || "$folder_upper" == "${target}_"* ]]; then
        SAMPLES+=("\$folder_name")
        break
      fi
    done
  done
else
  for d in "\${candidate_dirs[@]}"; do
    [ -d "\$d" ] && SAMPLES+=("$(basename "$d")")
  done
fi

if [ "\${#SAMPLES[@]}" -eq 0 ]; then
  if [ "\$FILTER_ACTIVE" -eq 1 ]; then
    echo "[WARNING] No sample matching targets (${FILTER_TARGETS[*]:-none}) found in$SELECT_DOMAIN_DIR"
  else
    echo "[WARNING] No samples found in \$SELECT_DOMAIN_DIR"
  fi
  exit 0
fi

mkdir -p "\$FOLDSEEK_ARCHIVES"

for sample in "\${SAMPLES[@]}"; do
  sample_dom_dir="$SELECT_DOMAIN_DIR/$sample"
  pdb_query="$(find "$sample_dom_dir" -maxdepth 1 -type f -name "\${sample}_extracellular_*.pdb" | sort | head -n 1)"

  if [ -z "${pdb_query:-}" ] \vert{}\vert{} [ ! -f "$pdb_query" ]; then
    echo "[WARNING] No extracellular PDB found for $sample in$sample_dom_dir; skipping."
    continue
  fi

  out_dir="$FOLDSEEK_ARCHIVES/$sample"
  mkdir -p "\$out_dir"

  for db_entry in "\${DATABASES[@]}"; do
    db_tag="\${db_entry%%:*}"
    db_path="\${db_entry#*:}"
    if [ -n "\$OUT_SUFFIX" ]; then
      tmp_dir="\$out_dir/tmp_${db_tag}_${OUT_SUFFIX}"
      out_tsv="$out_dir/${sample}_foldseek_${db_tag}_${OUT_SUFFIX}.tsv"
    else
      tmp_dir="$out_dir/tmp_${db_tag}"
      out_tsv="\$out_dir/${sample}_foldseek_${db_tag}.tsv"
    fi

    rm -rf "\$tmp_dir"

    fs_args=(
      easy-search
      "\$pdb_query"
      "\$db_path"
      "\$out_tsv"
      "\$tmp_dir"
      -e "\$EVALUE_CUTOFF"
      -c "\$COV_CUTOFF"
      --cov-mode "\$COV_MODE"
      --max-seqs "\$MAX_SEQS"
      --threads "\$THREADS"
      --format-output "\$FORMAT_COLS"
    )
    if [ -n "\$SENSITIVITY" ]; then
      fs_args+=(-s "\$SENSITIVITY")
    fi

    echo "[INFO] Foldseek [$sample] -> db=$db_tag | query=$(basename "$pdb_query") | output=$(basename "$out_tsv")"
    "$FOLDSEEK_BIN" "${fs_args[@]}"

    rm -rf "\$tmp_dir
