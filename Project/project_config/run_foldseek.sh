#!/usr/bin/env bash
set -Eeuo pipefail

export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolver_project_root() {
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

PROJECT_ROOT="$(resolver_project_root)"

ARQUIVO_LISTA=""
ALVOS_CLI=()

while [ "$#" -gt 0 ]; do
  case "$1" in
    --arquivo)
      ARQUIVO_LISTA="${2:-}"
      shift 2
      ;;
    --arquivo=*)
      ARQUIVO_LISTA="${1#*=}"
      shift
      ;;
    *)
      ALVOS_CLI+=("$1")
      shift
      ;;
  esac
done

if [ -z "${FOLDSEEK_BIN:-}" ]; then
  if [ -x "$HOME/foldseek/bin/foldseek" ]; then
    FOLDSEEK_BIN="$HOME/foldseek/bin/foldseek"
  elif command -v foldseek >/dev/null 2>&1; then
    FOLDSEEK_BIN="$(command -v foldseek)"
  else
    for candidate in \
      "$HOME/miniconda3/envs"/*/bin/foldseek \
      "$HOME/miniconda3/bin/foldseek" \
      /usr/local/bin/foldseek \
      /usr/bin/foldseek; do
      if [ -x "$candidate" ]; then
        FOLDSEEK_BIN="$candidate"
        break
      fi
    done
  fi
fi

FOLDSEEK_BIN="${FOLDSEEK_BIN:-$HOME/foldseek/bin/foldseek}"
SELECT_DOMAIN_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"
FOLDSEEK_ARCHIVES="${FOLDSEEK_ARCHIVES:-$PROJECT_ROOT/foldseek_archives}"
LISTA_PADRAO="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

case "$SELECT_DOMAIN_DIR" in /*) ;; *) SELECT_DOMAIN_DIR="$PROJECT_ROOT/$SELECT_DOMAIN_DIR" ;; esac
case "$FOLDSEEK_ARCHIVES" in /*) ;; *) FOLDSEEK_ARCHIVES="$PROJECT_ROOT/$FOLDSEEK_ARCHIVES" ;; esac
case "$LISTA_PADRAO" in /*) ;; *) LISTA_PADRAO="$PROJECT_ROOT/$LISTA_PADRAO" ;; esac

SWISSPROT_DB="${FOLDSEEK_SWISSPROT_DB:-$FOLDSEEK_ARCHIVES/afdb_swissprot_db/afdb_swissprot}"
PDB_DB="${FOLDSEEK_PDB_DB:-$FOLDSEEK_ARCHIVES/pdb_db/pdb}"

EVALUE_CUTOFF="${FOLDSEEK_EVALUE:-1e-1}"
COV_CUTOFF="${FOLDSEEK_COV:-0.0}"
COV_MODE="${FOLDSEEK_COV_MODE:-0}"
MAX_SEQS="${FOLDSEEK_MAX_SEQS:-2000}"
THREADS="${FOLDSEEK_THREADS:-4}"
SENSITIVITY="${FOLDSEEK_SENSITIVITY:-9.5}"
OUT_SUFFIX="${FOLDSEEK_OUT_SUFFIX:-}"

FORMAT_COLS="query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,prob"

if [ ! -x "$FOLDSEEK_BIN" ]; then
  echo "[ERRO] Binário do Foldseek não encontrado em: $FOLDSEEK_BIN" >&2
  exit 1
fi

if [ ! -d "$SELECT_DOMAIN_DIR" ]; then
  echo "[ERRO] Diretório select_domain não encontrado em: $SELECT_DOMAIN_DIR" >&2
  exit 1
fi

DATABASES=()
if [ -f "${SWISSPROT_DB}.dbtype" ] || [ -f "${SWISSPROT_DB}" ]; then
  DATABASES+=("swissprot:${SWISSPROT_DB}")
fi
if [ -f "${PDB_DB}.dbtype" ] || [ -f "${PDB_DB}" ]; then
  DATABASES+=("pdb:${PDB_DB}")
fi

if [ "${#DATABASES[@]}" -eq 0 ]; then
  echo "[ERRO] Nenhum banco Foldseek válido encontrado em $FOLDSEEK_ARCHIVES" >&2
  exit 1
fi

FILTRO_ATIVO=0
ALVOS_FILTRO=()
FONTE_ALVOS=""

if [ -n "$ARQUIVO_LISTA" ]; then
  FILTRO_ATIVO=1
  case "$ARQUIVO_LISTA" in /*) ;; *) ARQUIVO_LISTA="$PROJECT_ROOT/$ARQUIVO_LISTA" ;; esac
  if [ -f "$ARQUIVO_LISTA" ]; then
    FONTE_ALVOS="$(cat "$ARQUIVO_LISTA")"
  fi
elif [ "${#ALVOS_CLI[@]}" -gt 0 ]; then
  FILTRO_ATIVO=1
  FONTE_ALVOS="$(printf '%s\n' "${ALVOS_CLI[@]}")"
elif [ -f "$LISTA_PADRAO" ]; then
  FILTRO_ATIVO=1
  FONTE_ALVOS="$(cat "$LISTA_PADRAO")"
fi

if [ -n "$FONTE_ALVOS" ]; then
  TOKENS_LIMPOS="$(FOLDSEEK_RAW_ALVOS="$FONTE_ALVOS" python3 - << 'EOF'
import os, re

raw = os.environ.get("FOLDSEEK_RAW_ALVOS", "")
vistos = set()
for linha in raw.splitlines():
    limpa = linha.split("#", 1)[0].strip()
    if not limpa:
        continue
    for tok in re.split(r"[\s,;]+", limpa):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
)"
  while IFS= read -r token; do
    if [ -n "$token" ]; then
      ALVOS_FILTRO+=("$token")
    fi
  done <<< "$TOKENS_LIMPOS"
fi

shopt -s nullglob
candidatos_dirs=("$SELECT_DOMAIN_DIR"/*)
AMOSTRAS=()

if [ "$FILTRO_ATIVO" -eq 1 ] && [ "${#ALVOS_FILTRO[@]}" -gt 0 ]; then
  for d in "${candidatos_dirs[@]}"; do
    [ -d "$d" ] || continue
    nome_pasta="$(basename "$d")"
    nome_upper="${nome_pasta^^}"
    for alvo in "${ALVOS_FILTRO[@]}"; do
      if [[ "$nome_upper" == "$alvo" || "$nome_upper" == *"_${alvo}" || "$nome_upper" == "${alvo}_"* ]]; then
        AMOSTRAS+=("$nome_pasta")
        break
      fi
    done
  done
else
  for d in "${candidatos_dirs[@]}"; do
    [ -d "$d" ] && AMOSTRAS+=("$(basename "$d")")
  done
fi

if [ "${#AMOSTRAS[@]}" -eq 0 ]; then
  if [ "$FILTRO_ATIVO" -eq 1 ]; then
    echo "[AVISO] Nenhuma amostra correspondente aos alvos (${ALVOS_FILTRO[*]:-nenhum}) encontrada em $SELECT_DOMAIN_DIR"
  else
    echo "[AVISO] Nenhuma amostra encontrada em $SELECT_DOMAIN_DIR"
  fi
  exit 0
fi

mkdir -p "$FOLDSEEK_ARCHIVES"

for amostra in "${AMOSTRAS[@]}"; do
  sample_dom_dir="$SELECT_DOMAIN_DIR/$amostra"
  pdb_query="$(find "$sample_dom_dir" -maxdepth 1 -type f -name "${amostra}_extracellular_*.pdb" | sort | head -n 1)"

  if [ -z "${pdb_query:-}" ] || [ ! -f "$pdb_query" ]; then
    echo "[AVISO] Nenhum PDB extracelular encontrado para $amostra em $sample_dom_dir; pulando."
    continue
  fi

  out_dir="$FOLDSEEK_ARCHIVES/$amostra"
  mkdir -p "$out_dir"
  rm -f "$out_dir"/.foldseek_params*.txt

  for db_entry in "${DATABASES[@]}"; do
    db_tag="${db_entry%%:*}"
    db_path="${db_entry#*:}"
    if [ -n "$OUT_SUFFIX" ]; then
      tmp_dir="$out_dir/tmp_${db_tag}_${OUT_SUFFIX}"
      out_tsv="$out_dir/${amostra}_foldseek_${db_tag}_${OUT_SUFFIX}.tsv"
      params_file="$out_dir/.foldseek_params_${db_tag}_${OUT_SUFFIX}.txt"
    else
      tmp_dir="$out_dir/tmp_${db_tag}"
      out_tsv="$out_dir/${amostra}_foldseek_${db_tag}.tsv"
      params_file="$out_dir/.foldseek_params_${db_tag}.txt"
    fi

    rm -rf "$tmp_dir"

    run_params=(
      -e "$EVALUE_CUTOFF"
      -c "$COV_CUTOFF"
      --cov-mode "$COV_MODE"
      --max-seqs "$MAX_SEQS"
      --threads "$THREADS"
      --format-output "$FORMAT_COLS"
    )
    if [ -n "$SENSITIVITY" ]; then
      run_params+=(-s "$SENSITIVITY")
    fi

    {
      echo "-e ${EVALUE_CUTOFF}"
      echo "-c ${COV_CUTOFF}"
      echo "--cov-mode ${COV_MODE}"
      echo "--max-seqs ${MAX_SEQS}"
      echo "--threads ${THREADS}"
      echo "--format-output ${FORMAT_COLS}"
      if [ -n "$SENSITIVITY" ]; then
        echo "-s ${SENSITIVITY}"
      fi
    } > "$params_file"

    fs_args=(
      easy-search
      "$pdb_query"
      "$db_path"
      "$out_tsv"
      "$tmp_dir"
      "${run_params[@]}"
    )

    echo "[INFO] Foldseek [$amostra] -> banco=$db_tag | query=$(basename "$pdb_query") | saida=$(basename "$out_tsv")"
    "$FOLDSEEK_BIN" "${fs_args[@]}"

    rm -rf "$tmp_dir"
    echo "[OK] Salvo: $out_tsv ($(wc -l < "$out_tsv") linhas)"
  done
done