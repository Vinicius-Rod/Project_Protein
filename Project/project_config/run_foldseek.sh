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
KEEP_DB=0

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
    --keep-db)
      KEEP_DB=1
      shift
      ;;
    *)
      ALVOS_CLI+=("$1")
      shift
      ;;
  esac
done

SELECT_DOMAIN_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"
FOLDSEEK_ARCHIVES="${FOLDSEEK_ARCHIVES:-$PROJECT_ROOT/foldseek_archives}"
LISTA_PADRAO="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

# Diretório do banco Swiss-Prot local (onde o script procura e onde será baixado se ausente/vazio)
SWISSPROT_DB_DIR="${FOLDSEEK_SWISSPROT_DB_DIR:-${SWISSPROT_DB_DIR:-$PROJECT_ROOT/foldseek_db/swissprot}}"
SWISSPROT_DB_NAME="${FOLDSEEK_SWISSPROT_DB_NAME:-swissprot}"
SWISSPROT_REMOTE_NAME="${FOLDSEEK_SWISSPROT_REMOTE_NAME:-Alphafold/Swiss-Prot}"
SWISSPROT_TMP_DIR="${FOLDSEEK_SWISSPROT_TMP_DIR:-${SWISSPROT_DB_DIR}_tmp}"
CLEANUP_SWISSPROT_DB="${FOLDSEEK_CLEANUP_SWISSPROT_DB:-1}"

case "$SELECT_DOMAIN_DIR" in /*) ;; *) SELECT_DOMAIN_DIR="$PROJECT_ROOT/$SELECT_DOMAIN_DIR" ;; esac
case "$FOLDSEEK_ARCHIVES" in /*) ;; *) FOLDSEEK_ARCHIVES="$PROJECT_ROOT/$FOLDSEEK_ARCHIVES" ;; esac
case "$LISTA_PADRAO" in /*) ;; *) LISTA_PADRAO="$PROJECT_ROOT/$LISTA_PADRAO" ;; esac
case "$SWISSPROT_DB_DIR" in /*) ;; *) SWISSPROT_DB_DIR="$PROJECT_ROOT/$SWISSPROT_DB_DIR" ;; esac
case "$SWISSPROT_TMP_DIR" in /*) ;; *) SWISSPROT_TMP_DIR="$PROJECT_ROOT/$SWISSPROT_TMP_DIR" ;; esac

OUT_SUFFIX="${FOLDSEEK_OUT_SUFFIX:-}"
THREADS="${FOLDSEEK_THREADS:-4}"
SENSITIVITY="${FOLDSEEK_SENSITIVITY:-9.5}"
EVALUE_CUTOFF="${FOLDSEEK_EVALUE:-1e-1}"
COV_FRACTION="${FOLDSEEK_COV:-0.0}"
COV_MODE="${FOLDSEEK_COV_MODE:-0}"
MAX_SEQS="${FOLDSEEK_MAX_SEQS:-2000}"
FORMAT_OUTPUT="${FOLDSEEK_FORMAT_OUTPUT:-query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,prob}"

if [ ! -d "$SELECT_DOMAIN_DIR" ]; then
  echo "[ERRO] Diretório select_domain não encontrado em: $SELECT_DOMAIN_DIR" >&2
  exit 1
fi

command -v foldseek >/dev/null 2>&1 || { echo "[ERRO] 'foldseek' não encontrado no PATH." >&2; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "[ERRO] 'python3' não encontrado." >&2; exit 1; }

dir_has_files() {
  local d="$1"
  [ -d "$d" ] && [ -n "$(ls -A "$d" 2>/dev/null)" ]
}

cleanup_swissprot_db() {
  if [ "$KEEP_DB" -eq 1 ] || [ "$CLEANUP_SWISSPROT_DB" != "1" ]; then
    echo "[INFO] Mantendo pasta do banco Swiss-Prot em: $SWISSPROT_DB_DIR"
    return 0
  fi

  if [ -d "$SWISSPROT_TMP_DIR" ]; then
    rm -rf "$SWISSPROT_TMP_DIR"
  fi

  if [ -d "$SWISSPROT_DB_DIR" ]; then
    echo "[INFO] Removendo pasta do banco Swiss-Prot para poupar espaço: $SWISSPROT_DB_DIR"
    rm -rf "$SWISSPROT_DB_DIR"
  fi
}

trap cleanup_swissprot_db EXIT

ensure_swissprot_db() {
  local db_prefix="$SWISSPROT_DB_DIR/$SWISSPROT_DB_NAME"

  if dir_has_files "$SWISSPROT_DB_DIR" && compgen -G "${db_prefix}*" >/dev/null 2>&1; then
    echo "[INFO] Banco Swiss-Prot já existe e não está vazio em: $SWISSPROT_DB_DIR"
    return 0
  fi

  echo "[INFO] Pasta do banco Swiss-Prot ausente ou vazia. Baixando (${SWISSPROT_REMOTE_NAME}) para: $SWISSPROT_DB_DIR"
  mkdir -p "$SWISSPROT_DB_DIR" "$SWISSPROT_TMP_DIR"
  foldseek databases "$SWISSPROT_REMOTE_NAME" "$db_prefix" "$SWISSPROT_TMP_DIR" --threads "$THREADS"
  rm -rf "$SWISSPROT_TMP_DIR"

  if ! dir_has_files "$SWISSPROT_DB_DIR"; then
    echo "[ERRO] Falha ao baixar/preparar o banco Swiss-Prot em: $SWISSPROT_DB_DIR" >&2
    return 1
  fi
}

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

# Garante que o banco Swiss-Prot esteja disponível antes de iniciar as buscas
ensure_swissprot_db
SWISSPROT_DB_PATH="$SWISSPROT_DB_DIR/$SWISSPROT_DB_NAME"

clean_target_column() {
  local tsv_path="$1"
  [ -f "$tsv_path" ] || return 0
  python3 - "$tsv_path" << 'EOF'
import sys

path = sys.argv[1]
with open(path, "r", encoding="utf-8") as fh:
    lines = fh.readlines()

cleaned = []
for line in lines:
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) >= 2 and parts[1]:
        parts[1] = parts[1].strip().split()[0]
        cleaned.append("\t".join(parts))

with open(path, "w", encoding="utf-8") as fh:
    if cleaned:
        fh.write("\n".join(cleaned) + "\n")
EOF
}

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

  if [ -n "$OUT_SUFFIX" ]; then
    out_tsv="$out_dir/${amostra}_foldseek_swissprot_${OUT_SUFFIX}.tsv"
    params_file="$out_dir/.foldseek_params_swissprot_${OUT_SUFFIX}.txt"
  else
    out_tsv="$out_dir/${amostra}_foldseek_swissprot.tsv"
    params_file="$out_dir/.foldseek_params_swissprot.txt"
  fi

  tmp_work_dir="$(mktemp -d "${out_dir}/.tmp_foldseek_XXXXXX")"

  {
    echo "mode=local_swissprot"
    echo "database=$SWISSPROT_DB_PATH"
    echo "-s ${SENSITIVITY}"
    echo "-e ${EVALUE_CUTOFF}"
    echo "-c ${COV_FRACTION}"
    echo "--cov-mode ${COV_MODE}"
    echo "--max-seqs ${MAX_SEQS}"
    echo "--threads ${THREADS}"
    echo "format_output=${FORMAT_OUTPUT}"
  } > "$params_file"

  echo "[INFO] Foldseek local [$amostra] -> banco=$SWISSPROT_DB_PATH | query=$(basename "$pdb_query") | saida=$(basename "$out_tsv")"

  foldseek easy-search \
    "$pdb_query" \
    "$SWISSPROT_DB_PATH" \
    "$out_tsv" \
    "$tmp_work_dir" \
    -s "$SENSITIVITY" \
    -e "$EVALUE_CUTOFF" \
    -c "$COV_FRACTION" \
    --cov-mode "$COV_MODE" \
    --max-seqs "$MAX_SEQS" \
    --threads "$THREADS" \
    --format-output "$FORMAT_OUTPUT"

  clean_target_column "$out_tsv"
  rm -rf "$tmp_work_dir"

  echo "[OK] Salvo: $out_tsv ($(wc -l < "$out_tsv") linhas)"
done
Se o caminho onde o seu projeto procura o banco local tiver outro nome de pasta (por exemplo, `foldseek_dbs/swissprot` ou similar), basta passar `FOLDSEEK_SWISSPROT_DB_DIR=...` ao rodar. Quer ajustar algum caminho padrão antes de executar?
