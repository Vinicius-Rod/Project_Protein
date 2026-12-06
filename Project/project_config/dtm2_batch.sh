#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolver_project_root() {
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

PROJECT_ROOT="$(resolver_project_root)"

ARQUIVO_LISTA=""
ALVOS_CLI=()

while [[ $# -gt 0 ]]; do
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

INPUT_DIR="${PROT_ARCHIVES:-$PROJECT_ROOT/prot_archives}"
OUTPUT_ROOT="${DEEPTMHMM_ARCHIVES:-$PROJECT_ROOT/deeptmhmm_archives}"
LISTA_PADRAO="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

[[ "$INPUT_DIR" != /* ]] && INPUT_DIR="$PROJECT_ROOT/$INPUT_DIR"
[[ "$OUTPUT_ROOT" != /* ]] && OUTPUT_ROOT="$PROJECT_ROOT/$OUTPUT_ROOT"
[[ "$LISTA_PADRAO" != /* ]] && LISTA_PADRAO="$PROJECT_ROOT/$LISTA_PADRAO"

FILTRO_ATIVO=0
ALVOS_FILTRO=()

if [[ -n "$ARQUIVO_LISTA" ]]; then
  FILTRO_ATIVO=1
  if [[ "$ARQUIVO_LISTA" != /* ]]; then
    ARQUIVO_LISTA="$PROJECT_ROOT/$ARQUIVO_LISTA"
  fi
  if [[ -f "$ARQUIVO_LISTA" ]]; then
    mapfile -t ALVOS_FILTRO < <(
      python3 - "$ARQUIVO_LISTA" << 'EOF'
import re, sys
from pathlib import Path

texto = Path(sys.argv[1]).read_text(encoding="utf-8")
vistos = set()
for linha in texto.splitlines():
    limpa = linha.split("#", 1)[0].strip()
    if not limpa:
        continue
    for tok in re.split(r"[\s,;]+", limpa):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
    )
  fi
elif [[ ${#ALVOS_CLI[@]} -gt 0 ]]; then
  FILTRO_ATIVO=1
  mapfile -t ALVOS_FILTRO < <(
    python3 - "${ALVOS_CLI[@]}" << 'EOF'
import re, sys

vistos = set()
for arg in sys.argv[1:]:
    for tok in re.split(r"[\s,;]+", arg.strip()):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
  )
elif [[ -f "$LISTA_PADRAO" ]]; then
  FILTRO_ATIVO=1
  mapfile -t ALVOS_FILTRO < <(
    python3 - "$LISTA_PADRAO" << 'EOF'
import re, sys
from pathlib import Path

texto = Path(sys.argv[1]).read_text(encoding="utf-8")
vistos = set()
for linha in texto.splitlines():
    limpa = linha.split("#", 1)[0].strip()
    if not limpa:
        continue
    for tok in re.split(r"[\s,;]+", limpa):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
  )
fi

mkdir -p "$OUTPUT_ROOT"

shopt -s nullglob
candidatos_fasta=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*/*.fasta)
fasta_files=()

if [[ "$FILTRO_ATIVO" -eq 1 && ${#ALVOS_FILTRO[@]} -gt 0 ]]; then
  for fasta_path in "${candidatos_fasta[@]}"; do
    base_sem_ext="$(basename "${fasta_path%.fasta}")"
    base_upper="${base_sem_ext^^}"
    for alvo in "${ALVOS_FILTRO[@]}"; do
      if [[ "$base_upper" == "$alvo" || "$base_upper" == *"_${alvo}" || "$base_upper" == "${alvo}_"* ]]; then
        fasta_files+=("$fasta_path")
        break
      fi
    done
  done
else
  fasta_files=("${candidatos_fasta[@]}")
fi

if [[ ${#fasta_files[@]} -eq 0 ]]; then
  if [[ "$FILTRO_ATIVO" -eq 1 ]]; then
    echo "Nenhum arquivo .fasta correspondente aos alvos (${ALVOS_FILTRO[*]:-nenhum}) encontrado em: $INPUT_DIR" >&2
    exit 1
  else
    echo "Nenhum arquivo .fasta encontrado em: $INPUT_DIR"
    exit 0
  fi
fi

for fasta_path in "${fasta_files[@]}"; do
  filename="$(basename "$fasta_path")"
  sample_name="${filename%.fasta}"
  sample_out_dir="$OUTPUT_ROOT/$sample_name"

  mkdir -p "$sample_out_dir"
  echo "Processando: $filename -> $sample_out_dir"

  dtm2 "$fasta_path" "$sample_out_dir"

  for out_file in "$sample_out_dir"/*; do
    [ -e "$out_file" ] || continue
    out_name="$(basename "$out_file")"

    # Evita renomear duas vezes caso o arquivo já tenha o prefixo
    if [[ "$out_name" != "${sample_name}_"* ]]; then
      mv "$out_file" "$sample_out_dir/${sample_name}_${out_name}"
    fi
  done
done

echo "Concluído."
