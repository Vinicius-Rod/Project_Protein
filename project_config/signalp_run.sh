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

PASTA_FASTA="${PROT_ARCHIVES:-$PROJECT_ROOT/prot_archives}"
BASE_SAIDA="${SIGNALP_OUTPUT:-$PROJECT_ROOT/signalp_archives/signalp6_output}"
LISTA_PADRAO="${PROTEINS_LIST_FILE:-$PROJECT_ROOT/project_config/proteins_list.txt}"

[[ "$PASTA_FASTA" != /* ]] && PASTA_FASTA="$PROJECT_ROOT/$PASTA_FASTA"
[[ "$BASE_SAIDA" != /* ]] && BASE_SAIDA="$PROJECT_ROOT/$BASE_SAIDA"
[[ "$LISTA_PADRAO" != /* ]] && LISTA_PADRAO="$PROJECT_ROOT/$LISTA_PADRAO"

# Resolve lista de alvos (se --arquivo ou argumentos forem passados, filtra estritamente por eles)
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

SIGNALP_BIN="${SIGNALP_BIN:-$HOME/miniconda3/envs/signalp6/bin/signalp6}"

# Usa signalp6 do PATH se o binário do ambiente não existir no caminho padrão
if [[ ! -x "$SIGNALP_BIN" ]]; then
  SIGNALP_BIN="signalp6"
fi

shopt -s nullglob
candidatos_fasta=("$PASTA_FASTA"/*.fasta "$PASTA_FASTA"/*/*.fasta)
arquivos_fasta=()

if [[ "$FILTRO_ATIVO" -eq 1 && ${#ALVOS_FILTRO[@]} -gt 0 ]]; then
  for fasta in "${candidatos_fasta[@]}"; do
    base_sem_ext="$(basename "${fasta%.fasta}")"
    base_upper="${base_sem_ext^^}"
    for alvo in "${ALVOS_FILTRO[@]}"; do
      if [[ "$base_upper" == "$alvo" || "$base_upper" == *"_${alvo}" || "$base_upper" == "${alvo}_"* ]]; then
        arquivos_fasta+=("$fasta")
        break
      fi
    done
  done
else
  arquivos_fasta=("${candidatos_fasta[@]}")
fi

if [[ ${#arquivos_fasta[@]} -eq 0 ]]; then
  if [[ "$FILTRO_ATIVO" -eq 1 ]]; then
    echo "Nenhum arquivo .fasta correspondente aos alvos (${ALVOS_FILTRO[*]:-nenhum}) encontrado em: $PASTA_FASTA" >&2
  else
    echo "Nenhum arquivo .fasta encontrado em: $PASTA_FASTA" >&2
  fi
  exit 1
fi

for fasta in "${arquivos_fasta[@]}"; do
  nome_arquivo="$(basename "$fasta")"
  prot="${nome_arquivo%.fasta}"

  pasta_prot="$BASE_SAIDA/$prot"
  pasta_temp="$pasta_prot/.tmp_signalp"

  rm -rf "$pasta_temp"
  mkdir -p "$pasta_prot" "$pasta_temp"

  echo "=== Processando $prot ($nome_arquivo) ==="
  "$SIGNALP_BIN" \
    --fastafile "$fasta" \
    --output_dir "$pasta_temp" \
    --organism other \
    --format txt \
    --mode fast

  # Move e renomeia todos os arquivos e subpastas gerados adicionando "<prot>_" na frente
  for item in "$pasta_temp"/* "$pasta_temp"/.*; do
    base_item="$(basename "$item")"
    if [[ "$base_item" == "." || "$base_item" == ".." || ! -e "$item" ]]; then
      continue
    fi

    if [[ "$base_item" == "${prot}_"* ]]; then
      novo_nome="$base_item"
    else
      novo_nome="${prot}_${base_item}"
    fi

    mv "$item" "$pasta_prot/$novo_nome"
  done

  rmdir "$pasta_temp"
  echo "Resultados salvos em: $pasta_prot"
done
