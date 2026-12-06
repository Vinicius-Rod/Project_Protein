#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# RUN PIPELINE (1/6 a 6/6)
# 1. Download PDB e FASTA
# 2. SignalP 6.0
# 3. DeepTMHMM (dtm2_batch.sh)
# 4. Recorte de domínio extracelular com PyMOL (select_domain.sh)
# 5. Busca estrutural em lote com Foldseek (run_foldseek.sh)
# 6. Anotação dos resultados Swiss-Prot em results/ (annotate_all_swissprot.py)
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

PATH_CONFIG_SH="${PATH_CONFIG_SH:-}"
if [[ -z "$PATH_CONFIG_SH" ]]; then
  for candidato_cfg in \
    "$PROJECT_ROOT/project_config/path_config.sh" \
    "$SCRIPT_DIR/path_config.sh"; do
    if [[ -f "$candidato_cfg" ]]; then
      PATH_CONFIG_SH="$candidato_cfg"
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

coletar_proteinas_recentes() {
  local inicio_epoch="$1"
  shift
  local -a pastas_alvo=("$@")

  python3 - "$inicio_epoch" "${pastas_alvo[@]}" << 'EOF'
from pathlib import Path
import sys

inicio = float(sys.argv[1])
pastas = [Path(p) for p in sys.argv[2:]]
encontradas = []
vistas = set()

for base in pastas:
    if not base.exists():
        continue
    for sub in sorted(base.iterdir()):
        if not sub.is_dir():
            continue
        nome = sub.name
        if nome.startswith(("tmp_", "afdb_", "pdb_")) or nome == "signalp6_output":
            continue
        recente = False
        try:
            if sub.stat().st_mtime >= inicio:
                recente = True
        except OSError:
            pass
        if not recente:
            for arq in sub.rglob("*"):
                try:
                    if arq.is_file() and arq.stat().st_mtime >= inicio:
                        recente = True
                        break
                except OSError:
                    continue
        if recente and nome not in vistas:
            vistas.add(nome)
            encontradas.append(nome)

for p in encontradas:
    print(p)
EOF
}

anexar_etapa_proteina() {
  local proteina="$1"
  local titulo_etapa="$2"
  local inicio_epoch="$3"
  shift 3
  local -a pastas_alvo=("$@")
  local log_prot="$LOG_DIR/${proteina}.txt"

  {
    echo "$titulo_etapa"
    local achou=0
    local dir_base
    for dir_base in "${pastas_alvo[@]}"; do
      if [[ -d "$dir_base" ]]; then
        while IFS= read -r -d '' arquivo; do
          echo "- $arquivo"
          achou=1
        done < <(
          find "$dir_base" -type f -newermt "@$inicio_epoch" \
            -path "*/${proteina}/*" \
            -print0 2>/dev/null | sort -z
        )
      fi
    done
    if [[ "$achou" -eq 0 ]]; then
      echo "- (nenhum arquivo novo criado)"
    fi
    echo ""
  } >> "$log_prot"
}

anexar_resumo_topologia_proteina() {
  local proteina="$1"
  local log_prot="$LOG_DIR/${proteina}.txt"

  python3 - "$BASE_PROJECT" "$proteina" >> "$log_prot" << 'EOF'
import json
from pathlib import Path
import re
import sys

project_root = Path(sys.argv[1])
proteina = sys.argv[2]

pdb_candidatos = sorted((project_root / "prot_archives" / proteina).glob("*.pdb"))
sp_candidatos = sorted((project_root / "signalp_archives" / "signalp6_output" / proteina).glob("*prediction_results.txt"))
dtm_candidatos = sorted((project_root / "deeptmhmm_archives" / proteina).glob("*TMRs.gff3"))
info_candidatos = sorted((project_root / "select_domain" / proteina).glob("*_extracellular_info.json"))

pdb_in = pdb_candidatos[0] if pdb_candidatos else None
sp_txt = sp_candidatos[0] if sp_candidatos else None
dtm_gff = dtm_candidatos[0] if dtm_candidatos else None
info_json = info_candidatos[0] if info_candidatos else None

sp_pred = "N/A"
sp_cs = "N/A"
sp_mature = "N/A"
if sp_txt and sp_txt.exists():
    for linha in sp_txt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not linha.strip() or linha.startswith("#"):
            continue
        cols = linha.split("\t")
        if len(cols) >= 2:
            sp_pred = cols[1].strip()
        m = re.search(r"CS pos:\s*(\d+)\s*-\s*(\d+)", linha)
        if m:
            sp_cs = f"{m.group(1)}-{m.group(2)}"
            sp_mature = m.group(2)
        break

dtm_signal = None
dtm_ec = []
if dtm_gff and dtm_gff.exists():
    for linha in dtm_gff.read_text(encoding="utf-8", errors="ignore").splitlines():
        linha = linha.strip()
        if not linha or linha.startswith("#") or linha.startswith("//"):
            continue
        cols = linha.split("\t")
        if len(cols) >= 5:
            feat = cols[2].strip().lower()
            s = int(cols[3].strip())
            e = int(cols[4].strip())
            if feat == "signal":
                dtm_signal = (s, e)
            elif feat == "extracellular":
                dtm_ec.append((s, e))

intervalo_str = "N/A"
if info_json and info_json.exists():
    try:
        data = json.loads(info_json.read_text(encoding="utf-8"))
        iv = data.get("intervalo_extracelular") or {}
        if iv.get("inicio") is not None and iv.get("fim") is not None:
            intervalo_str = f"{iv['inicio']}-{iv['fim']}"
    except Exception:
        pass

if intervalo_str == "N/A" and dtm_ec:
    ec_s, ec_e = max(dtm_ec, key=lambda r: r[1] - r[0])
    ini = ec_s
    if sp_pred.upper() == "SP" and sp_mature.isdigit():
        ini = max(ec_s, int(sp_mature))
    intervalo_str = f"{ini}-{ec_e}"

print(f"=== {proteina} ===")
print(f"  PDB entrada: {pdb_in if pdb_in else 'N/A'}")
print(f"  SignalP txt: {sp_txt if sp_txt else 'N/A'}")
print(f"  DeepTMHMM:   {dtm_gff if dtm_gff else 'N/A'}")
print(f"  SignalP:     {sp_pred} | CS: {sp_cs} (madura: {sp_mature})")
print(f"  DeepTMHMM:   signal={dtm_signal} | extracellular={dtm_ec}")
print(f"  Intervalo extracelular recortado: {intervalo_str}")
EOF
}

registrar_etapa_todas() {
  local titulo_etapa="$1"
  local inicio_epoch="$2"
  shift 2
  local -a pastas_alvo=("$@")

  mapfile -t prots < <(coletar_proteinas_recentes "$inicio_epoch" "${pastas_alvo[@]}")
  for prot in "${prots[@]}"; do
    anexar_etapa_proteina "$prot" "$titulo_etapa" "$inicio_epoch" "${pastas_alvo[@]}"
  done
}

SIGNALP_ENV_BIN="${SIGNALP_ENV_BIN:-$HOME/miniconda3/envs/signalp6/bin}"
DTM2_ENV_BIN="${DTM2_ENV_BIN:-$HOME/miniconda3/envs/dtm2_env/bin}"

export SIGNALP_BIN="${SIGNALP_BIN:-$SIGNALP_ENV_BIN/signalp6}"
export DTM2_BIN="${DTM2_BIN:-$DTM2_ENV_BIN/dtm2}"
export DTM2_ENV_BIN

for bin_dir in "$DTM2_ENV_BIN" "$SIGNALP_ENV_BIN"; do
  if [[ -d "$bin_dir" ]]; then
    export PATH="$bin_dir:$PATH"
  fi
done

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
    echo "Erro: script não encontrado em $script" >&2
    exit 1
  fi
done

INICIO_PIPELINE=$(date +%s)

echo "=== [1/6] Baixando arquivos PDB e FASTA ==="
t1=$(date +%s)
python3 "$DOWNLOAD_PY" "$@"
registrar_etapa_todas "[1/6] Download PDB e FASTA" "$t1" "$PROT_ARCHIVES"

echo ""
echo "=== [2/6] Executando SignalP 6.0 ==="
t2=$(date +%s)
bash "$SIGNALP_SH" "$@"
registrar_etapa_todas "[2/6] SignalP 6.0" "$t2" "$SIGNALP_OUTPUT"

echo ""
echo "=== [3/6] Executando DeepTMHMM (dtm2_batch.sh) ==="
t3=$(date +%s)
bash "$DTM2_SH" "$@"
registrar_etapa_todas "[3/6] DeepTMHMM" "$t3" "$DEEPTMHMM_ARCHIVES"

echo ""
echo "=== [4/6] Recortando domínio extracelular com PyMOL (select_domain.sh) ==="
t4=$(date +%s)
bash "$SELECT_DOMAIN_SH" "$@"
registrar_etapa_todas "[4/6] Recorte de domínio extracelular (PyMOL)" "$t4" "$SELECT_DOMAIN_DIR"

echo ""
echo "=== [5/6] Executando busca estrutural com Foldseek (run_foldseek.sh) ==="
t5=$(date +%s)
bash "$FOLDSEEK_SH" "$@"
registrar_etapa_todas "[5/6] Foldseek" "$t5" "$FOLDSEEK_ARCHIVES" "$RESULTS_DIR"

echo ""
echo "=== [6/6] Anotando resultados Swiss-Prot em results/ (annotate_all_swissprot.py) ==="
t6=$(date +%s)
python3 "$ANNOTATE_SWISSPROT_PY" "$@"
registrar_etapa_todas "[6/6] Anotação Swiss-Prot" "$t6" "$RESULTS_DIR"

mapfile -t PROTEINAS_PROCESSADAS < <(
  coletar_proteinas_recentes "$INICIO_PIPELINE" \
    "$PROT_ARCHIVES" \
    "$SIGNALP_OUTPUT" \
    "$DEEPTMHMM_ARCHIVES" \
    "$SELECT_DOMAIN_DIR" \
    "$FOLDSEEK_ARCHIVES" \
    "$RESULTS_DIR"
)

for prot in "${PROTEINAS_PROCESSADAS[@]}"; do
  : > "$LOG_DIR/${prot}.txt"
done

for prot in "${PROTEINAS_PROCESSADAS[@]}"; do
  anexar_etapa_proteina "$prot" "[1/6] Download PDB e FASTA" "$INICIO_PIPELINE" "$PROT_ARCHIVES"
  anexar_etapa_proteina "$prot" "[2/6] SignalP 6.0" "$INICIO_PIPELINE" "$SIGNALP_OUTPUT"
  anexar_etapa_proteina "$prot" "[3/6] DeepTMHMM" "$INICIO_PIPELINE" "$DEEPTMHMM_ARCHIVES"
  anexar_etapa_proteina "$prot" "[4/6] Recorte de domínio extracelular (PyMOL)" "$INICIO_PIPELINE" "$SELECT_DOMAIN_DIR"
  anexar_etapa_proteina "$prot" "[5/6] Foldseek" "$INICIO_PIPELINE" "$FOLDSEEK_ARCHIVES"
  anexar_etapa_proteina "$prot" "[6/6] Anotação Swiss-Prot" "$INICIO_PIPELINE" "$RESULTS_DIR"
  anexar_resumo_topologia_proteina "$prot"
done

echo ""
echo "Pipeline concluído com sucesso (etapas 1/6 a 6/6)."
echo "Logs (.txt) salvos em: $LOG_DIR"
