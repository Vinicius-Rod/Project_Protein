
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# SELECT DOMAIN
# Recorte de regioes extracelulares com PyMOL
# Resultados preservados para utilizacao pelo Foldseek.
# ============================================================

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

OUTPUT_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"

case "$OUTPUT_DIR" in
  /*) ;;
  *) OUTPUT_DIR="$PROJECT_ROOT/$OUTPUT_DIR" ;;
esac

export BASE_PROJECT="${BASE_PROJECT:-$PROJECT_ROOT}"
export PROJECT_CONFIG="${PROJECT_CONFIG:-$BASE_PROJECT/project_config}"
export PROT_ARCHIVES="${PROT_ARCHIVES:-$BASE_PROJECT/prot_archives}"
export SIGNALP_ARCHIVES="${SIGNALP_ARCHIVES:-$BASE_PROJECT/signalp_archives}"
export SIGNALP_OUTPUT="${SIGNALP_OUTPUT:-$SIGNALP_ARCHIVES/signalp6_output}"
export DEEPTMHMM_ARCHIVES="${DEEPTMHMM_ARCHIVES:-$BASE_PROJECT/deeptmhmm_archives}"
export SELECT_DOMAIN_DIR="$OUTPUT_DIR"
export PROTEINS_LIST_FILE="${PROTEINS_LIST_FILE:-$PROJECT_CONFIG/proteins_list.txt}"
export SELECT_DOMAIN_TOLERANCIA="${SELECT_DOMAIN_TOLERANCIA:-2}"

# ============================================================
# LOCALIZAR PYMOL
# ============================================================

PYMOL_BIN="${PYMOL_BIN:-}"

if [ -z "$PYMOL_BIN" ]; then
  if command -v pymol >/dev/null 2>&1; then
    PYMOL_BIN="$(command -v pymol)"
  else
    for candidate in \
      "$HOME/pymol/pymol" \
      "$HOME/miniconda3/envs"/*/bin/pymol \
      "$HOME/miniconda3/bin/pymol"; do

      if [ -x "$candidate" ]; then
        PYMOL_BIN="$candidate"
        break
      fi
    done
  fi
fi

if [ -z "$PYMOL_BIN" ] || [ ! -x "$PYMOL_BIN" ]; then
  echo "[ERRO] PyMOL nao encontrado." >&2
  exit 1
fi

export PATH="$(dirname "$PYMOL_BIN"):$PATH"

# ============================================================
# ARGUMENTOS
# ============================================================

SELECT_DOMAIN_ARGS=""

if [ "$#" -gt 0 ]; then
  SELECT_DOMAIN_ARGS="$(printf '%s\n' "$@")"
fi

export SELECT_DOMAIN_ARGS

# ============================================================
# CRIAR DIRETORIO DE SAIDA
# ============================================================

mkdir -p "$OUTPUT_DIR"

echo
echo "============================================================"
echo "                 SELECT DOMAIN"
echo "============================================================"
echo "[INFO] Projeto: $PROJECT_ROOT"
echo "[INFO] Configuracao: ambiente / path_config.sh"
echo "[INFO] PyMOL: $PYMOL_BIN"
echo "[INFO] Tolerancia: $SELECT_DOMAIN_TOLERANCIA"
echo "============================================================"
echo

# ============================================================
# ARQUIVOS TEMPORARIOS
# ============================================================

TMP_RUN="$(mktemp "${TMPDIR:-/tmp}/select_domain_XXXXXX.py")"
STATUS_FILE="$(mktemp "${TMPDIR:-/tmp}/select_domain_status_XXXXXX")"

echo "1" > "$STATUS_FILE"

# ============================================================
# LIMPEZA AUTOMATICA
# Preserva OUTPUT_DIR para o Foldseek.
# ============================================================

limpar_temporarios() {
  echo
  echo "[INFO] Removendo arquivos temporarios..."

  rm -f -- "$TMP_RUN" "$STATUS_FILE"

  # Remove caches Python nos locais indicados.
  rm -rf -- "$SCRIPT_DIR/__pycache__"
  rm -rf -- "$PROJECT_ROOT/__pycache__"

  echo "[INFO] Arquivos temporarios removidos."
  echo "[INFO] Resultados preservados em: $OUTPUT_DIR"
}

trap 'limpar_temporarios' EXIT

# ============================================================
# SCRIPT PYTHON / PYMOL
# ============================================================

cat << 'PYTHON' > "$TMP_RUN"

import json
import os
from pathlib import Path
import re
import sys
import traceback

sys.dont_write_bytecode = True

from pymol import cmd

project_root = Path(os.environ["BASE_PROJECT"]).resolve()
prot_dir = Path(os.environ["PROT_ARCHIVES"]).resolve()
sp_dir = Path(os.environ["SIGNALP_OUTPUT"]).resolve()
dtm_dir = Path(os.environ["DEEPTMHMM_ARCHIVES"]).resolve()
out_dir = Path(os.environ["SELECT_DOMAIN_DIR"]).resolve()
lista_padrao = Path(os.environ["PROTEINS_LIST_FILE"]).resolve()
tolerancia = int(os.environ.get("SELECT_DOMAIN_TOLERANCIA", "2"))
status_file = Path(os.environ["SELECT_DOMAIN_STATUS_FILE"])


def parse_tokens(texto: str) -> list[str]:
    tokens = []
    vistos = set()

    for linha in texto.splitlines():
        limpa = linha.split("#", 1)[0].strip()

        if not limpa:
            continue

        for tok in re.split(r"[\s,;]+", limpa):
            t = tok.strip().upper()

            if t and t not in vistos:
                vistos.add(t)
                tokens.append(t)

    return tokens


def resolver_filtros() -> tuple[bool, list[str]]:
    raw_args = os.environ.get("SELECT_DOMAIN_ARGS", "")
    itens = [ln.strip() for ln in raw_args.splitlines() if ln.strip()]

    arquivo_lista = ""
    posicionais = []
    i = 0

    while i < len(itens):
        if itens[i] == "--arquivo" and i + 1 < len(itens):
            arquivo_lista = itens[i + 1]
            i += 2

        elif itens[i].startswith("--arquivo="):
            arquivo_lista = itens[i].split("=", 1)[1]
            i += 1

        else:
            posicionais.append(itens[i])
            i += 1

    if arquivo_lista:
        p = Path(arquivo_lista).expanduser()

        if not p.is_absolute():
            p = (project_root / p).resolve()

        return True, parse_tokens(
            p.read_text(encoding="utf-8")
        ) if p.is_file() else []

    if posicionais:
        return True, parse_tokens("\n".join(posicionais))

    if lista_padrao.is_file():
        return True, parse_tokens(
            lista_padrao.read_text(encoding="utf-8")
        )

    return False, []


def bate_alvo(nome_pasta: str, filtros: list[str]) -> bool:
    up = nome_pasta.upper()

    return any(
        up == f or
        up.startswith(f + "_") or
        up.endswith("_" + f)
        for f in filtros
    )


def achar_arquivo(pasta: Path, padroes: list[str]) -> Path | None:
    if not pasta.is_dir():
        return None

    for pat in padroes:
        achados = sorted(pasta.glob(pat))

        if achados:
            return achados[0]

    return None


def ler_signalp(arq: Path | None) -> dict:
    res = {
        "prediction": None,
        "cs_left": None,
        "cs_right": None,
        "mature_start": None
    }

    if not arq or not arq.is_file():
        return res

    for linha in arq.read_text(
        encoding="utf-8",
        errors="ignore"
    ).splitlines():

        if not linha.strip() or linha.startswith("#"):
            continue

        cols = linha.split("\t")

        if len(cols) >= 2:
            res["prediction"] = cols[1].strip()

        m = re.search(
            r"CS pos:\s*(\d+)\s*-\s*(\d+)",
            linha
        )

        if m:
            res["cs_left"] = int(m.group(1))
            res["cs_right"] = int(m.group(2))
            res["mature_start"] = int(m.group(2))

        break

    return res


def ler_deeptmhmm(arq: Path | None) -> dict:
    res = {
        "signal": None,
        "extracellular": []
    }

    if not arq or not arq.is_file():
        return res

    for linha in arq.read_text(
        encoding="utf-8",
        errors="ignore"
    ).splitlines():

        s = linha.strip()

        if not s or s.startswith("#") or s.startswith("//"):
            continue

        cols = s.split("\t")

        if len(cols) >= 5:
            feat = cols[2].strip().lower()
            a = int(cols[3].strip())
            b = int(cols[4].strip())

            if feat == "signal":
                res["signal"] = (a, b)

            elif feat == "extracellular":
                res["extracellular"].append((a, b))

    return res


def calcular_intervalo(sp: dict, dtm: dict):
    avisos = []

    ec_list = dtm.get("extracellular") or []

    if not ec_list:
        avisos.append(
            "Nenhuma regiao Extracellular encontrada no TMRs.gff3."
        )
        return None, None, avisos

    ec_ini, ec_fim = max(
        ec_list,
        key=lambda r: r[1] - r[0]
    )

    ini, fim = ec_ini, ec_fim

    if (
        (sp.get("prediction") or "").upper() == "SP"
        and sp.get("mature_start") is not None
    ):

        sp_mat = int(sp["mature_start"])

        if dtm.get("signal") is not None:
            dtm_mat = int(dtm["signal"][1]) + 1

            if abs(sp_mat - dtm_mat) > tolerancia:
                avisos.append(
                    f"Divergencia SignalP ({sp_mat}) "
                    f"vs DeepTMHMM ({dtm_mat})."
                )

        ini = max(ec_ini, sp_mat)

    if ini > fim:
        avisos.append(
            f"Intervalo invalido ({ini}-{fim})."
        )
        return None, None, avisos

    return ini, fim, avisos


def recortar_pdb(
    pdb_in: Path,
    pdb_out: Path,
    ini: int,
    fim: int
) -> int:

    obj = f"recorte_{ini}_{fim}"

    pdb_out.parent.mkdir(parents=True, exist_ok=True)

    cmd.reinitialize()
    cmd.load(str(pdb_in), "modelo_af")

    cmd.create(
        obj,
        f"modelo_af and resi {ini}-{fim}"
    )

    cmd.delete("modelo_af")

    cmd.remove(
        f"{obj} and not resi {ini}-{fim}"
    )

    cmd.show("cartoon", obj)

    cmd.spectrum(
        "count",
        "rainbow",
        selection=f"{obj} and name CA"
    )

    cmd.zoom(obj)
    cmd.save(str(pdb_out), obj)

    ca_atoms = cmd.get_model(
        f"{obj} and name CA"
    )

    return len({
        (a.chain, a.resi)
        for a in ca_atoms.atom
    })


try:

    amostras_todas = []
    vistas = set()

    for base in (prot_dir, dtm_dir, sp_dir):

        if base.is_dir():

            for sub in sorted(base.iterdir()):

                if sub.is_dir() and sub.name not in vistas:
                    vistas.add(sub.name)
                    amostras_todas.append(sub.name)

    filtro_ativo, filtros = resolver_filtros()

    amostras = (
        [
            a for a in amostras_todas
            if bate_alvo(a, filtros)
        ]
        if filtro_ativo and filtros
        else amostras_todas
    )

    print(
        f"[INFO] Amostras detectadas: {amostras}",
        flush=True
    )

    for amostra in amostras:

        pdb_in = achar_arquivo(
            prot_dir / amostra,
            [f"{amostra}.pdb", "*.pdb"]
        )

        sp_txt = achar_arquivo(
            sp_dir / amostra,
            ["*prediction_results.txt", "*.txt"]
        )

        dtm_gff = achar_arquivo(
            dtm_dir / amostra,
            ["*TMRs.gff3", "*.gff3"]
        )

        sp = ler_signalp(sp_txt)
        dtm = ler_deeptmhmm(dtm_gff)

        ini, fim, avisos = calcular_intervalo(sp, dtm)

        print(f"\n=== {amostra} ===", flush=True)

        for av in avisos:
            print(f"  [AVISO] {av}", flush=True)

        if (
            ini is None
            or fim is None
            or not pdb_in
            or not pdb_in.is_file()
        ):

            print(
                f"  [PULADO] Dados incompletos para {amostra}.",
                flush=True
            )

            continue

        pasta_out = out_dir / amostra

        pdb_out = (
            pasta_out /
            f"{amostra}_extracellular_{ini}-{fim}.pdb"
        )

        n_res = recortar_pdb(
            pdb_in,
            pdb_out,
            ini,
            fim
        )

        print(
            f"  Intervalo extracelular recortado: "
            f"{ini}-{fim} ({n_res} residuos CA)",
            flush=True
        )

        info = {
            "amostra": amostra,
            "pdb_entrada": str(pdb_in),
            "intervalo_extracelular": {
                "inicio": ini,
                "fim": fim
            },
            "signalp": sp,
            "deeptmhmm": dtm,
            "avisos": avisos,
            "pdb_saida": str(pdb_out),
            "residuos_pdb": n_res
        }

        (
            pasta_out /
            f"{amostra}_extracellular_info.json"
        ).write_text(
            json.dumps(
                info,
                indent=2,
                ensure_ascii=False
            ),
            encoding="utf-8"
        )

    status_file.write_text("0\n", encoding="utf-8")

except BaseException:

    traceback.print_exc()

    status_file.write_text("1\n", encoding="utf-8")

PYTHON

# ============================================================
# EXECUTAR PYMOL
# ============================================================

export SELECT_DOMAIN_STATUS_FILE="$STATUS_FILE"

"$PYMOL_BIN" -cq "$TMP_RUN"

STATUS="$(cat "$STATUS_FILE" 2>/dev/null || echo "1")"

if [ "$STATUS" -eq 0 ]; then
  echo "[SUCESSO] Recorte de dominio finalizado."
  echo "[INFO] PDBs disponiveis para a etapa Foldseek."
else
  echo "[ERRO] Recorte de dominio falhou."
fi

exit "$STATUS"

