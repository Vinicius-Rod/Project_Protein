import argparse
import json
import os
from pathlib import Path
import re
import shutil
import sys
import urllib.request

# Evita gerar __pycache__ / arquivos .pyc durante a execução deste script
sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent


def resolver_project_root() -> Path:
    env_base = os.environ.get("BASE_PROJECT", "").strip()
    if env_base:
        base = Path(env_base).expanduser().resolve()
    elif SCRIPT_DIR.name == "project_config":
        base = SCRIPT_DIR.parent.resolve()
    else:
        base = SCRIPT_DIR.resolve()

    if base.name != "Project" and (base / "Project").is_dir():
        base = (base / "Project").resolve()
    return base


PROJECT_ROOT = resolver_project_root()
UNIPROT_PADRAO = "Q9BRK3"
USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) chikv-ppi-pipeline/1.0"


def limpar_pycache(pasta: Path) -> None:
    pycache_dir = pasta / "__pycache__"
    if pycache_dir.exists() and pycache_dir.is_dir():
        shutil.rmtree(pycache_dir, ignore_errors=True)


def obter_caminho_env(nome_var: str, padrao: Path) -> Path:
    raw = os.environ.get(nome_var, "").strip().strip('"').strip("'")
    if not raw:
        return padrao.resolve()
    caminho = Path(raw).expanduser()
    if not caminho.is_absolute():
        caminho = PROJECT_ROOT / caminho
    return caminho.resolve()


def resolver_caminho(caminho_str: str | Path, padrao: Path) -> Path:
    texto = str(caminho_str).strip().strip('"').strip("'")
    if not texto:
        return padrao.resolve()
    caminho = Path(texto).expanduser()
    if not caminho.is_absolute():
        caminho = PROJECT_ROOT / caminho
    return caminho.resolve()


def sanitizar_nome(texto: str) -> str:
    limpo = re.sub(r"[^A-Za-z0-9_-]+", "_", texto.strip())
    return limpo.strip("_")


def parsear_ids(texto_bruto: str) -> list[str]:
    ids: list[str] = []
    vistos: set[str] = set()

    for linha in texto_bruto.splitlines():
        sem_comentario = linha.split("#", 1)[0].strip()
        if not sem_comentario:
            continue
        for token in re.split(r"[\s,;]+", sem_comentario):
            uid = token.strip().upper()
            if uid and uid not in vistos:
                vistos.add(uid)
                ids.append(uid)
    return ids


def carregar_lista_proteinas(arquivo_lista: Path) -> list[str]:
    if not arquivo_lista.exists():
        print(f"Aviso: '{arquivo_lista}' não encontrado. Usando padrão [{UNIPROT_PADRAO}].")
        return [UNIPROT_PADRAO]
    ids = parsear_ids(arquivo_lista.read_text(encoding="utf-8"))
    if not ids:
        print(f"Aviso: '{arquivo_lista}' está vazio. Usando padrão [{UNIPROT_PADRAO}].")
        return [UNIPROT_PADRAO]
    return ids


def buscar_json(url: str, timeout: int = 15) -> object:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def obter_sigla_proteina(uniprot_id: str) -> str:
    uid = uniprot_id.strip().upper()
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.json"
    try:
        dados = buscar_json(url, timeout=15)
        if isinstance(dados, dict):
            genes = dados.get("genes") or []
            if genes and isinstance(genes, list):
                gene_name = (genes[0].get("geneName") or {}).get("value")
                if gene_name:
                    sigla = sanitizar_nome(gene_name)
                    if sigla:
                        return sigla

            entry_id = dados.get("uniProtkbId")
            if entry_id and isinstance(entry_id, str):
                sigla = sanitizar_nome(entry_id.split("_")[0])
                if sigla:
                    return sigla
    except Exception as exc:
        print(f"Aviso ao consultar sigla de {uid}: {exc}")

    return uid


def obter_url_pdb(uniprot_id: str) -> str:
    uid = uniprot_id.strip().upper()
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
    try:
        dados = buscar_json(api_url, timeout=15)
        if isinstance(dados, list) and dados and dados[0].get("pdbUrl"):
            return dados[0]["pdbUrl"]
    except Exception:
        pass
    return f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v4.pdb"


def baixar_arquivo(url: str, destino: Path, rotulo: str) -> None:
    print(f"Baixando {rotulo} de {url}...")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=30) as resp:
            destino.write_bytes(resp.read())
        print(f"{rotulo} salvo em: {destino}")
    except Exception as exc:
        print(f"Erro ao baixar {rotulo}: {exc}")


def processar_proteina(uniprot_id: str, pasta_base: Path) -> None:
    uid = uniprot_id.strip().upper()
    sigla = obter_sigla_proteina(uid)
    prefixo = f"{sigla}_{uid}"
    pasta_proteina = pasta_base / prefixo
    pasta_proteina.mkdir(parents=True, exist_ok=True)

    print(f"\n--- Processando alvo: {sigla} ({uid}) -> {pasta_proteina} ---")
    baixar_arquivo(obter_url_pdb(uid), pasta_proteina / f"{prefixo}.pdb", "Modelo PDB")
    baixar_arquivo(
        f"https://rest.uniprot.org/uniprotkb/{uid}.fasta",
        pasta_proteina / f"{prefixo}.fasta",
        "Sequência FASTA",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Baixa modelos PDB (AlphaFold) e sequências FASTA (UniProt) por proteína."
    )
    parser.add_argument(
        "proteinas",
        nargs="*",
        help="UniProt IDs avulsos ou separados por vírgula (opcional).",
    )
    parser.add_argument(
        "--arquivo",
        type=Path,
        default=None,
        help="Caminho de um arquivo .txt com UniProt IDs (padrão: PROTEINS_LIST_FILE do ambiente).",
    )
    args = parser.parse_args()

    try:
        pasta_base = obter_caminho_env("PROT_ARCHIVES", PROJECT_ROOT / "prot_archives")
        arquivo_lista_padrao = obter_caminho_env(
            "PROTEINS_LIST_FILE", PROJECT_ROOT / "project_config" / "proteins_list.txt"
        )
        pasta_base.mkdir(parents=True, exist_ok=True)

        texto_cli = "\n".join(args.proteinas).strip()
        if args.arquivo is not None:
            ids = carregar_lista_proteinas(
                resolver_caminho(args.arquivo, arquivo_lista_padrao)
            )
        elif texto_cli:
            ids = parsear_ids(texto_cli) or [UNIPROT_PADRAO]
        else:
            ids = carregar_lista_proteinas(arquivo_lista_padrao)

        for uniprot_id in ids:
            processar_proteina(uniprot_id, pasta_base)
    finally:
        limpar_pycache(SCRIPT_DIR)
        limpar_pycache(PROJECT_ROOT)


if __name__ == "__main__":
    main()
