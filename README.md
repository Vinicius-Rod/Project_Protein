## Minimum Requirements

To run this pipeline locally, ensure the following external tools and databases are installed and accessible (via default paths, `PATH`, or environment variables):

- **DeepTMHMM2 (`dtm2`)**: Used in `dtm2_batch.sh` to predict transmembrane topology and extracellular regions (`*TMRs.gff3`). Defaults to `$HOME/miniconda3/envs/dtm2_env/bin/dtm2` (configurable via `DTM2_BIN` or `DTM2_ENV_BIN`).
- **Foldseek**: Used in `run_foldseek.sh` (`foldseek easy-search`) for structural similarity searches against local reference databases (such as `afdb_swissprot` and/or `pdb`). Auto-detected in `$HOME/foldseek/bin/foldseek`, `PATH`, or Conda/system paths, and configurable via `FOLDSEEK_BIN`.
- **SignalP 6.0 (`signalp6`)**: Used in `signalp_run.sh` (`--organism other --format txt --mode fast`) to predict signal peptides and cleavage sites (`*prediction_results.txt`). Defaults to `$HOME/miniconda3/envs/signalp6/bin/signalp6` or `signalp6` on `PATH` (configurable via `SIGNALP_BIN` or `SIGNALP_ENV_BIN`).
- **PyMOL**: Used in `select_domain.sh` (`pymol -cq`) to crop extracellular structural intervals from input PDB models into `<SAMPLE>_extracellular_<start>-<end>.pdb`. Auto-detected in `PATH`, `$HOME/pymol/pymol`, or Conda environments, and configurable via `PYMOL_BIN`.
- **Foldseek & Reference Databases**: Used in run_foldseek.sh (foldseek easy-search) for structural similarity searches. The Foldseek binary is auto-detected in $HOME/foldseek/bin/foldseek, PATH, or Conda/system paths (configurable via FOLDSEEK_BIN). Both reference databases must also be downloaded and placed in their expected directories under foldseek_archives (or configured via environment variables): AlphaFold/UniProt Swiss-Prot (afdb_swissprot): foldseek_archives/afdb_swissprot_db/afdb_swissprot (FOLDSEEK_SWISSPROT_DB). PDB (pdb): foldseek_archives/pdb_db/pdb (FOLDSEEK_PDB_DB).

## Directory Structure

Running the pipeline and configuration scripts sets up the following layout under `Project/`:

```text
Project/
├── project_config/
│   ├── proteins_list.txt
│   ├── path_config.sh
│   ├── download_pdb-fasta.py
│   ├── signalp_run.sh
│   ├── dtm2_batch.sh
│   ├── select_domain.sh
│   ├── run_foldseek.sh
│   └── annotate_all_swissprot.py
├── prot_archives/
│   └── <SAMPLE>/
├── signalp_archives/
│   └── signalp6_output/
│       └── <SAMPLE>/
├── deeptmhmm_archives/
│   └── <SAMPLE>/
├── select_domain/
│   └── <SAMPLE>/
├── foldseek_archives/
│   ├── afdb_swissprot_db/
│   ├── pdb_db/
│   ├── prostt5_weights/
│   ├── tmp/
│   └── <SAMPLE>/
├── results/
│   ├── annotation_cache.json
│   └── <SAMPLE>/
└── log/
    └── <SAMPLE>.txt
```

## Configuration: Project Path and Protein IDs

### Editing `path_config.sh` to Set the Project Path

Edit `project_config/path_config.sh` (specifically `DEFAULT_BASE_PROJECT`, or pass the path directly when sourcing/running) to define the root `Project` directory and automatically create the expected pipeline subdirectories (`prot_archives`, `signalp_archives`, `deeptmhmm_archives`, `select_domain`, `foldseek_archives`, `results`, `log`, and local database/weight folders). You can also override individual paths at runtime via environment variables (`BASE_PROJECT`, `PROT_ARCHIVES`, `SIGNALP_OUTPUT`, `DEEPTMHMM_ARCHIVES`, `SELECT_DOMAIN_DIR`, `FOLDSEEK_ARCHIVES`, `FOLDSEEK_SWISSPROT_DB`, `FOLDSEEK_PDB_DB`, `RESULTS_DIR`, `LOG_DIR`, and `PROTEINS_LIST_FILE`)

### How the Protein IDs `.txt` File Works

By default, the scripts read target protein IDs from `project_config/proteins_list.txt` (or from a custom `.txt` file passed via `--arquivo <path/to/file.txt>`)

- **Format and delimiters**: Put one UniProt ID per line (such as `Q9BRK3` or `P19320-2`), or separate multiple IDs with whitespace, commas (`,`), or semicolons (`;`)
- **Comments and blank lines**: Empty lines are ignored, and anything after `#` on a line is treated as a comment and stripped out.

## Pipeline Scripts (Execution Order)

### 1. `project_config/path_config.sh`
Centralizes project paths and creates required directories (`prot_archives`, `signalp_archives`, `deeptmhmm_archives`, `select_domain`, `foldseek_archives`, `results`, `log`, and local database/weight folders). It resolves the project root from a passed argument, `BASE_PROJECT`, a default path, or the directory layout, and exports environment variables used across the pipeline.

### 2. `project_config/download_pdb-fasta.py`
Downloads AlphaFold PDB structures and UniProt FASTA sequences for target UniProt IDs (from CLI arguments, `--arquivo`, `proteins_list.txt`, or `Q9BRK3` by default). It queries UniProt to resolve gene symbols/prefixes and saves `<PREFIX>.pdb` and `<PREFIX>.fasta` inside `prot_archives/<PREFIX>/`.

### 3. `project_config/signalp_run.sh`
Runs SignalP 6.0 (`signalp6 --organism other --format txt --mode fast`) on matching `.fasta` files from `prot_archives` (filtered by CLI targets, `--arquivo`, or `proteins_list.txt` when applicable). Outputs are written to a temporary folder and moved into `signalp_archives/signalp6_output/<SAMPLE>/` prefixed with `<SAMPLE>_`.

### 4. `project_config/dtm2_batch.sh`
Runs DeepTMHMM (`dtm2`) in batch mode on matching `.fasta` files from `prot_archives` (filtered by CLI targets, `--arquivo`, or `proteins_list.txt` when applicable). Results are saved under `deeptmhmm_archives/<SAMPLE>/` with filenames prefixed by `<SAMPLE>_`.

### 5. `project_config/select_domain.sh`
Combines SignalP 6.0 predictions (`*prediction_results.txt`) and DeepTMHMM topology (`*TMRs.gff3`) with input PDB structures to determine the extracellular residue range and crop it with PyMOL (`pymol -cq`). It writes `<SAMPLE>_extracellular_<start>-<end>.pdb` and `<SAMPLE>_extracellular_info.json` to `select_domain/<SAMPLE>/`.

### 6. `project_config/run_foldseek.sh`
Runs structural similarity searches (`foldseek easy-search`) using each sample's `<SAMPLE>_extracellular_*.pdb` query against available local databases (`afdb_swissprot` and/or `pdb`). Outputs 13-column TSV files (`<SAMPLE>_foldseek_<db>.tsv`, or with an optional suffix) in `foldseek_archives/<SAMPLE>/` and cleans up temporary search directories.

### 7. `project_config/annotate_all_swissprot.py`
Reads `<SAMPLE>_foldseek_swissprot.tsv` files from `foldseek_archives`, extracts UniProt accessions, fetches gene symbol, protein name, and organism metadata from the UniProt REST API (cached in `results/annotation_cache.json`), and writes annotated TSV files (filtering for *Homo sapiens* by default unless `--keep-all-species` is passed) to `results/<SAMPLE>/`.

### 8. `project_config/run_pipeline.sh`
Orchestrates stages 1 through 6 (`download_pdb-fasta.py`, `signalp_run.sh`, `dtm2_batch.sh`, `select_domain.sh`, `run_foldseek.sh`, and `annotate_all_swissprot.py`), forwarding CLI arguments (`$@`) to each step. After execution, it compiles per-sample summary logs in `log/<SAMPLE>.txt` listing created files and topology/extracellular interval details
- **Normalization and deduplication**: IDs are trimmed, converted to uppercase, and deduplicated while preserving order.
- **How scripts use the list**:
  - `download_pdb-fasta.py` uses the UniProt IDs to fetch PDB structures and FASTA sequences and organizes outputs under `<GENE_SYMBOL>_<UNIPROT_ID>/` (falling back to `Q9BRK3` if the default list file is missing or empty)
  - Downstream stages (`signalp_run.sh`, `dtm2_batch.sh`, `select_domain.sh`, `run_foldseek.sh`, and `annotate_all_swissprot.py`) match each token against folder/file names (exact match or prefix/suffix with `_`, case-insensitive) to filter which samples are processed
