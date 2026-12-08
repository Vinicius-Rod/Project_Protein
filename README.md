## Minimum Requirements

To run this pipeline locally, ensure the following external tools and databases are installed and accessible (via default paths, `PATH`, or environment variables):

- **DeepTMHMM (`dtm2`)**: Used in `dtm2_batch.sh` to predict transmembrane topology and extracellular regions (`*TMRs.gff3`). Defaults to `$HOME/miniconda3/envs/dtm2_env/bin/dtm2` (configurable via `DTM2_BIN` or `DTM2_ENV_BIN`).
- **Foldseek**: Used in `run_foldseek.sh` (`foldseek easy-search`) for structural similarity searches against local reference databases (such as `afdb_swissprot` and/or `pdb`). Auto-detected in `$HOME/foldseek/bin/foldseek`, `PATH`, or Conda/system paths, and configurable via `FOLDSEEK_BIN`.
- **SignalP 6.0 (`signalp6`)**: Used in `signalp_run.sh` (`--organism other --format txt --mode fast`) to predict signal peptides and cleavage sites (`*prediction_results.txt`). Defaults to `$HOME/miniconda3/envs/signalp6/bin/signalp6` or `signalp6` on `PATH` (configurable via `SIGNALP_BIN` or `SIGNALP_ENV_BIN`).
- **PyMOL**: Used in `select_domain.sh` (`pymol -cq`) to crop extracellular structural intervals from input PDB models into `<SAMPLE>_extracellular_<start>-<end>.pdb`. Auto-detected in `PATH`, `$HOME/pymol/pymol`, or Conda environments, and configurable via `PYMOL_BIN`.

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
'''

## Configuration: Project Path and Protein IDs

### Editing `path_config.sh` to Set the Project Path

Edit `project_config/path_config.sh` (specifically `DEFAULT_BASE_PROJECT`, or pass the path directly when sourcing/running) to define the root `Project` directory and automatically create the expected pipeline subdirectories (`prot_archives`, `signalp_archives`, `deeptmhmm_archives`, `select_domain`, `foldseek_archives`, `results`, `log`, and local database/weight folders)[cite: 5]. You can also override individual paths at runtime via environment variables (`BASE_PROJECT`, `PROT_ARCHIVES`, `SIGNALP_OUTPUT`, `DEEPTMHMM_ARCHIVES`, `SELECT_DOMAIN_DIR`, `FOLDSEEK_ARCHIVES`, `FOLDSEEK_SWISSPROT_DB`, `FOLDSEEK_PDB_DB`, `RESULTS_DIR`, `LOG_DIR`, and `PROTEINS_LIST_FILE`)[cite: 2, 3, 4, 5, 7, 8, 9].

### How the Protein IDs `.txt` File Works

By default, the scripts read target protein IDs from `project_config/proteins_list.txt` (or from a custom `.txt` file passed via `--arquivo <path/to/file.txt>`)[cite: 2, 3, 4, 7, 9]:

- **Format and delimiters**: Put one UniProt ID per line (such as `Q9BRK3` or `P19320-2`), or separate multiple IDs with whitespace, commas (`,`), or semicolons (`;`)[cite: 2, 3, 4, 6, 7, 9].
- **Comments and blank lines**: Empty lines are ignored, and anything after `#` on a line is treated as a comment and stripped out[cite: 2, 3, 4, 7, 9].
- **Normalization and deduplication**: IDs are trimmed, converted to uppercase, and deduplicated while preserving order[cite: 2, 3, 4, 7, 9].
- **How scripts use the list**:
  - `download_pdb-fasta.py` uses the UniProt IDs to fetch PDB structures and FASTA sequences and organizes outputs under `<GENE_SYMBOL>_<UNIPROT_ID>/` (falling back to `Q9BRK3` if the default list file is missing or empty)[cite: 3].
  - Downstream stages (`signalp_run.sh`, `dtm2_batch.sh`, `select_domain.sh`, `run_foldseek.sh`, and `annotate_all_swissprot.py`) match each token against folder/file names (exact match or prefix/suffix with `_`, case-insensitive) to filter which samples are processed[cite: 1, 2, 4, 7, 9].
