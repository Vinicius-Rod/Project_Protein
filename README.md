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
