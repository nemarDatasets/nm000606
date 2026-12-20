# Configurable Paths in `code/`

All hardcoded machine-specific directory paths in the conversion scripts (`code/convert_mmr_hfb.py`, `code/convert_yqf_helper.py`, `code/bids_common.py`) have been replaced with `<PATH_TO_DATA>` placeholders (overridable via environment variables such as `R`). Replace `<PATH_TO_DATA>` with your local input/working directory before re-running.
