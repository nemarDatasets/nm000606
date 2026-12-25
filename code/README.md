# Conversion code

Conversion scripts bundled in this release:
- `code/convert_mmr_hfb.py`: Main conversion script producing the BIDS BrainVision HFB power-envelope release (`sub-01/ieeg/`).
- `code/bids_common.py`: Shared JSON/TSV/BrainVision writer utilities imported by `code/convert_mmr_hfb.py`.
- `code/convert_yqf_helper.py`: Helper for a second mode of the script that handles a different source; it was not used to make this dataset.
- `code/conversion_report.json`, `code/precision_report.json`, `code/summary.json`: Verification reports recorded at conversion time.
- `code/PATHS.md`: Path configuration note (`<PATH_TO_DATA>`).

Third-party Python packages required to re-run: `h5py`, `mat-io` (`matio`), `mne`, `numpy`, `scipy`.

The converter also writes a `sourcedata/` folder with copies of the release files. That folder is not part of this NEMAR copy.
