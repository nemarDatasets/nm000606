# Conversion code

Conversion scripts bundled in this release:
- `code/convert_mmr_hfb.py`: Main conversion script producing the BIDS BrainVision HFB power-envelope release (`sub-01/ieeg/`).
- `code/bids_common.py`: Shared JSON/TSV/BrainVision writer utilities imported by `code/convert_mmr_hfb.py`.
- `code/convert_yqf_helper.py`: Auxiliary helper module referenced by `code/convert_mmr_hfb.py`.
- `code/conversion_report.json`, `code/precision_report.json`, `code/summary.json`: Verification reports recorded at conversion time.
- `code/PATHS.md`: Path configuration note (`<PATH_TO_DATA>`).

Third-party Python packages required to re-run: `h5py`, `mat-io` (`matio`), `mne`, `numpy`, `scipy`.
