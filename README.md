[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000606-blue)](https://doi.org/10.82901/nemar.nm000606)

# MMR task high-frequency-band (HFB) power envelopes (derivative, not raw iEEG voltage)

The original source files are not part of this NEMAR copy: `sourcedata/` was removed on 2026-12-25. The release MAT remains available from figshare (https://doi.org/10.6084/m9.figshare.14675415.v2).

NEMAR BIDS release of the figshare record "iEEG_data" (doi:10.6084/m9.figshare.14675415.v2). The record is licensed
CC BY 4.0 (Claire Perry, Josef Parvizi, Pedro Pinheiro-Chagas, 2021).

## Source

- figshare record "iEEG_data", version 2: https://doi.org/10.6084/m9.figshare.14675415.v2 (DOI 10.6084/m9.figshare.14675415.v2),
  one file, `iEEG_data.mat`.
- Associated paper: Lyu et al. 2021, PNAS 118:e2100522118, https://doi.org/10.1073/pnas.2100522118.

## What this is: a band-power ENVELOPE, not voltage
- The signal is the high-frequency broadband (HFB) POWER ENVELOPE, 70-170 Hz, computed by the authors: notch filter
  (57-63, 117-123, 177-183 Hz), common-average re-reference, Morlet wavelet power at 70-170 Hz in 10 Hz steps, each sample
  rescaled by the log ratio to the whole recording, averaged over 70-170 Hz, then band-passed 0.1-1 Hz (record text).
- It is NOT a voltage time series and has no physical unit (values are normalised, roughly z-scored, bounded below and
  right-skewed). The raw voltage recording is not part of the release.

## Contents
- Subjects: 1 participant (`sub-01`, Stanford); sessions: none (no session labels); task `mmr`
  (math, autobiographical-memory and fact statements, true/false response).
- Recordings: 1 (`sub-01_task-mmr_acq-hfb_ieeg`), with 170 channels at 500 Hz; 226 trial epochs x 2601 samples (epoch -0.2 to 5.0 s around the
  statement onset), written back to back (0.327 h of epochs; discontinuous at every trial boundary). `events.tsv` gives
  each epoch, its stimulus onset and the non-identifying trial columns of the release `trialinfo` table.
- Values: float32 of the release float64 (max relative error 5.96e-08, code/precision_report.json).
- Channels: release `label`; status bad = release `badChan`. Electrode positions: release `elinfo` MNI coordinates
  (space-Other, template not stated) with its anatomical labels.

## Withheld from the release
- `volumes` (256x256x256 MRI volume, may show the face) and `cortex` (surface meshes).
- Recording block file names, the absolute `StimulusOnsetTime` clock, the texts of autobiographical statements (they can be
  personal), per-sample bad-index lists and the per-channel copies of `trialinfo` (`trialinfo_all`).
- The release MAT itself (it contains the MRI volume), and the remaining columns of its `elinfo` electrode table.

## Ethics

The associated paper (doi:10.1073/pnas.2100522118, PMC8307613) states: "The Stanford institutional review board committee has approved the experiments described in this report. Informed consent for experiments was obtained prior to surgery and by the research team."

## Citation and contact

Claire Perry, Josef Parvizi, Pedro Pinheiro-Chagas (2021). "iEEG_data". figshare, version 2. https://doi.org/10.6084/m9.figshare.14675415.v2.

## Licence

- CC-BY-4.0, the licence (CC BY 4.0) recorded in the source's DataCite record.

## At a glance

- 1 participant(s); task(s): mmr (BIDS conversion; values stored as float32).

## Directory/File Layout

- Top level: `.bidsignore`, `.gitattributes`, `.gitignore`, `dataset_description.json`, `README`, `CHANGES`, `LICENSE`, `participants.json`, and `participants.tsv`.
- `sub-01/ieeg/`: `sub-01_space-Other_coordsystem.json`, `sub-01_space-Other_electrodes.json`, `sub-01_space-Other_electrodes.tsv`, `sub-01_task-mmr_acq-hfb_channels.tsv`, `sub-01_task-mmr_acq-hfb_events.json`, `sub-01_task-mmr_acq-hfb_events.tsv`, `sub-01_task-mmr_acq-hfb_ieeg.eeg`, `sub-01_task-mmr_acq-hfb_ieeg.json`, `sub-01_task-mmr_acq-hfb_ieeg.vhdr`, and `sub-01_task-mmr_acq-hfb_ieeg.vmrk`.
- `code/`: `PATHS.md`, `README.md`, `bids_common.py`, `convert_mmr_hfb.py`, `convert_yqf_helper.py`, `conversion_report.json`, `precision_report.json`, and `summary.json`.
- `derivatives/neuralreport/`: `README.md`, `dataset_description.json`, `report.html`, and `summary.json`.
- `.nemar/`: `metadata.json`; `.github/workflows/`: `bids-validation.yml`, `pr-merge.yml`, and `version-check.yml`.
