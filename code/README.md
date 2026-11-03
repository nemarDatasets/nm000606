# Conversion code

## Shipped helpers and provenance (close-out, 3 Nov 2026)

Conversion scripts: `code/dep1024c_conv.py`.

Files added in this commit, copied byte-identically from the campaign harness (no code was edited; origin paths: `W` = `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` on Voyager, `P` = `projects/ieeg-nemar-handoff` in the campaign workspace):

| file | origin | sha256 | why |
|---|---|---|---|
| `code/dep1024c_yqf.py` | `W/harness/dep1024c_yqf.py` | `4993b92b2637d90e067641726d9fdddbda9d0a64bdb631dc580435cbc1ed3558` | imported by `code/dep1024c_conv.py` |

The helper copies are the harness versions as of 3 Nov 2026. A helper may have been edited after this dataset was converted; the dataset files, not a re-run, are the reference.

Third-party Python packages imported (not shipped): `h5py`, mat-io 1.0.0 (PyPI `mat-io`, BSD-3-Clause, https://github.com/foreverallama/matio; imports as `matio`), `mne`, `numpy`, `scipy`. Every other import resolves to the Python standard library or to a file in this `code/` folder.

The scripts contain absolute paths of the conversion environment; `PATHS.md` lists each one and what to use instead. The scripts themselves are unchanged.
