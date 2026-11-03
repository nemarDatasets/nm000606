# Absolute paths in `code/` (close-out, 3 Nov 2026)

The conversion scripts were run on Voyager (SDSC) inside Kubernetes Jobs and keep the paths of that environment. They are listed here instead of being edited, so the scripts stay exactly as run. To re-run a script, replace each path with the location named in the last column.

| file | line | path as written | what it is / what to use |
|---|---|---|---|
| `code/b3w3_common.py` | 5 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_conv.py` | 16 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_conv.py` | 17 | `/work/dep1024c` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_conv.py` | 73 | `/work/dep1024a/fig-14675415/src/iEEG_data.mat` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 21 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005/harness` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_yqf.py` | 24 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_yqf.py` | 25 | `/work/dep1024c/yqf-yqftv/src` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 44 | `/work/dep1024c/yqf-yqftv/dl.tsv` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 101 | `/work/yqf_tmp` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 102 | `/work/yqf_tmp/` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
