# Absolute paths in `code/` (close-out, 3 Nov 2026)

The conversion scripts were run on Voyager (SDSC) inside Kubernetes Jobs and keep the paths of that environment. They are listed here instead of being edited, so the scripts stay exactly as run. Paths are shown here with placeholders: `<campaign_root>` is the campaign root on Voyager and `<job_scratch>` is the scratch directory of the Kubernetes Job. To re-run a script, replace each path with the location named in the last column.

| file | line | path in the script | what it is / what to use |
|---|---|---|---|
| `code/b3w3_common.py` | 5 | `<campaign_root>` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_conv.py` | 16 | `<campaign_root>` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_conv.py` | 17 | `<job_scratch>/dep1024c` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_conv.py` | 73 | `<job_scratch>/dep1024a/fig-14675415/src/iEEG_data.mat` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 21 | `<campaign_root>/harness` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_yqf.py` | 24 | `<campaign_root>` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/dep1024c_yqf.py` | 25 | `<job_scratch>/dep1024c/yqf-yqftv/src` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 44 | `<job_scratch>/dep1024c/yqf-yqftv/dl.tsv` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 101 | `<job_scratch>/yqf_tmp` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
| `code/dep1024c_yqf.py` | 102 | `<job_scratch>/yqf_tmp/` | scratch directory inside the Kubernetes Job (emptyDir); any temporary directory works |
