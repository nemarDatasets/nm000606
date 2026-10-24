"""dep1024c (yqftv-fig-gc-1024, subagent dd466e9c; Bruno direct 24 Oct 17:04 CEST "private, and then, later we decide... i don't
[think] power envelopes count as time series"): two PRIVATE, never-published NEMAR deposits.

Modes:
  fhb : figshare 14675415 (Perry/Parvizi/Pinheiro-Chagas, iEEG_data.mat of patient S19_137, Lyu et al. 2021 PNAS; CC BY 4.0):
        HFB (70-170 Hz) band-power ENVELOPE epochs, NOT voltage -> BIDS DERIVATIVE, uncounted (Bruno 24 Oct 17:04 CEST).
  yqf : OSF yqftv (iEEG_VSTM; Liu, ..., Axmacher, Xue, PNAS 2020 doi:10.1073/pnas.2006752117; NO LICENCE STATED) -> raw
        BIDS-iEEG, lossless: BrainVision .eeg bytes copied unchanged; Neuroscan .cnt -> BrainVision INT_16/INT_32 with the
        file's own per-channel resolution (stored integers kept); EDF copied with a de-identified header.
Usage: python dep1024c_conv.py <mode> <out_tree>     Prints CONVERT_DONE when every run reads back exactly.
"""
import glob, hashlib, json, os, re, shutil, struct, sys

import numpy as np

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005"
W = f"{R}/work/dep1024c"
sys.path.insert(0, f"{R}/harness")
sys.path.insert(0, f"{R}/pylib_matio")
from b3w3_common import wjson, wtsv, write_vhdr, scrub_mat_header, add_electrodes_na, bv_name  # noqa: E402
import mne  # noqa: E402

mne.set_log_level("ERROR")
MODE, OUT = sys.argv[1], sys.argv[2]
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
QD = []


def copy_scrubbed_mat(src, dst):
    b = open(src, "rb").read()
    nb, _ = scrub_mat_header(b)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "wb").write(nb)
    return len(nb) == len(b) and nb[116:] == b[116:]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def first(x):
    """matio cell/array wrapper -> scalar/str."""
    while isinstance(x, (list, tuple, np.ndarray)) and np.size(x) == 1 and not isinstance(x, str):
        x = x[0] if isinstance(x, (list, tuple)) else np.asarray(x, dtype=object).flat[0]
    if isinstance(x, np.ndarray) and x.size == 0:
        return "n/a"
    if type(x).__name__.startswith("Matlab"):
        return "n/a"
    if isinstance(x, float) and np.isnan(x):
        return "n/a"
    if isinstance(x, (np.floating, float)):
        v = float(x); return int(v) if v.is_integer() else round(v, 6)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


# ================================================================================================ fhb
def fhb():
    """figshare 14675415 iEEG_data.mat: wave (226 trials x 170 ch x 2601 samples, float64, 500 Hz, -0.2..5.0 s) = HFB power
    envelope (Morlet 70-170 Hz, log-ratio rescaled, averaged, 0.1-1 Hz band-passed; z-scored-like values), MMR task.
    -> one run (acq-hfb), trials written back to back (discontinuous), float32; events = trials with the non-identifying
    columns of trialinfo; channels from label / elinfo; electrodes from elinfo MNI_coord (as released).
    Withheld: `volumes` (256^3 head/brain MRI volume, may show the face), `cortex` meshes, recording block file names,
    absolute StimulusOnsetTime, autobiographical statement texts (wlist of condNames 'autobio')."""
    import matio
    P = f"{R}/work/dep1024a/fig-14675415/src/iEEG_data.mat"
    S = matio.load_from_mat(P)["iEEG_data"]
    g = lambda k: S[k].flat[0] if isinstance(S[k], np.ndarray) and S[k].dtype == object else S[k]
    wave = np.asarray(g("wave"), dtype=np.float64)
    fs = float(first(g("fsample"))); tm = np.asarray(g("time"), dtype=float).ravel()
    labels = [str(first(x)) for x in np.asarray(g("label"), dtype=object).ravel()]
    chan_num = [int(x) for x in np.asarray(g("chan_num")).ravel()]
    badc = set(int(x) for x in np.asarray(g("badChan")).ravel())
    bt = [np.asarray(x).ravel().astype(int).tolist() if np.size(x) else [] for x in np.asarray(g("bad_trials"), dtype=object).ravel()]
    ti = g("trialinfo"); el = g("elinfo")
    nt, nch, ns = wave.shape
    assert nch == len(labels) == len(chan_num) and ns == tm.size, (wave.shape, len(labels), tm.size)
    X = np.ascontiguousarray(wave.transpose(0, 2, 1).reshape(nt * ns, nch))  # trials back to back, samples x channels
    sub = "sub-01"; D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
    stem = f"{sub}_task-mmr_acq-hfb_ieeg"
    X32 = X.astype("<f4"); X32.tofile(os.path.join(D, stem + ".eeg"))
    names = [bv_name(n) for n in labels]
    write_vhdr(os.path.join(D, stem), nch, fs, names, ["n/a"] * nch, fmt="IEEE_FLOAT_32",
               comment="dep1024c_conv.py fhb: figshare 14675415 iEEG_data.wave = HFB 70-170 Hz POWER ENVELOPE (not voltage), float32")
    back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype="<f4").reshape(X.shape)
    rt = bool(np.array_equal(back, X32))
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=True)
    gg = raw.get_data().T
    mok = raw.n_times == X.shape[0] and len(raw.ch_names) == nch and any(np.allclose(gg, X32.astype(np.float64) * k, rtol=1e-6, atol=0) for k in (1.0, 1e-6))
    fin = np.isfinite(X)
    mre = float(np.max(np.abs(X32.astype(np.float64)[fin] - X[fin]) / np.maximum(np.abs(X[fin]), 1e-300)))
    QD.append(dict(stem=stem, max_rel_err_f32=mre))
    # channels / electrodes
    eln = {int(first(r["chan_num"])): r for _, r in el.iterrows()} if el is not None else {}
    crow, erow = [], []
    for k, (n, c) in enumerate(zip(names, chan_num)):
        r = eln.get(c)
        typ = "ECOG" if r is not None and str(first(r["sEEG_ECoG"])).lower().startswith("ecog") else "SEEG"
        grp = re.match(r"^([A-Za-z]+)", n).group(1) if re.match(r"^[A-Za-z]", n) else "n/a"
        st = "bad" if c in badc else "good"
        crow.append([n, typ, "n/a", 70, 170, fs, "common average (before the envelope)", grp, st,
                     "release badChan (exclusion criteria)" if st == "bad" else "n/a",
                     "HFB 70-170 Hz power envelope (log-ratio normalised, 0.1-1 Hz band-passed), NOT voltage; release channel " + str(c)])
        if r is not None:
            def f3(p):
                return ["n/a" if (first(r[f"{p}_{i}"]) == "n/a") else first(r[f"{p}_{i}"]) for i in (1, 2, 3)]
            hemi = str(first(r["LvsR"])).strip().upper()
            hemi = hemi if hemi in ("L", "R") else "n/a"
            lab_ = lambda q: (lambda v: "n/a" if v in ("", "n/a", "nan") else v)(str(first(r[q])).strip())
            erow.append([n] + f3("MNI_coord") + ["n/a", grp, hemi] + [lab_(q) for q in ("WMvsGM", "FS_label", "FS_vol", "Desikan_Killiany", "Destrieux", "Yeo7", "Yeo17", "DK_long_josef")])
    wtsv(os.path.join(D, stem.replace("_ieeg", "_channels") + ".tsv"), COLS, crow)
    if erow:
        wtsv(os.path.join(D, f"{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group", "hemisphere", "tissue", "FS_label", "FS_vol", "Desikan_Killiany", "Destrieux", "Yeo7", "Yeo17", "region_label"], erow)
        wjson(os.path.join(D, f"{sub}_space-Other_electrodes.json"), {
            "SpatialReference": "n/a (MNI coordinates as released; template not stated)",
            "hemisphere": {"Description": "hemisphere (release elinfo.LvsR)"},
            "tissue": {"Description": "grey or white matter (release elinfo.WMvsGM)"},
            "FS_label": {"Description": "electrode label in the FreeSurfer table (release elinfo.FS_label)"},
            "FS_vol": {"Description": "FreeSurfer volumetric segmentation label (release elinfo.FS_vol)"},
            "Desikan_Killiany": {"Description": "Desikan-Killiany atlas label (release elinfo)"},
            "Destrieux": {"Description": "Destrieux atlas label (release elinfo)"},
            "Yeo7": {"Description": "Yeo 7-network label (release elinfo)"},
            "Yeo17": {"Description": "Yeo 17-network label (release elinfo)"},
            "region_label": {"Description": "authors' region label (release elinfo.DK_long_josef)"}})
        wjson(os.path.join(D, f"{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "mm",
              "iEEGCoordinateSystemDescription": "MNI coordinates as released in iEEG_data.elinfo (MNI_coord_1..3); the exact MNI template is not stated in the release. Native/other coordinates of elinfo are in sourcedata/figshare-14675415/elinfo.tsv."})
    else:
        add_electrodes_na(OUT, "No electrode table in the release.")
    # events = trials
    keep = ["condNames", "conds_math_memory", "keys", "RT", "isCalc", "Operand1", "Operand2", "Operator", "CorrectResult", "PresResult",
            "Deviant", "AbsDeviant", "Accuracy", "allonsets", "nstim", "RT_lock", "bad_epochs", "correctness", "decadeCross", "ls_sl",
            "decadeCross_str", "ls_sl_str", "spike_hfb"]
    keep = [k for k in keep if k in ti.columns]
    blocks = {}
    ev = []
    t0 = float(tm[0])
    for i, (_, r) in enumerate(ti.iterrows()):
        cond = str(first(r["condNames"])) if "condNames" in ti.columns else "n/a"
        stim = "[withheld: autobiographical statement]" if cond.lower().startswith("autobio") else str(first(r["wlist"]))
        b = str(first(r["block"])) if "block" in ti.columns else "n/a"
        blocks.setdefault(b, f"block{len(blocks) + 1}")
        ev.append([round(i * ns / fs, 6), round(ns / fs, 6), cond, i + 1, round(i * ns / fs - t0, 6), stim, blocks[b]] + [first(r[k]) for k in keep])
    wtsv(os.path.join(D, stem.replace("_ieeg", "_events") + ".tsv"),
         ["onset", "duration", "trial_type", "trial", "stimulus_onset", "stimulus", "block"] + keep, ev)
    wjson(os.path.join(D, stem.replace("_ieeg", "_events") + ".json"), {
        "onset": {"Description": "start of the trial epoch in the concatenated run (each epoch = release time -0.2..5.0 s around stimulus onset)", "Units": "s"},
        "stimulus_onset": {"Description": "stimulus onset (epoch time 0) in the run", "Units": "s"},
        "stimulus": {"Description": "statement shown (release trialinfo.wlist); autobiographical statements withheld for privacy"},
        "block": {"Description": "recording block, renumbered (release block = clinical recording file name, withheld)"},
        "bad_epochs": {"Description": "release trialinfo.bad_epochs (1 = epoch excluded by the authors' criteria)"},
        "trial": {"Description": "trial number (release trialinfo row)"},
        **{k: {"Description": f"release trialinfo.{k}"} for k in keep}})
    dur = X.shape[0] / fs
    wjson(os.path.join(D, stem + ".json"), {
        "TaskName": "mmr", "TaskDescription": "MMR task: math, memory (autobiographical) and fact statements; press 1 if true, 2 if false (figshare 14675415 record text). Data = HFB power envelope epochs, NOT voltage.",
        "SamplingFrequency": fs, "PowerLineFrequency": 60,
        "SoftwareFilters": {"NotchButterworth": {"Description": "zero-phase 3rd-order Butterworth band-stop 57-63, 117-123, 177-183 Hz"},
                            "HFBEnvelope": {"Description": "common average re-reference; Morlet wavelet power 70-170 Hz (10 Hz steps), each sample rescaled by the log ratio to the whole recording, averaged over 70-170 Hz, then zero-phase 4th-order Butterworth 0.1-1 Hz"}},
        "HardwareFilters": "n/a", "Manufacturer": "Nihon Kohden", "ManufacturersModelName": "WEE-1200 (recorded at 1000 Hz; released at 500 Hz)",
        "iEEGReference": "common average (applied by the authors before the envelope)", "iEEGGround": "n/a",
        "SEEGChannelCount": sum(1 for c in crow if c[1] == "SEEG"), "ECOGChannelCount": sum(1 for c in crow if c[1] == "ECOG"),
        "RecordingType": "epoched", "EpochLength": round(ns / fs, 6), "RecordingDuration": round(dur, 6)})
    # sourcedata: non-identifying release fields as text
    SD = os.path.join(OUT, "sourcedata", "figshare-14675415"); os.makedirs(SD, exist_ok=True)
    elc = [c for c in el.columns]
    wtsv(os.path.join(SD, "elinfo.tsv"), elc, [[str(first(r[c])) if not isinstance(first(r[c]), (int, float)) else first(r[c]) for c in elc] for _, r in el.iterrows()])
    wjson(os.path.join(SD, "iEEG_data_fields.json"), {
        "time_s": [round(float(t), 6) for t in tm], "fsample": fs, "label": labels, "chan_num": chan_num, "badChan": sorted(badc),
        "bad_trials_per_channel": {labels[i]: bt[i] for i in range(len(labels))}, "project_name": str(first(g("project_name"))),
        "withheld": ["volumes (256x256x256 MRI volume: may show the face)", "cortex (surface meshes)", "trialinfo.block (clinical recording file names)",
                     "trialinfo.StimulusOnsetTime (absolute clock)", "trialinfo.wlist of autobiographical trials", "trialinfo bad_inds_* sample lists", "trialinfo_all (per-channel copies of trialinfo)"]})
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "release_id"], [[sub, "S19_137"]])
    wjson(os.path.join(OUT, "participants.json"), {"release_id": {"Description": "patient code in the figshare record (Stanford, Lyu et al. 2021 PNAS)"}})
    hrs = dur / 3600
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "MMR task HFB power envelopes, 1 patient (figshare 14675415) - private NEMAR copy, DERIVATIVE, band-power envelope not voltage, not counted as time series",
        "BIDSVersion": "1.10.0", "DatasetType": "derivative", "License": "CC-BY-4.0",
        "Authors": ["Claire Perry", "Josef Parvizi", "Pedro Pinheiro-Chagas"],
        "HowToAcknowledge": "Cite figshare doi:10.6084/m9.figshare.14675415.v2 (Perry, Parvizi, Pinheiro-Chagas 2021, CC BY 4.0) and Lyu et al. 2021 PNAS 118:e2100522118.",
        "ReferencesAndLinks": ["https://doi.org/10.6084/m9.figshare.14675415.v2", "https://doi.org/10.1073/pnas.2100522118"],
        "SourceDatasets": [{"DOI": "doi:10.6084/m9.figshare.14675415.v2", "URL": "https://figshare.com/articles/dataset/14675415"}],
        "GeneratedBy": [{"Name": "Authors' HFB pipeline (figshare 14675415 record text)", "Description": "notch, common average, Morlet 70-170 Hz power, log-ratio rescaling, average, 0.1-1 Hz band-pass; 500 Hz epochs"},
                        {"Name": "dep1024c_conv.py", "Description": "wave -> BrainVision float32, trials back to back; tables as TSV. Code in code/."}]})
    open(os.path.join(OUT, "README"), "w").write(f"""# MMR task HFB power envelopes (figshare 14675415) - PRIVATE NEMAR COPY, DERIVATIVE, NOT VOLTAGE

Private NEMAR copy of figshare record 14675415 (doi:10.6084/m9.figshare.14675415.v2); do not publish. The record is licensed
CC BY 4.0 (Claire Perry, Josef Parvizi, Pedro Pinheiro-Chagas, 2021). This copy was deposited as a PRIVATE, never-published
NEMAR dataset by decision of Bruno Aristimunha (October 2026). Publication, release or any change of visibility is not
authorised for this copy.

## What this is: a band-power ENVELOPE, not voltage
- The signal is the high-frequency broadband (HFB) POWER ENVELOPE, 70-170 Hz, computed by the authors: notch filter
  (57-63, 117-123, 177-183 Hz), common-average re-reference, Morlet wavelet power at 70-170 Hz in 10 Hz steps, each sample
  rescaled by the log ratio to the whole recording, averaged over 70-170 Hz, then band-passed 0.1-1 Hz (record text).
- It is NOT a voltage time series and has no physical unit (values are normalised, roughly z-scored, bounded below and
  right-skewed). The raw voltage recording is not part of the release.
- Counting rule: under Bruno Aristimunha's rule of October 2026 ("power envelopes" do not count as time series), this
  dataset is NOT counted as iEEG time series (hours or subjects) in the atlas. It is kept as a private, uncounted derivative.

## Contents
- 1 participant (`sub-01` = release patient S19_137, Stanford; Lyu et al. 2021 PNAS 118:e2100522118), task `mmr`
  (math, autobiographical-memory and fact statements, true/false response).
- One run `acq-hfb`: {nt} trial epochs x {nch} channels x {ns} samples at {fs:g} Hz (epoch -0.2 to 5.0 s around the
  statement onset), written back to back ({hrs:.3f} h of epochs; discontinuous at every trial boundary). `events.tsv` gives
  each epoch, its stimulus onset and the non-identifying trial columns of the release `trialinfo` table.
- Values: float32 of the release float64 (max relative error {mre:.2e}, code/precision_report.json).
- Channels: release `label`; status bad = release `badChan`. Electrode positions: release `elinfo` MNI coordinates
  (space-Other, template not stated) with its anatomical labels; the whole `elinfo` table is in sourcedata as TSV.

## Withheld from the release
- `volumes` (256x256x256 MRI volume, may show the face) and `cortex` (surface meshes).
- Recording block file names, the absolute `StimulusOnsetTime` clock, the texts of autobiographical statements (they can be
  personal), per-sample bad-index lists and the per-channel copies of `trialinfo` (`trialinfo_all`).
- The release MAT itself (it contains the MRI volume). Everything kept is listed in
  sourcedata/figshare-14675415/iEEG_data_fields.json.
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    recs = [dict(stem=stem, n_trials=nt, n_channels=nch, n_samples=X.shape[0], sfreq=fs, dur_s=dur, roundtrip=rt, mne_ok=bool(mok))]
    print(stem, X.shape, "rt", rt, "mne", mok, flush=True)
    return recs, [sub], hrs, True, dict(counted_as_timeseries=False, signal="HFB 70-170 Hz power envelope, not voltage")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    fn = {"fhb": fhb}
    if MODE == "yqf":
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from dep1024c_yqf import yqf  # noqa: E402
        fn["yqf"] = lambda: yqf(OUT, QD)
    recs, subs, hrs, src_ok, extra = fn[MODE]()
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    for f in [os.path.abspath(__file__), f"{R}/harness/b3w3_common.py"] + ([f"{R}/harness/dep1024c_yqf.py"] if MODE == "yqf" else []):
        shutil.copy(f, os.path.join(OUT, "code", os.path.basename(f)))
    json.dump(recs, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=0, default=str)
    json.dump(QD, open(os.path.join(OUT, "code", "precision_report.json"), "w"), indent=0, default=str)
    ok = all(r["roundtrip"] and r["mne_ok"] for r in recs) and src_ok
    summ = dict(mode=MODE, runs=len(recs), subjects=subs, n_subjects=len(subs), hours=hrs, rt_all=ok, sourcedata_identical_after_header=src_ok,
                max_rel_err_f32=max((q.get("max_rel_err_f32") or 0.0 for q in QD), default=0.0), **extra)
    json.dump(summ, open(os.path.join(OUT, "code", "summary.json"), "w"), indent=1, default=str)
    print(json.dumps(summ, default=str))
    print("CONVERT_DONE" if ok else "CONVERT_RT_FAIL")
