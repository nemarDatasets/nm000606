"""dep1024c yqf mode (imported by dep1024c_conv.py): OSF yqftv (iEEG_VSTM; Liu, ..., Axmacher, Xue, PNAS 2020 117(51):32329,
doi:10.1073/pnas.2006752117). NO LICENCE STATED on the OSF project (node_license null) -> PRIVATE NEMAR copy only, never to be
published or redistributed until the authors grant permission; decision pending with Bruno (direct, 24 Oct 17:04 CEST).

Lossless raw BIDS-iEEG, one run per release file runRsetS -> run-(2*(R-1)+S) (= behaviour column 8 "(run ID-1)*2+set ID"):
  BrainVision (sub01-07, 09, 10, 12-16, 18): .eeg bytes copied unchanged (sha256 == OSF sha256); .vhdr only DataFile/MarkerFile
    renamed; .vmrk DataFile renamed and the 'New Segment' recording timestamps set to day 01 (year, month, time kept).
  Neuroscan CNT (sub08, 11, 17; int32, baseline 0): the stored int32 sample block is written byte for byte as BrainVision
    INT_32 with the file's own per-channel resolution sens*cal/204.8 uV; markers from the CNT event table (MNE). The CNT setup
    header (date/time) is not copied.
  EDF (sub19, Nicolet): copied byte for byte except the header patient field (-> 'X X X X'), recording field (-> 'X') and
    start day (-> 01); flat channels marked bad; events from the authors' EEGLAB MAT (EEG.event type/latency; same sample
    count as the EDF). The EEGLAB MATs themselves are not copied (history/comments/file paths).
Every run is checked: byte equality where copied, MNE read of source vs deposit on 3 windows.
"""
import glob, hashlib, json, os, re, shutil, struct, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import scipy.io as sio
import mne
sys.path.insert(0, "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005/harness")
from b3w3_common import wjson, wtsv, write_vhdr, bv_name  # noqa: E402

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005"
S = f"{R}/work/dep1024c/yqf-yqftv/src"
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
TASK = "vstm"
CODE = {255: "fixation", 239: "maintenance_onset"}


def sha256(p, a=0, b=None):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        f.seek(a); left = (os.path.getsize(p) if b is None else b) - a
        while left > 0:
            x = f.read(min(1 << 24, left))
            if not x: break
            h.update(x); left -= len(x)
    return h.hexdigest()


def osf_sha():
    d = {}
    for l in open(f"{R}/work/dep1024c/yqf-yqftv/dl.tsv"):
        n, u, s, c = l.rstrip("\n").split("\t"); d[n] = c.split(":", 1)[1]
    return d


def ttype(code):
    if code in CODE: return CODE[code]
    if code is not None and 1 <= code <= 238: return "stimulus_onset"
    return "other"


def mne_cmp(src_raw, dst_raw, win=20000):
    ok = src_raw.n_times == dst_raw.n_times and len(src_raw.ch_names) == len(dst_raw.ch_names)
    n = src_raw.n_times
    for a in sorted({0, max(0, n // 2 - win // 2), max(0, n - win)}):
        b = min(n, a + win)
        x = src_raw.get_data(start=a, stop=b); y = dst_raw.get_data(start=a, stop=b)
        ok = ok and bool(np.allclose(x, y, rtol=1e-7, atol=1e-15))
    return bool(ok)


def bv_markers(vmrk_text, fs):
    """BrainVision markers -> events rows; 'New Segment' rows (beyond the first) become 'new_segment' events."""
    ev = []
    for l in vmrk_text.splitlines():
        m = re.match(r"^Mk(\d+)=([^,]*),([^,]*),(\d+),(\d+),", l)
        if not m: continue
        typ, desc, pos = m.group(2), m.group(3).strip(), int(m.group(4))
        if typ == "New Segment":
            if pos > 1: ev.append([round((pos - 1) / fs, 6), 0, "new_segment", "n/a", pos - 1])
            continue
        c = re.match(r"^S\s*(\d+)$", desc)
        code = int(c.group(1)) if c else None
        ev.append([round((pos - 1) / fs, 6), 0, ttype(code), code if code is not None else desc or "n/a", pos - 1])
    return ev


def day01_segment(l):
    """'MkN=New Segment,,pos,1,ch,YYYYMMDDhhmmssuuuuuu' -> day set to 01."""
    m = re.match(r"^(Mk\d+=New Segment,[^,]*,\d+,\d+,\d+,)(\d{4})(\d{2})(\d{2})(\d{12})\s*$", l)
    if not m: return l, 0
    return m.group(1) + m.group(2) + m.group(3) + "01" + m.group(5), 1


def do_bv(sub, run, src_vhdr, D, sh):
    stem = f"{sub}_task-{TASK}_run-{run:02d}_ieeg"
    vt = open(src_vhdr, encoding="utf-8").read()
    eeg_src = os.path.join(os.path.dirname(src_vhdr), re.search(r"^DataFile=(.*)$", vt, re.M).group(1).strip())
    mrk_src = os.path.join(os.path.dirname(src_vhdr), re.search(r"^MarkerFile=(.*)$", vt, re.M).group(1).strip())
    fixed_ref = []
    # release quirk (sub15 run1set2): the header names '_run1set2.eeg/.vmrk' but the files are 'run1set2.eeg/.vmrk'
    if not os.path.exists(eeg_src):
        fixed_ref.append(os.path.basename(eeg_src)); eeg_src = src_vhdr[:-5] + ".eeg"
    if not os.path.exists(mrk_src):
        fixed_ref.append(os.path.basename(mrk_src)); mrk_src = src_vhdr[:-5] + ".vmrk"
    src_read = src_vhdr
    if fixed_ref:   # MNE read of the source needs a header pointing at the real files: temporary copy in the Job's /work
        os.makedirs("/work/yqf_tmp", exist_ok=True)
        src_read = f"/work/yqf_tmp/{sub}_run{run}.vhdr"
        t2 = re.sub(r"^DataFile=.*$", f"DataFile={eeg_src}", vt, flags=re.M)
        t2 = re.sub(r"^MarkerFile=.*$", f"MarkerFile={mrk_src}", t2, flags=re.M)
        open(src_read, "w", encoding="utf-8").write(t2)
    shutil.copyfile(eeg_src, os.path.join(D, stem + ".eeg"))
    rel = os.path.relpath(eeg_src, S)
    ok_bytes = sha256(os.path.join(D, stem + ".eeg")) == sh[rel]
    vt2 = re.sub(r"^DataFile=.*$", f"DataFile={stem}.eeg", vt, flags=re.M)
    vt2 = re.sub(r"^MarkerFile=.*$", f"MarkerFile={stem}.vmrk", vt2, flags=re.M)
    open(os.path.join(D, stem + ".vhdr"), "w", encoding="utf-8").write(vt2)
    mt = open(mrk_src, encoding="utf-8").read()
    mt2 = re.sub(r"^DataFile=.*$", f"DataFile={stem}.eeg", mt, flags=re.M)
    nseg = 0; L = []
    for l in mt2.splitlines():
        l2, k = day01_segment(l); nseg += k; L.append(l2)
    open(os.path.join(D, stem + ".vmrk"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    a = mne.io.read_raw_brainvision(src_read, preload=False); b = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
    mok = mne_cmp(a, b)
    fs = b.info["sfreq"]
    names = re.findall(r"^Ch\d+=([^,]*),", vt, re.M)
    res = re.findall(r"^Ch\d+=[^,]*,[^,]*,([^,]*),", vt, re.M)
    hp = re.findall(r"^\d+\s+\S+\s+\d+\s+[\d.]+ \S+\s+([\d.]+|DC)\s+([\d.]+)\s+(\S+)", vt, re.M)
    lowc = [("n/a" if h[0] == "DC" else round(1 / (2 * np.pi * float(h[0])), 4)) for h in hp] if len(hp) == len(names) else ["n/a"] * len(names)
    highc = [float(h[1]) for h in hp] if len(hp) == len(names) else ["n/a"] * len(names)
    return dict(stem=stem, fmt="BrainVision", src=rel, names=names, fs=fs, n=b.n_times, roundtrip=bool(ok_bytes and nseg >= 1), mne_ok=mok, header_ref_fixed=fixed_ref,
                segments_dayset=nseg, events=bv_markers(L and "\n".join(L), fs), lowc=lowc, highc=highc, res=res, unit="uV",
                manufacturer="Brain Products", model="BrainVision Recorder Professional (header: V. 1.20.0801)")


def do_cnt(sub, run, src, D, sh):
    stem = f"{sub}_task-{TASK}_run-{run:02d}_ieeg"
    hb = open(src, "rb").read(900)
    nch = struct.unpack("<H", hb[370:372])[0]; rate = struct.unpack("<H", hb[376:378])[0]
    evpos = struct.unpack("<i", hb[886:890])[0]
    ch = open(src, "rb").read(900 + 75 * nch)
    names, res = [], []
    for i in range(nch):
        e = ch[900 + 75 * i: 975 + 75 * i]
        names.append(e[:10].split(b"\0")[0].decode("latin-1").strip())
        base = struct.unpack("<h", e[47:49])[0]; sens = struct.unpack("<f", e[59:63])[0]; cal = struct.unpack("<f", e[71:75])[0]
        assert base == 0, (src, i, base)
        res.append(float(sens) * float(cal) / 204.8)
    d0 = 900 + 75 * nch; nb = evpos - d0
    assert nb % (4 * nch) == 0, (src, nb, nch)
    ns = nb // (4 * nch)
    with open(src, "rb") as fi, open(os.path.join(D, stem + ".eeg"), "wb") as fo:
        fi.seek(d0); left = nb
        while left > 0:
            x = fi.read(min(1 << 24, left)); fo.write(x); left -= len(x)
    ok_bytes = sha256(os.path.join(D, stem + ".eeg")) == sha256(src, d0, evpos)
    a = mne.io.read_raw_cnt(src, data_format="int32", preload=False)
    ev = []
    for o, desc in zip(a.annotations.onset, a.annotations.description):
        c = re.match(r"^\d+$", desc.strip())
        code = int(desc) if c else None
        ev.append([round(float(o), 6), 0, ttype(code) if code is not None else "response" if "keypad" in desc.lower() else "other",
                   code if code is not None else desc.strip(), int(round(float(o) * rate))])
    mk = [("Stimulus", f"S{e[3]:>3}" if isinstance(e[3], int) else str(e[3]), e[4], 1) for e in ev]
    write_vhdr(os.path.join(D, stem), nch, float(rate), [bv_name(n) for n in names], ["µV"] * nch, fmt="INT_32", resolutions=res,
               comment="dep1024c: Neuroscan CNT int32 sample block copied byte for byte; resolution = sens*cal/204.8 uV per channel (baseline 0)", markers=mk)
    b = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
    mok = mne_cmp(a, b) and ns == a.n_times
    return dict(stem=stem, fmt="NeuroscanCNT->BrainVision INT_32", src=os.path.relpath(src, S), names=names, fs=float(rate), n=ns,
                roundtrip=bool(ok_bytes), mne_ok=mok, events=ev, lowc=["n/a"] * nch, highc=["n/a"] * nch, res=[repr(r) for r in res], unit="uV",
                manufacturer="Compumedics Neuroscan", model="n/a (CNT header revision kept out)")


def h5str(f, ref):
    o = f[ref]
    a = np.asarray(o)
    if o.attrs.get("MATLAB_class", b"") == b"char":
        return "".join(chr(c) for c in a.ravel()) if a.dtype != np.uint64 else ""
    return a.ravel()[0].item() if a.size else None


def do_edf(sub, run, src, D, sh):
    import h5py
    stem = f"{sub}_task-{TASK}_run-{run:02d}_ieeg"
    dst = os.path.join(D, stem + ".edf")
    shutil.copyfile(src, dst)
    with open(dst, "r+b") as f:
        h = bytearray(f.read(256))
        ns = int(h[252:256]); hb = int(h[184:192])
        h[8:88] = b"X X X X".ljust(80)
        h[88:168] = b"X".ljust(80)
        sd = h[168:176].decode("latin-1")
        assert re.fullmatch(r"\d\d\.\d\d\.\d\d", sd), "bad startdate"
        h[168:170] = b"01"
        f.seek(0); f.write(bytes(h))
    same_tail = sha256(dst, hb) == sha256(src, hb)
    same_sig = open(dst, "rb").read(hb)[256:] == open(src, "rb").read(hb)[256:]
    a = mne.io.read_raw_edf(src, preload=False); b = mne.io.read_raw_edf(dst, preload=False)
    mok = mne_cmp(a, b)
    names = b.ch_names; fs = b.info["sfreq"]
    # flat channels (release readme: "channels that record nothing")
    flat = []
    x = b.get_data()
    flat = [names[i] for i in range(len(names)) if np.ptp(x[i]) == 0]
    del x
    # events from the authors' EEGLAB MAT (same sample count)
    ev = []; mat_ok = False; mlabels = []
    mp = src[:-4] + ".mat"
    try:
        with h5py.File(mp, "r") as f:
            E = f["EEG/event"]; npts = int(np.asarray(f["EEG/pnts"]).ravel()[0])
            for i in range(E["type"].shape[0]):
                t = h5str(f, E["type"][i, 0]); lat = h5str(f, E["latency"][i, 0])
                code = int(t) if isinstance(t, (int, float)) or (isinstance(t, str) and t.strip().isdigit()) else None
                ev.append([round((float(lat) - 1) / fs, 6), 0, ttype(code) if code is not None else "other", code if code is not None else str(t), int(round(float(lat) - 1))])
            L = f["EEG/chanlocs/labels"]
            mlabels = [h5str(f, L[0, i]) for i in range(L.shape[1])]
            mat_ok = npts == b.n_times
    except Exception as e:
        print("EDF_MAT_EVENTS_ERR", stem, repr(e)[:200], flush=True)
    return dict(stem=stem, fmt="EDF (header de-identified)", src=os.path.relpath(src, S), names=names, fs=fs, n=b.n_times,
                roundtrip=bool(same_tail and same_sig), mne_ok=mok, events=ev, events_from_mat=mat_ok, mat_labels=mlabels, flat=flat,
                lowc=["n/a"] * len(names), highc=["n/a"] * len(names), unit="uV", manufacturer="Natus Nicolet", model="n/a")


def chtype(name, fmt, unit_map=None):
    u = name.upper()
    if fmt.startswith("EDF"):
        if u in ("EVENT", "TRIG"): return "TRIG"
        if u in ("OSAT", "PR", "PLETH"): return "MISC"
        if "EKG" in u or "ECG" in u: return "ECG"
        if "EMG" in u: return "EMG"
        if "EOG" in u: return "EOG"
        if unit_map and unit_map.get(name) not in ("uV", "µV"): return "MISC"
        return "SEEG"
    return "SEEG"


def yqf(OUT, QD):
    sh = osf_sha()
    jobs = []
    for sd in sorted(glob.glob(f"{S}/ieeg data/sub*")):
        k = int(re.search(r"sub(\d+)", sd).group(1)); sub = f"sub-{k:02d}"
        for f in sorted(glob.glob(f"{sd}/run*set*.*")):
            m = re.match(r"run(\d+)set(\d+)\.(vhdr|cnt|edf)$", os.path.basename(f))
            if not m: continue
            run = (int(m.group(1)) - 1) * 2 + int(m.group(2))
            jobs.append((sub, run, f, m.group(3), m.group(1), m.group(2)))
    only = [x for x in os.environ.get("YQF_SUBS", "").split(",") if x]   # test runs only: e.g. YQF_SUBS=sub01,sub08,sub19
    if only:
        jobs = [j for j in jobs if j[0].replace("-", "") in only]
    for sub in sorted({j[0] for j in jobs}):
        os.makedirs(os.path.join(OUT, sub, "ieeg"), exist_ok=True)

    def one(j):
        sub, run, f, ext, rr, ss = j
        D = os.path.join(OUT, sub, "ieeg")
        r = {"vhdr": do_bv, "cnt": do_cnt, "edf": do_edf}[ext](sub, run, f, D, sh)
        r.update(sub=sub, run=run, release_run=int(rr), release_set=int(ss), dur_s=r["n"] / r["fs"])
        print(r["stem"], r["fmt"], r["n"], r["fs"], "rt", r["roundtrip"], "mne", r["mne_ok"], flush=True)
        return r
    with ThreadPoolExecutor(4) as ex:
        recs = list(ex.map(one, jobs))
    # electrode tables (clean channels): orig_id = recording channel number (EDF sub: index into the authors' EEGLAB channel list)
    SD = os.path.join(OUT, "sourcedata", "osf-yqftv"); os.makedirs(SD, exist_ok=True)
    clean = {}
    for sub in sorted({r["sub"] for r in recs}):
        k = int(sub[4:])
        lab = sio.loadmat(f"{S}/electrodes_information/clean_channel_native_label/clean_chan_sub{k:02d}.mat", squeeze_me=True)["sub_ele_clean"]
        crd = sio.loadmat(f"{S}/electrodes_information/clean_channel_normalized_coordinates/clean_chan_sub{k:02d}.mat", squeeze_me=True)["sub_ele_clean"]
        lab = np.atleast_1d(lab); crd = np.atleast_1d(crd)
        rows = []
        cd = {int(c["orig_id"]): (float(c["x"]), float(c["y"]), float(c["z"])) for c in crd}
        for l in lab:
            o = int(l["orig_id"]); xyz = cd.get(o, ("n/a",) * 3)
            rows.append([int(l["chan_idx"]), o, str(l["filenames"]), round(float(l["distance"]), 6), str(l["label"])] + [round(v, 4) if v != "n/a" else v for v in xyz])
        wtsv(os.path.join(SD, "electrodes_information", f"clean_chan_sub{k:02d}.tsv"), ["chan_idx", "orig_id", "contact_name", "distance", "native_label", "mni_x", "mni_y", "mni_z"], rows)
        clean[sub] = rows
    # channels / sidecars / events / electrodes
    subs = sorted({r["sub"] for r in recs})
    mapinfo = {}
    for sub in subs:
        rs = [r for r in recs if r["sub"] == sub]
        r0 = rs[0]
        names = r0["names"]
        # map clean orig_id -> channel name of the recording
        if r0["fmt"].startswith("EDF"):
            ml = r0.get("mat_labels") or []
            idmap = {i + 1: ml[i] for i in range(len(ml))}
        else:
            idmap = {i + 1: names[i] for i in range(len(names))}
        cmap = {}
        for row in clean[sub]:
            nm = idmap.get(row[1])
            if nm in names: cmap[nm] = row
        mapinfo[sub] = dict(clean_rows=len(clean[sub]), mapped=len(cmap))
        for r in rs:
            D = os.path.join(OUT, sub, "ieeg"); stem = r["stem"]
            crow = []
            for i, n in enumerate(r["names"]):
                t = chtype(n, r["fmt"])
                if r["fmt"].startswith("EDF") and n in r.get("flat", []):
                    st, sd_ = "bad", "flat (records nothing; release readme)"
                elif t == "SEEG" and n in cmap:
                    st, sd_ = "good", "n/a"
                elif t == "SEEG":
                    st, sd_ = "bad", "not in the authors' clean-channel list (electrodes_information)"
                else:
                    st, sd_ = "good", "n/a"
                desc = (f"clean channel {cmap[n][2]}, native label {cmap[n][4]}" if n in cmap else f"release channel {n}")
                crow.append([bv_name(n) if not r["fmt"].startswith("EDF") else n, t, "uV" if t in ("SEEG", "ECG", "EMG", "EOG") else "n/a",
                             r["lowc"][i] if i < len(r["lowc"]) else "n/a", r["highc"][i] if i < len(r["highc"]) else "n/a",
                             r["fs"], "n/a", re.match(r"^([A-Za-z]+'?)", n).group(1) if re.match(r"^[A-Za-z]", n) else "n/a", st, sd_, desc])
            wtsv(os.path.join(D, stem.replace("_ieeg", "_channels") + ".tsv"), COLS, crow)
            wtsv(os.path.join(D, stem.replace("_ieeg", "_events") + ".tsv"), ["onset", "duration", "trial_type", "value", "sample"], r["events"])
            n_seeg = sum(1 for c in crow if c[1] == "SEEG")
            wjson(os.path.join(D, stem + ".json"), {
                "TaskName": TASK, "TaskDescription": "Visual short-term memory task with cue words and pictures (Liu et al. 2020 PNAS); triggers: 255 fixation, word ID = stimulus onset, 239 maintenance onset (release readme).",
                "SamplingFrequency": r["fs"], "PowerLineFrequency": 50, "SoftwareFilters": "n/a",
                "HardwareFilters": ({"Amplifier": {"Description": "time constant 10 s (low cutoff ~0.016 Hz), high cutoff 250 Hz, notch off (BrainVision header)"}} if r["fmt"] == "BrainVision" else "n/a"),
                "Manufacturer": r["manufacturer"], "ManufacturersModelName": r["model"], "iEEGReference": "n/a (not stated in the release files)",
                "iEEGGround": "n/a", "iEEGPlacementScheme": "stereotactic depth electrodes (SEEG)",
                "SEEGChannelCount": n_seeg, "ECOGChannelCount": 0, "TriggerChannelCount": sum(1 for c in crow if c[1] == "TRIG"),
                "MiscChannelCount": sum(1 for c in crow if c[1] == "MISC"), "ECGChannelCount": sum(1 for c in crow if c[1] == "ECG"),
                "RecordingType": "continuous", "RecordingDuration": round(r["dur_s"], 6)})
        D = os.path.join(OUT, sub, "ieeg")
        el = [[n, *(cmap[n][5:8] if n in cmap else ("n/a",) * 3), "n/a", re.match(r"^([A-Za-z]+'?)", n).group(1) if re.match(r"^[A-Za-z]", n) else "n/a",
               cmap[n][4] if n in cmap else "n/a"] for n in names if chtype(n, r0["fmt"]) == "SEEG"]
        el = [[(bv_name(e[0]) if not r0["fmt"].startswith("EDF") else e[0])] + e[1:] for e in el]
        wtsv(os.path.join(D, f"{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group", "native_label"], el)
        wjson(os.path.join(D, f"{sub}_space-Other_electrodes.json"), {"SpatialReference": "n/a (normalized MNI coordinates as released; template not stated)",
              "native_label": {"Description": "native anatomical label of the clean channel (release electrodes_information/clean_channel_native_label)"}})
        wjson(os.path.join(D, f"{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "mm",
              "iEEGCoordinateSystemDescription": "Normalized MNI coordinates of the authors' clean channels as released (electrodes_information/clean_channel_normalized_coordinates); other contacts n/a. Template not stated."})
        wtsv(os.path.join(OUT, sub, f"{sub}_scans.tsv"), ["filename", "source_file"],
             [[f"ieeg/{r['stem']}.{'edf' if r['fmt'].startswith('EDF') else 'vhdr'}", r["src"]] for r in rs])
    # behaviour, readmes, stimuli
    bcols = ["trial_id", "picture_id", "word_id", "lag", "repetition", "stm_performance", "ltm_performance", "run_set_index", "reaction_time", "col10", "col11"]
    for p in sorted(glob.glob(f"{S}/behavior results/*.mat")):
        if only and os.path.basename(p)[:5] not in only: continue
        a = np.atleast_2d(sio.loadmat(p, squeeze_me=True)["ISR_idx"])
        wtsv(os.path.join(SD, "behavior_results", os.path.basename(p)[:-4] + ".tsv"), bcols[:a.shape[1]] if a.shape[1] <= len(bcols) else [f"col{i + 1}" for i in range(a.shape[1])],
             [["n/a" if (isinstance(v, float) and np.isnan(v)) else (int(v) if float(v).is_integer() else round(float(v), 6)) for v in row] for row in a])
    rd = open(f"{S}/readme.txt", encoding="utf-8", errors="replace").read()
    rd = re.sub(r"\b(\d{4})-(\d{2})-(\d{2})\b", lambda m: f"{m.group(1)}-{m.group(2)} [day omitted]", rd)
    open(os.path.join(SD, "readme.txt"), "w").write(rd)
    for s_ in ("sub01", "sub19"):
        shutil.copyfile(f"{S}/ieeg data/{s_}/readme.txt", os.path.join(SD, f"readme_{s_}.txt"))
    nst = 0
    for p in sorted(glob.glob(f"{S}/stimuli/*/*")):
        d = os.path.basename(os.path.dirname(p)).replace(" ", "_")
        os.makedirs(os.path.join(OUT, "stimuli", d), exist_ok=True)
        shutil.copyfile(p, os.path.join(OUT, "stimuli", d, os.path.basename(p).replace(" ", "_"))); nst += 1
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "release_id", "recording_format"],
         [[s, f"sub{int(s[4:]):02d}", [r for r in recs if r["sub"] == s][0]["fmt"]] for s in subs])
    wjson(os.path.join(OUT, "participants.json"), {"release_id": {"Description": "folder name in the OSF release ('ieeg data/subNN')"},
                                                   "recording_format": {"Description": "format of the release recording and how it was written here"}})
    hrs = sum(r["dur_s"] for r in recs) / 3600
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "iEEG visual short-term memory (OSF yqftv, Liu et al. 2020 PNAS) - PRIVATE NEMAR copy, NO LICENCE STATED, do not publish or redistribute",
        "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "restricted/no licence stated",
        "Authors": ["Jing Liu", "Nikolai Axmacher", "Gui Xue"],
        "HowToAcknowledge": "Cite Liu J, ..., Axmacher N, Xue G. Stable maintenance of multiple representational formats in human visual short-term memory. PNAS 2020;117(51):32329-32339, doi:10.1073/pnas.2006752117, and the OSF project https://osf.io/yqftv/.",
        "ReferencesAndLinks": ["https://osf.io/yqftv/", "https://doi.org/10.1073/pnas.2006752117"],
        "GeneratedBy": [{"Name": "dep1024c_conv.py (yqf mode)", "Description": "lossless BIDS-iEEG of the OSF release; code in code/"}]})
    nmap = sum(v["mapped"] for v in mapinfo.values()); ncl = sum(v["clean_rows"] for v in mapinfo.values())
    open(os.path.join(OUT, "README"), "w").write(f"""# iEEG visual short-term memory (OSF yqftv) - PRIVATE NEMAR COPY - NO LICENCE STATED

NO LICENCE STATED. The OSF project https://osf.io/yqftv/ ("iEEG_VSTM", data of Liu et al. 2020 PNAS) carries no licence
(OSF node licence: none) and no other terms of use. This is a PRIVATE copy only: it must never be published, released,
made public or redistributed until the authors grant permission. Whether to keep it, ask the authors or remove it is a
decision pending with Bruno Aristimunha (October 2026: "private, and then, later we decide"). Publication, release or any
change of visibility is not authorised for this copy.

## Source
- OSF project yqftv "iEEG_VSTM" ("visual short-term memory task"), 552 files, 34,862,767,312 bytes, every file checked
  against the OSF sha256.
- Article: Liu J, ..., Axmacher N, Xue G. Stable maintenance of multiple representational formats in human visual
  short-term memory. PNAS 2020;117(51):32329-32339, doi:10.1073/pnas.2006752117. Data statement: "Intracranial EEG data and
  materials are available at the Open Science Framework: https://osf.io/yqftv/".
- Release readme (sourcedata/osf-yqftv/readme.txt): triggers 255 = fixation, word ID = stimulus onset, 239 = maintenance onset.

## Contents
- {len(subs)} participants (`sub-NN` = release folder subNN), {len(recs)} runs, {hrs:.3f} h of continuous SEEG.
  `run-K` = release file runRsetS with K = 2*(R-1)+S (the behaviour table's column 8).
- BrainVision subjects: the release `.eeg` files unchanged (byte-identical, sha256 checked); headers only renamed. One
  release header (sub15 run1set2) named its data/marker files '_run1set2.*' while the files are 'run1set2.*'; the renamed
  header points at the right files.
- Neuroscan subjects (sub-08, sub-11, sub-17): the CNT int32 sample block written unchanged as BrainVision INT_32 with the
  file's own per-channel resolution (sens x cal / 204.8 uV, baseline 0); markers from the CNT event table.
- Nicolet subject (sub-19): the release EDF files, byte-identical except the de-identified header (below). Flat channels
  ("channels that record nothing", release readme) are marked bad. Events come from the authors' EEGLAB MAT files (EEG.event,
  same sample count as the EDF); those MAT files are not included (they hold processing history and file paths).
- Channel names are as released (recording channel numbers for BrainVision/CNT). Channel status good = in the authors'
  clean-channel list (electrodes_information), bad otherwise; {nmap} of {ncl} clean-channel rows were matched to a recording
  channel. Electrode coordinates: the authors' normalized MNI coordinates for clean channels (space-Other, template not
  stated), n/a for the other contacts. Full electrode tables, behaviour tables (columns per the release readme) and readmes
  are in sourcedata/osf-yqftv/; stimuli (cue words, pictures) in stimuli/.

## De-identification (this copy only)
- BrainVision marker files: the 'New Segment' recording timestamps were set to day 01 (year, month and clock time kept).
- EDF headers (sub-19): patient field -> 'X X X X', recording field -> 'X', start day -> 01 (month, year, time kept).
- Neuroscan CNT setup headers (with the recording date) are not copied. The release MAT headers are not copied.
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    QD.append(dict(note="lossless: copied bytes / int32 block / EDF data", max_rel_err_f32=0.0))
    clean_recs = [{k: v for k, v in r.items() if k not in ("events", "names", "mat_labels", "lowc", "highc", "res")} | {"n_events": len(r["events"])} for r in recs]
    return clean_recs, subs, hrs, True, dict(mapping=mapinfo, n_stimuli=nst, licence="none stated (private copy, decision pending)")
