"""Quick look at a Waters MassLynx .raw folder without converting it.

Reads the text descriptions (_HEADER.TXT, _extern.inf, _CHROMS.INF), the per-scan index of every
function (_FUNCnnn.IDX) and the analog traces (_CHROnnn.DAT). Spectra themselves are not decoded:
for those, convert the run with msconvert.

Index layouts (little-endian):
  30-byte records (e.g. Xevo G3 QTof MS functions): uint32 peak count at 4 (low 22 bits),
      float32 total ion current at 8, float32 retention time (min) at 12, uint64 data offset at 22.
  22-byte records (older instruments, PDA functions): uint32 data offset at 0, uint32 count at 4,
      float32 retention time at 12.
_CHRO .DAT: 128-byte header, then (float32 time in min, float32 value) pairs.
"""

import glob
import os
import re

import numpy as np
import pandas as pd


def _text(path):
    try:
        with open(path, "rb") as fh:
            return fh.read().decode("latin-1").replace("\r", "")  # MassLynx writes Windows-1252 text
    except OSError:
        return ""


def read_header(raw):
    out = {}
    for line in _text(os.path.join(raw, "_HEADER.TXT")).splitlines():
        m = re.match(r"\$\$ ([^:]+):\s*(.*)", line)
        if m and m.group(2).strip():
            out[m.group(1).strip()] = m.group(2).strip()
    return out


def read_extern(raw):
    """General settings and a dict of settings per function number from _extern.inf."""
    text = _text(next(iter(glob.glob(os.path.join(raw, "_[eE][xX][tT][eE][rR][nN].[iI][nN][fF]"))), ""))
    general, funcs = {}, {}
    cur = general
    for line in text.splitlines():
        m = re.match(r"Function Parameters - Function (\d+) - (.+)", line.strip())
        if m:
            cur = funcs.setdefault(int(m.group(1)), {"Type": m.group(2).strip()})
            continue
        parts = re.split(r"\t+", line.strip())
        if len(parts) >= 2 and parts[0]:
            cur.setdefault(parts[0].strip(), parts[-1].strip())
    return general, funcs


def read_index(path):
    """(retention times, peak counts, TIC or None, layout) for one _FUNC .IDX file."""
    raw = open(path, "rb").read()

    def plausible(rt):
        return len(rt) > 1 and np.all(np.isfinite(rt)) and rt.min() >= 0 and rt.max() < 1e4 and np.all(np.diff(rt) >= 0)

    if len(raw) % 30 == 0:
        n = len(raw) // 30
        rt = np.ndarray(n, "<f", raw, 12, 30)
        if plausible(rt):
            cnt = np.ndarray(n, "<I", raw, 4, 30) & 0x3FFFFF
            return rt.astype(float), cnt.astype(int), np.ndarray(n, "<f", raw, 8, 30).astype(float), "30-byte"
    if len(raw) % 22 == 0:
        n = len(raw) // 22
        rt = np.ndarray(n, "<f", raw, 12, 22)
        if plausible(rt):
            return rt.astype(float), (np.ndarray(n, "<I", raw, 4, 22) & 0x3FFFFF).astype(int), None, "22-byte"
    return None


CLOUD_ATTRS = 0x1000 | 0x40000 | 0x400000  # Windows OFFLINE, RECALL_ON_OPEN, RECALL_ON_DATA_ACCESS (OneDrive etc.)


def expected_data_size(idx_path):
    """Bytes the matching _FUNC .DAT must have, from the last scan's offset and peak count."""
    raw = open(idx_path, "rb").read()
    for rec, off_fmt, off_at in ((30, "<Q", 22), (22, "<I", 0)):
        if len(raw) % rec:
            continue
        n = len(raw) // rec
        rt = np.ndarray(n, "<f", raw, 12, rec)
        if not (n > 1 and np.all(np.isfinite(rt)) and np.all(np.diff(rt) >= 0)):
            continue
        off = np.ndarray(n, off_fmt, raw, off_at, rec).astype(np.int64)
        cnt = (np.ndarray(n, "<I", raw, 4, rec) & 0x3FFFFF).astype(np.int64)
        nz = np.nonzero(cnt)[0]
        if len(nz) < 2:
            return None
        bpp = int(round(np.median(np.diff(off[nz]) / cnt[nz[:-1]])))
        return int(off[nz[-1]] + cnt[nz[-1]] * bpp)
    return None


def data_file_status(idx_path):
    """Is the scan data behind this index complete? Returns (status, detail)."""
    dat = idx_path[:-3] + "DAT"
    expected = expected_data_size(idx_path)
    if not os.path.exists(dat):
        return "missing", f"{os.path.basename(dat)} is not in the folder"
    st_ = os.stat(dat)
    if getattr(st_, "st_file_attributes", 0) & CLOUD_ATTRS:
        return "cloud-only", (f"{os.path.basename(dat)} is a cloud placeholder (e.g. OneDrive Files On-Demand): "
                              "make it available offline or copy the run to a local folder")
    if expected and st_.st_size < expected:
        return "incomplete", f"{os.path.basename(dat)} is {st_.st_size / 1e9:.2f} GB but the index needs {expected / 1e9:.2f} GB"
    return "ok", f"{st_.st_size / 1e9:.2f} GB" + (" (matches the index)" if expected else "")


def check_folder(raw):
    """Problems that stop a conversion from producing spectra, as a list of messages."""
    issues = []
    if "onedrive" in os.path.abspath(raw).lower():
        issues.append("The run is inside OneDrive. Large files there are often cloud-only placeholders that converters "
                      "cannot read — copy the run to a local folder (e.g. C:\\MSdata) or mark it "
                      "'Always keep on this device'.")
    nested = [d for d in os.listdir(raw) if d.lower().endswith(".raw") and os.path.isdir(os.path.join(raw, d))]
    if nested:
        issues.append(f"This folder contains another .raw folder ({nested[0]}), as happens after unzipping. "
                      "Point to the inner folder — the one that holds _HEADER.TXT and the _FUNC files.")
    if not os.path.exists(os.path.join(raw, "_HEADER.TXT")) and not nested:
        issues.append("No _HEADER.TXT here — this does not look like a complete Waters .raw folder.")
    _, settings = read_extern(raw)
    for idx in sorted(glob.glob(os.path.join(raw, "_FUNC[0-9][0-9][0-9].IDX"))):
        num = int(re.search(r"(\d{3})", os.path.basename(idx)).group(1))
        status, detail = data_file_status(idx)
        if status != "ok" and num in settings:  # MS functions; PDA functions are not needed for MS data
            issues.append(f"Function {num}: {detail}.")
    return issues


def read_chro_channels(raw):
    """[(name, unit, times, values)] for the analog traces (pressure, temperatures, UV channels)."""
    names = []
    # _CHROMS.INF holds fixed-size binary records; each name is followed by "$CC$,scale,…,unit"
    for m in re.finditer(r"([\x20-\x7e]+)\x00*\$CC\$,([\x20-\x7e]*)", _text(os.path.join(raw, "_CHROMS.INF"))):
        label = re.sub(r"^\(\d+\)\s*", "", m.group(1).strip())
        fields = m.group(2).split(",")
        unit = fields[-1].strip()
        try:
            scale = float(fields[0])
        except ValueError:
            scale = 1.0
        if unit == "AU" and abs(scale - 1e6) < 1:
            unit = "µAU"
        names.append((label, unit))
    out = []
    for i, path in enumerate(sorted(glob.glob(os.path.join(raw, "_CHRO[0-9][0-9][0-9].DAT")))):
        data = open(path, "rb").read()
        n = (len(data) - 0x80) // 8
        if n <= 0:
            continue
        t = np.ndarray(n, "<f", data, 0x80, 8).astype(float)
        y = np.ndarray(n, "<f", data, 0x84, 8).astype(float)
        name, unit = names[i] if i < len(names) else (os.path.basename(path), "")
        out.append((name, unit, t, y))
    return out


def quick_look(raw):
    """Everything readable without decoding spectra: header, function table, TICs, analog traces."""
    header = read_header(raw)
    general, settings = read_extern(raw)
    rows, tics = [], {}
    for idx in sorted(glob.glob(os.path.join(raw, "_FUNC[0-9][0-9][0-9].IDX"))):
        num = int(re.search(r"(\d{3})", os.path.basename(idx)).group(1))
        res = read_index(idx)
        s = settings.get(num, {})
        kind = s.get("Type", "MS function" if res and res[3] == "30-byte" else "UV/PDA or other detector")
        ce = (s.get("Ramp High Energy from") or
              (f"{s['Collision Energy Ramp Start (eV)']}→{s.get('Collision Energy Ramp End (eV)', '?')} eV ramp"
               if "Collision Energy Ramp Start (eV)" in s and "Collision Energy Ramp End (eV)" in s else None) or
              s.get("Parent Survey Low CE (V)") or s.get("Collision Energy (eV)") or
              s.get("Using Auto Transfer Collision Energy (eV)") or "")
        row = {"Function": num, "Type": kind, "Collision energy": ce,
               "Scan time (s)": s.get("Scan Time (sec)", s.get("Survey Scan Time", "")),
               "Mass range": (f"{s.get('Start Mass', s.get('Survey Start Mass', ''))}–"
                              f"{s.get('End Mass', s.get('Survey End Mass', ''))}") if s else "",
               "Data format": s.get("Data Format", s.get("Survey Data Format", "")),
               "Data file": data_file_status(idx)[1]}
        if res:
            rt, cnt, tic, layout = res
            row.update({"Scans": len(rt), "Time (min)": f"{rt.min():.2f}–{rt.max():.2f}",
                        "Peaks/scan (median)": int(np.median(cnt))})
            if tic is not None:
                tics[num] = (rt, tic)
        rows.append(row)
    info = {k: header[k] for k in ("Acquired Name", "Acquired Date", "Acquired Time", "Instrument", "Sample Description",
                                   "SampleID", "Bottle Number", "MS Method", "Inlet Method", "Job Code") if k in header}
    for k in ("Polarity", "Analyser", "Resolution", "Capillary (kV)", "Sampling Cone", "Source Temperature (°C)",
              "Desolvation Temperature (°C)", "Reference Scan Frequency(sec)", "LockSpray Flow State"):
        key = next((g for g in general if g.replace("�", "°").startswith(k.split(" (")[0])), None)
        if key:
            info[k] = general[key]
    cal = next((v for k, v in header.items() if k.startswith("Cal MS1 Dynamic Params")), "")
    if cal:
        info["Calibration"] = ", ".join(x for x in cal.split(",")[-2:] if x).strip("� ")
    return {"info": info, "functions": pd.DataFrame(rows), "tics": tics, "channels": read_chro_channels(raw),
            "issues": check_folder(raw)}


# ---------------------------------------------------------------- spectrum records in _FUNCnnn.DAT
# Layouts follow the clean-room format notes of OpenWRaw (Sigilweaver, Apache-2.0,
# docs/format/04-func-dat.md); this is an independent Python implementation.
#   6 bytes  (Encoding A): u16 ion count, u8 exponent in the high nibble, u24 normalised m/z mantissa
#   8 bytes  (Encoding D): u32 intensity as 16.16 fixed point, u32 m/z word (5-bit exponent, 27-bit mantissa)
#   12 bytes (Encoding E): u32 compressed intensity, u32 m/z word as in D, u32 auxiliary word (ignored)
# m/z is uncalibrated; the _HEADER.TXT "Cal Function N" polynomial (type T1) applies to sqrt(m/z).

def read_offsets(path):
    """Byte offset of every scan in the matching .DAT file (30-byte index: u64 at +0x16; 22-byte: u32 at +0)."""
    raw = open(path, "rb").read()
    layout = read_index(path)
    if layout is None:
        return None
    n = len(raw) // (30 if layout[3] == "30-byte" else 22)
    if layout[3] == "30-byte":
        return np.ndarray(n, "<Q", raw, 0x16, 30).astype(np.int64)
    return np.ndarray(n, "<I", raw, 0, 22).astype(np.int64)


def _mz_word(w):
    w = w.astype(np.uint64)
    return (w & 0x7FFFFFF).astype(float) * np.exp2((w >> 27).astype(float) - 27)


def mz_word_ok(w):
    return bool(w.size) and bool(np.all(w & (1 << 26))) and bool(np.all(np.diff(_mz_word(w)) >= 0))


def decode_records(buf, width):
    """(uncalibrated m/z, intensity, flagged) from the raw bytes of one scan."""
    n = len(buf) // width
    if width == 6:
        b = np.frombuffer(buf[:n * 6], np.uint8).reshape(n, 6).astype(np.uint32)
        count = b[:, 0] | (b[:, 1] << 8)
        mant = b[:, 3] | (b[:, 4] << 8) | (b[:, 5] << 16)
        mz = mant.astype(float) * np.exp2((b[:, 2] >> 4).astype(float) - 24)
        return mz, count.astype(float), np.zeros(n, bool)
    rec = np.frombuffer(buf[:n * width], "<u4").reshape(n, width // 4)
    mz = _mz_word(rec[:, 1])
    u = rec[:, 0]
    if width == 8:
        return mz, u.astype(float) / 65536.0, np.zeros(n, bool)
    inten = (u & 0x1FFFFF).astype(float) * np.exp2(((u >> 22) & 0x1F).astype(float) - 21)
    return mz, inten, (u >> 28 & 1).astype(bool)


def guess_width(buf, count=None):
    """Record width of one scan: from the peak count when known, else the width under which every m/z word
    is normalised (bit 26 set) and m/z never decreases."""
    if count:
        w = len(buf) / count
        if w in (6, 8, 12):
            return int(w)
    fits = [w for w in (8, 12) if len(buf) % w == 0 and len(buf) // w >= 3
            and mz_word_ok(np.frombuffer(buf[:len(buf) // w * w], "<u4").reshape(-1, w // 4)[:, 1])]
    return fits[0] if len(fits) == 1 else None


def calibration(header, func):
    """Coefficients of the T1 polynomial for a function (1-based), or None for no calibration."""
    val = header.get(f"Cal Function {func}", "")
    parts = [p.strip() for p in val.split(",") if p.strip()]
    if not parts or parts[-1].upper() != "T1":
        return None
    return [float(p) for p in parts[:-1]]


def calibrate(mz, coeffs):
    if not coeffs:
        return mz
    s = np.sqrt(mz)
    return np.polynomial.polynomial.polyval(s, coeffs) ** 2


def read_scan(raw, func, scan, width=None):
    """m/z, intensity and flags of one scan (0-based) of function func (1-based). Scans that run past the end of
    a partial .DAT file raise EOFError."""
    idx = os.path.join(raw, f"_FUNC{func:03d}.IDX")
    dat = os.path.join(raw, f"_FUNC{func:03d}.DAT")
    offs = read_offsets(idx)
    counts = read_index(idx)[1]
    size = os.path.getsize(dat)
    start = int(offs[scan])
    end = int(offs[scan + 1]) if scan + 1 < len(offs) else size
    if end > size:
        raise EOFError(f"scan {scan} ends at byte {end:,}, past the end of the file ({size:,} bytes)")
    with open(dat, "rb") as fh:
        fh.seek(start)
        buf = fh.read(end - start)
    if not buf:
        return np.empty(0), np.empty(0), np.empty(0, bool)
    width = width or guess_width(buf, int(counts[scan]))
    if width is None:
        raise ValueError(f"record width of scan {scan} could not be determined")
    mz, inten, flag = decode_records(buf, width)
    keep = inten > 0
    mz = calibrate(mz[keep], calibration(read_header(raw), func))
    return mz, inten[keep], flag[keep]


def tic_check(raw, func, max_scans=200):
    """Compare decoded intensity sums with the TIC stored in the index for the scans present in the .DAT file.
    Returns a table (scan, RT, peaks, decoded sum, sum without flagged points, index TIC, ratio)."""
    rt, _, tic, _ = read_index(os.path.join(raw, f"_FUNC{func:03d}.IDX"))
    rows = []
    for i in range(min(len(rt), max_scans)):
        try:
            mz, inten, flag = read_scan(raw, func, i)
        except EOFError:
            break
        ref = tic[i] if tic is not None else np.nan
        rows.append({"Scan": i, "RT (min)": rt[i], "Peaks": len(mz), "m/z min": mz.min() if len(mz) else np.nan,
                     "m/z max": mz.max() if len(mz) else np.nan, "Decoded sum": inten.sum(),
                     "Sum without flagged": inten[~flag].sum(), "Index TIC": ref,
                     "Ratio": inten[~flag].sum() / ref if ref else np.nan})
    return pd.DataFrame(rows)
