"""Microwave frequency vs dose and anneals, from the RGC, g2p and SANE polarization browsers' exported data.

Reads each browser's site/data (meta.json + col/*.bin) and, for RGC, its tools/export.py (cell log, material fills and
the target-dose PV, to follow material dose through cell transfers). Writes site/data/uwave.json:

    exps    per experiment: materials, each with 30 min (RGC) or 10 min (g2p, SANE) median bins per polarization sign
            [t, f GHz, material dose Pe/cm2, sign, anneals so far] and its anneals [t, dose, label]
    segs    per material, stretch between anneals and sign: straight-line slope of f against material dose (MHz per Pe/cm2)
    steps   per anneal and sign: median f in the last 3 h of that sign before the anneal and the first 3 h after (skipping
            30 min), from the adjacent stretches

Run with the rgc_browser venv (numpy, tzdata):  ..\\rgc_browser\\.venv\\Scripts\\python tools\\build.py
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import re
import sqlite3
import sys
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
ROOT = os.path.dirname(PROJ)
H = 3600
NAMES = {"rgc": "RGC", "g2p": "g2p / GEp", "sane": "SANE"}
LONG = {"rgc": "CLAS12 Run Group C, Hall B, 2022–23", "g2p": "g2p and GEp, Hall A, 2012", "sane": "SANE, Hall C, 2009"}
POL_MIN = {"rgc": 0.05, "g2p": 5, "sane": 5}     # |P| above which the NMR sign decides (RGC stores fractions, the others %)
BIN = {"rgc": 1800, "g2p": 600, "sane": 600}
U8 = ("cup", "kind", "mat", "pos", "sp", "lab", "ch")


def col(site, name):
    b = zlib.decompress(open(os.path.join(site, "data", "col", name + ".bin"), "rb").read())
    return np.frombuffer(b, np.float64 if name == "t" else np.uint8 if name in U8 else np.float32)


def meta(site):
    return json.load(open(os.path.join(site, "data", "meta.json"), encoding="utf-8"))


def rgc(proj):
    """RGC: one cell in the beam at a time (cell log stays). Material = the oldest fill the cell's contents came from."""
    sys.path.insert(0, os.path.join(proj, "tools"))
    import export as E
    db = sqlite3.connect(os.path.join(proj, "db", "rgc.sqlite"))
    db.row_factory = sqlite3.Row
    runs = E.read_runs()
    periods, _ = E.read_periods(runs)
    t_end = db.execute("SELECT MAX(start_stamp) FROM events").fetchone()[0]
    cl = E.read_cell_log(periods, t_end, [])
    fills = E.material_fills(cl)
    tt, cum, _ = E.dose_series(db, cl)
    D = lambda ts: float(np.interp(ts, tt, cum))

    def chain(fid):
        out = []
        while fid is not None:
            out.append(fid)
            fid = fills[fid]["parent"]
        return out

    def dose(fid, ts):
        fl = fills[fid]
        base = 0.0
        if fl["parent"] is not None:
            base = dose(fl["parent"], dt.datetime.fromisoformat(fl["date"] + "T12:00").replace(tzinfo=E.EASTERN).timestamp())
        return base + sum(D(min(s["t_end"], ts)) - D(s["t"]) for s in fl["stays"] if s["t"] < ts)

    site = os.path.join(proj, "site")
    m = meta(site)
    t, sp, f, pol = col(site, "t"), col(site, "sp"), col(site, "uwave_freq"), col(site, "pol")
    name = lambda fid: (lambda r: f'{r["material"]} (cell {r["cell"]})')(fills[chain(fid)[-1]])
    typ = {}
    rows = []
    for s in sorted((s for s in cl if s.get("_fill") is not None), key=lambda s: s["t"]):
        sel = np.nonzero((t >= s["t"]) & (t < s["t_end"]) & (sp == (0 if s["type"] == "NH3" else 1)) & np.isfinite(f))[0]
        if not len(sel):
            continue
        fid = s["_fill"]
        mine = set(chain(fid))
        a_t = sorted(a["t"] for a in m["anneals"] if a["fill"] in mine)
        dd = dose(fid, s["t"]) + np.interp(t[sel], tt, cum) - D(s["t"])
        key = name(fid)
        typ[key] = s["type"]
        for i, di in zip(sel, dd):
            rows.append((t[i], float(f[i]), float(pol[i]), key, float(di), int(np.searchsorted(a_t, t[i], "right"))))
    ann = [{"t": a["t"], "mats": [name(a["fill"])],
            "label": f'{a["bath_min"]} min in liquid argon' if a["bath_min"] else "liquid argon, time not recorded"}
           for a in m["anneals"] if a["fill"] is not None]
    return rows, ann, typ


def two_cup(site):
    """g2p, SANE: two cups share one EIO. A reading belongs to the cup whose material was most recently gaining dose
    (the one in the beam); the other cup's events are dropped."""
    m = meta(site)
    t, kind, mat = col(site, "t"), col(site, "kind"), col(site, "mat")
    f, pol, dm = col(site, "uwave_freq"), col(site, "pol"), col(site, "dose_mat").astype(float)
    mats = {x["id"]: x for x in m["materials"]}
    at = lambda a: a.get("t1") or a["t"]
    dose_ff, beam_t = {}, {}
    for mid in mats:
        s = np.nonzero(mat == mid)[0]
        if not len(s):
            continue
        d = dm[s]
        ok = np.isfinite(d)
        dfill = np.interp(t[s], t[s][ok], d[ok], left=0.0) if ok.any() else np.zeros(len(s))
        dose_ff[mid] = (t[s], dfill)
        beam_t[mid] = t[s][np.nonzero(np.diff(dfill) > 1e-6)[0] + 1]

    def active(ti, cands):
        best, bt = None, np.inf
        for mid in cands:
            bts = beam_t[mid]
            j = np.searchsorted(bts, ti, "right") - 1
            sc = min(ti - bts[j] if j >= 0 else np.inf, 3 * (bts[j + 1] - ti) if j + 1 < len(bts) else np.inf)
            if sc < bt:
                best, bt = mid, sc
        return best

    label = lambda x: f'{mats[x].get("desc") or mats[x].get("bottle")} ({mats[x]["cup"]} cup, material {x})'
    rows = []
    for i in np.nonzero((kind == 0) & np.isfinite(f) & (f > 1) & (mat > 0))[0]:
        mid, ti = int(mat[i]), t[i]
        pair = [x for x in dose_ff if mats[x].get("t0", 0) - 86400 <= ti <= (mats[x].get("t1") or 1e12) + 86400]
        a = active(ti, pair)
        if a is not None and a != mid:
            continue
        tm, dfill = dose_ff[mid]
        na = sum(1 for an in m["anneals"] if mid in (an.get("materials") or []) and at(an) < ti)
        rows.append((ti, float(f[i]), float(pol[i]), label(mid), float(np.interp(ti, tm, dfill)), na))
    ann = []
    for an in m["anneals"]:
        if not an.get("materials"):
            continue
        temp = an.get("temp1") or (f'{an["top_pt"]:g} K' if an.get("top_pt") else None)
        dur = an.get("duration") or (f'{an["goal_min"]:g} min' if an.get("goal_min") else None)
        lab = ", ".join(x for x in (temp and temp.replace("K", " K").replace("  ", " "), dur and re.sub(r"(\d)m$", r"\1 min", dur)) if x)
        ann.append({"t": at(an), "mats": [label(x) for x in an["materials"] if x in mats], "label": lab or "no record"})
    return rows, ann, {}


def analyse(exp, rows, ann, typ):
    t, f, pol, key, dose, na = (np.array([r[k] for r in rows]) for k in range(6))
    hi = f > 100
    good = np.where(hi, (f > 139.8) & (f < 140.8), (f > 69.7) & (f < 70.6))
    # The frequency says which sign is being pumped; the NMR sign lags it for hours after a flip. So the branch decides.
    # Readings within 15 MHz (7.5 MHz at 2.5 T) of the split are ambiguous and left out.
    split = np.where(hi, 140.3, 70.2)
    branch = sign = np.where(f > split, -1, 1)
    n_glitch = int((~good).sum())
    n_amb = int((good & (np.abs(f - split) < np.where(hi, 0.015, 0.0075))).sum())
    good &= np.abs(f - split) >= np.where(hi, 0.015, 0.0075)
    agree = {}
    t, f, key, dose, na, sign, hi, branch, pol = (a[good] for a in (t, f, key, dose, na, sign, hi, branch, pol))
    mats, segs, steps = [], [], []
    for k in sorted(set(key), key=lambda k: t[key == k].min()):
        s = key == k
        if s.sum() < 50:
            continue
        ok = s & np.isfinite(pol) & (np.abs(pol) > POL_MIN[exp])
        agree[k] = float(((pol[ok] < 0) == (branch[ok] < 0)).mean()) if ok.any() else None
        at = sorted(set(a["t"] for a in ann if k in a["mats"]))
        alab = {a["t"]: a["label"] for a in ann if k in a["mats"]}
        edges = [-np.inf] + at + [np.inf]
        pts = []
        for sg in (1, -1):
            ss = np.nonzero(s & (sign == sg))[0]
            b = np.floor(t[ss] / BIN[exp]).astype(np.int64)
            for ub in np.unique(b):
                j = ss[b == ub]
                if len(j) >= 2:
                    pts.append([round(float(np.median(t[j]))), round(float(np.median(f[j])), 4),
                                round(float(np.median(dose[j])), 3), sg, int(np.median(na[j]))])
        pts.sort()
        mats.append({"key": k, "type": typ.get(k, "NH3"), "field": "5 T" if hi[s].mean() > 0.5 else "2.5 T",
                     "dose_max": round(float(dose[s].max()), 2), "n": int(s.sum()), "agree": agree[k], "pts": pts,
                     "anneals": [{"t": ta, "dose": round(float(np.interp(ta, t[s], dose[s])), 3), "label": alab[ta]} for ta in at]})
        for j in range(len(edges) - 1):
            for sg in (1, -1):
                ss = s & (sign == sg) & (t > edges[j] + 0.5 * H) & (t < edges[j + 1])
                if ss.sum() < 20 or len(set(hi[ss])) > 1 or np.ptp(dose[ss]) <= 0.5:
                    continue
                segs.append({"exp": exp, "mat": k, "seg": j, "sign": sg, "n": int(ss.sum()), "d0": round(float(dose[ss].min()), 2),
                             "d1": round(float(dose[ss].max()), 2), "slope": round(float(np.polyfit(dose[ss], f[ss], 1)[0] * 1e3), 2)})
        for j, ta in enumerate(at):
            for sg in (1, -1):
                b = s & (sign == sg) & (t > edges[j] + 0.5 * H) & (t < ta)
                af = s & (sign == sg) & (t > ta + 0.5 * H) & (t < edges[j + 2])
                if b.sum() < 5 or af.sum() < 5:
                    continue
                bb, aa = b & (t > t[b].max() - 3 * H), af & (t < t[af].min() + 3 * H)
                if hi[bb].mean() != hi[aa].mean():
                    continue
                fb, fa = float(np.median(f[bb])), float(np.median(f[aa]))
                steps.append({"exp": exp, "mat": k, "t": ta, "sign": sg, "n": j + 1, "fb": round(fb, 4), "fa": round(fa, 4),
                              "df": round((fa - fb) * 1e3, 1), "dose": round(float(np.interp(ta, t[s], dose[s])), 2),
                              "lag_b": round((ta - t[b].max()) / H, 1), "lag_a": round((t[af].min() - ta) / H, 1), "label": alab[ta]})
    return {"name": NAMES[exp], "long": LONG[exp], "n_events": int(len(t)), "n_glitch": n_glitch, "n_ambiguous": n_amb, "n_anneals": len(ann),
            "mats": mats}, segs, steps


def stamp_assets(site):
    """Cache-bust: tag app.js / style.css in index.html with a hash of their contents."""
    page = os.path.join(site, "index.html")
    html = open(page, encoding="utf-8").read()
    for name, attr in (("app.js", "src"), ("style.css", "href")):
        v = hashlib.sha1(open(os.path.join(site, name), "rb").read()).hexdigest()[:10]
        html, n = re.subn(rf'{attr}="{re.escape(name)}(\?v=[0-9a-f]*)?"', f'{attr}="{name}?v={v}"', html)
        assert n == 1, (name, n)
    with open(page, "w", encoding="utf-8", newline="") as fh:
        fh.write(html)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rgc", default=os.path.join(ROOT, "rgc_browser"))
    ap.add_argument("--g2p", default=os.path.join(ROOT, "g2p_target", "g2p_browser"))
    ap.add_argument("--sane", default=os.path.join(ROOT, "sane_browser", "sane_browser"))
    ap.add_argument("--out", default=os.path.join(PROJ, "site", "data"))
    a = ap.parse_args()
    src = {"rgc": rgc(a.rgc), "g2p": two_cup(os.path.join(a.g2p, "site")), "sane": two_cup(os.path.join(a.sane, "site"))}
    out = {"generated": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "exps": {}, "segs": [], "steps": [],
           "sources": {k: meta(os.path.join(p, "site"))["generated"] for k, p in (("rgc", a.rgc), ("g2p", a.g2p), ("sane", a.sane))}}
    for exp, (rows, ann, typ) in src.items():
        e, segs, steps = analyse(exp, rows, ann, typ)
        out["exps"][exp] = e
        out["segs"] += segs
        out["steps"] += steps
        print(f"{exp}: {e['n_events']} events, {len(e['mats'])} materials, {e['n_anneals']} anneals, "
              f"{len(segs)} stretches, {len(steps)} anneal steps, {e['n_glitch']} glitches and {e['n_ambiguous']} ambiguous dropped")
    for sg, nm in ((1, "positive"), (-1, "negative")):
        sl = np.array([x["slope"] for x in out["segs"] if x["sign"] == sg])
        df = np.array([x["df"] for x in out["steps"] if x["sign"] == sg])
        print(f"{nm}: slope median {np.median(sl):+.1f} MHz per Pe/cm2, outward in {int((sl * sg < 0).sum())}/{len(sl)}; "
              f"anneal step median {np.median(df):+.1f} MHz, toward the other sign in {int((df * sg > 5).sum())}/{len(df)}")
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "uwave.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, separators=(",", ":"), allow_nan=False)
    print(f"wrote {os.path.join(a.out, 'uwave.json')} ({os.path.getsize(os.path.join(a.out, 'uwave.json')) / 1e3:.0f} kB)")
    stamp_assets(os.path.dirname(os.path.abspath(a.out)))


if __name__ == "__main__":
    main()
