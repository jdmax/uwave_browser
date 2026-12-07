"""Polarization, microwave frequency, dose and anneals of the RGC, g2p/GEp and SANE polarized targets, by anneal cycle.

Reads each polarization browser's site/data (meta.json + col/*.bin) and, for RGC, its tools/export.py (cell log, material
fills and the target-dose PV, to follow material dose through cell transfers). Writes site/data/uwave.json:

    exps     per experiment: counts
    mats     per material: polarization (1 h bins) and frequency (30 min / 10 min bins) against time and material dose,
             and its anneals with how they were done (temperature, minutes, flip)
    cycles   one row per material and stretch between anneals ("cycle"): the anneal that started it, dose, polarization
             (peak, hours to peak, end, slope with dose after the peak, peak / previous peak) and frequency (step at the start,
             drift during it, recovery fraction)
    segs     frequency drift: straight-line slope of f against material dose per cycle and sign
    steps    frequency step at an anneal: last 3 h of a sign before against the first 3 h after (skipping 30 min)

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
PSRC = {"rgc": "online area × offline CC (CLAS-note calibration), the RGC browser's pol_off",
        "g2p": "online area × the material's offline CC (the g2p online CCs are about twice too large)",
        "sane": "online area × Yale gain × the material's offline CC (the 2011 corrected online polarization), the SANE browser's pol_corr"}
FBIN = {"rgc": 1800, "g2p": 600, "sane": 600}
U8 = ("cup", "kind", "mat", "pos", "sp", "lab", "ch")
# How well an anneal worked, from the cycle after it (see classify)
RISE, RISE_DOSE, RISE_H = 0.08, 0.3, 2.0   # over-annealed: |P| climbs >= 8% to its peak, over >= 0.3 Pe/cm2 and >= 2 h,
BUILD = (2, 12)                             # counted from 2 h (NH3) / 12 h (ND3) into the run: the median DNP build-up to 90%
                                            # in these data (38 NH3 and 6 ND3 rebuilds from near zero)
UNDER = 0.9                                 # under-annealed: peak below 90% of the previous peak (same sign for ND3)
ODD = 0.5                                   # a peak below half of that, or of the level just before the anneal: not the anneal
MIN_DOSE, MIN_BINS = 0.5, 6


def col(site, name):
    b = zlib.decompress(open(os.path.join(site, "data", "col", name + ".bin"), "rb").read())
    return np.frombuffer(b, np.float64 if name == "t" else np.uint8 if name in U8 else np.float32)


def meta(site):
    return json.load(open(os.path.join(site, "data", "meta.json"), encoding="utf-8"))


def fnum(s):
    m = re.search(r"[\d.]+", str(s or ""))
    return float(m.group()) if m else None


# ---------------------------------------------------------------------------------------------------------- loaders
# Each returns events (t, f GHz or nan, P % signed or nan, material key, material dose Pe/cm2), the anneals
# [{t, mats, T, min, flip, label}] and material info {key: {type, field}}.

def load_rgc(proj):
    """RGC: one cell in the beam at a time (cell log stays). Material = the oldest fill its contents came from."""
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
    t, sp, f, pol = col(site, "t"), col(site, "sp"), col(site, "uwave_freq"), col(site, "pol_off")
    name = lambda fid: (lambda r: f'{r["material"]} (cell {r["cell"]})')(fills[chain(fid)[-1]])
    info, parts, stays = {}, [], {}
    prev = None                                   # material of the previous beam row, whatever the sample
    for s in sorted((s for s in cl if s["beam"] and s["t"] is not None and not s["post"]), key=lambda s: s["t"]):
        fid = s.get("_fill")
        key = name(fid) if fid is not None else None
        after_other, prev = prev != key, key
        if key is None:
            continue
        sel = np.nonzero((t >= s["t"]) & (t < s["t_end"]) & (sp == (0 if s["type"] == "NH3" else 1)))[0]
        if not len(sel):
            continue
        info[key] = {"type": s["type"], "field": 5.0}
        dd = dose(fid, s["t"]) + np.interp(t[sel], tt, cum) - D(s["t"])
        parts.append((t[sel], f[sel].astype(float), pol[sel].astype(float) * 100, np.full(len(sel), key, object), dd))
        stays.setdefault(key, []).append({"t0": float(t[sel].min()), "t1": float(t[sel].max()), "cell": s["cell"],
                                          "anneal": s["anneal"], "after_other": after_other})
    ev = tuple(np.concatenate([p[k] for p in parts]) for k in range(5))
    ann = []
    for a in m["anneals"]:
        if a["fill"] is None:
            continue
        key, ta, moved = name(a["fill"]), a["t"], None
        if not a["time_known"]:
            ta, moved = place_anneal(ev, key, ta, [p["t0"] for p in m["periods"] if p["sp"] == a["sp"]])
            if moved:
                fmt = lambda x: dt.datetime.fromtimestamp(x, dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
                print(f"rgc: anneal {a['id']} ({key}) logged {fmt(a['t'])} without a time, placed at {fmt(ta)}")
        ann.append({"t": ta, "mats": [key], "T": 87.0, "min": a["bath_min"], "flip": bool(a.get("flip")), "kind": "anneal",
                    "label": (f'{a["bath_min"]} min' if a["bath_min"] else "time not recorded") + " in liquid argon (87 K)",
                    "src": "cell log" + (", time from the polarization record" if moved else "")})
    # A cell taken out of the beam is stored in liquid argon (87 K) until it goes back in: a long anneal at the same
    # temperature as the logged ones. Each return after another sample was in the beam starts a cycle, marked as storage,
    # with the time out (last reading before to first after) as its duration.
    for key, ss in stays.items():
        for p, s in zip(ss, ss[1:]):
            if s["after_other"] and not s["anneal"]:
                out_d = (s["t0"] - p["t1"]) / 86400
                where = f', back in cell {s["cell"]}' if s["cell"] != p["cell"] else ""
                ann.append({"t": s["t0"], "mats": [key], "T": 87.0, "min": round(out_d * 1440), "flip": None, "kind": "storage",
                            "label": f"stored in liquid argon (87 K) for {out_d:.1f} d{where} (cell change)",
                            "src": "cell log; duration is the time out of the beam"})
    return ev, ann, info


def place_anneal(ev, key, t_log, period_starts, gap=1800):
    """Time of an anneal whose cell-log row has no time (logged at noon). While the cell is out, the material's
    polarization readings stop or drop to ~0 (|P| < 2%). Candidates are such dead stretches starting within 18 h of the
    logged noon. Preferred: one at whose end a new CLAS-note calibration period of the species starts. Otherwise the
    longest one across which polarization changes sign or comes back lower (an unchanged value is a gap in the record).
    Returns its end (back in the beam), else the logged time."""
    t, _, P, k, _ = ev
    s = (k == key) & np.isfinite(P) & (np.abs(P) >= 2) & (np.abs(P) <= 100)
    tl, pl = t[s], P[s]
    o = np.argsort(tl)
    tl, pl = tl[o], pl[o]
    cand = [i for i in np.nonzero(np.diff(tl) > gap)[0] if abs(tl[i] - t_log) <= 18 * H]
    span = lambda i: tl[i + 1] - tl[i]
    period = [i for i in cand if any(tl[i] < p <= tl[i + 1] + H for p in period_starts)]
    change = [i for i in cand if np.sign(pl[i + 1]) != np.sign(pl[i]) or abs(pl[i + 1]) < 0.8 * abs(pl[i])]
    best = max(period or change, key=span, default=None)
    return (float(tl[best + 1]), True) if best is not None else (t_log, False)


def load_two_cup(site, exp):
    """g2p, SANE: two cups share one EIO. A reading belongs to the cup whose material was most recently gaining dose
    (the one in the beam); the other cup's events are dropped."""
    m = meta(site)
    t, kind, mat = col(site, "t"), col(site, "kind"), col(site, "mat")
    f, dm = col(site, "uwave_freq").astype(float), col(site, "dose_mat").astype(float)
    mats = {x["id"]: x for x in m["materials"]}
    if exp == "g2p":
        area = col(site, "area").astype(float)
        cc = np.array([np.nan] + [mats[i]["cc_off"] if i in mats and mats[i].get("cc_off") else np.nan for i in range(1, 256)])
        P = area * cc[mat]
    else:
        P = col(site, "pol_corr").astype(float)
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
    span = {x: (mats[x].get("t0", 0) - 86400, (mats[x].get("t1") or 1e12) + 86400) for x in dose_ff}
    keep, dose = [], []
    for i in np.nonzero((kind == 0) & (mat > 0))[0]:
        mid, ti = int(mat[i]), t[i]
        if mid not in dose_ff:
            continue
        a = active(ti, [x for x in dose_ff if span[x][0] <= ti <= span[x][1]])
        if a is not None and a != mid:
            continue
        keep.append(i)
        tm, dfill = dose_ff[mid]
        dose.append(float(np.interp(ti, tm, dfill)))
    keep = np.array(keep)
    ev = (t[keep], np.where(f[keep] > 1, f[keep], np.nan), P[keep], np.array([label(int(x)) for x in mat[keep]], object), np.array(dose))
    info = {}
    for x in mats:
        fld = 5.0
        if exp == "g2p":
            cfg = next((c for c in m["configs"] if c.get("name") == mats[x].get("config_name")), {})
            fld = 2.5 if "2.5" in str(cfg.get("name") or cfg.get("field") or "") else 5.0
        info[label(x)] = {"type": "NH3", "field": fld}
    ann = []
    for an in m["anneals"]:
        for x in an.get("materials") or []:
            if x not in mats:
                continue
            bot = mats[x]["cup"] == "bot"
            if exp == "g2p":
                T = an.get("plat_bot" if bot else "plat_top") or fnum(an.get("temp2" if bot else "temp1")) or fnum(an.get("temp1"))
                mn = an.get("plat_min_bot" if bot else "plat_min_top") or fnum(an.get("duration"))
                src = "temperature log" if an.get("plat_top") else "anneal table" if an.get("temp1") else None
            else:
                T = (an.get("bot_pt") if bot else None) or an.get("top_pt")
                mn = an.get("goal_min")
                src = "anneal list (set point and goal time)"
            lab = ", ".join(s for s in (f"{T:g} K" if T else None, f"{mn:g} min" if mn else None) if s) or "no record"
            ann.append({"t": at(an), "mats": [label(x)], "T": T, "min": mn, "flip": None, "label": lab, "src": src if T else None})
    return ev, ann, info


# ---------------------------------------------------------------------------------------------------------- analysis
def bins(t, y, d, width, minn=2):
    """Median y and dose in fixed time bins: [[t, y, dose, n], ...]."""
    if not len(t):
        return []
    b = np.floor(t / width).astype(np.int64)
    o = np.argsort(b, kind="stable")
    b, t, y, d = b[o], t[o], y[o], d[o]
    cut = np.nonzero(np.diff(b))[0] + 1
    out = []
    for tt, yy, dd in zip(np.split(t, cut), np.split(y, cut), np.split(d, cut)):
        if len(tt) >= minn:
            out.append([float(np.median(tt)), float(np.median(yy)), float(np.median(dd)), len(tt)])
    return out


def analyse(exp, ev, ann, info):
    t, f, P, key, dose = ev
    o = np.argsort(t, kind="stable")
    t, f, P, key, dose = t[o], f[o], P[o], key[o], dose[o]
    hasf = np.isfinite(f)
    hi = f > 100
    goodf = hasf & np.where(hi, (f > 139.8) & (f < 140.8), (f > 69.7) & (f < 70.6))
    split = np.where(hi, 140.3, 70.2)
    sign = np.where(f > split, -1, 1)            # the frequency decides which sign is pumped; the NMR sign lags it
    amb = goodf & (np.abs(f - split) < np.where(hi, 0.015, 0.0075))
    n_glitch, n_amb = int((hasf & ~goodf).sum()), int(amb.sum())
    goodf &= ~amb
    goodP = np.isfinite(P) & (np.abs(P) <= 100)
    mats, segs, steps, cycles = [], [], [], []
    for k in sorted(set(key), key=lambda k: t[key == k].min()):
        s = key == k
        sf, sp = s & goodf, s & goodP
        if sf.sum() < 50 and sp.sum() < 50:
            continue
        inf = info.get(k, {"type": "NH3", "field": 5.0})
        field = 2.5 if (sf.any() and hi[sf].mean() < 0.5) else inf["field"]
        group = "ND3" if inf["type"] == "ND3" else "NH3 2.5 T" if field == 2.5 else "NH3 5 T"
        an = sorted((a for a in ann if k in a["mats"]), key=lambda a: a["t"])
        seen = set()
        an = [a for a in an if not (a["t"] in seen or seen.add(a["t"]))]
        at = [a["t"] for a in an]
        Dk = lambda ts: float(np.interp(ts, t[s], dose[s]))
        ok = sp & sf & (np.abs(P) > 5)
        agree = float(((P[ok] < 0) == (sign[ok] < 0)).mean()) if ok.sum() > 20 else None
        # plot bins
        fpts = []
        for sg in (1, -1):
            ss = sf & (sign == sg)
            fpts += [[round(b[0]), round(b[1], 4), round(b[2], 3), sg] for b in bins(t[ss], f[ss], dose[ss], FBIN[exp])]
        fpts.sort()
        ppts = [[round(b[0]), round(b[1], 1), round(b[2], 3), b[3]] for b in bins(t[sp], P[sp], dose[sp], H, 3)]
        tf, hf = t[sf], hi[sf]

        def field_at(ts):   # True = 5 T, False = 2.5 T, None = no frequency reading within 2 h
            if not len(tf):
                return None
            i = int(np.clip(np.searchsorted(tf, ts), 1, len(tf) - 1))
            i = i if abs(tf[i] - ts) < abs(tf[i - 1] - ts) else i - 1
            return bool(hf[i]) if abs(tf[i] - ts) < 2 * H else None
        mats.append({"exp": exp, "key": k, "type": inf["type"], "field": field, "group": group,
                     "dose_max": round(float(dose[s].max()), 2), "n": int(s.sum()), "nf": int(sf.sum()), "agree": agree,
                     "fpts": fpts, "ppts": ppts,
                     "anneals": [{"t": a["t"], "dose": round(Dk(a["t"]), 3), "T": a["T"], "min": a["min"], "flip": a["flip"],
                                  "label": a["label"], "src": a.get("src"), "kind": a.get("kind", "anneal")} for a in an]})
        edges = [-np.inf] + at + [np.inf]     # the 30 min skip after edges[j] only matters after a real anneal
        # frequency drift per cycle and sign, and steps at anneals
        seg_of, step_of = {}, {}
        for j in range(len(edges) - 1):
            for sg in (1, -1):
                ss = sf & (sign == sg) & (t > edges[j] + 0.5 * H) & (t < edges[j + 1])
                if ss.sum() < 20 or len(set(hi[ss])) > 1 or np.ptp(dose[ss]) <= 0.5:
                    continue
                x = {"exp": exp, "mat": k, "seg": j, "sign": sg, "n": int(ss.sum()), "d0": round(float(dose[ss].min()), 2),
                     "d1": round(float(dose[ss].max()), 2), "slope": round(float(np.polyfit(dose[ss], f[ss], 1)[0] * 1e3), 2)}
                segs.append(x)
                seg_of[(j, sg)] = x
        for j, ta in enumerate(at):
            for sg in (1, -1):
                b = sf & (sign == sg) & (t > edges[j] + 0.5 * H) & (t < ta)
                af = sf & (sign == sg) & (t > ta + 0.5 * H) & (t < edges[j + 2])
                if b.sum() < 5 or af.sum() < 5:
                    continue
                bb, aa = b & (t > t[b].max() - 3 * H), af & (t < t[af].min() + 3 * H)
                if hi[bb].mean() != hi[aa].mean():
                    continue
                fb, fa = float(np.median(f[bb])), float(np.median(f[aa]))
                x = {"exp": exp, "mat": k, "t": ta, "sign": sg, "n": j + 1, "fb": round(fb, 4), "fa": round(fa, 4),
                     "df": round((fa - fb) * 1e3, 1), "dose": round(Dk(ta), 2),
                     "lag_b": round((ta - t[b].max()) / H, 1), "lag_a": round((t[af].min() - ta) / H, 1), "label": an[j]["label"], "kind": an[j].get("kind", "anneal")}
                steps.append(x)
                step_of[(j + 1, sg)] = x
        # cycles
        # reference for recovery: the previous peak; for ND3 the previous peak of the same sign, since ND3 polarizes to about
        # 41% positive against 32% negative (NH3: 70% against 67%)
        prev_peak, prev_ref, last = None, None, {}
        for j in range(len(edges) - 1):
            c0, c1 = edges[j], edges[j + 1]
            saved = (prev_ref, dict(last))
            a = an[j - 1] if j else None
            # the field can change within a material's life (g2p ramped from 2.5 T to 5 T with materials still in place):
            # the cycle takes its majority field, and polarization bins whose nearest frequency reading (within 2 h) is at the
            # other field are left out of the cycle's numbers
            cf = sf & (t > c0) & (t < c1)
            chi = bool(hi[cf].mean() >= 0.5) if cf.any() else field == 5.0
            cgroup = "ND3" if inf["type"] == "ND3" else "NH3 5 T" if chi else "NH3 2.5 T"
            pb = [b for b in ppts if c0 + 0.5 * H < b[0] < c1 and field_at(b[0]) in (None, chi)]
            cy = {"exp": exp, "mat": k, "group": cgroup, "j": j, "t0": round(float(c0 if j else t[s].min())), "t1": round(float(c1 if j < len(at) else t[s].max())),
                  "T": a and a["T"], "min": a and a["min"], "flip": a and a["flip"], "label": a and a["label"], "src": a and a.get("src"), "kind": a and a.get("kind", "anneal"),
                  "d0": round(Dk(c0 if j else t[s].min()), 2), "d1": round(Dk(min(c1, t[s].max())), 2)}
            cy["dgain"] = round(cy["d1"] - cy["d0"], 2)
            cy["dprev"] = cycles[-1]["dgain"] if j and cycles and cycles[-1]["mat"] == k else None
            if len(pb) >= 3:
                y = np.abs(np.array([b[1] for b in pb]))
                ys = np.array([np.median(y[max(0, i - 1):i + 2]) for i in range(len(y))])   # 3-bin running median
                ip = int(np.argmax(ys))
                sg_n = np.sign([b[1] for b in pb])
                # after the peak, follow it only while the sign holds and |P| stays above 30% of the peak: a flip inside the
                # cycle (polarization reversing through zero) is not decay with dose
                psg, stop = np.sign(pb[ip][1]), len(pb)
                for i in range(ip, len(pb)):
                    if np.sign(pb[i][1]) != psg or abs(pb[i][1]) < 0.3 * ys[ip]:
                        stop = i
                        break
                after = pb[ip:stop]
                cy.update({"peak": round(float(ys[ip]), 1), "h_peak": round((pb[ip][0] - (c0 if j else pb[0][0])) / H, 1),
                           "t_peak": round(pb[ip][0]), "d_peak": round(pb[ip][2], 2), "p_end": round(float(np.median(np.abs([b[1] for b in after[-3:]]))), 1),
                           "psign": int(psg), "flip_in": stop < len(pb), "nbins": len(pb)})
                da = np.array([b[2] for b in after])
                if len(after) >= 6 and np.ptp(da) > 0.5:
                    cy["pslope"] = round(float(np.polyfit(da, np.abs([b[1] for b in after]), 1)[0]), 2)
                if prev_peak:
                    cy["ratio"] = round(cy["peak"] / prev_peak, 3)
                prev_peak = cy["peak"]
                # the run of same-sign, polarizing bins that leads up to the peak: where it starts and from what level
                y_raw, k0 = np.abs([b[1] for b in pb]), ip
                while k0 and sg_n[k0 - 1] == psg and y_raw[k0 - 1] > max(5, 0.3 * ys[ip]):
                    k0 -= 1
                # skip the DNP build-up: a rise within BUILD hours of the run's start is not dose at work
                k1 = next((i for i in range(k0, ip + 1) if pb[i][0] >= pb[k0][0] + BUILD[inf["type"] == "ND3"] * H), ip)
                p0 = float(np.median(y_raw[k1:min(k1 + 3, ip + 1)]))
                cy.update({"p0": round(p0, 1), "rise": round(1 - p0 / ys[ip], 3), "d_rise": round(pb[ip][2] - pb[k1][2], 2),
                           "h_rise": round((pb[ip][0] - pb[k1][0]) / H, 1)})
                ref = last.get(psg) if inf["type"] == "ND3" else prev_ref
                if ref:
                    cy["rref"] = round(cy["peak"] / ref, 3)
                last[psg] = prev_ref = cy["peak"]
            else:
                prev_peak, prev_ref, last = None, None, {}
            for sg, nm in ((1, "pos"), (-1, "neg")):
                st, sd, sdp = step_of.get((j, sg)), seg_of.get((j, sg)), seg_of.get((j - 1, sg))
                if sd:
                    cy[f"drift_{nm}"] = round(-sd["slope"] * sg, 2)        # MHz per Pe/cm2 away from the other sign
                if st:
                    cy[f"step_{nm}"] = round(st["df"] * sg, 1)             # MHz toward the other sign
                    if sdp:
                        away = -sdp["slope"] * sg * (sdp["d1"] - sdp["d0"])
                        if away > 5:
                            cy[f"rec_{nm}"] = round(cy[f"step_{nm}"] / away, 2)
            if j:
                cy["cls"], cy["why"] = classify(cy, cycles[-1] if cycles and cycles[-1]["mat"] == k else None)
                if cy["why"].endswith("before the anneal"):   # a peak set aside as not the anneal's doing is no reference either
                    prev_ref, last = saved
            cycles.append(cy)
    return {"name": NAMES[exp], "long": LONG[exp], "psrc": PSRC[exp], "n_events": int(len(t)), "n_freq": int(goodf.sum()),
            "n_glitch": n_glitch, "n_ambiguous": n_amb, "n_anneals": len({a["t"] for a in ann if a.get("kind", "anneal") == "anneal"}),
            "n_storage": len({a["t"] for a in ann if a.get("kind") == "storage"})}, mats, segs, steps, cycles


def classify(cy, prev):
    """How well the anneal (or RGC cell change) that started this cycle worked, from the polarization after it.

    over          too strong: too few radicals left, so |P| starts low and climbs with dose to its peak before it decays
    under         too weak: |P| peaks at once, below 90% of the previous peak (of the same sign for ND3), then decays
    good          |P| peaks at once, within 10% of that peak or above it, then decays
    inconclusive  too little data or dose to tell, no earlier peak, or a peak so low that something
                  other than the anneal is at work (polarizing at a poor frequency, say)
    """
    if "peak" not in cy or cy["nbins"] < MIN_BINS:
        return "inconclusive", "too few polarization readings"
    if cy["dgain"] < MIN_DOSE:
        return "inconclusive", f"only {cy['dgain']:.2f} Pe/cm² in the cycle"
    floor = max(x for x in (cy.get("rref") and cy["peak"] / cy["rref"], prev and prev.get("p_end"), 0) if x is not None)
    if cy["peak"] < ODD * floor:
        return "inconclusive", f"peak {cy['peak']:.0f}% is under half of the {floor:.0f}% before the anneal"
    if cy["rise"] >= RISE and cy["d_rise"] >= RISE_DOSE and cy["h_rise"] >= RISE_H:
        return "over", f"|P| climbed from {cy['p0']:.0f}% to {cy['peak']:.0f}% over {cy['d_rise']:.2f} Pe/cm² ({cy['h_rise']:.0f} h)"
    if cy.get("rref") is None:
        return "inconclusive", "no earlier peak to compare with"
    if cy["rref"] < UNDER:
        return "under", f"peak {cy['peak']:.0f}% is {100 * cy['rref']:.0f}% of the previous peak" + (" of the same sign" if cy["group"] == "ND3" else "")
    return "good", f"peak {cy['peak']:.0f}% is {100 * cy['rref']:.0f}% of the previous peak" + (" of the same sign" if cy["group"] == "ND3" else "")


CLS = ("under", "good", "over")


def trend_p(groups, n=20000, seed=1):
    """One-sided Jonckheere-Terpstra permutation p-value that values rise in the order of the groups."""
    v = np.concatenate([np.asarray(g, float) for g in groups])
    lab = np.repeat(np.arange(len(groups)), [len(g) for g in groups])
    C = (v[None, :] > v[:, None]) + 0.5 * (v[None, :] == v[:, None])   # C[a, b]: b above a
    stat = lambda L: float((C * (L[:, None] < L[None, :])).sum())
    obs, rng = stat(lab), np.random.default_rng(seed)
    return round(float(np.mean([stat(rng.permutation(lab)) >= obs for _ in range(n)])), 4)


def effect(cycles):
    """Frequency step at an anneal by how well the anneal worked: bath anneals (not RGC cell changes), both species."""
    out = {}
    for f in ("step", "rec"):
        g = [[c[f"{f}_{nm}"] for c in cycles if c.get("cls") == k and c["kind"] == "anneal" for nm in ("pos", "neg") if f"{f}_{nm}" in c]
             for k in CLS]
        out[f] = {"med": [round(float(np.median(x)), 2) if x else None for x in g], "n": [len(x) for x in g],
                  "p": trend_p([x for x in g if x])}
    return out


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
    src = {"rgc": load_rgc(a.rgc), "g2p": load_two_cup(os.path.join(a.g2p, "site"), "g2p"),
           "sane": load_two_cup(os.path.join(a.sane, "site"), "sane")}
    out = {"generated": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "exps": {}, "mats": [], "cycles": [],
           "segs": [], "steps": [],
           "sources": {k: meta(os.path.join(p, "site"))["generated"] for k, p in (("rgc", a.rgc), ("g2p", a.g2p), ("sane", a.sane))}}
    for exp, (ev, ann, info) in src.items():
        e, mats, segs, steps, cycles = analyse(exp, ev, ann, info)
        out["exps"][exp] = e
        for k, v in (("mats", mats), ("segs", segs), ("steps", steps), ("cycles", cycles)):
            out[k] += v
        print(f"{exp}: {e['n_events']} events ({e['n_freq']} with frequency), {len(mats)} materials, {e['n_anneals']} anneals, {e['n_storage']} cell-change storages, "
              f"{len(cycles)} cycles ({sum('peak' in c for c in cycles)} with a polarization peak), {len(steps)} frequency steps; "
              f"dropped {e['n_glitch']} glitches, {e['n_ambiguous']} ambiguous")
    for sg, nm in ((1, "positive"), (-1, "negative")):
        sl = np.array([x["slope"] for x in out["segs"] if x["sign"] == sg])
        df = np.array([x["df"] for x in out["steps"] if x["sign"] == sg])
        print(f"{nm}: frequency drift median {np.median(sl):+.1f} MHz per Pe/cm2, outward in {int((sl * sg < 0).sum())}/{len(sl)}; "
              f"step at anneal median {np.median(df):+.1f} MHz, toward the other sign in {int((df * sg > 5).sum())}/{len(df)}")
    for g in ("NH3 5 T", "NH3 2.5 T", "ND3"):
        cs = [c for c in out["cycles"] if c["group"] == g]
        r = np.array([c["ratio"] for c in cs if "ratio" in c])
        ps = np.array([c["pslope"] for c in cs if "pslope" in c])
        print(f"{g}: {len(cs)} cycles; peak / previous peak median {np.median(r) if len(r) else float('nan'):.2f} "
              f"(higher in {int((r > 1).sum())}/{len(r)}); P after the peak falls with dose in {int((ps < 0).sum())}/{len(ps)} cycles")
    for sp in ("NH3", "ND3"):
        cs = [c for c in out["cycles"] if c.get("cls") and (c["group"] == "ND3") == (sp == "ND3")]
        print(f"{sp} anneals: " + ", ".join(f"{k} {sum(c['cls'] == k for c in cs)}" for k in (*CLS, "inconclusive")))
    out["effect"] = effect(out["cycles"])
    e = out["effect"]
    print("bath anneals, frequency step by under / good / over: median " + " / ".join(map(str, e["step"]["med"])) +
          f" MHz (n {e['step']['n']}, trend p {e['step']['p']}); drift undone " + " / ".join(map(str, e["rec"]["med"])) +
          f" (n {e['rec']['n']}, p {e['rec']['p']})")
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, "uwave.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, separators=(",", ":"), allow_nan=False)
    print(f"wrote {path} ({os.path.getsize(path) / 1e3:.0f} kB)")
    stamp_assets(os.path.dirname(os.path.abspath(a.out)))


if __name__ == "__main__":
    main()
