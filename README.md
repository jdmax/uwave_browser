# Microwave Frequency, Dose and Anneals

A static web page on how the DNP microwave (EIO) frequency of three JLab polarized NH₃/ND₃ targets moved with radiation dose
and anneals: CLAS12 Run Group C (Hall B, 2022–23), g2p/GEp (Hall A, 2012) and SANE (Hall C, 2009). For each material it
shows the frequency against material dose or date, split by polarization sign, with the anneals marked. It also gives the
drift with dose between anneals and the step at each anneal for all three experiments.

The page needs no server-side code. Copy `site/` to any web space, such as `public_html`.

## Layout

```
tools/build.py     the three polarization browsers' site/data -> site/data/uwave.json
site/              the web page: index.html, app.js, style.css, LICENSE.txt, data/uwave.json (~440 kB)
```

It has no data of its own. It reads the exported data of the sibling projects:

```
../rgc_browser                  site/data (meta.json, col/*.bin), db/rgc.sqlite and tools/export.py (cell log, material
                                fills, TGT:PT12:Target_Dose) to follow material dose through cell transfers
../g2p_target/g2p_browser       site/data
../sane_browser/sane_browser    site/data
```

## Rebuild

Rebuild after any of the three browsers is re-exported. It uses the rgc_browser venv (numpy, tzdata) and takes about a minute:

```powershell
..\rgc_browser\.venv\Scripts\python tools\build.py
```

Options: `--rgc`, `--g2p`, `--sane` (project locations, defaults as above), `--out` (default `site/data`).
It prints the headline numbers and stamps `app.js` / `style.css` in `index.html` with a content hash, so browsers that cached
an earlier copy fetch the new one.

## Publish

Copy the contents of `site/` to a directory in your web space, for example:

```
robocopy site \\<server>\public_html\uwave_browser /MIR
```

The page loads its data with `fetch`, so it must be served over HTTP(S). Opening `index.html` from disk won't work.
To preview locally: `cd site; ..\..\rgc_browser\.venv\Scripts\python -m http.server 8765`, then open http://127.0.0.1:8765/.

## Method

* **Readings.** Every NMR event with a microwave frequency. RGC: the event's NMR channel must match the cell in the beam
  (cell log). g2p and SANE share one EIO between two cups. Each reading goes to the cup whose material was most recently
  gaining dose (the one in the beam), and the other cup's events are dropped.
* **Material dose.** RGC: the TGT:PT12:Target_Dose PV (beam current scaled to it before Jul 28, 2022), followed through
  transfers between cells, as in the RGC browser's Anneals table. Materials are named by the oldest fill their contents came
  from. g2p and SANE: each browser's offline `dose_mat`, carried forward between offline points.
* **Sign.** From the frequency. Above 140.3 GHz (70.2 GHz at 2.5 T) pumps negative polarization. Readings within 15 MHz
  (7.5 MHz) of the split are dropped as ambiguous. The NMR sign agrees for 99.5–100% of readings with |P| > 5% for every
  material with polarization data. The rest come just after flips, while the polarization is still reversing.
* **Glitches.** Readings outside 139.8–140.8 GHz (69.7–70.6 GHz) are dropped.
* **Drift (`segs`).** For each material, stretch between its anneals and sign: a straight-line fit of frequency against
  material dose. Kept when the stretch has at least 20 readings (from 30 min after the anneal) spanning more than 0.5 Pe/cm².
* **Steps (`steps`).** For each anneal and sign with readings in both adjacent stretches: the median of the last 3 h before
  the anneal against the first 3 h after it, skipping 30 min. `lag_b` / `lag_a` give the gap to those readings in hours.
* **Plot bins.** Medians in 30 min (RGC) or 10 min (g2p, SANE) bins per sign, for the per-material plot only. All the
  statistics use the individual readings.

The frequency is the operators' setting, not a measured optimum. The step at an anneal therefore includes any retuning that
was done then.

## Data format (site/data/uwave.json)

* `exps.<rgc|g2p|sane>`: `name`, `long`, `n_events`, `n_glitch`, `n_ambiguous`, `n_anneals`, and `mats`. Each material has
  `key`, `type`, `field`, `dose_max`, `n`, `agree` (NMR-sign agreement), `anneals` [{`t`, `dose`, `label`}] and `pts`
  [[t epoch s, f GHz, material dose Pe/cm², sign (+1 positive / −1 negative), anneals before]].
* `segs`: {`exp`, `mat`, `seg`, `sign`, `n`, `d0`, `d1`, `slope` (MHz per Pe/cm²)}.
* `steps`: {`exp`, `mat`, `t`, `n` (anneal number of the material), `sign`, `fb`, `fa` (GHz), `df` (MHz), `dose`, `lag_b`, `lag_a`, `label`}.
* `generated`, and `sources`: the build time of each browser export used.

## Author

Written in 2026 by J. Maxwell (https://orcid.org/0000-0003-2710-4646), [Jefferson Lab](https://www.jlab.org) Target Group.

## License

The code is under the MIT license (see [LICENSE](LICENSE); a copy is published as `site/LICENSE.txt`).
