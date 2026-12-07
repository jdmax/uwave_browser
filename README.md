# Dose, Anneals and Microwave Frequency

A static web page on how polarization and the DNP microwave (EIO) frequency of three JLab polarized NH₃/ND₃ targets
changed with radiation dose and anneals: CLAS12 Run Group C (Hall B, 2022–23), g2p/GEp (Hall A, 2012) and SANE (Hall C,
2009). The data are split into **cycles**: one material from one anneal to the next. Each cycle records how its anneal was
done, how polarization built up and decayed with dose, and how the microwave frequency moved.

The page has five parts:

* **Anneal results.** Every anneal and RGC cell change, classed by what polarization did next (good, under-annealed,
  over-annealed or inconclusive), NH₃ and ND₃ apart, with the frequency step at each anneal by class and a table of how each
  class was annealed and behaved.
* **By material.** Polarization and the two microwave frequencies (one per polarization sign) against material dose or date,
  with anneal badges shaded by temperature and the peak of each cycle marked. Clicking a badge or peak zooms to that cycle and
  shows its numbers.
* **Across experiments.** Four plots, filtered by material group (NH₃ 5 T, NH₃ 2.5 T, ND₃) and experiment:
  1. each material's cycle peaks against dose;
  2. polarization recovery at each anneal, against dose, coloured by anneal temperature and sized by duration;
  3. the fraction of frequency drift each anneal undid;
  4. frequency step against polarization recovery, with the frequency drift between anneals alongside.

  Every point opens its cycle.
* **Cycles.** The sortable cycle table behind the plots.
* **About the data.** Sources and method.

**Live page: https://jdmax.github.io/uwave_browser/**

The page needs no server-side code. It is published with GitHub Pages, and `site/` can also be copied to any web space
such as `public_html`.

## Layout

```
tools/build.py                 the three polarization browsers' site/data -> site/data/uwave.json
site/                          the web page: index.html, app.js, style.css, LICENSE.txt, data/uwave.json (~590 kB)
.github/workflows/pages.yml    publishes site/ to GitHub Pages on every push to main that changes it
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
an earlier copy fetch the new one. Commit `site/data/uwave.json` with the code: GitHub can't rebuild it, because the inputs
are local.

## Publish

**GitHub Pages.** The repository is https://github.com/jdmax/uwave_browser, and its Settings → Pages → Source is set to
**GitHub Actions**. Every push to `main` that changes `site/` redeploys the page at https://jdmax.github.io/uwave_browser/.
The runs are under the repository's Actions tab, and a run can be started by hand there ("Run workflow").

**Other web space.** Copy the contents of `site/`, for example `robocopy site \\<server>\public_html\uwave_browser /MIR`.

The page loads its data with `fetch`, so it must be served over HTTP(S). Opening `index.html` from disk won't work.
To preview locally: `cd site; ..\..\rgc_browser\.venv\Scripts\python -m http.server 8765`, then open http://127.0.0.1:8765/.

## Method

* **Material in the beam.** RGC: the cell in the beam (cell log), events of its NMR channel. g2p and SANE share one EIO and
  NMR between two cups. Each event goes to the cup whose material was most recently gaining dose (the one in the beam), and
  the other cup's events are dropped.
* **Material dose.** RGC: the TGT:PT12:Target_Dose PV (beam current scaled to it before Jul 28, 2022), followed through
  transfers between cells, as in the RGC browser's Anneals table. Materials are named by the oldest fill their contents came
  from. g2p and SANE: each browser's offline `dose_mat`, carried forward between offline points.
* **Polarization.** Offline-calibrated, with full coverage:
  * RGC: `pol_off` (online area × CLAS-note CC; the CLAS-note calibration constants are authoritative).
  * g2p: online area × the material's `cc_off` (the g2p online CCs give about twice the offline polarization).
  * SANE: `pol_corr` (online area × Yale gain × the material's offline CC, the 2011 corrected online values).

  |P| > 100% is dropped as a glitch, and 1 h medians with at least 3 events are used.
* **How anneals were done.**
  * RGC: liquid argon (87 K) and the logged bath minutes. Most cell-log anneal rows have a date but no time (logged at
    noon). These are placed at the end of a gap in the material's polarization readings on that day: preferably one at whose
    end a new CLAS-note calibration period starts, else the longest one across which |P| changes sign or comes back lower.
  * RGC cell changes: a cell out of the beam waits in liquid argon (87 K), so each return of a material to the beam after
    another sample is a storage anneal (`kind: "storage"`), 87 K for the time out (last reading before to first after).
    g2p and SANE have two cups on one insert; the cup out of the beam stays cold, so a cup change is not an anneal.
  * g2p: plateau temperature and minutes from the anneal temperature logs, else the anneal table.
  * SANE: the anneal list's set point (top Pt sensor, or bottom for the bottom cup where given) and goal minutes.
* **Microwave sign.** From the frequency: above 140.3 GHz (70.2 GHz at 2.5 T) pumps negative polarization. The NMR sign lags it
  after flips. Readings within 15 MHz (7.5 MHz) of the split, and counter glitches outside 139.8–140.8 GHz (69.7–70.6 GHz),
  are dropped.
* **Cycles.** Cut at each anneal of the material; cycle 0 is the fresh material. Each cycle takes its majority field from its
  frequency readings, because g2p ramped from 2.5 T to 5 T with materials in place. Polarization bins whose nearest frequency
  reading within 2 h is at the other field are left out. Per cycle:
  * `peak`: the highest 3-bin running median of |P|, from 30 min after the anneal, with `t_peak` and `d_peak`.
  * `p_end` and `pslope` (%/Pe/cm²): taken after the peak, following it only while the sign holds and |P| > 30% of the peak.
    `flip_in` marks a sign flip inside the cycle.
  * `ratio`: peak / previous cycle's peak.
  * `step_pos|neg`: the frequency step at the anneal, MHz toward the other sign.
  * `drift_pos|neg`: the frequency slope against dose during the cycle, MHz per Pe/cm² away from the other sign.
  * `rec_pos|neg`: the step divided by the previous cycle's drift away (its slope × dose span), when that drift exceeds 5 MHz.
* **Anneal classes (`cls`, `why`).** Each cycle after an anneal or cell change gets one class, tested in this order:
  * inconclusive: fewer than 6 hourly readings, less than 0.5 Pe/cm² in the cycle, or a peak under half of the level before
    the anneal (the reference peak or the previous cycle's `p_end`), as in RGC ND₃ periods D02 and D04. Such a peak is not
    used as a later reference.
  * over-annealed: |P| rises at least 8% to its peak (`rise`), over at least 0.3 Pe/cm² (`d_rise`) and 2 h (`h_rise`),
    counted from `p0`: the level 2 h (NH₃) or 12 h (ND₃) into the run of same-sign readings above 30% of the peak that leads
    to it. Those are the median times to 90% of a plateau in these data (38 NH₃ and 6 ND₃ rebuilds from near zero).
    A climb is not over-annealing, and the test falls through, if the gains of fix retunes between the start of that run and
    the peak (`tune_rise`) leave less than 8%. It is inconclusive ("still improving with dose") if the peak is more than 5%
    above `rbest`, the best earlier peak of the material (same sign for ND₃).
  * otherwise `rref` = peak / previous peak; for ND₃ the previous peak of the same sign (RGC ND₃: median 41% positive,
    32% negative; NH₃: 70% and 67%). Under 0.9 is under-annealed, 0.9 or more is good, none is inconclusive. `rref_tuned`
    uses the peak plus the gain of a fix retune of the peak's sign made within 0.25 Pe/cm² after it with the frequency
    unchanged since the peak: a peak held down by a wrong setting is judged at what it would have reached.

  `effect` holds the frequency step and `rec` medians at bath anneals (not cell changes) by class, under / good / over, with a
  one-sided Jonckheere–Terpstra permutation p-value for a rise in that order.
* **Retunes (`tunes`).** A move of one sign's frequency by 5 MHz or more (3 MHz at 2.5 T) between 10 min medians; moves less
  than 1.5 h apart are one retune (`moves`). |P| of that sign is averaged over a window before (`pb`) and after (`pa`) it,
  past a settling time: 1 h windows after 0.5 h for NH₃, 3 h after 1 h for ND₃. `trend` is the fit of |P| before carried
  forward; `gain` is the smaller of `pa − pb` and `pa − trend` when both have the same sign, else 0. Retunes within the DNP
  build-up after an anneal or flip, across a change of dose rate of more than 3×, or after which |P| fell below half,
  are skipped. `tune_null` holds the same
  measurement at hourly times with no move (`n`, `p5`, `p95`, `sd` per species); `kind` is fix (gain > p95), undo (a fix that
  reverses a worse move less than 6 h earlier), worse (gain < p5) or none. `held_h` is how long the wrong setting stood.
  Cycles carry `n_tunes` and `tune_gain` (the sum of their retunes' gains).
* **Preparation dose (`prep`, `prep_why`).** From a material's first cycle: under (it climbs, or for ND₃ a later peak reaches
  1.3× the first), over (it comes back higher after its first anneal), ok, unknown, or reload when the material had been
  used before (`reload`; `irr` is the recorded irradiation).
* **Frequency drift (`segs`).** A straight-line fit of frequency against material dose per cycle and sign: at least 20 readings
  (from 30 min after the anneal) spanning more than 0.5 Pe/cm².
* **Frequency steps (`steps`).** The median of the last 3 h of a sign before the anneal against the first 3 h after it
  (skipping 30 min), in adjacent cycles at the same field. `lag_b` / `lag_a` give the gap to those readings in hours.

Notes:
* The frequency is the operators' setting, not a measured optimum. The step at an anneal therefore includes any retuning done
  then.
* Crews made anneals hotter and longer as dose built up, so anneal temperature and duration partly reflect how damaged the
  material already was.
* The CLAS note's CC for RGC ND₃ periods D02 (Jul 28 – Aug 1, 2022) and D04 (Aug 8 – Sep 6) is −3.35 and −3.08 against
  −14.5 online, so those cycles' offline polarization is about four times lower than online.
* The classes depend on their thresholds. Against the median of all earlier peaks instead of the previous one, 13 of 16 NH₃
  under-anneals stay under, but all 3 ND₃ under-anneals become good. A frequency step of zero can mean nobody retuned.

## Data format (site/data/uwave.json)

* `exps.<rgc|g2p|sane>`: `name`, `long`, `psrc` (polarization source), `n_events`, `n_freq`, `n_glitch`, `n_ambiguous`,
  `n_anneals`, `n_storage`.
* `mats`: `exp`, `key`, `type`, `field`, `group`, `dose_max`, `n`, `nf`, `agree` (NMR-sign agreement), `irr`, `reload`, `prep`, `prep_why`, and:
  * `ppts`: [[t, P % signed, dose Pe/cm², events]], 1 h medians;
  * `fpts`: [[t, f GHz, dose, sign]], 30 min (RGC) or 10 min medians;
  * `anneals`: [{`t`, `dose`, `T`, `min`, `flip`, `label`, `src`, `kind`}].
* `cycles`: {`exp`, `mat`, `group`, `j`, `t0`, `t1`, `T`, `min`, `flip`, `label`, `src`, `kind` (anneal | storage), `d0`, `d1`, `dgain`, `dprev`, `peak`,
  `t_peak`, `d_peak`, `h_peak`, `p_end`, `pslope`, `psign`, `flip_in`, `ratio`, `step_*`, `drift_*`, `rec_*`, `p0`, `rise`, `d_rise`, `h_rise`, `rref`, `rref_tuned`, `rbest`,
  `nbins`, `n_tunes`, `tune_gain`, `tune_rise`, `cls`
  (under | good | over | inconclusive, after an anneal only), `why`}.
* `effect`: {`step`, `rec`}: {`med`, `n` (under, good, over), `p`}.
* `tunes`: {`exp`, `mat`, `nd`, `sign`, `t0`, `t1`, `f0`, `f1` (GHz), `out` (MHz away from the other sign), `pb`, `pa`, `trend`,
  `gain` (% polarization), `d`, `dd` (dose and dose across), `moves`, `kind`, `held_h`}; `tune_null`: {NH3, ND3}: {`n`, `p5`,
  `p95`, `sd`}.
* `segs`: {`exp`, `mat`, `seg` (cycle), `sign`, `n`, `d0`, `d1`, `slope` (MHz per Pe/cm²)}.
* `steps`: {`exp`, `mat`, `t`, `n` (anneal number), `sign`, `fb`, `fa` (GHz), `df` (MHz), `dose`, `lag_b`, `lag_a`, `label`}.
* `generated`, and `sources`: the build time of each browser export used.

## Author

Written in 2026 by J. Maxwell (https://orcid.org/0000-0003-2710-4646), [Jefferson Lab](https://www.jlab.org) Target Group.

## License

The code is under the MIT license (see [LICENSE](LICENSE); a copy is published as `site/LICENSE.txt`).
