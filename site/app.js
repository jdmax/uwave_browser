// Microwave frequency, dose and anneals: RGC, g2p/GEp and SANE. Data: data/uwave.json (tools/build.py).
'use strict';
const $ = s => document.querySelector(s);
const esc = v => String(v).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const EXPS = ['rgc', 'g2p', 'sane'];
const SHAPE = { rgc: 'c', g2p: 's', sane: 'd' };
const S = { d: null, exp: 'rgc', mat: null, x: 'dose', tz: 'America/New_York', hl: null, sort: ['date', 1] };

// ------------------------------------------------------------------ helpers
const med = a => { const b = [...a].sort((x, y) => x - y), n = b.length; return n ? (n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2) : NaN; };
const signed = (v, d = 0) => (v > 0 ? '+' : v < 0 ? '−' : '') + Math.abs(v).toFixed(d);
const fmtCache = {};
function fmtT(ts, tz = S.tz) {
  const key = tz;
  if (!fmtCache[key]) fmtCache[key] = new Intl.DateTimeFormat('en-CA', { timeZone: tz, hourCycle: 'h23', year: 'numeric',
    month: '2-digit', day: '2-digit', hour: '2-digit', minute: '2-digit' });
  return fmtCache[key].format(new Date(ts * 1000)).replace(',', '');
}
const tzName = () => S.tz === 'UTC' ? 'UTC' : 'ET';
function tzOffset(ts) {   // seconds to add to UTC to get local wall time in S.tz
  const p = Object.fromEntries(new Intl.DateTimeFormat('en-US', { timeZone: S.tz, hourCycle: 'h23', year: 'numeric', month: 'numeric',
    day: 'numeric', hour: 'numeric', minute: 'numeric', second: 'numeric' }).formatToParts(new Date(ts * 1000)).map(x => [x.type, x.value]));
  return (Date.UTC(+p.year, +p.month - 1, +p.day, +p.hour % 24, +p.minute, +p.second) / 1000) - Math.floor(ts);
}
function niceTicks(lo, hi, n) {
  const step = (hi - lo) / Math.max(1, n), p = 10 ** Math.floor(Math.log10(step));
  const m = [1, 2, 2.5, 5, 10].find(k => k * p >= step) * p, out = [];
  for (let v = Math.ceil(lo / m - 1e-9) * m; v <= hi + 1e-9; v += m) out.push(+v.toFixed(8));
  return out;
}
const tip = $('#tip');
function showTip(e, html) {
  tip.innerHTML = html; tip.hidden = false;
  const r = tip.getBoundingClientRect();
  let x = e.clientX + 14, y = e.clientY + 14;
  if (x + r.width > innerWidth - 8) x = e.clientX - r.width - 14;
  if (y + r.height > innerHeight - 8) y = e.clientY - r.height - 14;
  tip.style.left = x + 'px'; tip.style.top = y + 'px';
}
const hideTip = () => { tip.hidden = true; };
function nearest(svg, hits, e, rad) {
  const r = svg.getBoundingClientRect(), mx = e.clientX - r.left, my = e.clientY - r.top;
  let best = null, bd = rad * rad;
  for (const h of hits) { const d = (h.x - mx) ** 2 + (h.y - my) ** 2; if (d < bd) { bd = d; best = h; } }
  return best;
}
function mark(k, x, y, r, fill) {
  if (k === 's') return `<rect x="${x - r}" y="${y - r}" width="${2 * r}" height="${2 * r}" rx="1" fill="${fill}" stroke="var(--panel)" stroke-width="1.5"/>`;
  if (k === 'd') return `<path d="M${x} ${y - r * 1.35}L${x + r * 1.35} ${y}L${x} ${y + r * 1.35}L${x - r * 1.35} ${y}Z" fill="${fill}" stroke="var(--panel)" stroke-width="1.5"/>`;
  return `<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="var(--panel)" stroke-width="1.5"/>`;
}
const sgCol = sg => sg < 0 ? 'var(--neg)' : 'var(--pos)';
const sgName = sg => sg < 0 ? 'negative' : 'positive';
function fit(xs, ys) {
  const n = xs.length, mx = xs.reduce((a, b) => a + b) / n, my = ys.reduce((a, b) => a + b) / n;
  let sxx = 0, sxy = 0;
  for (let i = 0; i < n; i++) { sxx += (xs[i] - mx) ** 2; sxy += (xs[i] - mx) * (ys[i] - my); }
  const b = sxx ? sxy / sxx : 0;
  return [my - b * mx, b];
}
const matOf = (exp, key) => S.d.exps[exp].mats.find(m => m.key === key);

// ------------------------------------------------------------------ summary
function summary() {
  const d = S.d, f = sg => {
    const sl = d.segs.filter(x => x.sign === sg).map(x => x.slope), st = d.steps.filter(x => x.sign === sg).map(x => x.df);
    return { sl: med(sl), ns: sl.length, out: sl.filter(v => v * sg < 0).length, st: med(st), nd: st.length, tw: st.filter(v => v * sg > 5).length };
  };
  const p = f(1), n = f(-1);
  const fig = (sg, v, unit, l) => `<div class="fig"><div class="v" style="color:${sgCol(sg)}">${signed(v)}<small>${unit}</small></div><div class="l">${l}</div></div>`;
  $('#figs').innerHTML =
    fig(1, p.sl, 'MHz per Pe/cm²', `Positive polarization, drift with dose: down in ${p.out} of ${p.ns} stretches (median)`) +
    fig(-1, n.sl, 'MHz per Pe/cm²', `Negative polarization, drift with dose: up in ${n.out} of ${n.ns} stretches (median)`) +
    fig(1, p.st, 'MHz', `Positive polarization, step at an anneal: up in ${p.tw} of ${p.nd} (median)`) +
    fig(-1, n.st, 'MHz', `Negative polarization, step at an anneal: down in ${n.tw} of ${n.nd} (median)`);
  const e = d.exps;
  $('#stats').textContent = EXPS.map(k => `${e[k].name} ${e[k].n_events.toLocaleString()} readings, ${e[k].mats.length} materials, ${e[k].n_anneals} anneals`).join(' · ') +
    ` · dropped: ${EXPS.reduce((a, k) => a + e[k].n_glitch, 0)} glitches, ${EXPS.reduce((a, k) => a + (e[k].n_ambiguous || 0), 0)} ambiguous · built ${d.generated.slice(0, 10)}`;
}

// ------------------------------------------------------------------ explorer
function fillControls() {
  $('#expSeg').innerHTML = EXPS.map(k => `<button data-v="${k}" class="${k === S.exp ? 'on' : ''}" title="${esc(S.d.exps[k].long)}">${esc(S.d.exps[k].name)}</button>`).join('');
  const ms = S.d.exps[S.exp].mats;
  if (!ms.some(m => m.key === S.mat)) S.mat = ms.slice().sort((a, b) => b.anneals.length - a.anneals.length || b.pts.length - a.pts.length)[0].key;
  $('#matSel').innerHTML = ms.map(m => `<option value="${esc(m.key)}"${m.key === S.mat ? ' selected' : ''}>${esc(m.key)} · ${m.anneals.length} anneal${m.anneals.length === 1 ? '' : 's'} · ${m.dose_max} Pe/cm² · ${m.field}</option>`).join('');
  const m = matOf(S.exp, S.mat);
  const x = m.dose_max < 0.5 ? 'time' : S.x;
  document.querySelectorAll('#xSeg button').forEach(b => { b.classList.toggle('on', b.dataset.v === x); b.disabled = b.dataset.v === 'dose' && m.dose_max < 0.5; });
  document.querySelectorAll('#tzSeg button').forEach(b => b.classList.toggle('on', b.dataset.v === S.tz));
  const ag = m.agree == null ? 'no polarization above 5% to compare' : `NMR sign and frequency agree for ${(m.agree * 100).toFixed(1)}% of readings`;
  $('#exNote').textContent = `${m.n.toLocaleString()} readings. ${ag}.` + (m.dose_max < 0.5 ? ' No dose recorded for this material, so only the date axis is available.' : '') +
    ' Hover for values. Dots are medians of 30 min (RGC) or 10 min (g2p, SANE) bins.';
}
function drawEx() {
  const box = $('#ex'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const m = matOf(S.exp, S.mat), byDose = S.x === 'dose' && m.dose_max >= 0.5;
  const X = byDose ? p => p[2] : p => p[0], XA = a => byDose ? a.dose : a.t;
  const L = W < 520 ? 58 : 70, R = 14, T = 30, B = 40, G = 26, ph = (H - T - B - G) / 2;
  let x0 = Math.min(...m.pts.map(X), ...m.anneals.map(XA)), x1 = Math.max(...m.pts.map(X), ...m.anneals.map(XA));
  if (!(x1 > x0)) { x0 -= 1; x1 += 1; }
  const pad = (x1 - x0) * 0.02; x0 -= pad; x1 += pad;
  const sx = v => L + (v - x0) / (x1 - x0) * (W - L - R);
  let svg = '';
  const hits = [];
  for (const [sg, y0] of [[-1, T], [1, T + ph + G]]) {
    const pts = m.pts.filter(p => p[3] === sg), col = sgCol(sg);
    svg += `<rect x="${L}" y="${y0}" width="${W - L - R}" height="${ph}" fill="var(--canvas-bg)" stroke="var(--line)"/>`;
    if (!pts.length) { svg += `<text x="${(L + W - R) / 2}" y="${y0 + ph / 2 + 4}" text-anchor="middle">No ${sgName(sg)} polarization for this material</text>`; continue; }
    const fs = pts.map(p => p[1]).sort((a, b) => a - b), lo0 = fs[Math.floor(fs.length * 0.01)], hi0 = fs[Math.ceil(fs.length * 0.99) - 1];
    const yp = Math.max((hi0 - lo0) * 0.12, 0.01), lo = lo0 - yp, hi = hi0 + yp;
    const sy = v => y0 + ph - (Math.min(Math.max(v, lo), hi) - lo) / (hi - lo) * ph;
    for (const v of niceTicks(lo, hi, ph < 170 ? 3 : 5)) svg += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="var(--track)"/><text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${v.toFixed(hi - lo < 0.06 ? 3 : 2)}</text>`;
    svg += `<text class="lab" x="${L + 8}" y="${y0 + 16}">${sg < 0 ? 'Negative' : 'Positive'} polarization · GHz</text>`;
    for (const p of pts) { const x = sx(X(p)), y = sy(p[1]); svg += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2.2" fill="${col}" fill-opacity=".5"/>`; hits.push({ x, y, p, sg }); }
    const edges = [-Infinity, ...m.anneals.map(a => a.t), Infinity];
    for (let j = 0; j < edges.length - 1; j++) {
      const q = pts.filter(p => p[0] > edges[j] + 1800 && p[0] < edges[j + 1]);
      if (q.length < 8) continue;
      const qx = q.map(X), a0 = Math.min(...qx), a1 = Math.max(...qx);
      if (a1 - a0 < (x1 - x0) * 0.01) continue;
      const [a, b] = fit(qx, q.map(p => p[1]));
      svg += `<line x1="${sx(a0)}" x2="${sx(a1)}" y1="${sy(a + b * a0)}" y2="${sy(a + b * a1)}" stroke="${col}" stroke-width="2.5" stroke-linecap="round"/>`;
    }
  }
  // x axis
  const yb = T + 2 * ph + G;
  let ticks;
  if (byDose) ticks = niceTicks(Math.max(0, x0), x1, W < 520 ? 4 : 8).map(v => [v, String(v)]);
  else {
    const day = 86400, span = (x1 - x0) / day, st = [1, 2, 4, 7, 14, 30, 61, 91].find(k => span / k <= (W < 520 ? 4 : 7)) || 182;
    ticks = [];
    for (let d = Math.floor(x0 / day); d * day <= x1 + day; d += 1) {
      const t = d * day - tzOffset(d * day);
      if (t < x0 || t > x1) continue;
      if ((d % st) && st > 1) continue;
      ticks.push([t, fmtT(t).slice(0, 10)]);
    }
  }
  for (const [v, l] of ticks) svg += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${yb}" y2="${yb + 4}" stroke="var(--muted)"/><text x="${sx(v)}" y="${yb + 17}" text-anchor="middle">${l}</text>`;
  svg += `<text x="${W - R}" y="${H - 4}" text-anchor="end">${byDose ? 'Dose on the material (Pe/cm²)' : 'Date (' + tzName() + ')'}</text>`;
  m.anneals.forEach((a, i) => {
    const x = sx(XA(a)), h = S.hl === a.t;
    svg += `<line x1="${x}" x2="${x}" y1="${T - 6}" y2="${yb}" stroke="var(--anneal)" stroke-width="${h ? 2.2 : 1.2}" stroke-dasharray="${h ? '' : '4 3'}"/>` +
      `<circle cx="${x}" cy="${T - 13}" r="8" fill="var(--anneal)"/><text class="badge-t" x="${x}" y="${T - 9.5}" text-anchor="middle">${i + 1}</text>`;
    hits.push({ x, y: T - 13, ann: a, i });
  });
  box.innerHTML = `<svg>${svg}</svg>`;
  const el = box.firstChild;
  el.onmousemove = e => {
    const h = nearest(el, hits, e, 18);
    if (!h) return hideTip();
    if (h.ann) return showTip(e, `<b>Anneal ${h.i + 1}</b> · ${esc(h.ann.label)}<br>${fmtT(h.ann.t)} ${tzName()}<br>dose on the material <span class="mono">${h.ann.dose}</span> Pe/cm²`);
    const p = h.p;
    showTip(e, `<b class="mono">${p[1].toFixed(3)} GHz</b> · ${sgName(h.sg)} polarization<br>${fmtT(p[0])} ${tzName()}<br>dose <span class="mono">${p[2]}</span> Pe/cm² · ${p[4]} anneal${p[4] === 1 ? '' : 's'} before`);
  };
  el.onmouseleave = hideTip;
  $('#exLegend').innerHTML = `<span><span class="dot" style="background:var(--neg)"></span>Negative polarization</span><span><span class="dot" style="background:var(--pos)"></span>Positive polarization</span>` +
    `<span><span class="badge">n</span>Anneal</span><span>Lines: straight-line fit between anneals</span>`;
}
function openStep(s) {
  S.exp = s.exp; S.mat = s.mat; S.hl = s.t;
  fillControls(); drawEx();
  $('#explorer').scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// ------------------------------------------------------------------ drift and steps
function drawSp() {
  const box = $('#sp'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const rows = []; for (const e of EXPS) for (const sg of [1, -1]) rows.push([e, sg]);
  const L = W < 480 ? 92 : 118, R = 46, T = 6, B = 34, rh = (H - T - B) / rows.length, lim = 80;
  const sx = v => L + (Math.max(-lim, Math.min(lim, v)) + lim) / (2 * lim) * (W - L - R);
  let svg = '', seed = 7;
  const hits = [], rnd = () => (seed = seed * 16807 % 2147483647) / 2147483647;
  for (const v of niceTicks(-lim, lim, 4)) svg += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${T}" y2="${H - B}" stroke="${v === 0 ? 'var(--zero)' : 'var(--track)'}"/><text x="${sx(v)}" y="${H - B + 15}" text-anchor="middle">${signed(v)}</text>`;
  svg += `<text x="${W - R}" y="${H - 3}" text-anchor="end">MHz per Pe/cm², away from the other sign +</text>`;
  rows.forEach(([e, sg], i) => {
    const y = T + rh * (i + 0.5), v = S.d.segs.filter(q => q.exp === e && q.sign === sg);
    if (i % 2 === 0 && i) svg += `<line x1="${8}" x2="${W - 4}" y1="${T + rh * i}" y2="${T + rh * i}" stroke="var(--line)"/>`;
    svg += `<text class="lab" x="${L - 10}" y="${y + 4}" text-anchor="end">${esc(S.d.exps[e].name)} ${sg < 0 ? 'neg.' : 'pos.'}</text>`;
    for (const q of v) {
      const s = -q.slope * q.sign, x = sx(s), yy = y + (rnd() - 0.5) * rh * 0.55;
      svg += `<circle cx="${x}" cy="${yy}" r="3.8" fill="${sgCol(sg)}" fill-opacity=".7" stroke="var(--panel)"/>`;
      hits.push({ x, y: yy, q, s });
    }
    if (v.length) {
      const md = med(v.map(q => -q.slope * q.sign));
      svg += `<line x1="${sx(md)}" x2="${sx(md)}" y1="${y - rh * 0.38}" y2="${y + rh * 0.38}" stroke="var(--ink)" stroke-width="2.5"/>` +
        `<text x="${W - R + 6}" y="${y + 4}">${v.filter(q => -q.slope * q.sign > 0).length}/${v.length}</text>`;
    }
  });
  box.innerHTML = `<svg>${svg}</svg>`;
  const el = box.firstChild;
  el.onmousemove = e => {
    const h = nearest(el, hits, e, 12);
    if (!h) return hideTip();
    showTip(e, `<b class="mono">${signed(h.s, 1)}</b> MHz per Pe/cm² away from the other sign<br>${esc(h.q.mat)}<br>stretch ${h.q.seg + 1}, ${h.q.d0}–${h.q.d1} Pe/cm², ${h.q.n.toLocaleString()} readings`);
  };
  el.onmouseleave = hideTip;
}
function drawSt() {
  const box = $('#st'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const L = 50, R = 12, T = 26, B = 34, lim = 250, steps = S.d.steps;
  const dmax = Math.ceil(Math.max(...steps.map(q => q.dose)) / 10) * 10;
  const sx = v => L + v / dmax * (W - L - R), sy = v => T + (lim - Math.max(-lim, Math.min(lim, v))) / (2 * lim) * (H - T - B);
  let svg = '';
  const hits = [];
  for (const v of niceTicks(-lim, lim, 5)) svg += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="${v === 0 ? 'var(--zero)' : 'var(--track)'}"/><text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${signed(v)}</text>`;
  for (const v of niceTicks(0, dmax, W < 480 ? 3 : 6)) svg += `<text x="${sx(v)}" y="${H - B + 15}" text-anchor="middle">${v}</text>`;
  svg += `<text x="${W - R}" y="${H - 3}" text-anchor="end">Dose on the material at the anneal (Pe/cm²)</text>` +
    `<text x="${L}" y="${T - 12}">MHz: + toward the other sign, − away</text>`;
  for (const q of steps.slice().sort((a, b) => (a.t === S.hl) - (b.t === S.hl))) {
    const tw = q.df * q.sign, x = sx(q.dose), y = sy(tw);
    svg += mark(SHAPE[q.exp], x, y, q.t === S.hl ? 6.5 : 5, sgCol(q.sign));
    hits.push({ x, y, q, tw });
  }
  box.innerHTML = `<svg>${svg}</svg>`;
  const el = box.firstChild;
  el.onmousemove = e => {
    const h = nearest(el, hits, e, 14);
    el.style.cursor = h ? 'pointer' : '';
    if (!h) return hideTip();
    const q = h.q;
    showTip(e, `<b class="mono">${signed(h.tw)} MHz</b> toward the other sign · ${esc(S.d.exps[q.exp].name)}, ${sgName(q.sign)}<br>${esc(q.mat)}<br>anneal ${q.n}, ${fmtT(q.t).slice(0, 10)} (${esc(q.label)})<br><span class="mono">${q.fb.toFixed(3)} → ${q.fa.toFixed(3)}</span> GHz · gaps ${q.lag_b} h / ${q.lag_a} h`);
  };
  el.onmouseleave = () => { hideTip(); el.style.cursor = ''; };
  el.onclick = e => { const h = nearest(el, hits, e, 14); if (h) openStep(h.q); };
  $('#stLegend').innerHTML = EXPS.map(k => `<span><span class="dot ${SHAPE[k] === 's' ? 'sq' : SHAPE[k] === 'd' ? 'dia' : ''}" style="background:var(--muted)"></span>${esc(S.d.exps[k].name)}</span>`).join('') +
    `<span><span class="dot" style="background:var(--neg)"></span>Negative</span><span><span class="dot" style="background:var(--pos)"></span>Positive</span>`;
}

// ------------------------------------------------------------------ table
const COLS = [
  ['date', 'Date', q => q.t, q => fmtT(q.t).slice(0, 10)],
  ['exp', 'Experiment', q => EXPS.indexOf(q.exp), q => esc(S.d.exps[q.exp].name), 'l'],
  ['mat', 'Material', q => q.mat, q => esc(q.mat), 'l wraptxt'],
  ['n', 'Anneal', q => q.n, q => q.n],
  ['label', 'Anneal record', q => q.label, q => esc(q.label), 'l'],
  ['sign', 'Sign', q => q.sign, q => `<span style="color:${sgCol(q.sign)}">${q.sign < 0 ? 'neg.' : 'pos.'}</span>`, 'l'],
  ['dose', 'Dose Pe/cm²', q => q.dose, q => q.dose.toFixed(1)],
  ['fb', 'Before GHz', q => q.fb, q => q.fb.toFixed(3)],
  ['fa', 'After GHz', q => q.fa, q => q.fa.toFixed(3)],
  ['df', 'Δf MHz', q => q.df, q => signed(q.df)],
  ['tw', 'Toward MHz', q => q.df * q.sign, q => signed(q.df * q.sign)],
  ['gap', 'Gap h', q => Math.max(q.lag_b, q.lag_a), q => `${q.lag_b} / ${q.lag_a}`],
];
function table() {
  const [k, dir] = S.sort, c = COLS.find(x => x[0] === k);
  const rows = S.d.steps.slice().sort((a, b) => { const va = c[2](a), vb = c[2](b); return (va < vb ? -1 : va > vb ? 1 : a.t - b.t) * dir; });
  $('#pairTable').innerHTML = `<thead><tr>${COLS.map(x => `<th data-k="${x[0]}" class="${(x[4] || '').split(' ')[0]}${x[0] === k ? ' sorted' + (dir > 0 ? ' asc' : '') : ''}">${x[1]}</th>`).join('')}</tr></thead>` +
    `<tbody>${rows.map((q, i) => `<tr data-i="${i}" class="${q.t === S.hl ? 'hl' : ''}">${COLS.map(x => `<td class="${x[4] || ''}">${x[3](q)}</td>`).join('')}</tr>`).join('')}</tbody>`;
  $('#pairTable thead').onclick = e => { const th = e.target.closest('th'); if (!th) return; S.sort = [th.dataset.k, S.sort[0] === th.dataset.k ? -S.sort[1] : 1]; table(); };
  $('#pairTable tbody').onclick = e => { const tr = e.target.closest('tr'); if (tr) { openStep(rows[+tr.dataset.i]); table(); } };
  $('#pairCount').textContent = `${rows.length} before/after pairs`;
}

// ------------------------------------------------------------------ init
function redrawAll() { drawEx(); drawSp(); drawSt(); }
function wire() {
  $('#expSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; S.exp = b.dataset.v; S.mat = null; S.hl = null; fillControls(); drawEx(); });
  $('#matSel').addEventListener('change', e => { S.mat = e.target.value; S.hl = null; fillControls(); drawEx(); });
  $('#xSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b || b.disabled) return; S.x = b.dataset.v; fillControls(); drawEx(); });
  $('#tzSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; S.tz = b.dataset.v; fillControls(); drawEx(); table(); });
  $('#themeBtn').addEventListener('click', () => {
    const dark = getComputedStyle(document.documentElement).getPropertyValue('--bg').trim() === '#0e141a';
    document.documentElement.dataset.theme = dark ? 'light' : 'dark';
    try { localStorage.setItem('uwave-theme', document.documentElement.dataset.theme); } catch {}
  });
  for (const id of ['#ex', '#sp', '#st']) new ResizeObserver(() => id === '#ex' ? drawEx() : id === '#sp' ? drawSp() : drawSt()).observe($(id));
}
async function init() {
  try { const th = localStorage.getItem('uwave-theme'); if (th) document.documentElement.dataset.theme = th; } catch {}
  const r = await fetch(new URL('data/uwave.json', location.href).href);
  if (!r.ok) throw new Error(`data/uwave.json: HTTP ${r.status}`);
  S.d = await r.json();
  summary(); fillControls(); table(); wire(); redrawAll();
}
init().catch(e => { console.error(e); $('#stats').textContent = 'Failed to load data: ' + e.message; });
