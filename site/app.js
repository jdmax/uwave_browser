// Dose, anneals and microwave frequency: RGC, g2p/GEp and SANE, by anneal cycle. Data: data/uwave.json (tools/build.py).
'use strict';
const $ = s => document.querySelector(s);
const esc = v => String(v).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const EXPS = ['rgc', 'g2p', 'sane'];
const GROUPS = ['NH3 5 T', 'NH3 2.5 T', 'ND3'];
const GNAME = { 'NH3 5 T': 'NH₃ 5 T', 'NH3 2.5 T': 'NH₃ 2.5 T', 'ND3': 'ND₃ 5 T' };
const SHAPE = { rgc: 'c', g2p: 's', sane: 'd' };
const T_LO = 75, T_HI = 105;
const S = { d: null, exp: 'rgc', mat: null, x: 'dose', tz: 'America/New_York', cyc: null, sort: ['t0', 1], out: 'dprev',
  grp: new Set(GROUPS), exps: new Set(EXPS), hlMat: null };

// ------------------------------------------------------------------ helpers
const med = a => { const b = [...a].sort((x, y) => x - y), n = b.length; return n ? (n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2) : NaN; };
const signed = (v, d = 0) => v == null || !isFinite(v) ? '—' : (v > 0 ? '+' : v < 0 ? '−' : '') + Math.abs(v).toFixed(d);
const num = (v, d = 1) => v == null || !isFinite(v) ? '—' : (+v).toFixed(d);
const fmtCache = {};
function fmtT(ts, tz = S.tz) {
  if (!fmtCache[tz]) fmtCache[tz] = new Intl.DateTimeFormat('en-CA', { timeZone: tz, hourCycle: 'h23', year: 'numeric',
    month: '2-digit', day: '2-digit', hour: '2-digit', minute: '2-digit' });
  return fmtCache[tz].format(new Date(ts * 1000)).replace(',', '');
}
const tzName = () => S.tz === 'UTC' ? 'UTC' : 'ET';
function tzOffset(ts) {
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
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function hexRgb(h) { h = h.replace('#', ''); if (h.length === 3) h = [...h].map(c => c + c).join(''); return [0, 2, 4].map(i => parseInt(h.slice(i, i + 2), 16)); }
function tempCol(T) {
  if (T == null) return null;
  const a = hexRgb(cssv('--t-lo')), b = hexRgb(cssv('--t-hi')), u = Math.max(0, Math.min(1, (T - T_LO) / (T_HI - T_LO)));
  return `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * u)).join(',')})`;
}
const minR = m => m == null ? 5 : 3 + 0.9 * Math.sqrt(m);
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
function mark(k, x, y, r, fill, stroke = 'var(--panel)', extra = '') {
  const st = `fill="${fill}" stroke="${stroke}" stroke-width="1.4" ${extra}`;
  if (k === 's') return `<rect x="${x - r * 0.9}" y="${y - r * 0.9}" width="${1.8 * r}" height="${1.8 * r}" rx="1" ${st}/>`;
  if (k === 'd') return `<path d="M${x} ${y - r * 1.3}L${x + r * 1.3} ${y}L${x} ${y + r * 1.3}L${x - r * 1.3} ${y}Z" ${st}/>`;
  return `<circle cx="${x}" cy="${y}" r="${r}" ${st}/>`;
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
const matOf = (exp, key) => S.d.mats.find(m => m.exp === exp && m.key === key);
const cyclesOf = m => S.d.cycles.filter(c => c.exp === m.exp && c.mat === m.key);
const shown = c => S.grp.has(c.group) && S.exps.has(c.exp);
const expName = e => S.d.exps[e].name;
const cycName = c => c.j ? `cycle ${c.j}` : 'cycle 0 (fresh)';
const isRet = x => x && x.kind === 'storage';   // RGC cell change: stored in liquid argon (87 K) while out of the beam
// how well the anneal that started a cycle worked (tools/build.py classify)
const CLS = ['under', 'good', 'over', 'inconclusive'];
const CNAME = { under: 'Under-annealed', good: 'Good', over: 'Over-annealed', inconclusive: 'Inconclusive' };
const CSHORT = { under: 'Under', good: 'Good', over: 'Over', inconclusive: 'Inconclusive' };
const clsCol = k => `var(--c-${k === 'inconclusive' ? 'inc' : k})`;
const clsTag = c => c && c.cls ? `<span class="cls ${c.cls}">${CNAME[c.cls]}</span>` : '';
const isND = c => c.group === 'ND3';
// operator retunes (tools/build.py retunes, tune_kinds)
const tunesOf = m => S.d.tunes.filter(u => u.exp === m.exp && u.mat === m.key);
function doseAt(m, ts) {
  const p = m.ppts;
  if (!p.length) return 0;
  let i = p.findIndex(q => q[0] >= ts);
  if (i < 0) return p[p.length - 1][2];
  if (i === 0) return p[0][2];
  const a = p[i - 1], b = p[i];
  return a[2] + (b[2] - a[2]) * (ts - a[0]) / (b[0] - a[0] || 1);
}
const TKIND = { fix: 'Fixed a setting that was off', worse: 'Moved to a worse setting', undo: 'Undid a worse move', none: 'No clear effect' };
function tuneTip(u) {
  return `<b>Retune · ${TKIND[u.kind]}</b><br>${fmtT(u.t0)} → ${fmtT(u.t1).slice(11)} ${tzName()} · ${sgName(u.sign)} sign<br>` +
    `<span class="mono">${u.f0.toFixed(4)} → ${u.f1.toFixed(4)}</span> GHz (${signed(u.out)} MHz ${u.out >= 0 ? 'outward' : 'inward'}${u.moves > 1 ? `, ${u.moves} moves` : ''})<br>` +
    `|P| <span class="mono">${num(u.pb)} → ${num(u.pa)}%</span> · gain beyond the trend <span class="mono">${signed(u.gain, 1)}%</span>` +
    (u.held_h != null ? `<br>${u.kind === 'fix' ? 'the setting it replaced had been in place' : 'the worse setting stayed'} <span class="mono">${num(u.held_h, 1)}</span> h` : '');
}
function axes(svg, { L, R, T, B, W, H, x0, x1, y0, y1, sx, sy, xl, yl, nx = 6, ny = 5, yfmt = v => v, xfmt = v => v, zero }) {
  let o = '';
  for (const v of niceTicks(y0, y1, ny)) o += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="${v === zero ? 'var(--zero)' : 'var(--track)'}"/><text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${yfmt(v)}</text>`;
  for (const v of niceTicks(x0, x1, W < 480 ? Math.min(nx, 4) : nx)) o += `<text x="${sx(v)}" y="${H - B + 15}" text-anchor="middle">${xfmt(v)}</text>`;
  o += `<text x="${W - R}" y="${H - 3}" text-anchor="end">${xl}</text><text x="${L}" y="${T - 8}">${yl}</text>`;
  return o;
}
function hoverable(box, svg, hits, rad, tipf, click) {
  const el = box.firstChild;
  el.onmousemove = e => { const h = nearest(el, hits, e, rad); el.style.cursor = h && click ? 'pointer' : ''; if (!h) return hideTip(); showTip(e, tipf(h)); };
  el.onmouseleave = () => { hideTip(); el.style.cursor = ''; };
  if (click) el.onclick = e => { const h = nearest(el, hits, e, rad); if (h) click(h); };
}
function cycTip(c) {
  return `<b>${esc(expName(c.exp))} · ${esc(c.mat)}</b><br>${cycName(c)}${c.label ? ' · ' + esc(c.label) : ''}${c.flip ? ' · flipped' : ''}<br>` +
    `peak <span class="mono">${num(c.peak)}%</span> at <span class="mono">${num(c.d_peak, 2)}</span> Pe/cm²` +
    (c.ratio != null ? ` · ×<span class="mono">${num(c.ratio, 2)}</span> the previous peak` : '') +
    `<br>dose <span class="mono">${num(c.d0, 2)} → ${num(c.d1, 2)}</span> Pe/cm²` +
    (c.pslope != null ? ` · after the peak <span class="mono">${signed(c.pslope, 1)}</span> %/Pe/cm²` : '') +
    (c.cls ? `<br>${clsTag(c)}: ${esc(c.why)}` : '');
}

// ------------------------------------------------------------------ summary
function cycleAt(exp, mat, ts) { return S.d.cycles.find(c => c.exp === exp && c.mat === mat && c.t0 <= ts && ts < c.t1) || S.d.cycles.find(c => c.exp === exp && c.mat === mat); }
function tuneTable() {
  const rows = S.d.tunes.filter(u => u.kind === 'fix' || u.kind === 'worse').sort((a, b) => b.kind.localeCompare(a.kind) || Math.abs(b.gain) - Math.abs(a.gain));
  const head = ['Retune', 'Exp.', 'Material', 'When', 'Sign', 'Move, MHz', '|P| before → after', 'Gain beyond trend', 'Wrong setting held'];
  $('#tuneTable').innerHTML = `<thead><tr>${head.map((h, i) => `<th class="${i < 5 ? 'l' : ''}">${h}</th>`).join('')}</tr></thead><tbody>` +
    rows.map((u, i) => `<tr data-i="${i}" style="cursor:pointer"><td class="l">${u.kind === 'fix' ? '▲ fixed' : '▽ worse'}</td><td class="l">${esc(expName(u.exp))}</td>` +
      `<td class="l wraptxt">${esc(u.mat)}</td><td class="l">${fmtT(u.t0).slice(0, 16)}</td><td class="l">${u.sign < 0 ? 'neg.' : 'pos.'}</td>` +
      `<td>${signed(u.out)} <span class="muted">${u.out >= 0 ? 'out' : 'in'}</span></td><td>${num(u.pb)} → ${num(u.pa)}</td><td>${signed(u.gain, 1)}%</td>` +
      `<td>${u.held_h != null ? num(u.held_h, 1) + ' h' : '—'}</td></tr>`).join('') + '</tbody>';
  $('#tuneTable tbody').onclick = e => { const tr = e.target.closest('tr'); if (!tr) return; const u = rows[+tr.dataset.i]; openCycle(cycleAt(u.exp, u.mat, u.t0)); };
  const n = S.d.tunes.length, nf = S.d.tunes.filter(u => u.kind === 'fix').length, nw = S.d.tunes.filter(u => u.kind === 'worse').length;
  $('#tuneCount').textContent = `${nf} fixed and ${nw} worse, of ${n} retunes measured`;
}
const PNAME = { under: 'Under-irradiated', ok: 'Peaked at once', over: 'Over-irradiated?', reload: 'Not fresh', unknown: 'Too little data' };
function prepTable() {
  const order = ['under', 'over', 'ok', 'reload', 'unknown'];
  const ms = S.d.mats.slice().sort((a, b) => order.indexOf(a.prep) - order.indexOf(b.prep) || EXPS.indexOf(a.exp) - EXPS.indexOf(b.exp));
  const head = ['Preparation', 'Exp.', 'Material', 'Type', 'Irradiation (g2p)', 'Why'];
  $('#prepTable').innerHTML = `<thead><tr>${head.map(h => `<th class="l">${h}</th>`).join('')}</tr></thead><tbody>` +
    ms.map((m, i) => `<tr data-i="${i}" style="cursor:pointer"><td class="l">${PNAME[m.prep]}</td><td class="l">${esc(expName(m.exp))}</td><td class="l wraptxt">${esc(m.key)}</td>` +
      `<td class="l">${GNAME[m.group]}</td><td class="l">${m.irr ? esc(m.irr) : '—'}</td><td class="l wraptxt">${esc(m.prep_why)}</td></tr>`).join('') + '</tbody>';
  $('#prepTable tbody').onclick = e => { const tr = e.target.closest('tr'); if (!tr) return; const m = ms[+tr.dataset.i]; const c = S.d.cycles.find(c => c.exp === m.exp && c.mat === m.key && c.j === 0); if (c) openCycle(c); };
}
function summary() {
  const d = S.d, cs = d.cycles, ef = d.effect;
  const seg = sg => { const v = d.segs.filter(x => x.sign === sg).map(x => x.slope); return { n: v.length, k: v.filter(x => x * sg < 0).length }; };
  const ps = cs.filter(c => c.pslope != null), rs = cs.filter(c => c.ratio != null), fp = seg(1), fn = seg(-1);
  const fig = (v, unit, l) => `<div class="fig"><div class="v">${v}<small>${unit}</small></div><div class="l">${l}</div></div>`;
  const ref = n => `<a href="#refs">[${n}]</a>`;
  const cnt = (f, k) => cs.filter(c => c.cls === k && f(c)).length;
  const nh = c => c.cls && !isND(c), nd = c => c.cls && isND(c);
  const rec = k => { const b = cs.filter(c => nh(c) && c.cls === k && c.kind === 'anneal' && c.T && c.min); return `${num(med(b.map(c => c.T)), 0)} K, ${num(med(b.map(c => c.min)), 0)} min`; };
  const ndb = cs.filter(c => nd(c) && c.kind === 'anneal'), mins = [...new Set(ndb.map(c => c.min))].sort((a, b) => b - a);
  const ndMin = mins.map(m => `${m} min: ${['over', 'good', 'under', 'inconclusive'].map(k => [k, ndb.filter(c => c.min === m && c.cls === k).length]).filter(x => x[1]).map(([k, n]) => `${n} ${CSHORT[k].toLowerCase()}`).join(', ')}`).join('; ');
  const nds = cs.filter(c => nd(c) && isRet(c) && c.cls !== 'inconclusive');
  const ov = cs.filter(c => c.cls === 'over'), still = cs.filter(c => c.cls === 'inconclusive' && /still improving/.test(c.why || ''));
  const st = ef.step, rc = ef.rec;
  const T = d.tunes, tk = (k, nd_) => T.filter(u => u.kind === k && u.nd === nd_);
  const mh = (a, f) => num(med(a.map(f).filter(v => v != null)), 1);
  const fx = [tk('fix', false), tk('fix', true)], wo = [tk('worse', false), tk('worse', true)];
  const under = cs.filter(c => c.cls === 'under' && c.rref), short = num(100 * (1 - med(under.map(c => c.rref))), 0);
  const fresh = d.mats.filter(m => m.type !== 'ND3' && (m.prep === 'ok' || m.prep === 'under' || m.prep === 'over'));
  $('#sumHead').textContent = 'Under-annealed baths left the microwave frequency where it was; good ones brought it most of the way back. Over-annealing hardly happened, and mistuned frequencies cost only a few percent';
  $('#sumText').innerHTML = `Each anneal and RGC cell change in the three experiments is classed by what polarization did next, NH₃ and ND₃ apart: ` +
    `<span class="cls good">good</span>, <span class="cls under">under-annealed</span> (peaks at once, short of the previous peak), ` +
    `<span class="cls over">over-annealed</span> (starts low and climbs with dose) or <span class="cls inconclusive">inconclusive</span>. ` +
    `Polarization also climbs while operators are still finding the frequency, and while a material is still improving with dose: under-irradiated in preparation, or ND₃, which keeps improving with dose in the cold. ` +
    `Allowing for both leaves ${ov.length} over-annealed cycle${ov.length === 1 ? '' : 's'} in all (${ov.map(c => `${esc(expName(c.exp))} ${c.group === 'ND3' ? 'ND₃' : 'NH₃'}, ${esc(c.label)}`).join('; ')}); ` +
    `${still.length} climbs were the material still improving. ` +
    `At the bath anneals, the frequency step toward the other sign separates good from under-annealed: a median ${signed(st.med[1])} MHz against ${signed(st.med[0], 1)} MHz, undoing ${num(100 * rc.med[1], 0)}% against ${num(100 * rc.med[0], 0)}% of the drift since the anneal before (p = ${num(st.p, 3)}). ` +
    `NH₃'s good and under-annealed baths used the same recipes (median ${rec('good')} against ${rec('under')}). RGC's ND₃ baths at 87 K: ${ndMin}; all ${nds.length} of its classifiable cell changes, days in liquid argon, were good. ` +
    `<br><br>The frequency is set by hand. Of ${T.length} operator retunes measured, ${fx[0].length + fx[1].length} clearly fixed a setting that had been off and ${wo[0].length + wo[1].length} clearly moved to a worse one; the rest made no difference beyond the noise. ` +
    `A wrong setting fixed later had been in place a median ${mh(fx[0], u => u.held_h)} h for NH₃ and ${mh(fx[1], u => u.held_h)} h for ND₃, and cost ${mh(fx[0], u => u.gain)}% and ${mh(fx[1], u => u.gain)}%. ` +
    `That is too little to explain the under-annealed cycles, which fell a median ${short}% short of the previous peak, so their small frequency steps are more likely a sign of the weak anneal than its cause. ` +
    `Of ${fresh.length} fresh NH₃ materials with enough data, ${fresh.filter(m => m.prep === 'ok').length} peaked at once (neither under- nor over-irradiated) and ${fresh.filter(m => m.prep === 'under').length} climbed; RGC's ND₃ climbed from 24% to 53% over its life. ` +
    `McKee ${ref(1)} describes the frequency drift for ND₃; neither earlier paper relates the step to how well the anneal worked. The rest confirms the known behaviour of irradiated ammonia ${ref(2)}: polarization falls after its peak in ${ps.filter(c => c.pslope < 0).length} of ${ps.length} cycles and the frequency drifts outward in ${fp.k + fn.k} of ${fp.n + fn.n}. ` +
    `<a href="#anneals">Anneal results</a> has the classes, the retunes and the fresh materials; <a href="#about">About the data</a> compares the numbers with both papers.`;
  $('#figs').innerHTML =
    fig(`${signed(st.med[0], 1)} / ${signed(st.med[1])}`, 'MHz', `Frequency step at a bath anneal, median: under-annealed / good (${st.n[0]}, ${st.n[1]} steps). Undoes ${num(100 * rc.med[0], 0)}% / ${num(100 * rc.med[1], 0)}% of the drift. p = ${num(st.p, 3)}`) +
    fig(['good', 'under', 'over'].map(k => cnt(nh, k)).join(' / '), '', `NH₃ anneals good / under / over-annealed, of ${cs.filter(nh).length} (${cnt(nh, 'inconclusive')} inconclusive). Same recipes for good and under: ${rec('good')} against ${rec('under')}`) +
    fig(`${fx[0].length + fx[1].length} / ${wo[0].length + wo[1].length}`, '', `Operator retunes that fixed a wrong setting / moved to a worse one, of ${T.length}. A wrong setting cost ${mh(fx[0], u => u.gain)}% (NH₃) / ${mh(fx[1], u => u.gain)}% (ND₃)`) +
    fig(`${nds.filter(c => c.cls === 'good').length} of ${nds.length}`, '', `RGC ND₃ cell changes (days at 87 K) that came out good. Baths at 87 K: ${ndMin}`);
  const e = d.exps;
  $('#stats').textContent = EXPS.map(k => `${e[k].name} ${e[k].n_events.toLocaleString()} events, ${d.mats.filter(m => m.exp === k).length} materials, ${e[k].n_anneals} anneals${e[k].n_storage ? ` + ${e[k].n_storage} cell changes` : ''}`).join(' · ') +
    ` · ${cs.length} cycles · ${T.length} retunes · built ${d.generated.slice(0, 10)}`;
  $('#psrc').innerHTML = EXPS.map(k => `<li>${esc(e[k].name)}: ${esc(e[k].psrc)}.</li>`).join('');
}

// ------------------------------------------------------------------ anneal effectiveness
function drawEff() {
  const box = $('#eff'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const panels = [['NH₃ · RGC, g2p, SANE', c => !isND(c)], ['ND₃ · RGC', isND]];
  const gap = 28, L0 = 52, R = 10, T = 30, B = 48, pw = (W - L0 - R - gap) / 2, lim = 200;
  const sy = v => T + (lim - Math.max(-lim, Math.min(lim, v))) / (2 * lim) * (H - T - B);
  let svg = '', seed = 11;
  const hits = [], rnd = () => (seed = seed * 16807 % 2147483647) / 2147483647;
  svg += `<text x="12" y="${(T + H - B) / 2}" transform="rotate(-90 12 ${(T + H - B) / 2})" text-anchor="middle">Frequency step toward the other sign, MHz (clipped ±${lim})</text>`;
  panels.forEach(([title, sel], pi) => {
    const L = L0 + pi * (pw + gap), cw = pw / CLS.length;
    for (const v of niceTicks(-lim, lim, 4)) svg += `<line x1="${L}" x2="${L + pw}" y1="${sy(v)}" y2="${sy(v)}" stroke="${v === 0 ? 'var(--zero)' : 'var(--track)'}"/>` + (pi === 0 ? `<text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${signed(v)}</text>` : '');
    const all = S.d.cycles.filter(c => c.cls && sel(c));
    svg += `<text class="lab" x="${L}" y="${T - 12}">${title} · ${all.length} anneals and cell changes</text>`;
    CLS.forEach((k, ki) => {
      const cx = L + cw * (ki + 0.5), cs = all.filter(c => c.cls === k);
      svg += `<text x="${cx}" y="${H - B + 24}" text-anchor="middle">${CSHORT[k]}</text><text x="${cx}" y="${H - B + 38}" text-anchor="middle">${cs.length} cycle${cs.length === 1 ? '' : 's'}</text>`;
      const pts = [];
      for (const c of cs) for (const [sg, nm] of [[1, 'pos'], [-1, 'neg']]) if (c[`step_${nm}`] != null) pts.push({ c, sg, v: c[`step_${nm}`] });
      for (const p of pts) {
        const x = cx + (rnd() - 0.5) * Math.min(cw * 0.55, 60), y = sy(p.v), ret = isRet(p.c), col = clsCol(k);
        svg += mark(SHAPE[p.c.exp], x, y, 4.6, ret ? 'var(--panel)' : col, ret ? col : 'var(--panel)', ret ? 'stroke-width="1.8"' : '');
        hits.push({ x, y, ...p });
      }
      const bath = pts.filter(p => !isRet(p.c)).map(p => p.v);
      if (bath.length) {
        const m = med(bath), y = sy(m), hw = Math.min(cw * 0.36, 40);
        svg += `<line x1="${cx - hw}" x2="${cx + hw}" y1="${y}" y2="${y}" stroke="var(--ink)" stroke-width="2.5" stroke-linecap="round"/>` +
          `<text x="${cx + hw + 4}" y="${y + 4}">${signed(m)}</text>`;
      }
    });
  });
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 10, h => `<b class="mono">${signed(h.v, 1)} MHz</b> toward the other sign (${sgName(h.sg)} frequency)${isRet(h.c) ? ' · cell change' : ''}<br>` + cycTip(h.c), h => openCycle(h.c));
  $('#effLegend').innerHTML = EXPS.map(k => `<span><span class="dot ${SHAPE[k] === 's' ? 'sq' : SHAPE[k] === 'd' ? 'dia' : ''}" style="background:var(--ink-2)"></span>${esc(expName(k))}</span>`).join('') +
    `<span><span class="dot" style="border:1.5px solid var(--ink-2)"></span>RGC cell change</span><span>bar: median of bath anneals</span>`;
}
function effTable() {
  const cs = S.d.cycles.filter(c => c.cls);
  const mdn = (a, d = 0, f = v => num(v, d)) => { const v = a.filter(x => x != null && isFinite(x)); return v.length ? f(med(v)) : '—'; };
  const recipe = list => {
    const b = list.filter(c => c.kind === 'anneal' && c.min), st = list.filter(isRet), out = [];
    if (b.length) {
      const T = b.filter(c => c.T).map(c => c.T), mins = [...new Set(b.map(c => c.min))].sort((x, y) => x - y);
      const tPart = Math.min(...T) === Math.max(...T) ? `${num(T[0], 0)} K` : `${num(med(T), 0)} K (${num(Math.min(...T), 0)}–${num(Math.max(...T), 0)})`;
      const mPart = mins.length <= 3 ? mins.map(m => `${m} min ×${b.filter(c => c.min === m).length}`).join(', ') : `${num(med(b.map(c => c.min)), 0)} min (${Math.min(...mins)}–${Math.max(...mins)})`;
      out.push(`${b.length} bath${b.length > 1 ? 's' : ''}: ${tPart}, ${mPart}`);
    }
    if (st.length) out.push(`${st.length} cell change${st.length > 1 ? 's' : ''}: ${num(med(st.map(c => c.min / 1440)), 0)} d in liquid argon (median)`);
    const rest = list.length - b.length - st.length;
    if (rest) out.push(`${rest} not recorded`);
    return out.join('<br>');
  };
  const head = ['Result', 'Anneals', 'How they were done', 'Peak / previous', 'Peak |P| %', 'Dose to peak', 'Fall after peak, %/Pe', 'f step, baths', 'Drift undone, baths'];
  let rows = '';
  for (const [title, sel] of [['NH₃ at 2.5 and 5 T · RGC, g2p, SANE', c => !isND(c)], ['ND₃ at 5 T · RGC', isND]]) {
    rows += `<tr class="sp"><td colspan="${head.length}">${title}</td></tr>`;
    for (const k of CLS) {
      const l = cs.filter(c => sel(c) && c.cls === k);
      if (!l.length) continue;
      const by = EXPS.map(e => [e, l.filter(c => c.exp === e).length]).filter(x => x[1]).map(([e, n]) => `${esc(expName(e))} ${n}`).join(', ');
      const bath = l.filter(c => c.kind === 'anneal');
      const steps = bath.flatMap(c => [c.step_pos, c.step_neg]).filter(v => v != null), recs = bath.flatMap(c => [c.rec_pos, c.rec_neg]).filter(v => v != null);
      rows += `<tr><td class="l">${clsTag({ cls: k })}</td><td class="l">${l.length}<br><span class="muted">${by}</span></td><td class="l wraptxt">${recipe(l)}</td>` +
        `<td>${mdn(l.map(c => c.rref), 2, v => '×' + num(v, 2))}</td><td>${mdn(l.map(c => c.peak))}</td>` +
        `<td>${mdn(l.map(c => c.d_peak != null ? c.d_peak - c.d0 : null), 2, v => num(v, 2))}</td>` +
        `<td>${mdn(l.map(c => c.pslope != null && c.peak ? 100 * c.pslope / c.peak : null), 1, v => signed(v, 1))}</td>` +
        `<td>${steps.length ? signed(med(steps)) + ' MHz <span class="muted">(' + steps.length + ')</span>' : '—'}</td>` +
        `<td>${recs.length ? num(100 * med(recs), 0) + '% <span class="muted">(' + recs.length + ')</span>' : '—'}</td></tr>`;
    }
  }
  $('#effTable').innerHTML = `<thead><tr>${head.map((h, i) => `<th class="${i < 3 ? 'l' : ''}">${h}</th>`).join('')}</tr></thead><tbody>${rows}</tbody>`;
}

// ------------------------------------------------------------------ per-material plot
function fillControls() {
  $('#expSeg').innerHTML = EXPS.map(k => `<button data-v="${k}" class="${k === S.exp ? 'on' : ''}" title="${esc(S.d.exps[k].long)}">${esc(S.d.exps[k].name)}</button>`).join('');
  const ms = S.d.mats.filter(m => m.exp === S.exp);
  if (!ms.some(m => m.key === S.mat)) S.mat = ms.slice().sort((a, b) => b.anneals.length - a.anneals.length || b.n - a.n)[0].key;
  $('#matSel').innerHTML = ms.map(m => `<option value="${esc(m.key)}"${m.key === S.mat ? ' selected' : ''}>${esc(m.key)} · ${GNAME[m.group]} · ${m.anneals.length} anneal${m.anneals.length === 1 ? '' : 's'} · ${m.dose_max} Pe/cm²</option>`).join('');
  const m = matOf(S.exp, S.mat), noDose = m.dose_max < 0.5;
  document.querySelectorAll('#xSeg button').forEach(b => { b.classList.toggle('on', b.dataset.v === (noDose ? 'time' : S.x)); b.disabled = b.dataset.v === 'dose' && noDose; });
  document.querySelectorAll('#tzSeg button').forEach(b => b.classList.toggle('on', b.dataset.v === S.tz));
  $('#wholeBtn').hidden = !S.cyc;
  const ag = m.agree == null ? '' : ` NMR sign and frequency agree for ${(m.agree * 100).toFixed(1)}% of readings with |P| > 5%.`;
  $('#exNote').textContent = `${m.n.toLocaleString()} NMR events, ${m.nf.toLocaleString()} with a microwave frequency.${ag}` +
    (noDose ? ' No dose recorded for this material, so only the date axis is available.' : '') +
    ' Hover for values; click an anneal badge or a cycle in the polarization panel for its details.';
}
function drawEx() {
  const box = $('#ex'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const m = matOf(S.exp, S.mat), byDose = S.x === 'dose' && m.dose_max >= 0.5;
  const X = p => byDose ? p[2] : p[0], XA = a => byDose ? a.dose : a.t;
  const cyc = cyclesOf(m);
  const L = W < 520 ? 58 : 70, R = 14, T = 34, B = 40, G = 24;
  const hP = (H - T - B - 2 * G) * 0.4, hF = (H - T - B - 2 * G) * 0.3;
  let x0, x1;
  if (S.cyc) {
    const c = S.cyc;
    if (byDose) { const pad = Math.max(0.3, (c.d1 - c.d0) * 0.08); x0 = c.d0 - pad; x1 = c.d1 + pad; }
    else { const pad = Math.max(6 * 3600, (c.t1 - c.t0) * 0.05); x0 = c.t0 - pad; x1 = c.t1 + pad; }
  } else {
    const xs = [...m.ppts.map(X), ...m.fpts.map(X), ...m.anneals.map(XA)];
    x0 = Math.min(...xs); x1 = Math.max(...xs);
    const pad = (x1 - x0) * 0.02 || 1; x0 -= pad; x1 += pad;
  }
  const inX = v => v >= x0 && v <= x1;
  const sx = v => L + (v - x0) / (x1 - x0) * (W - L - R);
  let svg = `<defs><clipPath id="exclip"><rect x="${L}" y="0" width="${W - L - R}" height="${H}"/></clipPath></defs>`;
  const hits = [];
  // polarization panel
  const yP0 = T, pp = m.ppts.filter(p => inX(X(p)));
  const pmax = Math.min(100, Math.max(10, Math.ceil(Math.max(0, ...pp.map(p => Math.abs(p[1]))) / 10) * 10));
  const syP = v => yP0 + hP - v / pmax * hP;
  svg += `<rect x="${L}" y="${yP0}" width="${W - L - R}" height="${hP}" fill="var(--canvas-bg)" stroke="var(--line)"/>`;
  for (const v of niceTicks(0, pmax, hP < 150 ? 3 : 5)) svg += `<line x1="${L}" x2="${W - R}" y1="${syP(v)}" y2="${syP(v)}" stroke="var(--track)"/><text x="${L - 6}" y="${syP(v) + 4}" text-anchor="end">${v}</text>`;
  svg += `<text class="lab" x="${L + 8}" y="${yP0 + 16}">|P| % (1 h medians)</text><g clip-path="url(#exclip)">`;
  for (const p of pp) { const x = sx(X(p)), y = syP(Math.abs(p[1])); svg += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2.3" fill="${sgCol(Math.sign(p[1]) || 1)}" fill-opacity=".55"/>`; hits.push({ x, y, p, kind: 'P' }); }
  for (const c of cyc) if (c.peak != null) {
    const xv = byDose ? c.d_peak : c.t_peak;
    if (xv == null || !inX(xv)) continue;
    const pk = sx(xv), y = syP(c.peak);
    svg += `<path d="M${pk - 7} ${y - 9}L${pk + 7} ${y - 9}L${pk} ${y - 2}Z" fill="var(--ink)"/>`;
    hits.push({ x: pk, y: y - 6, c, kind: 'C' });
  }
  svg += '</g>';
  // frequency panels
  for (const [sg, y0] of [[-1, T + hP + G], [1, T + hP + G + hF + G]]) {
    const pts = m.fpts.filter(p => p[3] === sg && inX(X(p))), col = sgCol(sg);
    svg += `<rect x="${L}" y="${y0}" width="${W - L - R}" height="${hF}" fill="var(--canvas-bg)" stroke="var(--line)"/>`;
    if (!pts.length) { svg += `<text x="${(L + W - R) / 2}" y="${y0 + hF / 2 + 4}" text-anchor="middle">No ${sgName(sg)}-polarization frequency readings here</text>`; continue; }
    const fs = pts.map(p => p[1]).sort((a, b) => a - b), lo0 = fs[Math.floor(fs.length * 0.01)], hi0 = fs[Math.ceil(fs.length * 0.99) - 1];
    const yp = Math.max((hi0 - lo0) * 0.12, 0.01), lo = lo0 - yp, hi = hi0 + yp;
    const sy = v => y0 + hF - (Math.min(Math.max(v, lo), hi) - lo) / (hi - lo) * hF;
    for (const v of niceTicks(lo, hi, hF < 130 ? 2 : 4)) svg += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="var(--track)"/><text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${v.toFixed(hi - lo < 0.06 ? 3 : 2)}</text>`;
    svg += `<text class="lab" x="${L + 8}" y="${y0 + 16}">${sg < 0 ? 'Negative' : 'Positive'}-polarization frequency · GHz</text><g clip-path="url(#exclip)">`;
    for (const p of pts) { const x = sx(X(p)), y = sy(p[1]); svg += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2" fill="${col}" fill-opacity=".5"/>`; hits.push({ x, y, p, sg, kind: 'F' }); }
    const edges = [-Infinity, ...m.anneals.map(a => a.t), Infinity];
    for (let j = 0; j < edges.length - 1; j++) {
      const q = pts.filter(p => p[0] > edges[j] + 1800 && p[0] < edges[j + 1]);
      if (q.length < 8) continue;
      const qx = q.map(X), a0 = Math.min(...qx), a1 = Math.max(...qx);
      if (a1 - a0 < (x1 - x0) * 0.01) continue;
      const [a, b] = fit(qx, q.map(p => p[1]));
      svg += `<line x1="${sx(a0)}" x2="${sx(a1)}" y1="${sy(a + b * a0)}" y2="${sy(a + b * a1)}" stroke="${col}" stroke-width="2.5" stroke-linecap="round"/>`;
    }
    // operator retunes that clearly helped (▲, the setting before had been off) or hurt (▽)
    for (const u of tunesOf(m).filter(u => u.sign === sg && (u.kind === 'fix' || u.kind === 'worse'))) {
      const xv = byDose ? doseAt(m, u.t1) : u.t1;
      if (!inX(xv)) continue;
      const x = sx(xv), y = sy(u.f1), up = u.kind === 'fix', r = 5.5;
      svg += `<path d="${up ? `M${x} ${y - r}L${x + r} ${y + r * 0.8}L${x - r} ${y + r * 0.8}Z` : `M${x} ${y + r}L${x + r} ${y - r * 0.8}L${x - r} ${y - r * 0.8}Z`}" fill="${up ? 'var(--ink)' : 'var(--panel)'}" stroke="var(--ink)" stroke-width="1.4"/>`;
      hits.push({ x, y, u, kind: 'T' });
    }
    svg += '</g>';
  }
  // x axis
  const yb = H - B;
  let ticks;
  if (byDose) ticks = niceTicks(Math.max(0, x0), x1, W < 520 ? 4 : 8).map(v => [v, String(v)]);
  else {
    const day = 86400, span = (x1 - x0) / day, st = [1, 2, 4, 7, 14, 30, 61, 91].find(k => span / k <= (W < 520 ? 4 : 7)) || 182;
    ticks = [];
    if (span < 2) for (let v = Math.ceil(x0 / 21600) * 21600; v <= x1; v += 21600) ticks.push([v, fmtT(v).slice(5)]);
    else for (let dd = Math.floor(x0 / day); dd * day <= x1 + day; dd++) {
      const t = dd * day - tzOffset(dd * day);
      if (t < x0 || t > x1 || (st > 1 && dd % st)) continue;
      ticks.push([t, fmtT(t).slice(0, 10)]);
    }
  }
  for (const [v, l] of ticks) svg += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${yb}" y2="${yb + 4}" stroke="var(--muted)"/><text x="${sx(v)}" y="${yb + 17}" text-anchor="middle">${l}</text>`;
  svg += `<text x="${W - R}" y="${H - 4}" text-anchor="end">${byDose ? 'Dose on the material (Pe/cm²)' : 'Date (' + tzName() + ')'}</text>`;
  m.anneals.forEach((a, i) => {
    const xv = XA(a);
    if (!inX(xv)) return;
    const x = sx(xv), sel = S.cyc && S.cyc.j === i + 1, ret = isRet(a), fill = tempCol(a.T) || 'var(--panel)', r = ret ? 7.5 : 9;
    const lc = 'var(--anneal)';
    svg += `<line x1="${x}" x2="${x}" y1="${T - 12}" y2="${yb}" stroke="${lc}" stroke-width="${sel ? 2.2 : 1.1}" stroke-dasharray="${sel ? '' : ret ? '1.5 3' : '4 3'}"/>` +
      `<circle cx="${x}" cy="${T - 18}" r="${r}" fill="${fill}" stroke="${lc}" stroke-width="1.5"${ret ? ' stroke-dasharray="2 2"' : ''}/>` +
      `<text class="badge-t" x="${x}" y="${T - 14.5}" text-anchor="middle" style="fill:${a.T != null && a.T > 90 ? '#fff' : 'var(--ink)'}">${i + 1}</text>`;
    const ca = cyc.find(c => c.j === i + 1);
    if (ca && ca.cls) svg += `<rect x="${x + 6}" y="${T - 12}" width="7" height="7" rx="1.5" fill="${clsCol(ca.cls)}" stroke="var(--panel)" stroke-width="1"/>`;
    hits.push({ x, y: T - 18, a, i, kind: 'A' });
  });
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 16, h => {
    if (h.kind === 'A') { const ca = cyc.find(c => c.j === h.i + 1); return `<b>${isRet(h.a) ? 'Cell change' : 'Anneal'} ${h.i + 1}</b> · ${esc(h.a.label)}${h.a.flip ? ' · flipped' : ''}${h.a.src ? `<br><span class="muted">${esc(h.a.src)}</span>` : ''}<br>${fmtT(h.a.t)} ${tzName()}<br>dose on the material <span class="mono">${h.a.dose}</span> Pe/cm²` +
      (ca && ca.cls ? `<br>${clsTag(ca)}: ${esc(ca.why)}` : '') + '<br><i>Click for the cycle it started</i>'; }
    if (h.kind === 'C') return cycTip(h.c) + '<br><i>Click for details</i>';
    if (h.kind === 'T') return tuneTip(h.u);
    const p = h.p;
    if (h.kind === 'P') return `<b class="mono">${signed(p[1], 1)}%</b> · ${p[3]} events<br>${fmtT(p[0])} ${tzName()}<br>dose <span class="mono">${p[2]}</span> Pe/cm²`;
    return `<b class="mono">${p[1].toFixed(3)} GHz</b> · ${sgName(h.sg)}<br>${fmtT(p[0])} ${tzName()}<br>dose <span class="mono">${p[2]}</span> Pe/cm²`;
  }, h => {
    if (h.kind === 'A') openCycle(cyc.find(c => c.j === h.i + 1), false);
    else if (h.kind === 'C') openCycle(h.c, false);
  });
  const known = m.anneals.filter(a => a.T != null).map(a => a.T);
  $('#exLegend').innerHTML = `<span><span class="dot" style="background:var(--neg)"></span>Negative</span><span><span class="dot" style="background:var(--pos)"></span>Positive</span>` +
    `<span>▼ cycle peak</span><span><span class="badge">n</span>anneal, shaded by temperature${known.length ? '' : ' (none recorded)'}</span>` +
    `<span>square: how well it worked, ${['good', 'under', 'over', 'inconclusive'].map(k => `<span class="cls ${k}">${CSHORT[k].toLowerCase()}</span>`).join(' ')}</span>` +
    (m.anneals.some(isRet) ? `<span><span class="badge ret"></span>cell change: stored in liquid argon (87 K)</span>` : '') + `<span>Lines: fit within each cycle</span>` +
    `<span>▲ retune that fixed a setting that was off · ▽ retune to a worse one</span>`;
}
function card() {
  const c = S.cyc, el = $('#card');
  if (!c) { el.hidden = true; return; }
  const all = S.d.cycles.filter(x => x.exp === c.exp && x.mat === c.mat), prev = all.find(x => x.j === c.j - 1);
  const kv = (k, v) => `<div><span>${k}</span><span>${v}</span></div>`;
  el.innerHTML = `<h3>${esc(expName(c.exp))} · ${esc(c.mat)} · ${cycName(c)}</h3><div class="kvgrid">` +
    kv('Started by', c.j ? esc(c.label) + (c.flip ? ', flipped' : '') + (c.src ? ` <span class="muted">(${esc(c.src)})</span>` : '') : 'fresh material') +
    (c.cls ? kv('Anneal result', clsTag(c)) + kv('Because', esc(c.why)) : '') +
    kv('Start', fmtT(c.t0).slice(0, 16) + ' ' + tzName()) +
    kv('Dose at start', num(c.d0, 2) + ' Pe/cm²') + kv('Dose in this cycle', num(c.dgain, 2) + ' Pe/cm²') +
    kv('Peak |P|', num(c.peak) + '%') + kv('Dose to peak', c.d_peak != null ? num(c.d_peak - c.d0, 2) + ' Pe/cm²' : '—') +
    kv('|P| at end', num(c.p_end) + '%' + (c.flip_in ? ' (before a flip)' : '')) +
    kv('After the peak', c.pslope != null ? signed(c.pslope, 1) + ' %/Pe/cm²' : '—') +
    kv('Previous peak', prev && prev.peak != null ? num(prev.peak) + '%' : '—') + kv('Peak / previous', c.ratio != null ? '×' + num(c.ratio, 2) : '—') +
    kv('f step, positive', c.step_pos != null ? signed(c.step_pos) + ' MHz' + (c.rec_pos != null ? ` (${num(c.rec_pos * 100, 0)}% of drift)` : '') : '—') +
    kv('f step, negative', c.step_neg != null ? signed(c.step_neg) + ' MHz' + (c.rec_neg != null ? ` (${num(c.rec_neg * 100, 0)}% of drift)` : '') : '—') +
    kv('f drift, positive', c.drift_pos != null ? signed(c.drift_pos, 1) + ' MHz/Pe/cm²' : '—') +
    kv('f drift, negative', c.drift_neg != null ? signed(c.drift_neg, 1) + ' MHz/Pe/cm²' : '—') + '</div>';
  el.hidden = false;
}
function openCycle(c, scroll = true) {
  if (!c) return;
  S.exp = c.exp; S.mat = c.mat; S.cyc = c;
  fillControls(); drawEx(); card(); table();
  if (scroll) $('#explorer').scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// ------------------------------------------------------------------ across experiments
function drawLife() {
  const box = $('#life'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const groups = GROUPS.filter(g => S.grp.has(g)), n = Math.max(1, groups.length), gap = 22, L0 = 50, R = 10, T = 26, B = 34;
  const pw = (W - L0 - R - gap * (n - 1)) / n;
  let svg = '';
  const hits = [];
  groups.forEach((g, gi) => {
    const cs = S.d.cycles.filter(c => c.group === g && S.exps.has(c.exp) && c.peak != null);
    const L = L0 + gi * (pw + gap), xmax = Math.max(5, Math.ceil(Math.max(0, ...cs.map(c => c.d_peak)) / 5) * 5);
    const sx = v => L + v / xmax * pw, sy = v => T + (100 - v) / 100 * (H - T - B);
    for (const v of niceTicks(0, 100, 5)) svg += `<line x1="${L}" x2="${L + pw}" y1="${sy(v)}" y2="${sy(v)}" stroke="var(--track)"/>` + (gi === 0 ? `<text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end">${v}</text>` : '');
    for (const v of niceTicks(0, xmax, pw < 260 ? 3 : 5)) svg += `<text x="${sx(v)}" y="${H - B + 15}" text-anchor="middle">${v}</text>`;
    svg += `<text class="lab" x="${L}" y="${T - 10}">${GNAME[g]} · ${cs.length} cycles</text>`;
    if (gi === 0) svg += `<text x="12" y="${(T + H - B) / 2}" transform="rotate(-90 12 ${(T + H - B) / 2})" text-anchor="middle">Peak |P| %</text>`;
    const byMat = {};
    cs.forEach(c => (byMat[c.exp + '|' + c.mat] ||= []).push(c));
    for (const [k, list] of Object.entries(byMat)) {
      list.sort((a, b) => a.j - b.j);
      const hl = S.hlMat === k;
      if (list.length > 1) svg += `<polyline points="${list.map(c => `${sx(c.d_peak)},${sy(c.peak)}`).join(' ')}" fill="none" stroke="${hl ? 'var(--accent)' : 'var(--zero)'}" stroke-width="${hl ? 2.5 : 1.2}" opacity="${hl ? 1 : 0.8}"/>`;
    }
    for (const c of cs) {
      const x = sx(c.d_peak), y = sy(c.peak), hl = S.hlMat === c.exp + '|' + c.mat;
      svg += mark(SHAPE[c.exp], x, y, hl ? 5 : 4, hl ? 'var(--accent)' : 'var(--ink-2)');
      hits.push({ x, y, c });
    }
  });
  svg += `<text x="${W - R}" y="${H - 3}" text-anchor="end">Material dose at the cycle's peak (Pe/cm²)</text>`;
  box.innerHTML = `<svg>${svg}</svg>`;
  const el = box.firstChild;
  el.onmousemove = e => {
    const h = nearest(el, hits, e, 12), k = h ? h.c.exp + '|' + h.c.mat : null;
    el.style.cursor = h ? 'pointer' : '';
    if (k !== S.hlMat) { S.hlMat = k; drawLife(); return; }
    if (!h) return hideTip();
    showTip(e, cycTip(h.c));
  };
  el.onmouseleave = () => { hideTip(); if (S.hlMat) { S.hlMat = null; drawLife(); } };
  el.onclick = e => { const h = nearest(el, hits, e, 12); if (h) openCycle(h.c); };
  $('#lifeLegend').innerHTML = EXPS.map(k => `<span><span class="dot ${SHAPE[k] === 's' ? 'sq' : SHAPE[k] === 'd' ? 'dia' : ''}" style="background:var(--ink-2)"></span>${esc(expName(k))}</span>`).join('');
}
function drawOut() {
  const box = $('#out'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const key = S.out, cs = S.d.cycles.filter(c => shown(c) && c.ratio != null && c[key] != null);
  const L = 46, R = 12, T = 26, B = 34, ylo = 0.3, yhi = 1.8;
  const xmax = Math.max(2, Math.ceil(Math.max(0, ...cs.map(c => c[key])) / 2) * 2);
  const sx = v => L + v / xmax * (W - L - R), sy = v => T + (yhi - Math.max(ylo, Math.min(yhi, v))) / (yhi - ylo) * (H - T - B);
  let svg = axes(null, { L, R, T, B, W, H, x0: 0, x1: xmax, y0: ylo, y1: yhi, sx, sy, zero: 1, yfmt: v => '×' + v,
    xl: key === 'dprev' ? 'Dose in the cycle before the anneal (Pe/cm²)' : 'Material dose at the anneal (Pe/cm²)', yl: 'Peak after / peak before' });
  svg += `<line x1="${L}" x2="${W - R}" y1="${sy(1)}" y2="${sy(1)}" stroke="var(--zero)" stroke-width="1.5"/>`;
  const hits = [];
  for (const c of cs.slice().sort((a, b) => (b.min || 0) - (a.min || 0))) {
    const x = sx(c[key]), y = sy(c.ratio), col = tempCol(c.T);
    svg += mark(SHAPE[c.exp], x, y, minR(isRet(c) ? null : c.min), col || 'var(--panel)', col ? 'var(--panel)' : 'var(--muted)', 'fill-opacity=".9"' + (isRet(c) ? ' stroke-dasharray="2 2"' : ''));
    hits.push({ x, y, c });
  }
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 12, h => cycTip(h.c), h => openCycle(h.c));
  $('#outLegend').innerHTML = `<span>${T_LO} K<span class="tbar"></span>${T_HI} K (RGC: 87 K, liquid argon)</span><span>size: 10 → 45 min</span><span>dashed: RGC cell change, stored in liquid argon for days (fixed size)</span>` +
    EXPS.map(k => `<span><span class="dot ${SHAPE[k] === 's' ? 'sq' : SHAPE[k] === 'd' ? 'dia' : ''}" style="background:var(--muted)"></span>${esc(expName(k))}</span>`).join('');
}
function signPoints(f) {   // one point per cycle and sign with both values
  const out = [];
  for (const c of S.d.cycles.filter(shown)) for (const [sg, nm] of [[1, 'pos'], [-1, 'neg']]) { const p = f(c, nm); if (p) out.push({ ...p, c, sg }); }
  return out;
}
function drawRec() {
  const box = $('#rec'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const pts = signPoints((c, nm) => c[`rec_${nm}`] != null ? { xv: c.d0, yv: c[`rec_${nm}`] } : null);
  const L = 46, R = 12, T = 26, B = 34, ylo = -1, yhi = 3, xmax = Math.max(5, Math.ceil(Math.max(0, ...pts.map(p => p.xv)) / 10) * 10);
  const sx = v => L + v / xmax * (W - L - R), sy = v => T + (yhi - Math.max(ylo, Math.min(yhi, v))) / (yhi - ylo) * (H - T - B);
  let svg = axes(null, { L, R, T, B, W, H, x0: 0, x1: xmax, y0: ylo, y1: yhi, sx, sy, zero: 0, xl: 'Material dose at the anneal (Pe/cm²)', yl: 'Fraction of the drift undone (clipped −1 to 3)' });
  svg += `<line x1="${L}" x2="${W - R}" y1="${sy(1)}" y2="${sy(1)}" stroke="var(--zero)" stroke-dasharray="5 4"/><text x="${W - R - 4}" y="${sy(1) - 5}" text-anchor="end">fully back</text>`;
  const hits = [];
  for (const p of pts) { const x = sx(p.xv), y = sy(p.yv), ret = isRet(p.c); svg += mark(SHAPE[p.c.exp], x, y, 5, ret ? 'var(--panel)' : sgCol(p.sg), ret ? sgCol(p.sg) : 'var(--panel)'); hits.push({ x, y, ...p }); }
  if (!pts.length) svg += `<text x="${W / 2}" y="${H / 2}" text-anchor="middle">No anneals with the same sign on both sides in this selection</text>`;
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 12, h => `<b class="mono">${num(h.yv * 100, 0)}%</b> of the ${sgName(h.sg)}-sign drift undone<br>` + cycTip(h.c), h => openCycle(h.c));
}
function drawCpl() {
  const box = $('#cpl'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const pts = signPoints((c, nm) => c[`step_${nm}`] != null && c.ratio != null ? { xv: c[`step_${nm}`], yv: c.ratio } : null);
  const L = 46, R = 12, T = 26, B = 34, xl = -200, xh = 200, ylo = 0.3, yhi = 1.8;
  const sx = v => L + (Math.max(xl, Math.min(xh, v)) - xl) / (xh - xl) * (W - L - R), sy = v => T + (yhi - Math.max(ylo, Math.min(yhi, v))) / (yhi - ylo) * (H - T - B);
  let svg = axes(null, { L, R, T, B, W, H, x0: xl, x1: xh, y0: ylo, y1: yhi, sx, sy, zero: 1, yfmt: v => '×' + v, xfmt: v => signed(v),
    xl: 'Frequency step toward the other sign (MHz, clipped ±200)', yl: 'Polarization peak after / before' });
  svg += `<line x1="${sx(0)}" x2="${sx(0)}" y1="${T}" y2="${H - B}" stroke="var(--zero)"/><line x1="${L}" x2="${W - R}" y1="${sy(1)}" y2="${sy(1)}" stroke="var(--zero)" stroke-width="1.5"/>`;
  const hits = [];
  for (const p of pts) { const x = sx(p.xv), y = sy(p.yv), ret = isRet(p.c); svg += mark(SHAPE[p.c.exp], x, y, 5, ret ? 'var(--panel)' : sgCol(p.sg), ret ? sgCol(p.sg) : 'var(--panel)'); hits.push({ x, y, ...p }); }
  if (pts.length > 4) {
    const xs = pts.map(p => p.xv), ys = pts.map(p => p.yv), mx = xs.reduce((a, b) => a + b) / xs.length, my = ys.reduce((a, b) => a + b) / ys.length;
    const r = xs.reduce((a, x, i) => a + (x - mx) * (ys[i] - my), 0) / Math.sqrt(xs.reduce((a, x) => a + (x - mx) ** 2, 0) * ys.reduce((a, y) => a + (y - my) ** 2, 0));
    svg += `<text x="${W - R - 4}" y="${T + 14}" text-anchor="end">${pts.length} points · correlation r = ${r.toFixed(2)}</text>`;
  }
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 12, h => `<b class="mono">${signed(h.xv)} MHz</b> (${sgName(h.sg)}) · ×<span class="mono">${num(h.yv, 2)}</span><br>` + cycTip(h.c), h => openCycle(h.c));
}
function drawSp() {
  const box = $('#sp'), W = box.clientWidth, H = box.clientHeight;
  if (!W || !S.d) return;
  const rows = []; for (const e of EXPS.filter(e => S.exps.has(e))) for (const sg of [1, -1]) rows.push([e, sg]);
  const grpOf = Object.fromEntries(S.d.mats.map(m => [m.exp + '|' + m.key, m.group]));
  const L = W < 480 ? 92 : 118, R = 46, T = 6, B = 34, rh = (H - T - B) / Math.max(1, rows.length), lim = 80;
  const sx = v => L + (Math.max(-lim, Math.min(lim, v)) + lim) / (2 * lim) * (W - L - R);
  let svg = '', seed = 7;
  const hits = [], rnd = () => (seed = seed * 16807 % 2147483647) / 2147483647;
  for (const v of niceTicks(-lim, lim, 4)) svg += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${T}" y2="${H - B}" stroke="${v === 0 ? 'var(--zero)' : 'var(--track)'}"/><text x="${sx(v)}" y="${H - B + 15}" text-anchor="middle">${signed(v)}</text>`;
  svg += `<text x="${W - R}" y="${H - 3}" text-anchor="end">MHz per Pe/cm², away from the other sign +</text>`;
  rows.forEach(([e, sg], i) => {
    const y = T + rh * (i + 0.5), v = S.d.segs.filter(q => q.exp === e && q.sign === sg && S.grp.has(grpOf[q.exp + '|' + q.mat]));
    if (i % 2 === 0 && i) svg += `<line x1="8" x2="${W - 4}" y1="${T + rh * i}" y2="${T + rh * i}" stroke="var(--line)"/>`;
    svg += `<text class="lab" x="${L - 10}" y="${y + 4}" text-anchor="end">${esc(expName(e))} ${sg < 0 ? 'neg.' : 'pos.'}</text>`;
    for (const q of v) {
      const s = -q.slope * q.sign, x = sx(s), yy = y + (rnd() - 0.5) * rh * 0.55;
      svg += `<circle cx="${x}" cy="${yy}" r="3.6" fill="${sgCol(sg)}" fill-opacity=".7" stroke="var(--panel)"/>`;
      hits.push({ x, y: yy, q, s });
    }
    if (v.length) {
      const md = med(v.map(q => -q.slope * q.sign));
      svg += `<line x1="${sx(md)}" x2="${sx(md)}" y1="${y - rh * 0.38}" y2="${y + rh * 0.38}" stroke="var(--ink)" stroke-width="2.5"/><text x="${W - R + 6}" y="${y + 4}">${v.filter(q => -q.slope * q.sign > 0).length}/${v.length}</text>`;
    }
  });
  box.innerHTML = `<svg>${svg}</svg>`;
  hoverable(box, svg, hits, 12, h => `<b class="mono">${signed(h.s, 1)}</b> MHz per Pe/cm² away from the other sign<br>${esc(h.q.mat)}<br>cycle ${h.q.seg}, ${h.q.d0}–${h.q.d1} Pe/cm², ${h.q.n.toLocaleString()} readings`,
    h => openCycle(S.d.cycles.find(c => c.exp === h.q.exp && c.mat === h.q.mat && c.j === h.q.seg)));
}

// ------------------------------------------------------------------ cycle table
const COLS = [
  ['exp', 'Exp.', c => EXPS.indexOf(c.exp), c => esc(expName(c.exp)), 'l'],
  ['mat', 'Material', c => c.mat, c => esc(c.mat), 'l wraptxt'],
  ['group', 'Group', c => GROUPS.indexOf(c.group), c => GNAME[c.group], 'l'],
  ['j', 'Cycle', c => c.j, c => c.j],
  ['t0', 'Start', c => c.t0, c => fmtT(c.t0).slice(0, 10)],
  ['label', 'Anneal', c => c.T || 0, c => c.j ? esc(c.label) + (c.flip ? ' · flip' : '') : '<span class="muted">fresh</span>', 'l'],
  ['cls', 'Anneal result', c => c.cls ? CLS.indexOf(c.cls) : -1, c => c.cls ? clsTag(c) : '—', 'l'],
  ['d0', 'Dose start', c => c.d0, c => num(c.d0, 1)],
  ['dgain', 'Dose in cycle', c => c.dgain, c => num(c.dgain, 1)],
  ['peak', 'Peak |P| %', c => c.peak ?? -1, c => num(c.peak)],
  ['dpk', 'Dose to peak', c => c.d_peak != null ? c.d_peak - c.d0 : -1, c => c.d_peak != null ? num(c.d_peak - c.d0, 1) : '—'],
  ['p_end', 'End |P| %', c => c.p_end ?? -1, c => num(c.p_end) + (c.flip_in ? '<span class="muted">*</span>' : '')],
  ['pslope', 'After peak %/Pe', c => c.pslope ?? 99, c => signed(c.pslope, 1)],
  ['ratio', 'Peak / prev.', c => c.ratio ?? -1, c => c.ratio != null ? '×' + num(c.ratio, 2) : '—'],
  ['step_pos', 'f step + MHz', c => c.step_pos ?? -999, c => signed(c.step_pos)],
  ['step_neg', 'f step − MHz', c => c.step_neg ?? -999, c => signed(c.step_neg)],
  ['rec', 'f drift undone', c => c.rec_pos ?? c.rec_neg ?? -99, c => [c.rec_pos, c.rec_neg].filter(v => v != null).map(v => num(v * 100, 0) + '%').join(' / ') || '—'],
  ['drift_pos', 'f drift + MHz/Pe', c => c.drift_pos ?? -999, c => signed(c.drift_pos, 1)],
  ['drift_neg', 'f drift − MHz/Pe', c => c.drift_neg ?? -999, c => signed(c.drift_neg, 1)],
];
function table() {
  const [k, dir] = S.sort, cdef = COLS.find(x => x[0] === k);
  const rows = S.d.cycles.filter(shown).sort((a, b) => { const va = cdef[2](a), vb = cdef[2](b); return (va < vb ? -1 : va > vb ? 1 : 0) * dir || a.t0 - b.t0; });
  $('#cycTable').innerHTML = `<thead><tr>${COLS.map(x => `<th data-k="${x[0]}" class="${(x[4] || '').split(' ')[0]}${x[0] === k ? ' sorted' + (dir > 0 ? ' asc' : '') : ''}">${x[1]}</th>`).join('')}</tr></thead>` +
    `<tbody>${rows.map((c, i) => `<tr data-i="${i}" class="${c === S.cyc ? 'hl' : ''}">${COLS.map(x => `<td class="${x[4] || ''}">${x[3](c)}</td>`).join('')}</tr>`).join('')}</tbody>`;
  $('#cycTable thead').onclick = e => { const th = e.target.closest('th'); if (!th) return; S.sort = [th.dataset.k, S.sort[0] === th.dataset.k ? -S.sort[1] : 1]; table(); };
  $('#cycTable tbody').onclick = e => { const tr = e.target.closest('tr'); if (tr) openCycle(rows[+tr.dataset.i]); };
  $('#cycCount').textContent = `${rows.length} of ${S.d.cycles.length} cycles · * end value taken before a sign flip inside the cycle`;
}

// ------------------------------------------------------------------ filters, init
function chips() {
  const cnt = f => S.d.cycles.filter(f).length;
  $('#grpChips').innerHTML = GROUPS.map(g => `<label class="chip"><input type="checkbox" data-g="${g}"${S.grp.has(g) ? ' checked' : ''}><span>${GNAME[g]}</span><span class="cnt">${cnt(c => c.group === g)}</span></label>`).join('');
  $('#expChips').innerHTML = EXPS.map(e => `<label class="chip"><input type="checkbox" data-e="${e}"${S.exps.has(e) ? ' checked' : ''}><span>${esc(expName(e))}</span><span class="cnt">${cnt(c => c.exp === e)}</span></label>`).join('');
}
function redrawAcross() { drawLife(); drawOut(); drawRec(); drawCpl(); drawSp(); table(); }
function wire() {
  $('#expSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; S.exp = b.dataset.v; S.mat = null; S.cyc = null; fillControls(); drawEx(); card(); });
  $('#matSel').addEventListener('change', e => { S.mat = e.target.value; S.cyc = null; fillControls(); drawEx(); card(); });
  $('#xSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b || b.disabled) return; S.x = b.dataset.v; fillControls(); drawEx(); });
  $('#tzSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; S.tz = b.dataset.v; fillControls(); drawEx(); card(); table(); tuneTable(); });
  $('#wholeBtn').addEventListener('click', () => { S.cyc = null; fillControls(); drawEx(); card(); table(); });
  $('#outSeg').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; S.out = b.dataset.v; document.querySelectorAll('#outSeg button').forEach(x => x.classList.toggle('on', x === b)); drawOut(); });
  $('#grpChips').addEventListener('change', e => { const g = e.target.dataset.g; e.target.checked ? S.grp.add(g) : S.grp.delete(g); redrawAcross(); });
  $('#expChips').addEventListener('change', e => { const x = e.target.dataset.e; e.target.checked ? S.exps.add(x) : S.exps.delete(x); redrawAcross(); });
  $('#themeBtn').addEventListener('click', () => {
    const dark = cssv('--bg') === '#0e141a';
    document.documentElement.dataset.theme = dark ? 'light' : 'dark';
    try { localStorage.setItem('uwave-theme', document.documentElement.dataset.theme); } catch {}
    drawEff(); drawEx(); redrawAcross();
  });
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { drawEff(); drawEx(); redrawAcross(); });
  const draws = { '#eff': drawEff, '#ex': drawEx, '#life': drawLife, '#out': drawOut, '#rec': drawRec, '#cpl': drawCpl, '#sp': drawSp };
  for (const [id, f] of Object.entries(draws)) new ResizeObserver(() => f()).observe($(id));
}
async function init() {
  try { const th = localStorage.getItem('uwave-theme'); if (th) document.documentElement.dataset.theme = th; } catch {}
  const r = await fetch(new URL('data/uwave.json', location.href).href);
  if (!r.ok) throw new Error(`data/uwave.json: HTTP ${r.status}`);
  S.d = await r.json();
  summary(); effTable(); tuneTable(); prepTable(); chips(); fillControls(); wire(); drawEff(); drawEx(); redrawAcross();
}
init().catch(e => { console.error(e); $('#stats').textContent = 'Failed to load data: ' + e.message; });
