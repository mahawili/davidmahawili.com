/* Skew-T log-P and hodograph drawing, shared by the drill and the primer.
   A case is { lev: [[p mb, z m, T C, Td C, wdir, wspd kt], ...], zs: station height m, ix: {...} }.
   skewT(case, opts) and hodograph(case, opts) return SVG strings. */
"use strict";
window.SkewT = (() => {
/* ---------- thermodynamics ---------- */
const Rd = 287.04, Cp = 1005.7, Lv = 2.501e6, EPS = 0.622, K = 273.15;
const es = Tc => 6.112 * Math.exp(17.67 * Tc / (Tc + 243.5));            // hPa
const rs = (Tc, p) => EPS * es(Tc) / (p - es(Tc));                       // kg/kg
function moistStep(Tc, p, dp) {                                            // RK2 along a moist adiabat
  const f = (Tc, p) => {
    const T = Tc + K, r = rs(Tc, p);
    return (Rd * T + Lv * r) / (Cp + (Lv * Lv * r * EPS) / (Rd * T * T)) / p;
  };
  const k1 = f(Tc, p), k2 = f(Tc + k1 * dp / 2, p + dp / 2);
  return Tc + k2 * dp;
}
function moistLine(Tc, p0, pTop) {
  const pts = [[p0, Tc]];
  for (let p = p0; p > pTop; ) { const dp = -5; Tc = moistStep(Tc, p, dp); p += dp; pts.push([p, Tc]); }
  return pts;
}
function parcelTrace(p0, T0, Td0) {
  const T = T0 + K, Td = Td0 + K;
  const Tl = 1 / (1 / (Td - 56) + Math.log(T / Td) / 800) + 56;         // Bolton LCL temperature
  const pl = p0 * Math.pow(Tl / T, Cp / Rd);
  const pts = [];
  for (let p = p0; p > pl; p -= 5) pts.push([p, T * Math.pow(p / p0, Rd / Cp) - K]);
  pts.push([pl, Tl - K]);
  return { lcl: pl, lclT: Tl - K, pts: pts.concat(moistLine(Tl - K, pl, 100).slice(1)) };
}
const thetaE = (p, Tc, Tdc) => {                                           // Bolton, good enough to rank levels
  const r = rs(Tdc, p), T = Tc + K;
  const Tl = 1 / (1 / (Tdc + K - 56) + Math.log(T / (Tdc + K)) / 800) + 56;
  return T * Math.pow(1000 / p, 0.2854 * (1 - 0.28 * r)) * Math.exp((3.376 / Tl - 0.00254) * r * 1000 * (1 + 0.81 * r));
};

/* environment temperature at pressure p (log-p interpolation) */
function envT(c, p) {
  const lv = c.lev.filter(l => l[2] != null);
  for (let i = 1; i < lv.length; i++) if (lv[i - 1][0] >= p && lv[i][0] <= p) {
    const f = Math.log(lv[i - 1][0] / p) / Math.log(lv[i - 1][0] / lv[i][0]);
    return lv[i - 1][2] + f * (lv[i][2] - lv[i - 1][2]);
  }
  return null;
}
function heightAt(c, p) {
  const lv = c.lev;
  for (let i = 1; i < lv.length; i++) if (lv[i - 1][0] >= p && lv[i][0] <= p) {
    const f = Math.log(lv[i - 1][0] / p) / Math.log(lv[i - 1][0] / lv[i][0]);
    return lv[i - 1][1] + f * (lv[i][1] - lv[i - 1][1]);
  }
  return null;
}

/* parcel start points: surface, 100 mb mixed layer (from build), most unstable in lowest 300 mb */
function parcelStart(c, kind) {
  const lv = c.lev.filter(l => l[2] != null && l[3] != null);
  if (kind === "sb") return [lv[0][0], lv[0][2], lv[0][3]];
  if (kind === "mu") {
    let best = lv[0], be = -1;
    for (const l of lv) if (l[0] >= lv[0][0] - 300) { const t = thetaE(l[0], l[2], l[3]); if (t > be) { be = t; best = l; } }
    return [best[0], best[2], best[3]];
  }
  return c.ix.parcel;
}

/* positive (CAPE) and negative (CIN) areas between parcel and environment, plus LFC and EL */
function parcelAreas(c, start) {
  const tr = parcelTrace(...start);
  const pts = tr.pts.map(([p, Tp]) => [p, Tp, envT(c, p)]).filter(q => q[2] != null);
  const segs = []; let cur = null, lfc = null, el = null;
  for (let i = 0; i < pts.length; i++) {
    const [p, Tp, Te] = pts[i], sign = Tp > Te ? 1 : -1;
    if (!cur || cur.sign !== sign) {
      if (cur && i > 0) {                                                // close at the crossing
        const [p0, a0, b0] = pts[i - 1], d0 = a0 - b0, d1 = Tp - Te, f = d0 / (d0 - d1);
        const pc = Math.exp(Math.log(p0) + f * (Math.log(p) - Math.log(p0))), Tc = a0 + f * (Tp - a0);
        cur.pts.push([pc, Tc, Tc]);
        if (sign === 1 && lfc == null) lfc = pc;
        if (sign === -1 && cur.sign === 1) el = pc;
        cur = { sign, pts: [[pc, Tc, Tc]] };
      } else cur = { sign, pts: [] };
      segs.push(cur);
    }
    cur.pts.push(pts[i]);
  }
  // LFC: bottom of the deepest positive area; EL: its top (if the data reach it).
  // CIN: negative areas below the LFC. CAPE: positive areas above the LFC.
  const pos = segs.filter(s => s.sign > 0);
  if (!pos.length) return { trace: tr, cape: [], cin: [], lfc: null, el: null, start };
  const depth = s => Math.log(s.pts[0][0] / s.pts[s.pts.length - 1][0]);
  const main = pos.reduce((a, s) => depth(s) > depth(a) ? s : a);
  lfc = main.pts[0][0];
  const top = main.pts[main.pts.length - 1][0];
  el = segs.indexOf(main) < segs.length - 1 ? top : null;
  const cin = segs.filter(s => s.sign < 0 && s.pts[0][0] > lfc);
  const cape = pos.filter(s => s.pts[0][0] <= lfc);
  return { trace: tr, cape, cin, lfc: lfc >= start[0] - 1 ? null : lfc, el, start };
}

/* ---------- geometry ---------- */
const SK = { w: 600, h: 620, l: 44, r: 48, t: 10, b: 30, pTop: 100, pBot: 1050, tMin: -40, tMax: 50, skew: 35 };
SK.pw = SK.w - SK.l - SK.r; SK.ph = SK.h - SK.t - SK.b;
const sy = p => SK.t + SK.ph * Math.log(p / SK.pTop) / Math.log(SK.pBot / SK.pTop);
const py = y => SK.pTop * Math.exp((y - SK.t) / SK.ph * Math.log(SK.pBot / SK.pTop));
const sx = (Tc, p) => SK.l + SK.pw * ((Tc + SK.skew * Math.log(1000 / p)) - SK.tMin) / (SK.tMax - SK.tMin);
const tx = (x, p) => (x - SK.l) / SK.pw * (SK.tMax - SK.tMin) + SK.tMin - SK.skew * Math.log(1000 / p);
const path = pts => pts.map(([p, T], i) => `${i ? "L" : "M"}${sx(T, p).toFixed(1)},${sy(p).toFixed(1)}`).join("");

function barb(x, y, dir, spd) {
  const a = dir * Math.PI / 180, L = 22;
  const ux = Math.sin(a), uy = -Math.cos(a);
  const x2 = x + ux * L, y2 = y + uy * L;
  if (spd < 3) return `<circle cx="${x}" cy="${y}" r="3" fill="none"/>`;
  let s = `<line x1="${x}" y1="${y}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}"/>`;
  let v = Math.round(spd / 5) * 5, pos = 0;
  const px = -uy, pyy = ux;
  const at = d => [x2 - ux * d, y2 - uy * d];
  while (v >= 50) { const [ax, ay] = at(pos), [bx, by] = at(pos + 6);
    s += `<polygon points="${ax.toFixed(1)},${ay.toFixed(1)} ${(ax + px * 10).toFixed(1)},${(ay + pyy * 10).toFixed(1)} ${bx.toFixed(1)},${by.toFixed(1)}" fill="currentColor"/>`; v -= 50; pos += 8; }
  while (v >= 10) { const [ax, ay] = at(pos); s += `<line x1="${ax.toFixed(1)}" y1="${ay.toFixed(1)}" x2="${(ax + px * 10 - ux * 3).toFixed(1)}" y2="${(ay + pyy * 10 - uy * 3).toFixed(1)}"/>`; v -= 10; pos += 4; }
  if (v >= 5) { if (pos === 0) pos = 4; const [ax, ay] = at(pos); s += `<line x1="${ax.toFixed(1)}" y1="${ay.toFixed(1)}" x2="${(ax + px * 5 - ux * 1.5).toFixed(1)}" y2="${(ay + pyy * 5 - uy * 1.5).toFixed(1)}"/>`; }
  return s;
}

let BG = null;
function background() {
  if (BG) return BG;
  let g = `<g fill="none" stroke-width="1">`;
  for (const p of [1000, 925, 850, 700, 500, 400, 300, 250, 200, 150, 100]) {
    g += `<line class="f-bar" x1="${SK.l}" x2="${SK.l + SK.pw}" y1="${sy(p)}" y2="${sy(p)}" stroke="#b8bbbf"/>`;
    g += `<text x="${SK.l - 6}" y="${sy(p) + 4}" text-anchor="end" fill="#5d6168" stroke="none" font-size="11">${p}</text>`;
  }
  g += `<g clip-path="url(#skclip)">`;
  for (let T = -100; T <= 50; T += 10)
    g += `<path class="f-iso" d="${path([[SK.pBot, T], [SK.pTop, T]])}" stroke="${T === 0 ? "#8d9096" : "#c4c6c9"}"/>`;
  for (let th = 250; th <= 450; th += 10) {
    const pts = []; for (let p = SK.pBot; p >= SK.pTop; p -= 10) pts.push([p, th * Math.pow(p / 1000, Rd / Cp) - K]);
    g += `<path class="f-dry" d="${path(pts)}" stroke="#d2c8b8"/>`;
  }
  for (let T = -8; T <= 36; T += 4) g += `<path class="f-moist" d="${path(moistLine(T, 1000, 200))}" stroke="#c5d0c4" stroke-dasharray="5 3"/>`;
  for (const w of [2, 4, 8, 12, 16, 20]) {
    const pts = []; for (let p = SK.pBot; p >= 600; p -= 25) {
      const e = (w / 1000) * p / (EPS + w / 1000); const Tc = 243.5 * Math.log(e / 6.112) / (17.67 - Math.log(e / 6.112));
      pts.push([p, Tc]); }
    g += `<path class="f-mix" d="${path(pts)}" stroke="#bcc6ce" stroke-dasharray="2 3"/>`;
  }
  g += `</g>`;
  for (let T = -30; T <= 40; T += 10) {
    const x = sx(T, SK.pBot); if (x > SK.l && x < SK.l + SK.pw)
      g += `<text x="${x}" y="${SK.t + SK.ph + 16}" text-anchor="middle" fill="#5d6168" stroke="none" font-size="11">${T}°</text>`;
  }
  g += `</g>`;
  BG = g;
  return BG;
}

const areaPath = seg => {
  const up = seg.pts.map(([p, Tp]) => [p, Tp]), down = seg.pts.slice().reverse().map(([p, , Te]) => [p, Te]);
  return path(up.concat(down)) + "Z";
};

/* opts: parcel (true or "ml" | "sb" | "mu"), shade (CAPE/CIN areas), levels (LCL, LFC, EL labels),
         marks [{p, T, n}] numbered circles, hide {t, td, wind}, label (aria) */
function skewT(c, opts = {}) {
  const lv = c.lev;
  const tPts = lv.filter(l => l[2] != null).map(l => [l[0], l[2]]);
  const dPts = lv.filter(l => l[3] != null).map(l => [l[0], l[3]]);
  const hide = opts.hide || {};
  let extra = "", tags = "";
  if (opts.parcel) {
    const kind = opts.parcel === true ? "ml" : opts.parcel;
    const A = parcelAreas(c, parcelStart(c, kind));
    if (opts.shade) {
      for (const s of A.cape) extra += `<path d="${areaPath(s)}" fill="#1e2022" opacity=".13"/>`;
      for (const s of A.cin) extra += `<path d="${areaPath(s)}" fill="url(#cinhatch)"/>`;
    }
    extra += `<path d="${path(A.trace.pts)}" fill="none" stroke="#5d6168" stroke-width="1.5" stroke-dasharray="6 4"/>`;
    const tag = (p, name) => {
      if (p == null || p < SK.pTop) return;
      const x = SK.l + SK.pw - 4, y = sy(p);
      tags += `<line x1="${x - 26}" x2="${x}" y1="${y}" y2="${y}" stroke="#1e2022" stroke-width="1.3"/><text x="${x - 30}" y="${y + 4}" text-anchor="end" font-size="11" fill="#1e2022">${name}</text>`;
    };
    tag(A.trace.lcl, "LCL");
    if (opts.levels) { if (A.lfc && Math.abs(sy(A.lfc) - sy(A.trace.lcl)) > 12) tag(A.lfc, "LFC"); tag(A.el, "EL"); }
  }
  let hk = "";
  for (const km of [1, 3, 6, 9, 12]) {
    const zt = c.zs + km * 1000; let p = null;
    for (let i = 1; i < lv.length; i++) if (lv[i - 1][1] <= zt && lv[i][1] >= zt) {
      const f = (zt - lv[i - 1][1]) / (lv[i][1] - lv[i - 1][1]); p = Math.exp(Math.log(lv[i - 1][0]) + f * (Math.log(lv[i][0]) - Math.log(lv[i - 1][0]))); break; }
    if (p) hk += `<text x="${SK.l + 4}" y="${sy(p) + 4}" font-size="10" fill="#5d6168">${km} km</text>`;
  }
  let wb = "", lastY = 1e9;
  if (!hide.wind) for (const l of lv) if (l[4] != null && l[5] != null && l[0] >= SK.pTop && lastY - sy(l[0]) >= 20) {
    wb += barb(SK.l + SK.pw + 26, sy(l[0]), l[4], l[5]); lastY = sy(l[0]); }
  let mk = "";
  for (const m of opts.marks || []) {
    const x = sx(m.T, m.p), y = sy(m.p);
    mk += `<g class="mark"><circle cx="${x}" cy="${y}" r="9" fill="#e6e6e3" stroke="#1e2022" stroke-width="1.3"/><text x="${x}" y="${y + 4}" text-anchor="middle" font-size="11" fill="#1e2022">${m.n}</text></g>`;
  }
  const sfc = lv[0][0];
  return `<svg class="skewt" viewBox="0 0 ${SK.w} ${SK.h}" role="img" aria-label="${opts.label || "Skew-T log-P diagram"}">
    <defs><clipPath id="skclip"><rect x="${SK.l}" y="${SK.t}" width="${SK.pw}" height="${SK.ph}"/></clipPath>
      <pattern id="cinhatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="6" stroke="#1e2022" stroke-width="1.2" opacity=".45"/></pattern></defs>
    ${background()}
    <rect x="${SK.l}" y="${sy(sfc)}" width="${SK.pw}" height="${Math.max(0, SK.t + SK.ph - sy(sfc))}" fill="#d9d9d6"/>
    <g clip-path="url(#skclip)">
      ${extra}
      ${hide.td ? "" : `<path class="f-td" d="${path(dPts)}" fill="none" stroke="#1e2022" stroke-width="2.2" opacity=".55"/>`}
      ${hide.t ? "" : `<path class="f-t" d="${path(tPts)}" fill="none" stroke="#1e2022" stroke-width="2.6"/>`}
    </g>
    ${hk}${tags}${mk}
    <rect x="${SK.l}" y="${SK.t}" width="${SK.pw}" height="${SK.ph}" fill="none" stroke="#a9adb3"/>
    <g class="f-wind" stroke="#1e2022" stroke-width="1.3" color="#1e2022">${wb}</g>
    <line class="cursor" x1="${SK.l}" x2="${SK.l + SK.pw}" y1="-10" y2="-10" stroke="#1e2022" stroke-width="1" opacity="0"/>
  </svg>`;
}

/* opts: rm (mark right-mover), shade (shade 0-1 km storm-relative area) */
function hodograph(c, opts = {}) {
  const lv = c.lev.filter(l => l[4] != null && l[5] != null && l[1] - c.zs <= 10000);
  const top = Math.max(40, ...lv.map(l => l[5]), ...(c.ix.rm ? [Math.hypot(...c.ix.rm)] : []));
  const S = 260, mid = S / 2, R = 120, max = Math.ceil(top / 20) * 20;
  const uv = l => { const a = l[4] * Math.PI / 180; return [-l[5] * Math.sin(a), -l[5] * Math.cos(a)]; };
  const xy = ([u, v]) => [mid + u / max * R, mid - v / max * R];
  let g = "";
  for (let k = 20; k <= max; k += 20) g += `<circle cx="${mid}" cy="${mid}" r="${k / max * R}" fill="none" stroke="#c4c6c9"/><text x="${mid + 3}" y="${mid - k / max * R + 11}" font-size="9" fill="#5d6168">${k}</text>`;
  g += `<line x1="${mid - R}" x2="${mid + R}" y1="${mid}" y2="${mid}" stroke="#c4c6c9"/><line y1="${mid - R}" y2="${mid + R}" x1="${mid}" x2="${mid}" stroke="#c4c6c9"/>`;
  const line = pts => pts.map((l, i) => { const [x, y] = xy(uv(l)); return `${i ? "L" : "M"}${x.toFixed(1)},${y.toFixed(1)}`; }).join("");
  const low = lv.filter(l => l[1] - c.zs <= 3000);
  if (opts.shade && c.ix.rm) {
    const one = lv.filter(l => l[1] - c.zs <= 1000), [rx, ry] = xy(c.ix.rm);
    g += `<path d="${line(one)}L${rx},${ry}Z" fill="#1e2022" opacity=".13"/>`;
  }
  let marks = "";
  for (const km of [1, 3, 6, 9]) {
    const l = lv.reduce((b, l) => Math.abs(l[1] - c.zs - km * 1000) < Math.abs(b[1] - c.zs - km * 1000) ? l : b, lv[0]);
    if (Math.abs(l[1] - c.zs - km * 1000) < 600) { const [x, y] = xy(uv(l)); marks += `<circle cx="${x}" cy="${y}" r="2.5" fill="#1e2022"/><text x="${x + 4}" y="${y - 4}" font-size="10" fill="#1e2022">${km}</text>`; }
  }
  if (opts.rm && c.ix.rm) { const [x, y] = xy(c.ix.rm); marks += `<path d="M${x - 5},${y - 5}L${x + 5},${y + 5}M${x - 5},${y + 5}L${x + 5},${y - 5}" stroke="#1e2022" stroke-width="1.5"/><text x="${x + 7}" y="${y + 12}" font-size="10" fill="#1e2022">RM</text>`; }
  return `<svg class="hodo" viewBox="0 0 ${S} ${S}" role="img" aria-label="Hodograph, knots">${g}
    <path d="${line(lv)}" fill="none" stroke="#5d6168" stroke-width="1.3"/><path d="${line(low)}" fill="none" stroke="#1e2022" stroke-width="2.5"/>${marks}</svg>`;
}

/* hover readout: call after the SVG is in the page. out(text) gets a line, or "" when the pointer leaves */
function readout(svgEl, c, out) {
  const cur = svgEl.querySelector(".cursor");
  const move = e => {
    const r = svgEl.getBoundingClientRect(), sc = SK.w / r.width;
    const x = (e.clientX - r.left) * sc, y = (e.clientY - r.top) * sc;
    const p = py(y);
    if (y < SK.t || y > SK.t + SK.ph || p > c.lev[0][0]) { leave(); return; }
    const T = envT(c, p), z = heightAt(c, p);
    const td = c.lev.filter(l => l[3] != null).reduce((b, l) => Math.abs(l[0] - p) < Math.abs(b[0] - p) ? l : b)[3];
    const w = c.lev.filter(l => l[4] != null).reduce((b, l) => Math.abs(l[0] - p) < Math.abs(b[0] - p) ? l : b);
    cur.setAttribute("y1", y); cur.setAttribute("y2", y); cur.setAttribute("opacity", ".5");
    const f = v => `${Math.round(v)}°C (${Math.round(v * 9 / 5 + 32)}°F)`;
    out(`${Math.round(p)} mb · ${z == null ? "" : (Math.round((z - c.zs) / 100) / 10).toFixed(1) + " km up · "}temp ${T == null ? "n/a" : f(T)} · dewpoint ${td == null ? "n/a" : f(td)} · wind ${w[4] == null ? "n/a" : `${String(Math.round(w[4])).padStart(3, "0")}° at ${w[5]} kt`} · pointer at ${Math.round(tx(x, p))}°C`);
  };
  const leave = () => { cur.setAttribute("opacity", "0"); out(""); };
  svgEl.addEventListener("pointermove", move);
  svgEl.addEventListener("pointerleave", leave);
}

return { barb, skewT, hodograph, readout, parcelAreas, parcelStart, parcelTrace, envT, heightAt, SK };
})();
