'use strict';
/* 平面に描く図：構造式・楔形表示・投影式・電子式・共鳴のアニメーション。
   ベンゼン環の比率（内側の線の位置と長さ、円の半径、線の太さ）は、寺田侑祐氏の chemshortcut パッケージ
   （MIT License, https://github.com/doraTeX/chemshortcut）の図に合わせている。
   座標の単位は「環の一辺＝1」、y は上向き */
const Flat = (() => {
  const { sub, add, mul, dot, cross, unit } = Chem;
  const FONT = '"Latin Modern Roman", "LM Roman 10", "CMU Serif", "STIX Two Text", "Times New Roman", "Hiragino Mincho ProN", serif';
  const PX = 44, LW = 0.048, GAP = 0.18;
  const COL = { dat: 'var(--orange)', pi: 'var(--pink)', star: 'var(--orange)', ax: 'var(--blue)', eq: 'var(--orange)' };
  const state = { on: false, mode: 'formula', dirty: true, bond: null, ring: 0, t: 1 };
  const f3 = (x) => (Math.round(x * 1000) / 1000).toString();

  /* ---------- 化学式の文字 ---------- */
  const ctx = document.createElement('canvas').getContext('2d');
  const wcache = new Map();
  function chW(c, fs) {
    if (!wcache.has(c)) { ctx.font = `100px ${FONT}`; wcache.set(c, ctx.measureText(c).width / 100); }
    return wcache.get(c) * fs;
  }
  // 'CH3' → 下付き、'^{2+}' → 上付き
  function runs(s) {
    const out = [];
    const re = /\^\{([^}]*)\}|([A-Za-z)\]])(\d+)|([^\d^]+?(?=[A-Za-z)\]]\d|\^|$))|(\d+)/g;
    let m;
    while ((m = re.exec(s))) {
      if (m[1] != null) out.push([m[1], 2]);
      else if (m[2] != null) { out.push([m[2], 0]); out.push([m[3], 1]); }
      else out.push([m[4] ?? m[5], 0]);
    }
    return out;
  }
  const width = (rs, fs) => rs.reduce((s, [t, k]) => s + [...t].reduce((x, c) => x + chW(c, k ? fs * 0.7 : fs), 0), 0);
  // 左側に付く置換基の書き方。1 つの原子だけなら H3C・HO のように結合する原子を右端に、
  // 鎖なら (CH3)2CHCH2・CH3CONH・HOOC のように、原子団の並びを逆にする
  function reverse(s) {
    const tok = s.match(/\^\{[^}]*\}|COOH|COO|CHO(?![A-Za-z\d])|CO(?![a-z])|CN|NO2|SO3H|C6H5|[=≡–]|[A-Z][a-z]?(?:H\d*(?![a-z]))?\d*(?:\((?:[^()]|\([^()]*\))*\)\d*)*/g);
    if (!tok || tok.join('') !== s) return s;
    const FIX = { COOH: 'HOOC', COO: 'OOC', CHO: 'OHC', CN: 'NC', NO2: 'O2N', SO3H: 'HO3S' }, units = tok.filter((t) => t[0] !== '^').length;
    return tok.map((t, i) => {
      if (FIX[t]) return FIX[t];
      const m = /^([A-Z][a-z]?)(H\d*)?(\d*)((?:\(.*\)\d*)*)$/.exec(t), end = i === tok.length - 1 || (i === tok.length - 2 && tok[i + 1][0] === '^');
      if (!m || t === 'CO' || t === 'C6H5') return t;
      const [, e, h = '', n, par] = m;
      if (par) return end ? par + e + h : t;
      return h && end && (units === 1 || e !== 'C') ? h + e : t;
    }).reverse().join('');
  }
  const firstEl = (s) => /^[A-Z][a-z]?/.exec(s)?.[0] || s[0];

  /* ---------- 図の部品 ---------- */
  class Pic {
    constructor() { this.s = []; this.b = [Infinity, Infinity, -Infinity, -Infinity]; }
    see(x, y, r = 0) { const b = this.b; b[0] = Math.min(b[0], x - r); b[1] = Math.min(b[1], -y - r); b[2] = Math.max(b[2], x + r); b[3] = Math.max(b[3], -y + r); }
    line(p, q, o = {}) {
      this.see(...p, 0.05); this.see(...q, 0.05);
      this.s.push(`<line x1="${f3(p[0])}" y1="${f3(-p[1])}" x2="${f3(q[0])}" y2="${f3(-q[1])}" stroke="${o.c || 'currentColor'}" stroke-width="${f3(o.w || LW)}" stroke-linecap="${o.cap || 'round'}"${o.dash ? ` stroke-dasharray="${o.dash}"` : ''}${o.a != null ? ` opacity="${f3(o.a)}"` : ''}/>`);
    }
    poly(P, o = {}) {
      P.forEach((p) => this.see(...p));
      this.s.push(`<polygon points="${P.map((p) => `${f3(p[0])},${f3(-p[1])}`).join(' ')}" fill="${o.c || 'currentColor'}" stroke="${o.round ? o.c || 'currentColor' : 'none'}"${o.round ? ` stroke-width="${o.round}" stroke-linejoin="round"` : ''}${o.a != null ? ` opacity="${f3(o.a)}"` : ''}/>`);
    }
    circle(p, r, o = {}) {
      this.see(...p, r);
      this.s.push(`<circle cx="${f3(p[0])}" cy="${f3(-p[1])}" r="${f3(r)}" fill="${o.f || 'none'}" stroke="${o.c || (o.f ? 'none' : 'currentColor')}" stroke-width="${f3(o.w || LW)}"${o.dash ? ` stroke-dasharray="${o.dash}"` : ''}${o.a != null ? ` opacity="${f3(o.a)}"` : ''}/>`);
    }
    dot(p, r = 0.055, c = 'currentColor', a) { this.circle(p, r, { f: c, a }); }
    path(d, o = {}) { this.s.push(`<path d="${d}" fill="none" stroke="${o.c || 'currentColor'}" stroke-width="${f3(o.w || LW)}" stroke-linecap="round" stroke-linejoin="round"${o.x || ''}/>`); }
    // lab：label() の結果を原子の位置 p に置く
    label(p, lab, o = {}) {
      if (!lab) return;
      const fs = lab.fs;
      let x = p[0] + lab.x0;
      const y = -p[1] + 0.34 * fs;
      this.see(p[0] + lab.x0, p[1], 0.4 * fs); this.see(p[0] + lab.x1, p[1], 0.5 * fs);
      let h = '';
      for (const [t, k] of lab.rs) {
        const w = width([[t, k]], fs);
        h += `<tspan x="${f3(x)}" y="${f3(y + (k === 1 ? 0.18 * fs : k === 2 ? -0.36 * fs : 0))}" font-size="${f3(k ? fs * 0.7 : fs)}">${t}</tspan>`;
        x += w;
      }
      this.s.push(`<text font-family='${FONT}' fill="${o.c || 'currentColor'}"${o.a != null ? ` opacity="${f3(o.a)}"` : ''} stroke="none">${h}</text>`);
    }
    text(p, str, fs = 0.4, o = {}) { const l = label(str, 'c', fs); this.label(p, l, o); }
    svg(extra = '') {
      const [x0, y0, x1, y1] = this.b, m = 0.25;
      if (!isFinite(x0)) return '';
      const w = x1 - x0 + 2 * m, h = y1 - y0 + 2 * m;
      return `<svg xmlns="http://www.w3.org/2000/svg" fill="none" viewBox="${f3(x0 - m)} ${f3(y0 - m)} ${f3(w)} ${f3(h)}" style="max-width:${Math.round(w * PX * 1.6)}px;max-height:${Math.round(h * PX * 1.6)}px" ${extra}>${this.s.join('')}</svg>`;
    }
  }
  // side：'r'＝結合する文字が左端、'l'＝右端、'c'＝全体を中央に
  function label(str, side, fs) {
    if (!str) return null;
    const rs = runs(str), w = width(rs, fs);
    const main = width([[side === 'l' ? (/([A-Z][a-z]?)[^A-Z]*$/.exec(str)?.[1] || str[0]) : firstEl(str), 0]], fs);
    const x0 = side === 'r' ? -main / 2 : side === 'l' ? main / 2 - w : -w / 2;
    return { rs, fs, x0, x1: x0 + w, h: 0.36 * fs, str, side };
  }
  // 原子の位置から dir の向きに、文字の枠を出るまでの距離
  function exit(lab, dir, pad = 0.1) {
    if (!lab) return 0;
    const tx = dir[0] > 1e-6 ? (lab.x1 + pad) / dir[0] : dir[0] < -1e-6 ? (lab.x0 - pad) / dir[0] : Infinity;
    const ty = Math.abs(dir[1]) > 1e-6 ? (lab.h + pad) / Math.abs(dir[1]) : Infinity;
    return Math.min(tx, ty);
  }
  const s2 = (a, b) => [a[0] - b[0], a[1] - b[1]], a2 = (a, b) => [a[0] + b[0], a[1] + b[1]], m2 = (a, k) => [a[0] * k, a[1] * k];
  const n2 = (a) => Math.hypot(a[0], a[1]), u2 = (a) => m2(a, 1 / (n2(a) || 1)), pp = (d) => [-d[1], d[0]];
  const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];

  // 結合 1 本。la, lb は両端の文字。kind：up＝手前（実線のくさび）、down＝奥（破線のくさび）
  function bond(pic, P, Q, la, lb, o, opt = {}) {
    const d = u2(s2(Q, P)), L = n2(s2(Q, P)), n = pp(d);
    let ea = exit(la, d), eb = exit(lb, m2(d, -1));
    if (ea + eb > L * 0.9) { const z = L * 0.9 / (ea + eb); ea *= z; eb *= z; }
    const p = a2(P, m2(d, ea)), q = a2(Q, m2(d, -eb));
    const c = opt.c;
    // くさびの太い側の半幅。短い結合では細めにして、形をそろえる
    const W1 = Math.min(0.115, 0.05 + 0.085 * n2(s2(q, p))), W0 = 0.016;
    if (opt.wedge === 'up') { pic.poly([a2(p, m2(n, W0)), a2(q, m2(n, W1)), a2(q, m2(n, -W1)), a2(p, m2(n, -W0))], { c, round: 0.022 }); return; }
    if (opt.wedge === 'down') {
      const l = n2(s2(q, p)), N = Math.max(4, Math.round(l / 0.098));
      for (let k = 0; k <= N; k++) { const t = k / N, x = lerp(p, q, t), h = W0 + 0.012 + (W1 - W0 - 0.012) * t; pic.line(a2(x, m2(n, h)), a2(x, m2(n, -h)), { w: 0.043, cap: 'butt', c }); }
      return;
    }
    const shift = (k) => [a2(p, m2(n, k)), a2(q, m2(n, k))];
    if (opt.arrow) {   // 配位結合：電子対を出す側から受け取る側への矢印
      if (o === 3) { pic.line(...shift(0.12)); pic.line(...shift(0)); }
      const [x, y] = shift(o === 3 ? -0.12 : 0), h = 0.2;
      pic.line(x, a2(y, m2(d, -h * 0.7)), { c: COL.dat });
      pic.poly([y, a2(a2(y, m2(d, -h)), m2(n, 0.09)), a2(y, m2(d, -h * 0.72)), a2(a2(y, m2(d, -h)), m2(n, -0.09))], { c: COL.dat });
      return;
    }
    if (o === 1) { pic.line(p, q, { c, w: opt.w }); return; }
    if (o === 2 && opt.inner) {                       // 環：内側に少し短い線
      pic.line(p, q, { c });
      const s = dot2(s2(opt.inner, P), n) > 0 ? 1 : -1;
      const cut = (la || lb) ? 0.04 : 0.1;
      const [x, y] = shift(GAP * s);
      pic.line(a2(x, m2(d, la ? 0 : cut)), a2(y, m2(d, lb ? 0 : -cut)), { c });
      return;
    }
    if (o === 2) { pic.line(...shift(0.075), { c }); pic.line(...shift(-0.075), { c }); return; }
    pic.line(p, q, { c }); pic.line(...shift(0.13), { c }); pic.line(...shift(-0.13), { c });
  }
  const dot2 = (a, b) => a[0] * b[0] + a[1] * b[1];

  /* ---------- 原子団の示性式 ---------- */
  function group(G, i, from, depth = 0) {
    if (depth > 8) return null;
    const { e, q } = G.atoms[i];
    if (S.rings.some((r) => r.atoms.includes(i))) {
      const r = S.rings.find((x) => x.atoms.includes(i));
      const plain = r.aromatic && r.size === 6 && r.atoms.every((a) => G.atoms[a].e === 'C' && (a === i || G.adj[a].every((n) => r.atoms.includes(n.j) || G.atoms[n.j].e === 'H')));
      return plain ? 'C6H5' : null;
    }
    const ns = G.adj[i].filter((n) => n.j !== from);
    if (ns.some((n) => Electron.isMetal(G.atoms[n.j].e))) return null;
    const H = ns.filter((n) => G.atoms[n.j].e === 'H').length;
    const kids = ns.filter((n) => G.atoms[n.j].e !== 'H').map((n) => ({ o: G.bonds[n.k].o, t: group(G, n.j, i, depth + 1), e: G.atoms[n.j].e, j: n.j, q: G.atoms[n.j].q }));
    if (kids.some((k) => !k.t)) return null;
    const ch = q ? `^{${q > 0 ? '+' : '−'}}` : '';
    const oxo = kids.filter((k) => k.e === 'O' && G.adj[k.j].length === 1);
    if (e === 'N' && kids.length === 2 && oxo.length === 2 && !H) return 'NO2';
    if (e === 'C' && oxo.length === 2 && kids.length === 2) return 'COO^{−}';
    const HH = H ? 'H' + (H > 1 ? H : '') : '';
    if (oxo.length && (e === 'C' || e === 'S' || e === 'P')) {
      const rest = kids.filter((k) => !oxo.includes(k));
      if (rest.length > 1) return null;
      if (e === 'C' && HH) return 'CHO';
      return e + 'O' + (oxo.length > 1 ? oxo.length : '') + (rest[0]?.t || '');
    }
    const by = new Map();
    kids.sort((a, b) => a.t.length - b.t.length).forEach((k) => { const t = (k.o === 2 ? '=' : k.o === 3 && k.e !== 'N' ? '≡' : '') + k.t; by.set(t, (by.get(t) || 0) + 1); });
    const L = [...by];
    let s = e + HH + (q && !L.length ? ch : '');
    L.forEach(([t, n], x) => {
      const single = /^[A-Z][a-z]?$/.test(t);
      if (n > 1) s += single ? t + n : `(${t})${n}`;
      else s += x < L.length - 1 && !single ? `(${t})` : t;
    });
    return s;
  }
  const atomText = (G, i, withH = true, dropQ) => {
    const a = G.atoms[i], h = withH ? G.adj[i].filter((n) => G.atoms[n.j].e === 'H').length : 0;
    const q = dropQ ? 0 : a.q;
    return a.e + (h ? 'H' + (h > 1 ? h : '') : '') + (q ? `^{${Math.abs(q) > 1 ? Math.abs(q) : ''}${q > 0 ? '+' : '−'}}` : '');
  };

  /* ---------- 配置 ---------- */
  const heavyOf = (G) => G.atoms.map((a, i) => i).filter((i) => G.atoms[i].e !== 'H');
  // OpenChemLib の 2D 座標とくさび。水素は除いて配置する
  function oclLayout(G) {
    const hv = heavyOf(G);
    if (!S.mol || !hv.length) return null;
    try {
      const M = OCL.Molecule, m = S.mol.getCompactCopy();
      m.ensureHelperArrays(M.cHelperCIP);
      m.removeExplicitHydrogens(false, true);
      if (m.getAllAtoms() !== hv.length) return null;
      if (hv.some((h, k) => m.getAtomLabel(k) !== G.atoms[h].e)) return null;
      m.inventCoordinates();
      m.ensureHelperArrays(M.cHelperParities);
      m.setStereoBondsFromParity();
      const P = {}, W = new Map();
      hv.forEach((h, k) => { P[h] = [m.getAtomX(k), -m.getAtomY(k)]; });
      let len = 0;
      const nb = m.getAllBonds();
      for (let b = 0; b < nb; b++) {
        const a = hv[m.getBondAtom(0, b)], c = hv[m.getBondAtom(1, b)], t = m.getBondType(b);
        len += n2(s2(P[a], P[c]));
        if (t === M.cBondTypeUp || t === M.cBondTypeDown) W.set(G.adj[a].find((n) => n.j === c).k, { from: a, t: t === M.cBondTypeUp ? 'up' : 'down' });
      }
      if (nb) hv.forEach((h) => { P[h] = m2(P[h], nb / len); });
      return { P, W };
    } catch (e) { console.warn('2D', e); return null; }
  }
  // 錯イオンなど：中心のまわりに配位子を並べる（6 配位・4 配位はくさびで立体を示す）
  function starLayout(G, c, wedge, R0) {
    const ns = G.adj[c], P = { [c]: [0, 0] }, W = new Map();
    const D = ns.map((n) => unit(sub(S.X[n.j], S.X[c])));
    const slots = [];
    const at = (deg, len = R0) => [len * Math.cos(deg / Chem.DEG), len * Math.sin(deg / Chem.DEG)];
    if (ns.length === 6 && wedge) {
      const S6 = [[90, -90], [-150, 30], [-30, 150]], left = new Set(ns.keys());
      S6.forEach(([x, y], k) => {
        const i = Math.min(...left); left.delete(i);
        const j = [...left].reduce((a, b) => (dot(D[i], D[a]) < dot(D[i], D[b]) ? a : b)); left.delete(j);
        slots[i] = [x, k ? 'up' : null]; slots[j] = [y, k ? 'down' : null];
      });
    } else if (ns.length === 4 && wedge && Math.abs(dot(D[0], D[1])) < 0.6 && D.slice(1).every((d) => dot(D[0], d) > -0.7)) {
      [[90, null], [-160, null], [-62, 'up'], [-12, 'down']].forEach((s, i) => { slots[i] = s; });
    } else {
      // 平面に広げる：正方形なら実際の並び順を守る
      const f = Chem.fitPlane([S.X[c], ...ns.map((n) => S.X[n.j])]);
      const ang = D.map((d) => Math.atan2(dot(d, f.v), dot(d, f.u)));
      [...ns.keys()].sort((a, b) => ang[a] - ang[b]).forEach((i, k) => { slots[i] = [(ns.length === 2 ? 0 : 90) - 360 * k / ns.length, null]; });
    }
    ns.forEach((n, i) => {
      const [deg, w] = slots[i];
      P[n.j] = at(deg);
      if (w) W.set(n.k, { from: c, t: w });
      let prev = c, cur = n.j, r = R0;
      for (let g = 0; g < 6; g++) { const nx = G.adj[cur].find((m) => m.j !== prev && G.atoms[m.j].e !== 'H'); if (!nx) break; r += 1; P[nx.j] = at(deg, r); prev = cur; cur = nx.j; }
    });
    return heavyOf(G).every((i) => P[i]) ? { P, W } : null;
  }
  // 鎖状の分子：主鎖を横一列に置き、枝を上下に出す（教科書の構造式の並べ方）
  function gridLayout(nodes, nbr, lab, vx, vy) {
    const depth = (i, from) => 1 + Math.max(0, ...nbr(i).filter((n) => n.j !== from).map((n) => depth(n.j, i)));
    const far = (i) => { let best = [i, 0]; const go = (a, f, d) => { if (d > best[1]) best = [a, d]; nbr(a).forEach((n) => { if (n.j !== f) go(n.j, a, d + (n.o === 1 ? 1 : 0.9) - (n.h ? 0.5 : 0)); }); }; go(i, -1, 0); return best; };
    let [a] = far(nodes[0]), [b] = far(a);
    if (a > b) [a, b] = [b, a];
    // 水素の端ではなく重原子を根にする
    const root = nbr(a).length === 1 && nbr(a)[0].h2 ? nbr(a)[0].j : a;
    const P = {}, DIR = { E: [1, 0], W: [-1, 0], N: [0, 1], S: [0, -1] }, OPP = { E: 'W', W: 'E', N: 'S', S: 'N' };
    let ok = true;
    const place = (i, p, dir, from) => {
      P[i] = p;
      const kids = nbr(i).filter((n) => n.j !== from).map((n) => ({ ...n, d: depth(n.j, i) })).sort((x, y) => y.d - x.d || x.o - y.o || (x.h2 ? 1 : 0) - (y.h2 ? 1 : 0) || x.j - y.j);
      const free = [dir, ...(dir === 'E' || dir === 'W' ? ['N', 'S'] : ['E', 'W'])];
      if (from < 0) free.push(OPP[dir]);
      if (kids.length > free.length) { ok = false; return; }
      kids.forEach((n, k) => {
        const d = DIR[free[k]], stretch = n.h2 ? 1 : d[0] ? vx : vy;
        const need = d[0] > 0 ? (lab(i)?.x1 || 0) - (lab(n.j)?.x0 || 0) + 0.62 : d[0] < 0 ? -(lab(i)?.x0 || 0) + (lab(n.j)?.x1 || 0) + 0.62 : 0.95;
        place(n.j, a2(p, m2(d, Math.max(stretch, need))), free[k], i);
      });
    };
    place(root, [0, 0], 'E', -1);
    if (!ok || Object.keys(P).length !== nodes.length) return null;
    const box = nodes.map((i) => { const l = lab(i); return [P[i][0] + (l?.x0 || 0), P[i][0] + (l?.x1 || 0), P[i][1] - 0.3, P[i][1] + 0.3]; });
    for (let i = 0; i < box.length; i++) for (let j = i + 1; j < box.length; j++) {
      const A = box[i], B = box[j];
      if (A[0] < B[1] + 0.12 && B[0] < A[1] + 0.12 && A[2] < B[3] && B[2] < A[3]) return null;
    }
    return P;
  }
  // 空いている向き（既にある向きからいちばん離れた角度）
  function openDirs(used, n, prefer = [0, 90, 180, 270]) {
    const U = used.map((d) => Math.atan2(d[1], d[0]) * Chem.DEG), out = [];
    const gap = (a, b) => { const d = Math.abs(((a - b) % 360 + 540) % 360 - 180); return d; };
    for (let k = 0; k < n; k++) {
      let best = 0, bs = -1;
      for (let a = 0; a < 360; a += 15) {
        const s = Math.min(180, ...U.map((u) => gap(a, u))) + (prefer.some((p) => gap(a, p) < 1) ? 8 : 0) + (gap(a, 90) < 100 ? 0.5 : 0);
        if (s > bs) { bs = s; best = a; }
      }
      U.push(best); out.push([Math.cos(best / Chem.DEG), Math.sin(best / Chem.DEG)]);
    }
    return out;
  }
  // 水素を空いた角度に扇形に並べる
  function fanH(G, P, len) {
    heavyOf(G).forEach((i) => {
      if (!P[i]) return;
      const H = G.adj[i].filter((n) => G.atoms[n.j].e === 'H').map((n) => n.j);
      if (!H.length) return;
      const U = G.adj[i].filter((n) => P[n.j]).map((n) => { const d = s2(P[n.j], P[i]); return Math.atan2(d[1], d[0]); }).sort((a, b) => a - b);
      if (!U.length) { H.forEach((h, k) => { const a = Math.PI / 2 - 2 * Math.PI * k / H.length + (H.length === 2 ? Math.PI / 2 : 0); P[h] = a2(P[i], [len * Math.cos(a), len * Math.sin(a)]); }); return; }
      const gaps = U.map((a, k) => ({ a, g: (k + 1 < U.length ? U[k + 1] : U[0] + 2 * Math.PI) - a, n: 0 }));
      H.forEach(() => { gaps.sort((x, y) => y.g / (y.n + 1) - x.g / (x.n + 1))[0].n++; });
      let k = 0;
      for (const g of gaps) for (let j = 1; j <= g.n; j++) { const a = g.a + g.g * j / (g.n + 1); P[H[k++]] = a2(P[i], [len * Math.cos(a), len * Math.sin(a)]); }
    });
  }
  const center2 = (G, P, r) => m2(r.atoms.reduce((s, i) => a2(s, P[i]), [0, 0]), 1 / r.size);

  /* ---------- 構造式 ---------- */
  function formula(kind) {
    const G = Electron.graph(), st = S.set, hv = heavyOf(G);
    if (!G.atoms.length) return { note: '分子がありません。' };
    if (hv.length > 90) return { note: '原子が多すぎるため、構造式を描けません（水素以外 90 個まで）。' };
    const dat = st.fDative ? Electron.dative(G) : [];
    const dk = new Map(dat.map((x) => [x.k, x]));
    const dq = new Set(dat.flatMap((x) => [x.d, x.a]));
    const net = G.atoms.reduce((s, a) => s + a.q, 0);
    const metal = G.atoms.findIndex((a) => Electron.isMetal(a.e));
    const bracket = net !== 0 && (dat.length > 0 || kind === 'lewis') && (metal >= 0 || hv.length <= 6);
    const noQ = (i) => dq.has(i) || bracket;
    const ringAt = new Set(S.rings.flatMap((r) => r.atoms));
    const ezB = new Set(S.ez.map((d) => G.adj[d.a]?.find((n) => n.j === d.b)?.k));
    const ezA = new Set(S.ez.flatMap((d) => [d.a, d.b]));
    const stereo = new Set(S.stereo.map((s) => s.i));
    const full = kind === 'full';

    // 示性式にまとめる原子団（簡略表示）
    const text = new Map(), hidden = new Set();
    if (kind === 'condensed') {
      const core = new Set([...ringAt, ...(metal >= 0 ? [metal] : [])]);
      G.bonds.forEach((b) => { if (b.o === 2 && G.atoms[b.a].e === 'C' && G.atoms[b.b].e === 'C') { core.add(b.a); core.add(b.b); } });
      if (st.wedge) stereo.forEach((i) => core.add(i));
      if (core.size) {
        const reach = (i, from, seen) => { if (core.has(i)) return true; return G.adj[i].some((n) => n.j !== from && !seen.has(n.j) && (seen.add(n.j), reach(n.j, i, seen))); };
        const fold = (i, from) => {
          if (core.has(i) || reach(i, from, new Set([i, from]))) { if (!core.has(i)) { core.add(i); visit(i, from); } return; }
          const t = group(G, i, from);
          if (t && t.replace(/\^\{.\}/g, '').length <= 14 && (t.match(/\(/g) || []).length <= 1) {
            text.set(i, t);
            const drop = (a, f) => G.adj[a].forEach((n) => { if (n.j !== f) { hidden.add(n.j); drop(n.j, a); } });
            drop(i, from);
          } else visit(i, from);
        };
        const visit = (i, from) => G.adj[i].forEach((n) => { if (n.j !== from && G.atoms[n.j].e !== 'H') fold(n.j, i); });
        [...core].forEach((i) => G.adj[i].forEach((n) => { if (G.atoms[n.j].e !== 'H' && !core.has(n.j)) fold(n.j, i); }));
      }
    }
    const showH = (i) => full || (kind === 'condensed' && ezA.has(i));
    const nodes = G.atoms.map((_, i) => i).filter((i) => !hidden.has(i) && (G.atoms[i].e !== 'H' || showH(G.adj[i][0]?.j) || !hv.length));
    const inN = new Set(nodes);
    const str = (i) => {
      if (text.has(i)) return text.get(i);
      const a = G.atoms[i];
      if (full || a.e === 'H') return atomText(G, i, false, noQ(i));
      const hn = G.adj[i].filter((n) => inN.has(n.j)).length;
      if (a.e === 'C' && !a.q && hn && (kind === 'skeletal' || ringAt.has(i))) return '';
      return atomText(G, i, !showH(i), noQ(i));
    };

    // 配置を選ぶ
    let P = null, W = new Map(), fs = 0.62, grid = false;
    const single = hv.length === 1 && G.adj[hv[0]].length >= 2 ? hv[0] : -1;
    if (metal >= 0 || (single >= 0 && full)) {
      const r = starLayout(G, metal >= 0 ? metal : single, st.wedge, metal < 0 ? 1.3 : full ? 2.4 : 2);
      if (r) { P = r.P; W = r.W; }
      if (P && full && metal >= 0) fanH(G, P, 0.8);
    }
    if (!P && !ringAt.size && !ezB.size && !(st.wedge && stereo.size) && kind !== 'skeletal') {
      const L = new Map(nodes.map((i) => [i, label(str(i), 'r', fs)]));
      const nbr = (i) => G.adj[i].filter((n) => inN.has(n.j)).map((n) => ({ j: n.j, o: G.bonds[n.k].o, h2: G.atoms[n.j].e === 'H' }));
      for (const [vx, vy] of [[1, 1], [1, 2], [2, 2], [2, 3], [3, 3]]) { P = gridLayout(nodes, nbr, (i) => L.get(i), vx, vy); if (P) { grid = true; break; } }
    }
    if (!P) {
      const r = oclLayout(G);
      if (r) { P = r.P; W = r.W; if (nodes.some((i) => !P[i])) fanH(G, P, 0.72); }
    }
    if (!P) {   // OpenChemLib で配置できない構造：3D の座標を最も広がって見える向きから投影する
      const f = Chem.fitPlane(S.X.length > 2 ? S.X : [...S.X, [0, 9, 0], [9, 0, 0]].slice(0, 3)), l = G.bonds.reduce((s, b) => s + Chem.dist(S.X[b.a], S.X[b.b]), 0) / (G.bonds.length || 1);
      P = {}; nodes.forEach((i) => { const d = sub(S.X[i], f.c); P[i] = [dot(d, f.u) / l, dot(d, f.v) / l]; });
    }
    if (st.fTurn === 'h' && !grid && metal < 0 && single < 0) nodes.forEach((i) => { P[i] = [P[i][1], -P[i][0]]; });
    if (kind === 'condensed' && !grid && text.size && nodes.every((i) => text.has(i) || ringAt.has(i) || G.atoms[i].e !== 'C')) fs = 0.8;

    // 芳香環：ケクレ構造の向き・円（ロビンソン型）
    const ord = G.bonds.map((b) => b.o), inner = new Map(), circles = [];
    const ringBonds = (r) => r.atoms.map((a, k) => G.adj[a].find((n) => n.j === r.atoms[(k + 1) % r.size]).k);
    S.rings.forEach((r) => {
      if (!r.atoms.every((i) => P[i])) return;
      const c = center2(G, P, r), ks = ringBonds(r);
      const alone = !S.rings.some((x) => x !== r && x.aromatic && x.atoms.some((a) => r.atoms.includes(a)));
      const sextet = r.aromatic && r.size === 6;
      if (sextet && st.fRing === 'circle') { ks.forEach((k) => { ord[k] = 1; }); circles.push(c); }
      else if (sextet && st.fFlip && alone && ks.filter((k) => G.bonds[k].o === 2).length === 3) ks.forEach((k) => { ord[k] = 3 - G.bonds[k].o; });
      ks.forEach((k) => { if (!inner.has(k) || r.aromatic) inner.set(k, c); });
    });

    // 文字の向き：右側に結合があれば左へ伸ばす
    const lab = {};
    nodes.forEach((i) => {
      let t = str(i);
      if (!t) return;
      const D = G.adj[i].filter((n) => inN.has(n.j)).map((n) => u2(s2(P[n.j], P[i])));
      const R = D.some((d) => d[0] > 0.35), Lf = D.some((d) => d[0] < -0.35);
      let side = 'r';
      if (R && !Lf) side = 'l'; else if (R && Lf && !grid) side = D.every((d) => d[1] > -0.2) || D.every((d) => d[1] < 0.2) || t.length === 1 ? 'r' : 'c';
      if (grid && R && !Lf && G.atoms[i].e === 'C') side = 'r';
      if (side === 'r' && R && Lf && !grid) side = 'c';
      if (side === 'l') t = reverse(t);
      lab[i] = label(t, side, fs);
    });

    // 両端に文字がある結合が短くなりすぎないよう、全体を広げる
    let zoom = 1;
    if (!grid && metal < 0 && single < 0) {
      if (full) zoom = 1.4;
      G.bonds.forEach((b) => {
        if (!lab[b.a] || !lab[b.b] || !P[b.a] || !P[b.b]) return;
        const v = s2(P[b.b], P[b.a]), d = u2(v);
        zoom = Math.max(zoom, Math.min(1.7, (exit(lab[b.a], d) + exit(lab[b.b], m2(d, -1)) + 0.6) / n2(v)));
      });
      if (zoom > 1) { Object.keys(P).forEach((i) => { P[i] = m2(P[i], zoom); }); inner.forEach((c, k) => inner.set(k, m2(c, zoom))); }
    }

    const pic = new Pic();
    const starOn = st.wedge && st.stereo;
    G.bonds.forEach((b, k) => {
      if (!inN.has(b.a) || !inN.has(b.b)) return;
      let { a, b: c } = b;
      const x = dk.get(k), w = st.wedge ? W.get(k) : null;
      const opt = {};
      if (x) { a = x.d; c = x.a; opt.arrow = true; }
      if (w) { if (!x) { a = w.from; c = b.a === a ? b.b : b.a; opt.wedge = w.t; } else if (metal >= 0) { a = w.from; c = b.a === a ? b.b : b.a; opt.wedge = w.t; opt.arrow = false; opt.c = COL.dat; } }
      if (inner.has(k)) opt.inner = inner.get(k);
      bond(pic, P[a], P[c], lab[a], lab[c], ord[k], opt);
    });
    circles.forEach((c) => pic.circle(m2(c, zoom), 0.68 * zoom));
    nodes.forEach((i) => {
      if (lab[i]) pic.label(P[i], lab[i], { c: st.fColor && !['C', 'H'].includes(G.atoms[i].e) ? inkOf(G.atoms[i].e) : null });
      else pic.see(...P[i], 0.05);
      if (starOn && stereo.has(i)) {
        const s = S.stereo.find((y) => y.i === i);
        const [d] = openDirs(G.adj[i].filter((n) => P[n.j]).map((n) => s2(P[n.j], P[i])), 1, []);
        pic.text(a2(P[i], m2(d, lab[i] ? Math.max(0.42, exit(lab[i], d, 0.24)) : 0.42)), `*${s.cip}`, 0.34, { c: COL.star });
      }
    });
    if (bracket) brackets(pic, net);
    return { pic, G, P, W, nodes, ord, lab, text, kind, dk, net: bracket ? net : 0 };
  }
  const inkOf = (e) => ({ H: 'var(--label2)', C: 'currentColor', N: 'var(--blue)', O: 'var(--red)', S: '#b8960c', F: 'var(--green)', Cl: 'var(--green)', B: 'var(--pink)', P: 'var(--orange)' }[e] || Chem.color(e));
  // イオン全体を [ ] で囲み、右上に価数を書く
  function brackets(pic, q) {
    const [x0, y0, x1, y1] = pic.b, m = 0.22, a = x0 - m, b = x1 + m, t = -y0 + m, u = -y1 - m;
    for (const [x, s] of [[a, 1], [b, -1]]) { pic.line([x, t], [x, u]); pic.line([x, t], [x + 0.16 * s, t]); pic.line([x, u], [x + 0.16 * s, u]); }
    pic.label([b + 0.12, t - 0.08], label(`${Math.abs(q) > 1 ? Math.abs(q) : ''}${q > 0 ? '+' : '−'}`.replace(/^(\d)/, '$1'), 'r', 0.42));
    pic.see(b + 0.6, t);
  }

  /* ---------- 楔形表示 ---------- */
  // 今の 3D の向きをもとに、教科書の描き方に整える：結合の長さをそろえ、重なる結合は角度を開く
  function wedgeView() {
    const G = Electron.graph(), st = S.set, hv = heavyOf(G);
    let ax = viewAxes();
    const view = ax;
    // 環があるときは、環を正面（今見えている側）から見た向きにそろえる
    const main = S.rings.filter((r) => r.size >= 5).sort((a, b) => b.aromatic - a.aromatic || b.size - a.size)[0];
    if (main) {
      let t = Chem.fitPlane(main.atoms.map((i) => S.X[i])).n;
      if (dot(t, ax.toward) < 0) t = mul(t, -1);
      const base = Math.abs(dot(ax.right, t)) < 0.95 ? ax.right : ax.up, right = unit(sub(base, mul(t, dot(base, t))));
      ax = { ...ax, toward: t, right, up: cross(t, right) };
    }
    if (hv.length > 60) return { note: '原子が多すぎるため、楔形で描けません（水素以外 60 個まで）。' };
    // 水素は、小さい分子ではすべて、大きい分子では不斉中心のものだけを書く
    const star = new Set(S.stereo.map((s) => s.i)), small = hv.length <= 5;
    const nodes = G.atoms.map((_, i) => i).filter((i) => G.atoms[i].e !== 'H' || !hv.length || (st.showH && (small || star.has(G.adj[i][0]?.j))));
    const dat = st.fDative ? Electron.dative(G) : [], dq = new Set(dat.flatMap((x) => [x.d, x.a]));
    const inN = new Set(nodes), fs = 0.6;
    const nb = (i) => G.adj[i].filter((n) => inN.has(n.j));
    const bare = (i) => { const h = nb(i).filter((n) => G.atoms[n.j].e === 'H').length; return atomText(G, i, G.atoms[i].e !== 'H' && !h, dq.has(i)); };
    const D = Math.PI / 180, wrap = (a) => Math.atan2(Math.sin(a), Math.cos(a));
    const ringAt = new Set(S.rings.flatMap((r) => r.atoms)), ringB = new Set();
    S.rings.forEach((r) => r.atoms.forEach((a, x) => { const n = G.adj[a].find((m) => m.j === r.atoms[(x + 1) % r.size]); if (n) ringB.add(n.k); }));
    // 平面の炭素（sp²）には楔を付けない。ただしエチレンのように sp³ の原子がない分子では付ける
    const sp3 = nodes.some((i) => G.adj[i].length >= 4);
    const det = (a, b, c) => dot(a, cross(b, c));
    // ある向きから見た図を組み立て、見やすさ（cost）と立体配置の正しさ（bad）を調べる
    const layout = (ax) => {
    const Q = {}, Z = {}, P = {}, lab = {};
    nodes.forEach((i) => { const d = sub(S.X[i], ax.center); Q[i] = [dot(d, ax.right) / 1.4, dot(d, ax.up) / 1.4]; Z[i] = dot(d, ax.toward); });
    nodes.forEach((i) => { if (G.atoms[i].e !== 'C' || G.atoms[i].q || small || nb(i).length < 2) lab[i] = label(bare(i), 'r', fs); });
    const len = (i, j) => { const H = G.atoms[i].e === 'H' || G.atoms[j].e === 'H', f = Math.min(1, n2(s2(Q[j], Q[i])) / (H ? 0.76 : 1)); return (H ? 1.05 : 1.3) * (0.82 + 0.18 * f) + (lab[i] && lab[j] ? 0.2 : 0); };
    const queue = [];
    // 環は形を保って置き、そこから枝を伸ばす
    const putRing = (i) => { const st0 = [i]; const o = s2(P[i], m2(Q[i], 1.45)); while (st0.length) { const a = st0.pop(); S.rings.filter((r) => r.atoms.includes(a)).forEach((r) => r.atoms.forEach((b) => { if (!P[b]) { P[b] = a2(m2(Q[b], 1.45), o); queue.push(b); st0.push(b); } })); } };
    const root = nodes.find((i) => ringAt.has(i)) ?? nodes.slice().sort((a, b) => nb(b).filter((n) => G.atoms[n.j].e !== 'H').length - nb(a).filter((n) => G.atoms[n.j].e !== 'H').length || nb(b).length - nb(a).length)[0];
    for (const s0 of [root, ...nodes]) {
      if (s0 == null || P[s0]) continue;
      P[s0] = m2(Q[s0], 1.45); queue.push(s0);
      if (ringAt.has(s0)) putRing(s0);
      while (queue.length) {
        const i = queue.shift(), L = nb(i);
        const fix = L.filter((n) => P[n.j]).map((n) => { const d = s2(P[n.j], P[i]); return Math.atan2(d[1], d[0]); });
        const kid = L.filter((n) => !P[n.j]).map((n) => { const d = s2(Q[n.j], Q[i]); return { j: n.j, a: Math.atan2(d[1], d[0]), m: n2(d), z: Z[n.j] - Z[i] }; });
        const total = fix.length + kid.length, flat3 = L.some((n) => G.bonds[n.k].o > 1), gap = (total <= 2 ? 100 : total === 3 ? (flat3 ? 105 : 82) : Math.min(56, 330 / total)) * D;
        kid.sort((x, y) => x.a - y.a || x.z - y.z);
        for (let it = 0; it < 80; it++) {
          let moved = false;
          kid.forEach((x, a) => {
            fix.forEach((f) => { const d = wrap(x.a - f); if (Math.abs(d) < gap) { x.a += (d < 0 ? -1 : 1) * (gap - Math.abs(d)) * 0.5; moved = true; } });
            for (let b = a + 1; b < kid.length; b++) {
              const y = kid[b], d = wrap(y.a - x.a);
              if (Math.abs(d) >= gap - 1e-3) continue;
              const s = (d < 0 ? -1 : 1) * (gap - Math.abs(d)) * 0.5, wx = 0.15 + 1 / (0.2 + x.m), wy = 0.15 + 1 / (0.2 + y.m);   // こちらを向く結合ほど大きく動かす
              x.a -= s * wx / (wx + wy); y.a += s * wy / (wx + wy); moved = true;
            }
          });
          if (!moved) break;
        }
        kid.forEach((x) => { P[x.j] = a2(P[i], m2([Math.cos(x.a), Math.sin(x.a)], len(i, x.j))); queue.push(x.j); });
        kid.forEach((x) => { if (ringAt.has(x.j)) putRing(x.j); });
      }
    }
    // 離れた枝どうしがぶつかる末端は、少し向きを変える
    const ends = nodes.filter((i) => nb(i).length === 1 && nodes.length > 2);
    for (let t = 0; t < 2; t++) ends.forEach((i) => {
      const c = nb(i)[0].j, d = s2(P[i], P[c]);
      const cost = (p, k) => nodes.reduce((s, j) => { if (j === i || j === c) return s; const g = n2(s2(P[j], p)); return s + (g < 0.8 ? (0.8 - g) * 6 : 0); }, Math.abs(k) * 0.012);
      const best = [0, 12, -12, 24, -24, 36, -36, 50, -50].map((k) => { const a = k * D, p = a2(P[c], [d[0] * Math.cos(a) - d[1] * Math.sin(a), d[0] * Math.sin(a) + d[1] * Math.cos(a)]); return { p, s: cost(p, k) }; }).sort((x, y) => x.s - y.s)[0];
      P[i] = best.p;
    });
    nodes.forEach((i) => {
      if (!lab[i]) return;
      const E = nb(i).map((n) => u2(s2(P[n.j], P[i]))), R = E.some((d) => d[0] > 0.35), L = E.some((d) => d[0] < -0.35), t = bare(i);
      lab[i] = R && !L ? label(reverse(t), 'l', fs) : label(t, R && t.length > 1 ? 'c' : 'r', fs);
    });
    const order = G.bonds.map((b, k) => k).filter((k) => inN.has(G.bonds[k].a) && inN.has(G.bonds[k].b)).sort((x, y) => Z[G.bonds[x].a] + Z[G.bonds[x].b] - Z[G.bonds[y].a] - Z[G.bonds[y].b]);
    // 楔は、細い側を中心の原子（不斉中心を優先）に置く
    const W = {};
    for (const k of order) {
      let { a, b, o } = G.bonds[k];
      const rank = (i) => (star.has(i) ? 100 : 0) + G.adj[i].length * 10 - Math.abs(Z[i]) * 0.1;
      if (rank(a) < rank(b)) [a, b] = [b, a];
      const t = (Z[b] - Z[a]) / Chem.dist(S.X[a], S.X[b]), heavy = G.atoms[a].e !== 'H' && G.atoms[b].e !== 'H' && nb(b).length > 1;
      const on = o === 1 && !ringB.has(k) && !dat.some((x) => x.k === k) && Math.abs(t) > (heavy ? 0.5 : 0.34) && (!sp3 || G.adj[a].every((n) => G.bonds[n.k].o === 1));
      W[k] = { a, b, w: on ? Math.sign(t) : 0 };
    }
    // 図から読み取れる立体配置が実物と同じかを確かめ、違えば末端の楔を選び直す
    const hand = (V) => (V.length === 4 ? det(sub(V[0], V[3]), sub(V[1], V[3]), sub(V[2], V[3])) : det(...V));
    let bad = 0;
    for (const c of star) {
      const L = nb(c);
      if (L.length < 3 || L.length > 4) continue;
      const real = hand(L.map((n) => unit(sub(S.X[n.j], S.X[c]))));
      const drawn = () => hand(L.map((n) => { const w = W[n.k], d = u2(s2(P[n.j], P[c])); return [d[0], d[1], w.a === c ? w.w : 0]; }));
      const ok = () => drawn() * Math.sign(real) > 0.25;
      if (ok()) continue;
      const free = L.filter((n) => W[n.k].a === c && !ringB.has(n.k) && G.bonds[n.k].o === 1 && !star.has(n.j)), was = free.map((n) => W[n.k].w);
      let best = null;
      for (let m = 0; m < 3 ** free.length; m++) {
        let q = m, d = 0;
        free.forEach((n, x) => { const w = q % 3 - 1; q = Math.floor(q / 3); W[n.k].w = w; d += Math.abs(w - was[x]) + (w ? 0.1 : 0); });
        if (ok() && (!best || d < best.d)) best = { d, w: free.map((n) => W[n.k].w) };
      }
      free.forEach((n, x) => { W[n.k].w = best ? best.w[x] : was[x]; });
      if (!best) bad++;
    }
    // 見やすさ：文字どうし・文字と線の近さ、線の交わり、もとの向きからの角度のずれ
    let cost = bad * 1000;
    // 文字の占める四角：[左, 右, 下, 上]
    const box = {};
    nodes.forEach((i) => {
      if (!lab[i]) return;
      const E = nb(i).map((n) => u2(s2(P[n.j], P[i]))), R = E.some((d) => d[0] > 0.35), l = E.some((d) => d[0] < -0.35), w = 0.36 * (bare(i).replace(/[^A-Za-z0-9]/g, '').length - 1), [x, y] = P[i];
      box[i] = R && !l ? [x - 0.24 - w, x + 0.24, y - 0.24, y + 0.24] : R ? [x - 0.24 - w / 2, x + 0.24 + w / 2, y - 0.24, y + 0.24] : [x - 0.24, x + 0.24 + w, y - 0.24, y + 0.24];
    });
    const inBox = (p, b, m) => p[0] > b[0] - m && p[0] < b[1] + m && p[1] > b[2] - m && p[1] < b[3] + m;
    const near = (p, a, b) => { const d = s2(b, a), t = Math.max(0, Math.min(1, ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] ** 2 + d[1] ** 2 || 1))); return n2(s2(p, a2(a, m2(d, t)))); };
    const side = (p, a, b) => (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    nodes.forEach((i, x) => {
      for (let y = x + 1; y < nodes.length; y++) { const j = nodes[y], g = n2(s2(P[i], P[j])), need = lab[i] && lab[j] ? 0.95 : 0.7; if (g < need) cost += (need - g) * 12; }
      for (const k of order) { const { a, b } = G.bonds[k]; if (a === i || b === i) continue; const g = near(P[i], P[a], P[b]), need = lab[i] ? 0.5 : 0.3; if (g < need) cost += (need - g) * 14; }
      if (box[i]) {
        const A = box[i];
        for (let y = x + 1; y < nodes.length; y++) { const B = box[nodes[y]]; if (!B) continue; const w = Math.min(A[1], B[1]) - Math.max(A[0], B[0]) + 0.1, h = Math.min(A[3], B[3]) - Math.max(A[2], B[2]) + 0.1; if (w > 0 && h > 0) cost += 6 + 20 * Math.min(w, h); }
        for (const k of order) { const { a, b } = G.bonds[k]; if (a === i || b === i) continue; for (let t = 0; t <= 8; t++) if (inBox(lerp(P[a], P[b], t / 8), A, 0.06)) { cost += 6; break; } }
      }
      nb(i).forEach((n) => { if (n.j > i) { const p = u2(s2(P[n.j], P[i])), q = u2(s2(Q[n.j], Q[i])); cost += (1 - p[0] * q[0] - p[1] * q[1]) * 0.5; } });
    });
    order.forEach((k, x) => { for (let y = x + 1; y < order.length; y++) {
      const A = G.bonds[k], B = G.bonds[order[y]];
      if ([B.a, B.b].includes(A.a) || [B.a, B.b].includes(A.b)) continue;
      if (side(P[A.a], P[B.a], P[B.b]) * side(P[A.b], P[B.a], P[B.b]) < 0 && side(P[B.a], P[A.a], P[A.b]) * side(P[B.b], P[A.a], P[A.b]) < 0) cost += 8;
    } });
    return { P, Z, lab, W, order, cost, bad };
    };

    // 今の向きで見やすければそのまま使い、重なるときは少しずつ回した向きや鎖を横から見た向きと比べる
    let L = layout(ax), turned = false;
    if (!main && L.cost > 1.5) {
      const turn = (a, x, y) => {
        const t = unit(add(a.toward, add(mul(a.right, x), mul(a.up, y)))), r = unit(sub(a.right, mul(t, dot(a.right, t))));
        return { ...a, toward: t, right: r, up: cross(t, r) };
      };
      const c0 = [ax];
      if (hv.length > 2) {
        let t = Chem.fitPlane(hv.map((i) => S.X[i])).n;
        if (dot(t, ax.toward) < 0) t = mul(t, -1);
        // 鎖の長い方向を横に置く
        let far = [hv[0], hv[1]], m = 0;
        hv.forEach((i) => hv.forEach((j) => { const d = Chem.dist(S.X[i], S.X[j]); if (d > m) { m = d; far = [i, j]; } }));
        let e = sub(S.X[far[1]], S.X[far[0]]); e = unit(sub(e, mul(t, dot(e, t))));
        if (dot(e, ax.right) < 0) e = mul(e, -1);
        c0.push({ ...ax, toward: t, right: e, up: cross(t, e) });
      }
      for (const c of c0) for (const m of [0, 0.25, 0.55, 1]) for (let q = 0; q < (m ? 8 : 1); q++) {
        const a = turn(c, m * Math.cos(q * Math.PI / 4), m * Math.sin(q * Math.PI / 4)), l = layout(a);
        l.cost += (1 - dot(a.toward, view.toward)) * 0.6 + 0.4;
        if (l.cost < L.cost) { L = l; turned = true; }
      }
    }
    const { P, Z, lab, W, order } = L, pic = new Pic();
    const cen = new Map();
    S.rings.forEach((r) => { if (r.atoms.every((i) => P[i])) r.atoms.forEach((a, x) => cen.set(G.adj[a].find((m) => m.j === r.atoms[(x + 1) % r.size]).k, center2(G, P, r))); });
    for (const k of order) {
      const dv = dat.find((x) => x.k === k), o = G.bonds[k].o, { a, b, w } = W[k];
      if (dv) { bond(pic, P[dv.d], P[dv.a], lab[dv.d], lab[dv.a], o, { arrow: true }); continue; }
      bond(pic, P[a], P[b], lab[a], lab[b], o, { inner: cen.get(k), wedge: w ? (w > 0 ? 'up' : 'down') : null });
    }
    nodes.slice().sort((x, y) => Z[x] - Z[y]).forEach((i) => { pic.see(...P[i], 0.1); if (lab[i]) pic.label(P[i], lab[i], { c: st.fColor && !['C', 'H'].includes(G.atoms[i].e) ? inkOf(G.atoms[i].e) : null }); });
    return { pic, G, P, W, nodes, bad: L.bad, cost: L.cost, sub: `太いくさびは手前、破線のくさびは奥に向かう結合（${main ? '環を正面から見た図' : turned ? '重ならない向きに整えた図' : '今の 3D の向きをもとに整えた図'}）` };
  }

  /* ---------- フィッシャー投影式 ---------- */
  function fischer() {
    const G = Electron.graph(), ringAt = new Set(S.rings.flatMap((r) => r.atoms));
    const C = new Set(S.stereo.map((s) => s.i).filter((i) => G.atoms[i].e === 'C' && !ringAt.has(i)));
    if (!C.size) return { note: '鎖の上に不斉炭素原子がないため、フィッシャー投影式は描けません。乳酸・酒石酸・鎖状のグルコースなどで使えます。' };
    // 主鎖：不斉炭素をいちばん多く通る炭素の鎖
    let best = null;
    const go = (path) => {
      const i = path[path.length - 1];
      const sc = path.filter((a) => C.has(a)).length * 100 + path.length;
      if (!best || sc > best.sc) best = { sc, path: path.slice() };
      G.adj[i].forEach((n) => { if (G.atoms[n.j].e === 'C' && !ringAt.has(n.j) && !path.includes(n.j)) { path.push(n.j); go(path); path.pop(); } });
    };
    G.atoms.forEach((a, i) => { if (a.e === 'C' && !ringAt.has(i)) go([i]); });
    let ch = best.path;
    const ox = (i) => G.adj[i].reduce((s, n) => s + (['O', 'N', 'S', 'F', 'Cl', 'Br'].includes(G.atoms[n.j].e) ? G.bonds[n.k].o : 0), 0);
    const first = (p) => p.findIndex((i) => C.has(i));
    const d = ox(ch[0]) - ox(ch[ch.length - 1]);
    if (d < 0 || (d === 0 && first(ch) > first(ch.slice().reverse()))) ch = ch.slice().reverse();   // 酸化数の高い炭素を上に
    const X = S.X, pic = new Pic(), fs = 0.62;
    // 端が不斉炭素のとき（鎖が C 1 つだけの場合など）は、上下に置換基をとる
    const vert = (c, i) => (i >= 0 && i < ch.length ? ch[i] : null);
    const inner = ch.map((c, i) => i).filter((i) => C.has(ch[i]) || (i > 0 && i < ch.length - 1));
    const y = (i) => -i * 1.05;
    inner.forEach((i) => {
      const c = ch[i];
      let up = vert(c, i - 1), dn = vert(c, i + 1);
      const others = G.adj[c].map((n) => n.j).filter((j) => j !== up && j !== dn);
      if (up == null) up = others.splice(others.findIndex((j) => G.atoms[j].e !== 'H'), 1)[0];
      if (dn == null) dn = others.splice(others.findIndex((j) => G.atoms[j].e !== 'H'), 1)[0];
      const T = (j) => group(G, j, c) || 'R';
      if (i === 0 || !inner.includes(i - 1)) { const l = label(T(up), 'r', fs); bond(pic, [0, y(i)], [0, y(i - 1)], null, l, 1); pic.label([0, y(i - 1)], l); }
      if (inner.includes(i + 1)) pic.line([0, y(i)], [0, y(i + 1)]);
      else { const l = label(T(dn), 'r', fs); bond(pic, [0, y(i)], [0, y(i + 1)], null, l, 1); pic.label([0, y(i + 1)], l); }
      if (!C.has(c) && others.length === 1) {       // C=O など
        const l = label('O', 'r', fs); bond(pic, [0, y(i)], [1, y(i)], null, l, G.bonds[G.adj[c].find((n) => n.j === others[0]).k].o); pic.label([1, y(i)], l); return;
      }
      let [r, lft] = others;
      const o = X[c];
      if (dot(cross(sub(X[up], o), sub(X[r], o)), sub(X[dn], o)) < 0) [r, lft] = [lft, r];
      const R = label(T(r), 'r', fs), L = label(reverse(T(lft)), 'l', fs);
      bond(pic, [0, y(i)], [0.95, y(i)], null, R, 1); pic.label([0.95, y(i)], R);
      bond(pic, [0, y(i)], [-0.95, y(i)], null, L, 1); pic.label([-0.95, y(i)], L);
      const s = S.stereo.find((z) => z.i === c);
      if (s && S.set.stereo) pic.text([0.2, y(i) + 0.22], s.cip, 0.26, { c: COL.star });
    });
    return { pic, sub: '縦の線は奥、横の線は手前に向かう。上端は酸化数の高い炭素' };
  }

  /* ---------- ニューマン投影式・のこぎり台投影式 ---------- */
  function rotBonds(G) {
    return G.bonds.map((b, k) => ({ ...b, k })).filter((b) => b.o === 1 && [b.a, b.b].every((i) => G.atoms[i].e !== 'H' && !Electron.isMetal(G.atoms[i].e) && G.adj[i].length >= 2 && G.adj[i].length <= 4))
      .sort((x, y) => score(y) - score(x)).slice(0, 16);
    function score(b) { const hv = (i) => G.adj[i].filter((n) => G.atoms[n.j].e !== 'H').length; return 0.8 * (hv(b.a) + hv(b.b)) + G.adj[b.a].length + G.adj[b.b].length + (S.rings.some((r) => r.atoms.includes(b.a) && r.atoms.includes(b.b)) ? -3 : 0) + (S.stereo.some((s) => s.i === b.a || s.i === b.b) ? 0.5 : 0); }
  }
  function curBond(G) {
    const L = rotBonds(G);
    const b = L.find((x) => state.bond && x.a === state.bond[0] && x.b === state.bond[1]) || L[0];
    if (b) state.bond = [b.a, b.b];
    return b;
  }
  const rank = (G, i, from) => { const t = group(G, i, from) || 'R'; return G.atoms[i].e === 'H' ? 0 : 10 + t.length + (Builder.COV[G.atoms[i].e] || 1); };
  function around(G, b) {
    const X = S.X, w = unit(sub(X[b.b], X[b.a])), subs = (c, o) => G.adj[c].map((n) => n.j).filter((j) => j !== o).sort((x, y) => rank(G, y, c) - rank(G, x, c));
    const F = subs(b.a, b.b), B = subs(b.b, b.a);
    const perp = (p) => sub(p, mul(w, dot(p, w)));
    const up = unit(perp(sub(X[F[0]], X[b.a]))), r = cross(w, up);   // 視線は a → b。r は見ている人の右
    const ang = (j, c) => { const d = perp(sub(X[j], X[c])); return Math.atan2(dot(d, up), dot(d, r)); };
    return { F, B, w, up, r, ang, X };
  }
  const deg = (x) => `${Math.round(x) < 0 ? '−' : ''}${Math.abs(Math.round(x))}°`;
  function newman() {
    const G = Electron.graph(), b = curBond(G);
    if (!b) return { note: '両端に置換基をもつ単結合がないため、ニューマン投影式は描けません。' };
    const A = around(G, b), pic = new Pic(), fs = 0.62, R = 0.62, GAP = 0.42, NEAR = 0.7;
    // 真上・真下の近くでは、重なり合う相手（角度 a2）と反対の側へ文字を伸ばす
    const put = (j, c, a, r0, a2) => {
      const d = [Math.cos(a), Math.sin(a)], T = group(G, j, c) || 'R', side = (Math.abs(d[0]) < 0.5 && a2 != null ? Math.cos(a2) > d[0] : d[0] < -0.3) ? 'l' : 'r', l = label(side === 'l' ? reverse(T) : T, side, fs), Q = m2(d, 1.45);
      const e = Math.max(r0 + 0.2, 1.45 - exit(l, m2(d, -1)));
      pic.line(m2(d, r0), m2(d, e)); pic.label(Q, l);
    };
    const fa = A.F.map((j) => A.ang(j, b.a));
    const pair = [];
    A.B.forEach((j) => {
      let a = A.ang(j, b.b), k = -1;
      const off = (x) => Math.atan2(Math.sin(a - x), Math.cos(a - x)), near = fa.find((x) => Math.abs(off(x)) < NEAR);
      if (near != null) { k = fa.indexOf(near); a = near + (off(near) > 0.02 ? 1 : -1) * (GAP + (1 - GAP / NEAR) * Math.abs(off(near))); pair[k] = a; }   // 重なり形：文字が重ならないように、後ろの結合を少しずらして見せる
      put(j, b.b, a, R, k < 0 ? null : fa[k]);
    });
    pic.circle([0, 0], R);
    A.F.forEach((j, k) => put(j, b.a, fa[k], 0, pair[k]));
    pic.dot([0, 0], 0.05);
    const D = Chem.dihedral(S.X[A.F[0]], S.X[b.a], S.X[b.b], S.X[A.B[0]]);
    return { pic, G, sub: `手前 ${S.names[b.a]}（中心の点）・奥 ${S.names[b.b]}（円）　二面角 ${S.names[A.F[0]]}–${S.names[A.B[0]]} ${deg(D)}${Torsion.nameOf(G, [A.F[0], b.a, b.b, A.B[0]], D, '（', '）')}` };
  }
  function sawhorse() {
    const G = Electron.graph(), b = curBond(G);
    if (!b) return { note: '両端に置換基をもつ単結合がないため、のこぎり台投影式は描けません。' };
    const A = around(G, b), pic = new Pic(), fs = 0.58;
    const O = [0, 0], Q = [1.1, 1.75];   // 奥行きを急な斜めにとり、置換基の文字が中央の結合に重ならないようにする
    const pt = (j, c, o) => { const d = mul(sub(S.X[j], S.X[c]), 1 / (Chem.dist(S.X[j], S.X[c]) || 1)); const z = dot(d, A.w); return a2(o, [dot(d, A.r) * 1.1 + z * 0.47, dot(d, A.up) * 1.05 + z * 0.75]); };
    const put = (j, c, o) => { const p = pt(j, c, o), T = group(G, j, c) || 'R', side = p[0] - o[0] < (o === O ? 0.3 : -0.3) ? 'l' : 'r', l = label(side === 'l' ? reverse(T) : T, side, fs); bond(pic, o, p, null, l, 1); pic.label(p, l); };
    A.B.forEach((j) => put(j, b.b, Q));
    pic.line(O, Q, { w: LW * 1.5 });
    A.F.forEach((j) => put(j, b.a, O));
    return { pic, G, sub: `左下 ${S.names[b.a]} が手前、右上 ${S.names[b.b]} が奥` };
  }

  /* ---------- ハース投影式・いす形 ---------- */
  function sugarRings(G) {
    return S.rings.filter((r) => (r.size === 6 || r.size === 5) && !r.aromatic && r.atoms.every((i) => G.adj[i].length + Electron.lone(G, i).lp === 4))
      .sort((x, y) => (y.atoms.some((i) => G.atoms[i].e === 'O') ? 1 : 0) - (x.atoms.some((i) => G.atoms[i].e === 'O') ? 1 : 0));
  }
  function ringData(G, only6) {
    const L = sugarRings(G).filter((r) => !only6 || r.size === 6), r = L[state.ring] || L[0];
    if (!r) return null;
    let at = r.atoms.slice();
    const k = at.findIndex((i) => G.atoms[i].e === 'O');
    if (k >= 0) at = at.slice(k).concat(at.slice(0, k));
    const ano = (i) => G.adj[i].some((n) => !at.includes(n.j) && G.atoms[n.j].e === 'O');
    const kidsC = (i) => G.adj[i].some((n) => !at.includes(n.j) && G.atoms[n.j].e === 'C');
    // O の隣のアノマー炭素を C1 にする
    if (k >= 0 && ((ano(at[at.length - 1]) && !ano(at[1])) || (ano(at[at.length - 1]) === ano(at[1]) && kidsC(at[1]) && !kidsC(at[at.length - 1])))) at = [at[0], ...at.slice(1).reverse()];
    const X = S.X, c = Chem.centroid(at.map((i) => X[i]));
    let n = [0, 0, 0];
    at.forEach((i, j) => { n = add(n, cross(sub(X[i], c), sub(X[at[(j + 1) % at.length]], c))); });
    n = mul(unit(n), -1);   // 上から見て時計回りに番号が進む向きを「上」とする
    const subs = at.map((i) => {
      const s = G.adj[i].map((m) => m.j).filter((j) => !at.includes(j)).map((j) => ({ j, h: dot(sub(X[j], X[i]), n), T: group(G, j, i) || 'R' }));
      return s.sort((a, b) => b.h - a.h);
    });
    return { at, c, n, subs, O: k >= 0, size: at.length };
  }
  function haworth() {
    const G = Electron.graph(), D = ringData(G);
    if (!D) return { note: '飽和の五員環・六員環がないため、ハース投影式は描けません。β-D-グルコースなどで使えます。' };
    const six = D.size === 6;
    const P = six ? [[0.95, 0.98], [1.9, 0], [0.95, -0.98], [-0.95, -0.98], [-1.9, 0], [-0.95, 0.98]] : [[0, 1], [1.65, 0.2], [0.95, -0.9], [-0.95, -0.9], [-1.65, 0.2]];
    const pic = new Pic(), fs = 0.52, N = D.size, lab = D.at.map((i) => (G.atoms[i].e === 'C' ? null : label(G.atoms[i].e, 'r', fs)));
    const front = six ? [1, 2, 3] : [1, 2, 3];
    P.forEach((p, k) => {
      const q = P[(k + 1) % N];
      if (!front.includes(k)) { bond(pic, p, q, lab[k], lab[(k + 1) % N], 1); return; }
      // 手前の辺は太く、両脇は先細りに描く
      const w = 0.07, mid = k === 2, d = u2(s2(q, p)), n = pp(d);
      const a = mid || k === 3 ? w : 0.02, b = mid || k === 1 ? w : 0.02;
      pic.poly([a2(p, m2(n, a)), a2(q, m2(n, b)), a2(q, m2(n, -b)), a2(p, m2(n, -a))]);
      if (mid) { pic.dot(p, w); pic.dot(q, w); }
    });
    D.at.forEach((i, k) => {
      if (lab[k]) pic.label(P[k], lab[k]);
      const s = D.subs[k];
      if (s.length < 1) return;
      const up = s.length === 2 ? s[0] : s[0].h > 0 ? s[0] : null, dn = s.length === 2 ? s[1] : s[0].h > 0 ? null : s[0];
      [[up, 1], [dn, -1]].forEach(([x, sg]) => {
        if (!x || (x.T === 'H' && !S.set.fH)) return;
        const inn = P[k][1] * sg < 0 && Math.abs(P[k][0]) < 1.2;   // 環の内側に入る置換基
        const side = P[k][0] < -1.2 || (inn && P[k][0] > 0) ? 'l' : 'r', l = label(side === 'l' ? reverse(x.T) : x.T, side, fs);
        const Q = a2(P[k], [0, (inn ? 0.68 : 0.85) * sg]);
        bond(pic, P[k], Q, null, l, 1); pic.label(Q, l, { c: x.T === 'H' ? 'var(--label2)' : null });
      });
    });
    return { pic, G, sub: D.O ? `環の酸素を右奥、アノマー炭素を右端に置いた図。太い辺が手前` : '環を平面とみなした図。同じ側の置換基がシス' };
  }
  function chair() {
    const G = Electron.graph(), D = ringData(G, true);
    if (!D) return { note: '飽和の六員環がないため、いす形は描けません。シクロヘキサンや β-D-グルコースで使えます。' };
    const X = S.X, e0 = sub(X[D.at[1]], D.c), ex = unit(sub(e0, mul(D.n, dot(e0, D.n)))), ey = cross(D.n, ex);
    const ps = 14 / Chem.DEG, el = 17 / Chem.DEG;
    const proj = (p) => { const d = mul(sub(p, D.c), 1 / 1.3), a = dot(d, ex), b = dot(d, ey), z = dot(d, D.n); return [a * Math.cos(ps) - b * Math.sin(ps), z * Math.cos(el) * 1.15 + (a * Math.sin(ps) + b * Math.cos(ps)) * Math.sin(el)]; };
    const cp = S.rings.find((r) => r.atoms.includes(D.at[0]) && r.size === 6)?.cp;
    const z = D.at.map((i) => dot(sub(X[i], D.c), D.n)), sg = z[4] > 0 ? 1 : -1;
    // 椅子形なら教科書どおりの形（向かい合う辺が平行）に整え、それ以外の配座は 3D をそのまま投影する
    const ideal = z.every((h, k) => h * sg * (k % 2 ? -1 : 1) > 0.08);
    const T0 = [[1, 0.85], [1.9, -0.35], [0.55, -0.15], [-1, -0.85], [-1.9, 0.35], [-0.55, 0.15]];
    const pic = new Pic(), fs = 0.46, P = ideal ? (sg > 0 ? T0 : T0.map((_, k) => [-T0[5 - k][0], T0[5 - k][1]])) : D.at.map((i) => proj(X[i])), lab = D.at.map((i) => (G.atoms[i].e === 'C' ? null : label(G.atoms[i].e, 'r', fs)));
    let ax = 0, eq = 0;
    P.forEach((p, k) => bond(pic, p, P[(k + 1) % 6], lab[k], lab[(k + 1) % 6], 1, { w: k >= 1 && k <= 3 ? LW * 1.9 : LW }));
    D.at.forEach((i, k) => {
      if (lab[k]) pic.label(P[k], lab[k]);
      D.subs[k].forEach((s) => {
        const d = unit(sub(X[s.j], X[i])), isAx = Math.abs(dot(d, D.n)) > 0.8;
        if (s.T !== 'H') { if (isAx) ax++; else eq++; }
        if (s.T === 'H' && !S.set.fH) return;
        const inn = Math.abs(P[k][0]) < 0.8;
        const Q = !ideal ? proj(add(X[i], mul(d, 1.35))) : a2(P[k], isAx ? [0, (inn ? 1.45 : 1.15) * Math.sign(dot(d, D.n))] : m2(u2(s2(P[(k + 1) % 6], P[(k + 2) % 6])), 1.1)), side = (ideal && inn && !isAx ? P[k][0] > 0 : Q[0] - P[k][0] < -0.2) ? 'l' : 'r', l = label(side === 'l' ? reverse(s.T) : s.T, side, fs), c = isAx ? COL.ax : COL.eq;
        bond(pic, P[k], Q, null, l, 1, { c }); pic.label(Q, l, { c: s.T === 'H' ? 'var(--label2)' : null });
      });
    });
    return { pic, G, sub: `今の配座：${cp?.name || ''}　水素以外の置換基は<b style="color:var(--blue)">アキシアル</b> ${ax}・<b style="color:var(--orange)">エクアトリアル</b> ${eq}` };
  }

  /* ---------- 電子式 ---------- */
  function lewis(t = state.t) {
    const keep = { ...S.set };
    Object.assign(S.set, { fDative: false, wedge: false, fTurn: 'v', fRing: 'kekule', fFlip: false });
    const F = formula('full');
    Object.assign(S.set, { fDative: keep.fDative, wedge: keep.wedge, fTurn: keep.fTurn, fRing: keep.fRing, fFlip: keep.fFlip });
    if (F.note) return F;
    const { G } = F;
    if (G.atoms.length > 60) return { note: '原子が多すぎるため、電子式を描けません（60 個まで）。' };
    if (G.atoms.some((a) => Electron.isMetal(a.e))) return { note: '遷移元素を含む錯イオンは、価電子の数え方が典型元素と異なるため電子式では表しません。「立体」で配位結合の矢印を見てください。' };
    const P0 = F.P, ids = F.nodes, pic = new Pic(), fs = 0.56;
    const c = m2(ids.reduce((s, i) => a2(s, P0[i]), [0, 0]), 1 / ids.length);
    const P = {};
    ids.forEach((i) => { P[i] = a2(c, m2(s2(P0[i], c), 1.12 + 0.95 * (1 - t))); });
    const dv = new Map(Electron.dative(G).map((x) => [x.k, x]));
    if (S.set.octet && t > 0.98) ids.forEach((i) => { const L = Electron.lone(G, i), n = G.adj[i].reduce((s, m) => s + 2 * G.bonds[m.k].o, 0) + 2 * L.lp + L.rad; pic.circle(P[i], G.atoms[i].e === 'H' ? 0.68 : 0.74, { c: n === (G.atoms[i].e === 'H' ? 2 : 8) ? 'var(--green)' : 'var(--red)', w: 0.025, a: 0.8, dash: '.07 .05' }); });
    const ink = (i) => (G.atoms[i].e === 'C' ? 'currentColor' : G.atoms[i].e === 'H' ? 'var(--cyan)' : inkOf(G.atoms[i].e));
    G.bonds.forEach((b, k) => {
      const d = u2(s2(P[b.b], P[b.a])), n = pp(d), mid = m2(a2(P[b.a], P[b.b]), 0.5), x = dv.get(k);
      for (let p = 0; p < b.o; p++) {
        const off = (p - (b.o - 1) / 2) * 0.2;
        const own = x && p === 0 ? [x.d, x.d] : [b.a, b.b];
        own.forEach((o, j) => {
          const end = a2(a2(mid, m2(n, j ? -0.085 : 0.085)), m2(d, off));
          const dir = o === b.a ? d : m2(d, -1);
          const home = a2(P[o], a2(m2(dir, 0.42), m2(n, x && p === 0 ? (j ? -0.085 : 0.085) : (p - (b.o - 1) / 2) * 0.19)));
          pic.dot(lerp(home, end, t), 0.052, ink(o));
        });
      }
    });
    ids.forEach((i) => {
      pic.label(P[i], label(G.atoms[i].e, 'r', fs));
      const L = Electron.lone(G, i), D = openDirs(G.adj[i].map((n) => s2(P0[n.j], P0[i])), L.lp + L.rad);
      D.forEach((d, k) => { const m = a2(P[i], m2(d, 0.42)), n = pp(d); (k < L.lp ? [0.085, -0.085] : [0]).forEach((s) => pic.dot(a2(m, m2(n, s)), 0.052, ink(i))); });
    });
    const net = G.atoms.reduce((s, a) => s + a.q, 0);
    if (net) brackets(pic, net);
    return { pic, G, sub: t > 0.98 ? '点の色は、もとの持ち主の原子を表す。配位結合の電子対は 2 個とも同じ色' : '原子がもつ価電子を出し合うと、共有電子対ができる' };
  }

  /* ---------- 共鳴のアニメーション ---------- */
  const R = { list: [], k: 0, playing: false, raf: 0, geo: null, hybrid: false, key: '' };
  function resoSetup() {
    const G = Electron.graph();
    const key = (S.cur?.cid || S.cur?.key || '') + JSON.stringify(G.bonds) + S.set.minor;
    if (R.key === key && R.geo) return R.list.length;
    stopReso();
    Object.assign(R, { key, k: 0, hybrid: false, geo: null });
    if (G.atoms.length > 120 || G.atoms.some((a) => Electron.isMetal(a.e))) { R.list = []; return 0; }
    let L = Electron.resonance(G, S.rings);
    if (!S.set.minor) L = L.filter((s) => s.major);
    R.total = L.length;
    R.list = Electron.walk(L.slice(0, 12));
    if (R.list.length < 2) return R.list.length;
    // 配置：二重結合が動いても原子の位置は変えない
    const hv = heavyOf(G), lay = oclLayout(G);
    if (!lay) { R.list = []; return 0; }
    const P = lay.P, ringAt = new Set(S.rings.flatMap((r) => r.atoms)), fs = 0.6;
    const adj = (i) => G.adj[i].filter((n) => G.atoms[n.j].e !== 'H');
    const lab = {}, slot = {};
    hv.forEach((i) => {
      if (G.atoms[i].e === 'C' && ringAt.has(i)) return;
      const D = adj(i).map((n) => u2(s2(P[n.j], P[i]))), t = atomText(G, i, true, true);
      const right = D.some((d) => d[0] > 0.35), left = D.some((d) => d[0] < -0.35);
      lab[i] = label(right && !left ? reverse(t) : t, right && !left ? 'l' : right && left && t.length > 1 ? 'c' : 'r', fs);
    });
    // 文字と文字の間の結合が短くなりすぎないように広げる
    let zoom = 1;
    G.bonds.forEach((b) => {
      if (!P[b.a] || !P[b.b] || (!lab[b.a] && !lab[b.b])) return;
      const w = s2(P[b.b], P[b.a]), d = u2(w);
      zoom = Math.max(zoom, Math.min(1.8, (exit(lab[b.a], d) + exit(lab[b.b], m2(d, -1)) + 0.62) / n2(w)));
    });
    hv.forEach((i) => { P[i] = m2(P[i], zoom); });
    hv.forEach((i) => {
      const D = adj(i).map((n) => s2(P[n.j], P[i])), most = Math.max(...R.list.map((s) => Electron.lone(G, i, s.o, s.q).lp));
      if (lab[i] && lab[i].x1 > 0.4) D.push([1, 0]); if (lab[i] && lab[i].x0 < -0.4) D.push([-1, 0]);
      const O = openDirs(D, most + 1);
      slot[i] = { lp: O.slice(0, most), q: O[most] };
    });
    const cen = {};
    S.rings.forEach((r) => r.atoms.forEach((a, x) => { const n = G.adj[a].find((m) => m.j === r.atoms[(x + 1) % r.size]); cen[n.k] = center2(G, P, r); }));
    // 2 本目・3 本目の線の位置
    const lines = G.bonds.map((b, k) => {
      if (!P[b.a] || !P[b.b]) return null;
      const d = u2(s2(P[b.b], P[b.a])), n = pp(d), L0 = n2(s2(P[b.b], P[b.a]));
      const p = a2(P[b.a], m2(d, exit(lab[b.a], d))), q = a2(P[b.b], m2(d, -exit(lab[b.b], m2(d, -1))));
      const ref = cen[k] || a2(m2(a2(P[b.a], P[b.b]), 0.5), [0, 0.5]);
      const s = dot2(s2(ref, P[b.a]), n) >= -0.01 ? 1 : -1, cut = cen[k] ? 0.12 : 0.04 * L0;
      const g = cen[k] ? GAP : 0.16;
      return { base: [p, q], ex: [s, -s].map((z) => [a2(a2(p, m2(n, g * z)), m2(d, lab[b.a] ? 0.02 : cut)), a2(a2(q, m2(n, g * z)), m2(d, lab[b.b] ? -0.02 : -cut))]) };
    });
    // 動く電子対が結合にいちばん近い位置に来るように並べる（後ろのものから動く）
    hv.forEach((i) => {
      const n = G.adj[i].find((m) => lines[m.k] && new Set(R.list.map((s) => s.o[m.k])).size > 1);
      if (!n) return;
      const L = lines[n.k].ex[0], c = m2(a2(L[0], L[1]), 0.5), far = (d) => n2(s2(a2(P[i], m2(d, 0.6)), c));
      slot[i].lp.sort((x, y) => far(y) - far(x));
    });
    R.geo = { G, P, lab, slot, lines, hv, c: m2(hv.reduce((s, i) => a2(s, P[i]), [0, 0]), 1 / hv.length) };
    return R.list.length;
  }
  const lpSeg = (i, k) => { const g = R.geo, d = g.slot[i].lp[k] || [0, 1], l = g.lab[i], m = a2(g.P[i], m2(d, l ? Math.min(0.66, exit(l, d, 0.2)) : 0.24)), n = pp(d); return [a2(m, m2(n, 0.085)), a2(m, m2(n, -0.085))]; };
  // phase：0 静止、1 矢印を描く（t）、2 電子対が動く（t）
  function resoPic(phase = 0, t = 0) {
    const g = R.geo, G = g.G, pic = new Pic(), s = R.list[R.k], nx = R.list[(R.k + 1) % R.list.length];
    // 全構造で同じ範囲に収め、動いている間に大きさが変わらないようにする
    g.hv.forEach((i) => pic.see(...g.P[i], 0.95));
    if (g.lab) g.hv.forEach((i) => { if (g.lab[i]) { pic.see(g.P[i][0] + g.lab[i].x0, g.P[i][1], 0.3); pic.see(g.P[i][0] + g.lab[i].x1, g.P[i][1], 0.3); } });
    g.lines.forEach((l) => { if (l) pic.line(...l.base); });
    g.hv.forEach((i) => { if (g.lab[i]) pic.label(g.P[i], g.lab[i]); });
    const charge = (i, q, a) => {
      if (!q || a <= 0) return;
      const p = a2(g.P[i], m2(g.slot[i].q, g.lab[i] ? Math.min(0.95, exit(g.lab[i], g.slot[i].q, 0.34)) : 0.36));
      const c = q > 0 ? 'var(--red)' : 'var(--blue)';
      pic.circle(p, 0.14, { c, w: 0.03, a }); pic.line(a2(p, [-0.07, 0]), a2(p, [0.07, 0]), { c, w: 0.032, a }); if (q > 0) pic.line(a2(p, [0, -0.07]), a2(p, [0, 0.07]), { c, w: 0.032, a });
    };
    if (R.hybrid) {   // 共鳴混成体：平均した結合を破線で示す
      const L = R.list.filter((x) => x.major), use = L.length > 1 ? L : R.list;
      G.bonds.forEach((b, k) => {
        if (!g.lines[k]) return;
        const o = use.reduce((x, y) => x + y.o[k], 0) / use.length - 1;
        [0, 1].forEach((j) => { const z = Math.min(1, o - j); if (z > 0.01) pic.line(...g.lines[k].ex[j], { dash: z > 0.99 ? null : '.09 .1', c: z > 0.99 ? null : COL.pi, cap: 'butt' }); });
      });
      g.hv.forEach((i) => {
        const q = use.reduce((x, y) => x + y.q[i], 0) / use.length;
        const pos = a2(g.P[i], m2(g.slot[i].q, g.lab[i] ? Math.min(0.8, exit(g.lab[i], g.slot[i].q, 0.26)) : 0.4));
        if (Math.abs(q) > 0.01) pic.text(pos, `δ${q > 0 ? '+' : '−'}`, 0.36, { c: q > 0 ? 'var(--red)' : 'var(--blue)' });
      });
      return pic;
    }
    const mv = phase && R.list.length > 1 ? Electron.moves(G, s, nx) : null;
    const segOf = (x, st) => (x.k != null ? g.lines[x.k].ex[Math.max(0, Math.min(1, st.o[x.k] - 2))] : lpSeg(x.i, Electron.lone(G, x.i, st.o, st.q).lp - 1));
    const skipB = new Map(), skipL = new Map();
    if (mv && phase === 2) mv.forEach((m) => { const x = m.from; if (x.k != null) skipB.set(x.k, 1); else skipL.set(x.i, 1); });
    G.bonds.forEach((b, k) => { if (g.lines[k]) for (let j = 0; j < s.o[k] - 1 - (skipB.get(k) || 0); j++) pic.line(...g.lines[k].ex[j]); });
    g.hv.forEach((i) => {
      const n = Electron.lone(G, i, s.o, s.q).lp - (skipL.get(i) || 0);
      for (let k = 0; k < n; k++) lpSeg(i, k).forEach((p) => pic.dot(p, 0.045));
      if (phase === 2) { if (s.q[i] === nx.q[i]) charge(i, s.q[i], 1); else { charge(i, s.q[i], 1 - 2 * t); charge(i, nx.q[i], 2 * t - 1); } } else charge(i, s.q[i], 1);
    });
    if (phase === 2 && !mv) {
      G.bonds.forEach((b, k) => { if (g.lines[k]) for (let j = s.o[k] - 1; j < nx.o[k] - 1; j++) pic.line(...g.lines[k].ex[j], { a: t }); });
    }
    if (mv) mv.forEach((m) => {
      const A = segOf(m.from, s), B = segOf(m.to, nx);
      if (phase === 2) {
        const e = t * t * (3 - 2 * t);
        let [p, q] = A, [x, y] = B;
        if (n2(s2(p, x)) + n2(s2(q, y)) > n2(s2(p, y)) + n2(s2(q, x))) [x, y] = [y, x];
        pic.line(lerp(p, x, e), lerp(q, y, e), { c: COL.pi, w: LW * 1.3 });
        pic.dot(lerp(p, x, e), 0.06, COL.pi); pic.dot(lerp(q, y, e), 0.06, COL.pi);
        return;
      }
      // 電子対の動きを示す曲がった矢印
      const a = m2(a2(...A), 0.5), b0 = m2(a2(...B), 0.5);
      const d = s2(b0, a), L = n2(d), n = pp(u2(d));
      // 文字の上を通らないように、関係する原子から遠い側へふくらませる
      const ends = (x) => (x.k != null ? [G.bonds[x.k].a, G.bonds[x.k].b] : [x.i]);
      const at = ends(m.from).find((i) => ends(m.to).includes(i)), far = at != null && g.lab[at];
      const out = s2(m2(a2(a, b0), 0.5), far ? g.P[at] : g.c), sg = dot2(n, out) >= 0 ? 1 : -1;
      const c = a2(m2(a2(a, b0), 0.5), m2(n, sg * (0.3 + 0.35 * L + (far && m.from.k != null && m.to.k != null ? 0.5 : 0))));
      const b = a2(b0, m2(u2(s2(c, b0)), 0.07));
      const N = 24, pts = [];
      for (let i = 0; i <= N * t; i++) { const z = i / N; pts.push(lerp(lerp(a, c, z), lerp(c, b, z), z)); }
      if (pts.length < 2) return;
      pic.path('M' + pts.map((p) => `${f3(p[0])} ${f3(-p[1])}`).join('L'), { c: COL.pi, w: 0.045 });
      const e = pts[pts.length - 1], u = u2(s2(e, pts[Math.max(0, pts.length - 4)])), w = pp(u);
      pic.poly([a2(e, m2(u, 0.09)), a2(a2(e, m2(u, -0.13)), m2(w, 0.09)), a2(a2(e, m2(u, -0.13)), m2(w, -0.09))], { c: COL.pi });
    });
    return pic;
  }
  function resoLive() {   // 3D の π 電子雲も同じ構造に合わせる
    if (!state.on || state.mode !== 'reso' || !R.geo) { Electron.setLive(null); return; }
    const s = R.list[R.k];
    if (R.hybrid) Electron.setLive(null); else Electron.setLive({ o: s.o, q: s.q });
    if (S.set.split) { drawShapes(); viewer.render(); }
  }
  function playReso() {
    if (R.playing || R.list.length < 2 || !R.geo) return;
    R.playing = true; R.hybrid = false;
    const T = [900, 750, 800];
    let phase = 0, t0 = performance.now(), drawn = false;
    const step = (now) => {
      if (!R.playing) return;
      R.raf = requestAnimationFrame(step);
      const sp = T[phase] / (S.set.resoSpeed || 1), t = Math.min(1, (now - t0) / sp);
      if (phase || !drawn) { paint(resoPic(phase, t)); drawn = true; }
      if (t < 1) return;
      phase = (phase + 1) % 3; t0 = now; drawn = false;
      if (phase === 0) { R.k = (R.k + 1) % R.list.length; resoLive(); syncReso(); }
    };
    R.raf = requestAnimationFrame(step);
    syncReso();
  }
  function stopReso() { R.playing = false; cancelAnimationFrame(R.raf); }
  function syncReso() {
    const b = $('#resoPlay');
    b.querySelector('span').textContent = R.playing ? '止める' : '共鳴を動かす';
    b.querySelector('use').setAttribute('href', R.playing ? '#i-pause' : '#i-play');
    $$('#resoList .item').forEach((el) => el.classList.toggle('on', el.dataset.r === (R.hybrid ? 'h' : String(R.k))));
    if (state.on && state.mode === 'reso') $('#flatSub').textContent = R.hybrid ? '共鳴混成体：実際の分子はどの構造でもなく、これらを重ね合わせた 1 つの状態' : `共鳴構造 ${R.k + 1} / ${R.list.length}${R.list[R.k]?.major ? '' : '（寄与は小さい）'}`;
  }
  function renderResoPanel() {
    const n = S.model ? resoSetup() : 0;
    $('#resoPlay').disabled = n < 2;
    const G = R.geo?.G;
    $('#resoList').innerHTML = n < 2 ? `<div class="item"><div class="sub" style="margin:0">この分子には、${S.set.minor ? '' : '主な'}共鳴構造が 1 つしかありません。</div></div>` :
      R.list.map((s, i) => {
        const q = s.q.map((x, j) => (x ? `${S.names[j]} ${x > 0 ? '+' : '−'}` : '')).filter(Boolean).join('、');
        const db = G.bonds.map((b, k) => (s.o[k] > 1 ? `${S.names[b.a]}${s.o[k] === 3 ? '≡' : '='}${S.names[b.b]}` : '')).filter(Boolean);
        return `<div class="item click" data-r="${i}"><div class="hd"><b>構造 ${i + 1}</b><span class="r">${s.major ? '主' : '寄与小'}</span></div><div class="sub">${db.slice(0, 6).join('、')}${db.length > 6 ? ' ほか' : ''}${q ? `<br>電荷：${q}` : ''}</div></div>`;
      }).join('') + `<div class="item click" data-r="h"><div class="hd"><b>共鳴混成体</b></div><div class="sub">すべての主な構造を平均した実際の姿${bondAvg()}</div></div>` + (R.total > 12 ? `<div class="item"><div class="sub" style="margin:0">${R.total} 個のうち、寄与の大きい 12 個を表示しています。</div></div>` : '');
    $$('#resoList [data-r]').forEach((el) => el.addEventListener('click', () => {
      stopReso();
      R.hybrid = el.dataset.r === 'h';
      if (!R.hybrid) R.k = +el.dataset.r;
      setStage('reso');
    }));
    syncReso();
  }
  function bondAvg() {
    const G = R.geo.G, L = R.list.filter((s) => s.major);
    if (L.length < 2) return '';
    const k = G.bonds.findIndex((_, i) => new Set(L.map((s) => s.o[i])).size > 1);
    if (k < 0) return '';
    const o = L.reduce((x, s) => x + s.o[k], 0) / L.length;
    return `。${S.names[G.bonds[k].a]}–${S.names[G.bonds[k].b]} の平均の結合次数は ${o.toFixed(2)}`;
  }

  /* ---------- LaTeX ---------- */
  const tex = (s) => s.replace(/\^\{([^}]*)\}/g, (_, c) => `^${c.replace('−', '-')}`);
  // ベンゼン環と C=C は chemshortcut の命令、そのほかは chemfig で書き出す
  function latex() {
    const keep = S.set.wedge;
    const F = formula('condensed');
    if (F.note) return null;
    const { G, P, nodes, text } = F, ringAt = S.rings;
    const T = (i, from, left) => { const t = group(G, i, from); return t ? tex(left ? reverse(t) : t) : null; };
    if (ringAt.length === 1 && ringAt[0].aromatic && ringAt[0].size === 6 && ringAt[0].atoms.every((i) => G.atoms[i].e === 'C')) {
      const at = ringAt[0].atoms, circ = S.set.fRing === 'circle' ? 'circ' : '', bang = S.set.fFlip ? '!' : '';
      const sb = at.map((i) => G.adj[i].filter((n) => !at.includes(n.j) && G.atoms[n.j].e !== 'H').map((n) => ({ j: n.j, i }))[0] || null);
      const pos = sb.map((s, k) => (s ? k : -1)).filter((k) => k >= 0);
      const X = (k, left) => T(sb[k].j, sb[k].i, left);
      if (pos.every((k) => X(k))) {
        const cmd = (n) => `\\${n}${circ}${bang}`;
        if (!pos.length) return { pkg: 'chemshortcut', code: `${cmd('benzene')}${S.set.fTurn === 'h' ? '' : '*'}` };
        if (pos.length === 1) return { pkg: 'chemshortcut', code: `${cmd('phenyl')}${S.set.fTurn === 'h' ? '' : '*'}{${X(pos[0])}}` };
        if (pos.length === 2) {
          const d = Math.min((pos[1] - pos[0] + 6) % 6, (pos[0] - pos[1] + 6) % 6);
          if (d === 3) return { pkg: 'chemshortcut', code: `${cmd('pphenyl')}{${X(pos[0], true)}}{${X(pos[1])}}` };
          return { pkg: 'chemshortcut', code: `${cmd(d === 1 ? 'ophenyl' : 'mphenyl')}{${X(pos[0])}}{${X(pos[1])}}` };
        }
        // 位置番号の和が最小になるように番号を付ける
        let best = null;
        for (const dir of [1, -1]) for (let r = 0; r < 6; r++) {
          const m = pos.map((k) => [((dir * (k - r)) % 6 + 6) % 6 + 1, k]).sort((a, b) => a[0] - b[0]), c = m.map((x) => x[0]).join('');
          if (!best || c < best.c) best = { c, m };
        }
        return { pkg: 'chemshortcut', code: `${cmd('substbenzene')}{${best.c}}${best.m.map(([n, k]) => `{${X(k, n === 5 || n === 6)}}`).join('')}` };
      }
    }
    const db = G.bonds.filter((b) => b.o === 2 && G.atoms[b.a].e === 'C' && G.atoms[b.b].e === 'C');
    if (!ringAt.length && db.length === 1) {
      let { a, b } = db[0];
      if (P[a][0] > P[b][0]) [a, b] = [b, a];
      const ax = u2(s2(P[b], P[a])), n = pp(ax);
      const ez = S.ez[0];
      const subs = (c, o) => G.adj[c].map((m) => m.j).filter((j) => j !== o).sort((x, y) => (P[x] && P[y] ? dot2(s2(P[y], P[c]), n) - dot2(s2(P[x], P[c]), n) : 0));
      const L = subs(a, b), Rr = subs(b, a);
      if (L.length === 2 && Rr.length === 2) {
        const t = [T(L[0], a, true), T(L[1], a, true), T(Rr[0], b), T(Rr[1], b)];
        if (t.every(Boolean) && (ez ? [...L, ...Rr].every((j) => P[j]) : true)) return { pkg: 'chemshortcut', code: `\\alkene{${t.join('}{')}}` };
      }
    }
    S.set.wedge = keep;
    return { pkg: 'chemfig', code: chemfig(F) };
  }
  function chemfig(F) {
    const { G, P, W, nodes, lab, ord, dk, net } = F, inN = new Set(nodes), seen = new Set(), used = new Set(), hook = {}, close = {};
    // 結合する原子が何番目か。( ) は chemfig では枝の記号なので { } で包む（先頭にあれば 1 番目の原子と数えられる）
    const at = (i) => {
      if (!lab[i]) return '';
      if (lab[i].side !== 'l') return 1;
      const t = lab[i].str, L = [...(t[0] === '(' ? ['('] : []), ...(t.replace(/\((?:[^()]|\([^()]*\))*\)\d*/g, '').match(/[A-Z][a-z]?/g) || [])];
      return L.length;
    };
    const lt = (i) => lt0(i).replace(/\((?:[^()]|\([^()]*\))*\)(?:_\d+)?/g, '{$&}');
    const lt0 = (i) => (lab[i] ? lab[i].str.replace(/([A-Za-z)])(\d+)/g, '$1_$2').replace(/\^\{([^}]*)\}/g, (_, c) => `^{${c.replace('−', '-')}}`) : '');
    const sym = (k, a) => { const w = S.set.wedge && W.get(k); if (w) { const f = w.from === a; return w.t === 'up' ? (f ? '<' : '>') : (f ? '<:' : '>:'); } return { 1: '-', 2: '=', 3: '~' }[ord[k]]; };
    const adj = (i) => G.adj[i].filter((n) => inN.has(n.j));
    let id = 0;
    // 環を閉じる結合を先に決める
    const pre = (i, from) => { seen.add(i); adj(i).forEach((n) => { if (n.j === from || used.has(n.k)) return; used.add(n.k); if (seen.has(n.j)) { const h = 'abcdefghijklmnop'[id++ % 16]; (hook[n.j] ||= []).push(`?[${h}]`); (close[i] ||= []).push(`?[${h}${ord[n.k] > 1 ? `,${ord[n.k]}` : ''}]`); n.closed = true; G.bonds[n.k].closed = true; } else pre(n.j, i); }); };
    const start = nodes.find((i) => adj(i).length <= 1) ?? nodes[0];
    pre(start, -1);
    const vis = new Set();
    const go = (i, from) => {
      vis.add(i);
      const kids = adj(i).filter((n) => n.j !== from && !G.bonds[n.k].closed && !vis.has(n.j));
      let s = lt(i) + (hook[i] || []).join('') + (close[i] || []).join('');
      kids.forEach((n, k) => {
        const d = s2(P[n.j], P[i]), a = Math.round(Math.atan2(d[1], d[0]) * Chem.DEG), w = S.set.wedge && W.get(n.k), x = !w && dk.get(n.k);
        const opt = [`:${(a + 360) % 360}`, '', ...(Math.abs(d[0]) > 0.9 * n2(d) ? ['', ''] : [at(i), at(n.j)]), x ? (x.d === i ? '->' : '<-') : ''].join(',').replace(/,+$/, '');
        const part = `${sym(n.k, i)}[${opt}]${go(n.j, i)}`;
        s += k < kids.length - 1 ? `(${part})` : part;
      });
      return s;
    };
    const out = go(start, -1);
    const q = net && `${Math.abs(net) > 1 ? Math.abs(net) : ''}${net > 0 ? '+' : '-'}`;
    return net ? `$\\left[\\,\\vcenter{\\hbox{\\chemfig{${out}}}}\\,\\right]^{${q}}$` : `\\chemfig{${out}}`;
  }

  /* ---------- 画面への表示 ---------- */
  const KINDS = { skeletal: () => formula('skeletal'), condensed: () => formula('condensed'), full: () => formula('full'), view: wedgeView, fischer, newman, sawhorse, haworth, chair };
  const paint = (pic) => { $('#flatPic').innerHTML = pic.svg(); };
  function render() {
    state.dirty = false;
    if (!state.on) return;
    const box = $('#flatPic'), cap = $('#flatSub');
    if (!S.model) { box.innerHTML = ''; cap.textContent = ''; return; }
    if (state.mode === 'reso') {
      if (resoSetup() < 2) { stopReso(); box.innerHTML = '<p class="flat-note">この分子には、ほかの共鳴構造がありません。</p>'; cap.textContent = ''; return; }
      if (!R.playing) paint(resoPic());
      syncReso();
      return;
    }
    let r;
    try { r = state.mode === 'lewis' ? lewis() : KINDS[S.set.fKind](); } catch (e) { console.error(e); r = { note: 'この構造は図にできませんでした。' }; }
    box.innerHTML = r.note ? `<p class="flat-note">${r.note}</p>` : r.pic.svg();
    cap.innerHTML = r.sub || '';
    if (state.mode === 'formula') renderPanel(r);
  }
  function refresh() { if (state.on) render(); }

  // 「構造式」タブの、種類によって変わる部分
  function renderPanel(r) {
    const k = S.set.fKind, line = ['skeletal', 'condensed', 'full'].includes(k);
    $('#fOpt').hidden = !line;
    $('#fRingOpt').hidden = !line || !S.rings.some((x) => x.aromatic && x.size === 6);
    $('#fHRow').hidden = !['haworth', 'chair'].includes(k);
    const box = $('#fCtl');
    const sig = [k, S.cur?.cid, S.cur?.key, S.X.length, state.bond?.join(), state.ring].join('|');
    if (box.dataset.sig === sig) { Torsion.check(); return; }
    box.dataset.sig = sig; box.innerHTML = '';
    if ((k === 'newman' || k === 'sawhorse') && r.G) {
      Torsion.panel(box);
    } else if ((k === 'haworth' || k === 'chair') && r.G) {
      const L = sugarRings(r.G).filter((x) => k === 'haworth' || x.size === 6);
      if (L.length > 1) {
        box.innerHTML = `<h3>描く環</h3><div class="presets left">${L.map((x, i) => `<button type="button" class="mini-btn${i === state.ring ? ' on' : ''}" data-g="${i}">環 ${i + 1}（${x.size} 員環）</button>`).join('')}</div>`;
        box.querySelectorAll('[data-g]').forEach((el) => el.addEventListener('click', () => { state.ring = +el.dataset.g; render(); }));
      }
      if (k === 'chair') box.insertAdjacentHTML('beforeend', '<p class="footnote">「配座」タブで環を反転すると、アキシアルとエクアトリアルが入れ替わります。</p>');
    }
  }
  // 結合 b の奥側にある原子（環を含むと回せないので null）
  function side(G, b) {
    if (!S.mol) return null;
    const seen = new Set([b.a, b.b]), st = [b.b], out = [];
    while (st.length) { const i = st.pop(); out.push(i); for (const n of G.adj[i]) { if (n.j === b.a && i !== b.b) return null; if (!seen.has(n.j)) { seen.add(n.j); st.push(n.j); } } }
    return out;
  }
  // 画面の切り替え。mode：formula / lewis / reso / null（3D だけ）
  function setStage(mode) {
    const was = state.on, split = S.set.split;
    if (mode !== 'reso') stopReso();
    state.on = !!mode;
    if (mode) state.mode = mode;
    $('#flat').hidden = !mode;
    document.body.classList.toggle('flat-on', !!mode && !split);
    const sp = !!mode && split, changed = document.body.classList.contains('flat-split') !== sp;
    document.body.classList.toggle('flat-split', sp);
    render();
    if (was || mode) resoLive();
    if (S.model && mode !== 'reso') { drawShapes(); viewer.render(); }
    if (changed && S.model && !Crystal.active && !Rx.active) requestAnimationFrame(() => { viewer.resize(); fitView(); viewer.render(); LB.dirty = true; });
  }
  // 視点が変わったとき（楔形表示だけ描き直す）
  function onView() { if (state.on && state.mode === 'formula' && S.set.fKind === 'view') render(); }

  function svgText() {
    const el = $('#flatPic svg');
    if (!el) return null;
    const c = el.cloneNode(true), cs = getComputedStyle(document.documentElement);
    c.setAttribute('color', '#000');
    const vb = c.getAttribute('viewBox').split(' ').map(Number);
    c.setAttribute('width', Math.round(vb[2] * PX)); c.setAttribute('height', Math.round(vb[3] * PX)); c.removeAttribute('style');
    return new XMLSerializer().serializeToString(c).replace(/var\((--[a-z0-9]+)\)/g, (_, k) => (k === '--label2' ? '#666' : cs.getPropertyValue(k).trim()));
  }
  function save(name, blob) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000); }
  const fileName = () => `${S.cur?.ja || S.cur?.p?.Title || 'molecule'}（${state.mode === 'lewis' ? '電子式' : state.mode === 'reso' ? '共鳴' : '構造式'}）`;
  function saveSVG() { const s = svgText(); if (s) save(`${fileName()}.svg`, new Blob([s], { type: 'image/svg+xml' })); }
  function savePNG() {
    const s = svgText();
    if (!s) return;
    const img = new Image();
    img.onload = () => {
      const k = 4, c = document.createElement('canvas'); c.width = img.width * k; c.height = img.height * k;
      const g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height);
      c.toBlob((b) => save(`${fileName()}.png`, b));
    };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(s);
  }
  async function copyLatex() {
    const r = S.model && latex();
    if (!r) { toast('LaTeX にできませんでした', '', 'err'); return; }
    $('#texOut').hidden = false;
    $('#texOut').innerHTML = `<b>\\usepackage{${r.pkg}}</b><br><code>${esc(r.code)}</code>`;
    try { await navigator.clipboard.writeText(r.code); toast('LaTeX をコピーしました', `${r.pkg} パッケージの命令です。`, 'ok'); } catch (e) { toast('コピーできませんでした', '下のコードを選んでコピーしてください。', 'err'); }
  }

  function bind() {
    const again = () => { $('#texOut').hidden = true; render(); };
    // 種類の選択は 3 段に分かれているが、選べるのは全体で 1 つ
    const segs = ['#fKind1', '#fKind2', '#fKind3'];
    const sync = () => segs.forEach((s) => $$(`${s} button`).forEach((b) => b.classList.toggle('on', b.dataset.k === S.set.fKind)));
    segs.forEach((s) => $(s).addEventListener('click', (e) => { const b = e.target.closest('button'); if (!b) return; S.set.fKind = b.dataset.k; saveSettings(); sync(); again(); }));
    sync();
    segBind('#fRingSeg', 'ring', 'fRing', again); segBind('#fTurnSeg', 'turn', 'fTurn', again);
    const tog = (id, key, fn = again) => { const el = $(id); el.checked = S.set[key]; el.addEventListener('change', () => { S.set[key] = el.checked; saveSettings(); fn(); }); };
    tog('#tWedge', 'wedge'); tog('#tFDat', 'fDative'); tog('#tFColor', 'fColor'); tog('#tFFlip', 'fFlip'); tog('#tFH', 'fH');
    const both = ['#tSplit1', '#tSplit2'].map((s) => $(s));
    both.forEach((el) => { el.checked = S.set.split; el.addEventListener('change', () => { S.set.split = el.checked; both.forEach((x) => { x.checked = el.checked; }); saveSettings(); setStage(state.on ? state.mode : null); }); });
    $('#fSVG').addEventListener('click', saveSVG);
    $('#fTex').addEventListener('click', copyLatex);

    // 電子タブ
    const stage = () => setStage(S.set.eStage === '3d' ? null : S.set.eStage);
    segBind('#eStage', 'stage', 'eStage', () => { stage(); renderElectronPanel(); if (S.set.eStage === 'reso') playReso(); });
    const re3 = () => { applyStyle(); };
    segBind('#orbSeg', 'orb', 'orb', re3); segBind('#piSeg', 'pi', 'piStyle', re3);
    tog('#tLone', 'lone', re3); tog('#tPairs', 'pairs', re3); tog('#tDat', 'dative', re3); tog('#tOctet', 'octet');
    tog('#tMinor', 'minor', () => { R.key = ''; renderResoPanel(); render(); });
    const fr = $('#s-form');
    syncRangeFill(fr);
    const setT = (x) => { state.t = x; fr.value = Math.round(x * 100); syncRangeFill(fr); $('#v-form').textContent = x > 0.98 ? '結合' : x < 0.02 ? 'ばらばらの原子' : `${Math.round(x * 100)}%`; if (state.on && state.mode === 'lewis') render(); };
    fr.addEventListener('input', () => { formRaf = 0; if (state.mode !== 'lewis' || !state.on) $('#eStage [data-stage=lewis]').click(); setT(+fr.value / 100); });
    let formRaf = 0;
    $('#formPlay').addEventListener('click', () => {
      if (S.set.eStage !== 'lewis') $('#eStage [data-stage=lewis]').click();
      const id = ++formRaf || (formRaf = 1), t0 = performance.now();
      const step = (now) => { if (formRaf !== id) return; const x = Math.min(1, Math.max(0, (now - t0 - 350) / 1500)); setT(x * x * (3 - 2 * x)); if (x < 1) requestAnimationFrame(step); };
      requestAnimationFrame(step);
    });
    $('#resoPlay').addEventListener('click', () => {
      if (R.playing) { stopReso(); syncReso(); render(); return; }
      if (S.set.eStage !== 'reso') $('#eStage [data-stage=reso]').click(); else { setStage('reso'); playReso(); }
    });
    const sp = $('#s-reso');
    sp.value = S.set.resoSpeed; syncRangeFill(sp); $('#v-reso').textContent = `${S.set.resoSpeed.toFixed(1)} 倍`;
    sp.addEventListener('input', () => { S.set.resoSpeed = +sp.value; $('#v-reso').textContent = `${(+sp.value).toFixed(1)} 倍`; syncRangeFill(sp); saveSettings(); });
    Extras.chips('#fEx', ['glcopen', ['β-D-グルコース', 64689], 'glca', ['L-酒石酸', 444305], 'butane', 'dce', ['アスピリン', 2244], ['メタン', 297]]);
    Extras.chips('#eEx1', Extras.GROUPS.dative[1]);
    Extras.chips('#eEx2', [['ベンゼン', 241], ...Extras.GROUPS.reso[1]]);
    Extras.chips('#eEx3', [['水', 962], ['アンモニア', 222], ['二酸化炭素', 280], ['ベンゼン', 241], ...Extras.GROUPS.pi[1]]);
  }

  // 「電子」タブの集計と、タップした原子の説明
  let picked = -1;
  function renderElectronPanel(i = picked) {
    Polar.panel();
    if (!S.model) { $('#eSum').innerHTML = '分子を表示すると、結合の数が出ます。'; $('#eAtom').innerHTML = ''; $('#datList').innerHTML = ''; return; }
    picked = i < S.X.length ? i : -1;
    const G = Electron.graph(), s = Electron.summary(G);
    $('#eSum').innerHTML = `<span class="tag" style="background:${Electron.COL.sigma}">σ</span><b>${s.sigma}</b> 本　<span class="tag" style="background:${Electron.COL.piA}">π</span><b>${s.pi}</b> 本<br>孤立電子対 <b>${s.lp}</b> 組　配位結合 <b>${s.dat.length}</b> 本<br>単結合は σ、二重結合は σ＋π、三重結合は σ＋2π からできています。`;
    $('#datList').innerHTML = s.dat.slice(0, 12).map((x) => `<div class="item"><div class="hd"><span class="sw-c" style="background:${Electron.COL.dative}"></span><b>${S.names[x.d]} → ${S.names[x.a]}</b></div><div class="sub">${S.names[x.d]} が電子対を 2 個とも出し、${S.names[x.a]} が受け取る</div></div>`).join('');
    const box = $('#eAtom');
    if (picked < 0) { box.innerHTML = '<div class="item"><div class="sub" style="margin:0">このタブを開いている間、原子をタップすると価電子の内訳が出ます。</div></div>'; return; }
    const a = G.atoms[picked], L = Electron.lone(G, picked), sum = Electron.orderSum(G, picked), hy = Electron.hybrid(G, picked);
    const ve = Electron.VE[a.e], tot = 2 * sum + 2 * L.lp + L.rad, want = a.e === 'H' ? 2 : 8;
    box.innerHTML = `<div class="item"><div class="hd"><span class="sw-c" style="background:${Chem.color(a.e)}"></span><b>${S.names[picked]}</b><span class="r">${hy}</span></div><div class="sub">${ve ? `原子の価電子 ${ve} 個<br>σ 結合 ${G.adj[picked].length} 本・π 結合 ${sum - G.adj[picked].length} 本・孤立電子対 ${L.lp} 組${L.rad ? '・不対電子 1 個' : ''}${a.q ? `・形式電荷 ${a.q > 0 ? '+' : '−'}${Math.abs(a.q)}` : ''}<br>まわりの電子 ${tot} 個：${tot === want ? '<span class="ok">貴ガスと同じ配置</span>' : tot > want ? '<span class="ng">オクテットを超える</span>' : '<span class="ng">電子が足りない（電子対を受け取れる）</span>'}` : `遷移元素。配位数 ${G.adj[picked].length}、中心の電荷 ${a.q > 0 ? '+' : ''}${a.q}`}</div></div>`;
  }

  // 分子や座標が変わったとき（refreshGeometryPanels から）
  function onModel() {
    if (!R.playing || state.mode !== 'reso') R.key = R.key && R.geo ? R.key : '';
    if ($('.pane.on')?.dataset.pane === 'electron') { renderElectronPanel(); renderResoPanel(); }
    if (state.on) {
      const again = R.playing;
      render();
      if (state.mode === 'reso') { resoLive(); if (again || (R.list.length > 1 && !R.playing && !R.hybrid)) playReso(); }
    }
  }
  function reset() { stopReso(); R.key = ''; R.geo = null; Electron.setLive(null); picked = -1; state.bond = null; state.ring = 0; $('#texOut').hidden = true; }

  // タブを開いた・閉じたとき
  function onTab(tab) {
    if (tab === 'formula') setStage('formula');
    else if (tab === 'electron') {
      renderElectronPanel(); renderResoPanel();
      setStage(S.set.eStage === '3d' ? null : S.set.eStage);
      if (S.set.eStage === 'reso') playReso();
    } else if (state.on) setStage(null);
  }

  return { bind, onTab, onModel, onView, refresh, reset, renderElectronPanel, savePNG, latex, setStage,
    rot: { bonds: rotBonds, current: curBond, side, around, pick: (b) => { state.bond = [b.a, b.b]; } },
    get on() { return state.on; }, get covering() { return state.on && !S.set.split; }, _t: { formula, fischer, resoPic, R, KINDS } };
})();
