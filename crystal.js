'use strict';
/* 結晶：単位格子の作成と表示、隙間の探索、任意の平面での切断、イオン半径と隙間に入るイオンの考察。
   球と平面で切った立体は、ここで多角形の網目を作って 3Dmol.js に渡す。長さの単位は Å */
const Crystal = (() => {
  const { sub, add, mul, dot, cross, unit, dist } = Chem;
  const NA = 6.02214076e23;

  /* ---------- 結晶のデータ ---------- */
  // sp：[元素, 電荷, 半径 Å]。イオンは Shannon の結晶半径（配位数に応じた値）、金属・共有結合の結晶は原子間距離の半分。
  // at：[sp の番号, x, y, z]（分率座標）。a を省くと、球が接する長さから決める
  const F = [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]];
  const fcc = (s, d = [0, 0, 0]) => F.map((p) => [s, ...p.map((x, i) => (x + d[i]) % 1)]);
  const T8 = [0.25, 0.75].flatMap((x) => [0.25, 0.75].flatMap((y) => [0.25, 0.75].map((z) => [x, y, z])));
  const DB = {
    nacl: { g: 'イオン結晶', ja: '塩化ナトリウム', type: '塩化ナトリウム型', f: 'NaCl', Z: 4, sp: [['Na', 1, 1.16], ['Cl', -1, 1.67]], at: [...fcc(1), ...fcc(0, [0.5, 0, 0])], host: 1 },
    cscl: { g: 'イオン結晶', ja: '塩化セシウム', type: '塩化セシウム型', f: 'CsCl', Z: 1, sp: [['Cs', 1, 1.88], ['Cl', -1, 1.67]], at: [[1, 0, 0, 0], [0, 0.5, 0.5, 0.5]], host: 1 },
    zns: { g: 'イオン結晶', ja: '硫化亜鉛', type: '閃亜鉛鉱型', f: 'ZnS', Z: 4, sp: [['Zn', 2, 0.74], ['S', -2, 1.70]], at: [...fcc(1), ...fcc(0, [0.25, 0.25, 0.25])], host: 1 },
    caf2: { g: 'イオン結晶', ja: 'フッ化カルシウム', type: '蛍石型', f: 'CaF2', Z: 4, sp: [['Ca', 2, 1.26], ['F', -1, 1.17]], at: [...fcc(0), ...T8.map((p) => [1, ...p])], host: 0 },
    na2o: { g: 'イオン結晶', ja: '酸化ナトリウム', type: '逆蛍石型', f: 'Na2O', Z: 4, sp: [['Na', 1, 1.13], ['O', -2, 1.28]], at: [...fcc(1), ...T8.map((p) => [0, ...p])], host: 1 },
    tio2: { g: 'イオン結晶', ja: '酸化チタン(IV)', type: 'ルチル型', f: 'TiO2', Z: 2, ca: 0.644, sp: [['Ti', 4, 0.745], ['O', -2, 1.22]], at: [[0, 0, 0, 0], [0, 0.5, 0.5, 0.5], [1, 0.305, 0.305, 0], [1, 0.695, 0.695, 0], [1, 0.195, 0.805, 0.5], [1, 0.805, 0.195, 0.5]], host: 1 },
    srtio3: { g: 'イオン結晶', ja: 'チタン酸ストロンチウム', type: 'ペロブスカイト型', f: 'SrTiO3', Z: 1, sp: [['Sr', 2, 1.58], ['Ti', 4, 0.745], ['O', -2, 1.21]], at: [[0, 0, 0, 0], [1, 0.5, 0.5, 0.5], [2, 0.5, 0.5, 0], [2, 0.5, 0, 0.5], [2, 0, 0.5, 0.5]], host: 2 },
    cu: { g: '金属の結晶', ja: '銅', type: '面心立方格子', f: 'Cu', Z: 4, metal: true, sp: [['Cu', 0, 1.278]], at: fcc(0), host: 0 },
    al: { g: '金属の結晶', ja: 'アルミニウム', type: '面心立方格子', f: 'Al', Z: 4, metal: true, sp: [['Al', 0, 1.432]], at: fcc(0), host: 0 },
    fe: { g: '金属の結晶', ja: '鉄（α）', type: '体心立方格子', f: 'Fe', Z: 2, metal: true, bcc: true, sp: [['Fe', 0, 1.241]], at: [[0, 0, 0, 0], [0, 0.5, 0.5, 0.5]], host: 0 },
    na: { g: '金属の結晶', ja: 'ナトリウム', type: '体心立方格子', f: 'Na', Z: 2, metal: true, bcc: true, sp: [['Na', 0, 1.858]], at: [[0, 0, 0, 0], [0, 0.5, 0.5, 0.5]], host: 0 },
    mg: { g: '金属の結晶', ja: 'マグネシウム', type: '六方最密構造', f: 'Mg', Z: 2, metal: true, hex: true, ca: 1.633, sp: [['Mg', 0, 1.602]], at: [[0, 0, 0, 0], [0, 1 / 3, 2 / 3, 0.5]], host: 0 },
    po: { g: '金属の結晶', ja: 'ポロニウム', type: '単純立方格子', f: 'Po', Z: 1, metal: true, sp: [['Po', 0, 1.68]], at: [[0, 0, 0, 0]], host: 0 },
    c: { g: '共有結合の結晶', ja: 'ダイヤモンド', type: 'ダイヤモンド型', f: 'C', Z: 8, metal: true, sp: [['C', 0, 0.772]], at: [...fcc(0), ...fcc(0, [0.25, 0.25, 0.25])], host: 0 },
    si: { g: '共有結合の結晶', ja: 'ケイ素', type: 'ダイヤモンド型', f: 'Si', Z: 8, metal: true, sp: [['Si', 0, 1.176]], at: [...fcc(0), ...fcc(0, [0.25, 0.25, 0.25])], host: 0 }
  };
  // 隙間に入れてみるイオン・原子の半径（6 配位の結晶半径。H・C・N は共有結合半径の目安）
  const GUEST = [['H', '', 0.37], ['C', '', 0.77], ['N', '', 0.70], ['Be', '2+', 0.59], ['Al', '3+', 0.675], ['Fe', '3+', 0.785], ['Mg', '2+', 0.86], ['Zn', '2+', 0.88], ['Li', '+', 0.90], ['Na', '+', 1.16], ['Ca', '2+', 1.14], ['K', '+', 1.52], ['Cs', '+', 1.81]];
  const SHAPE = { 2: '直線', 3: '三角形', 4: '四面体', 5: '五配位', 6: '八面体', 8: '立方体', 12: '十二配位' };
  const extraW = { Po: 209, Cs: 132.91, Rb: 85.468, Sr: 87.62, Ba: 137.33, V: 50.942, U: 238.03, W: 183.84, Mo: 95.95, Pd: 106.42, Cd: 112.41 };
  const weight = (e) => Builder.weight({ atoms: [{ e }] }) || extraW[e] || 0;

  const C = { active: false, key: 'nacl', def: null, r: [], a: 5.66, autoA: true, style: 'cut', range: '1', cut: false, hkl: [1, 1, 1], normal: null, pos: 0, flip: false,
    voids: false, host: 1, vsel: 0, list: [], guest: false, gr: 0.9, region: null, geo: null };

  /* ---------- 格子 ---------- */
  function basis(def = C.def, a = C.a) {
    if (def.cell) {
      const [A, B, Cc, al, be, ga] = def.cell, k = a / A, D = Chem.DEG;
      const cg = Math.cos(ga / D), sg = Math.sin(ga / D), cx = Math.cos(be / D), cy = (Math.cos(al / D) - cx * cg) / sg;
      return [[a, 0, 0], [B * k * cg, B * k * sg, 0], mul([cx, cy, Math.sqrt(Math.max(0.01, 1 - cx * cx - cy * cy))], Cc * k)];
    }
    if (def.hex) return [[a, 0, 0], [-a / 2, a * Math.sqrt(3) / 2, 0], [0, 0, a * def.ca]];
    return [[a, 0, 0], [0, a, 0], [0, 0, a * (def.ca || 1)]];
  }
  const cart = (B, p) => add(add(mul(B[0], p[0]), mul(B[1], p[1])), mul(B[2], p[2]));
  const vol = (B) => Math.abs(dot(cross(B[0], B[1]), B[2]));
  // まわりの格子も含めた原子の一覧
  function images(B, lo, hi) {
    const out = [];
    for (let i = lo[0]; i <= hi[0]; i++) for (let j = lo[1]; j <= hi[1]; j++) for (let k = lo[2]; k <= hi[2]; k++)
      for (const [s, x, y, z] of C.def.at) out.push({ s, f: [x + i, y + j, z + k], p: cart(B, [x + i, y + j, z + k]) });
    return out;
  }
  // 種類ごとの最短距離（格子定数を a とみなしたとき）
  function nearest(a = 1) {
    const B = basis(C.def, a), im = images(B, [-1, -1, -1], [1, 1, 1]), n = C.def.sp.length, D = [...Array(n)].map(() => Array(n).fill(Infinity));
    for (const [s, x, y, z] of C.def.at) { const p = cart(B, [x, y, z]); for (const q of im) { const d = dist(p, q.p); if (d > 1e-4 * a) D[s][q.s] = Math.min(D[s][q.s], d); } }
    return D;
  }
  // 球が重ならずに接する最小の格子定数
  function contactA() {
    const D = nearest(1);
    let a = 0;
    D.forEach((row, i) => row.forEach((d, j) => { if (isFinite(d) && present(i) && present(j)) a = Math.max(a, (C.r[i] + C.r[j]) / d); }));
    return a || 5;
  }
  const present = (s) => C.def.at.some((x) => x[0] === s);
  function coordination(s) {
    const B = basis(), im = images(B, [-2, -2, -2], [2, 2, 2]), at = C.def.at.find((x) => x[0] === s);
    if (!at) return null;
    const p = cart(B, at.slice(1)), many = C.def.sp.filter((_, i) => present(i)).length > 1;
    const L = im.filter((q) => (many ? q.s !== s && (C.def.sp[q.s][1] * C.def.sp[s][1] <= 0) : true)).map((q) => ({ d: dist(p, q.p), s: q.s })).filter((x) => x.d > 1e-3).sort((x, y) => x.d - y.d);
    if (!L.length) return null;
    const near = L.filter((x) => x.d < L[0].d * 1.04);
    return { n: near.length, d: L[0].d, s: near[0].s };
  }

  /* ---------- 隙間：原子の表面からいちばん遠い点を探す ---------- */
  function findVoids() {
    const B = basis(), host = C.host === 'all' ? null : C.host;
    const all = images(B, [-1, -1, -1], [1, 1, 1]), H = all.filter((x) => host == null || x.s === host);
    if (!H.length) return [];
    const val = (p) => { let m = Infinity; for (const h of H) { const d = dist(p, h.p) - C.r[h.s]; if (d < m) m = d; } return m; };
    const wrap = (f) => f.map((x) => { const y = ((x % 1) + 1) % 1; return y > 0.999 ? 0 : y; });
    const inv = invert(B), len = B.map(Chem.norm), N = len.map((l) => (l > 8 ? 24 : 12));
    const grid = new Map(), id = (i, j, k) => ((i + N[0]) % N[0]) * 10000 + ((j + N[1]) % N[1]) * 100 + ((k + N[2]) % N[2]);
    for (let i = 0; i < N[0]; i++) for (let j = 0; j < N[1]; j++) for (let k = 0; k < N[2]; k++) grid.set(id(i, j, k), val(cart(B, [i / N[0], j / N[1], k / N[2]])));
    const found = [];
    const addV = (f, kind) => {
      f = wrap(f);
      const p = cart(B, f), r = val(p);
      if (r < 0.05) return;
      if (found.some((v) => Math.min(...[-1, 0, 1].flatMap((i) => [-1, 0, 1].flatMap((j) => [-1, 0, 1].map((k) => dist(p, add(v.p, cart(B, [i, j, k]))))))) < 0.25)) return;
      const near = H.filter((h) => dist(p, h.p) - C.r[h.s] < r + 0.04);
      found.push({ f, p, r, cn: kind?.cn || near.length, near: near.map((h) => sub(h.p, p)), hr: C.r[near[0].s], flat: kind?.flat });
    };
    if (C.def.bcc) {   // 体心立方の八面体間隙は極大ではなく鞍点なので、位置を直接与える
      const a = C.a;
      [[0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]].forEach((f) => {
        const p = cart(B, f), L = H.map((h) => sub(h.p, p)).filter((d) => Chem.norm(d) < 0.75 * a);
        found.push({ f, p, r: val(p), cn: 6, near: L, hr: C.r[0], flat: true });
      });
      for (const [x, y] of [[0.5, 0.25], [0.5, 0.75], [0.25, 0.5], [0.75, 0.5]]) [[x, y, 0], [x, 0, y], [0, x, y]].forEach((f) => addV(f));
    } else {
      for (let i = 0; i < N[0]; i++) for (let j = 0; j < N[1]; j++) for (let k = 0; k < N[2]; k++) {
        const v0 = grid.get(id(i, j, k));
        if (v0 < 0) continue;
        let top = true;
        for (let x = -1; x <= 1 && top; x++) for (let y = -1; y <= 1 && top; y++) for (let z = -1; z <= 1; z++) if (grid.get(id(i + x, j + y, k + z)) > v0 + 1e-9) { top = false; break; }
        if (!top) continue;
        // 格子点から細かく登って、極大の位置を決める
        let p = cart(B, [i / N[0], j / N[1], k / N[2]]), v = v0, st = 0.2;
        while (st > 5e-4) {
          let moved = false;
          for (const d of st > 0.02 ? DIRS2 : DIRS) { const q = add(p, mul(d, st)), w = val(q); if (w > v + 1e-7) { p = q; v = w; moved = true; break; } }
          if (!moved) st *= 0.5;
        }
        const f = [0, 1, 2].map((c) => dot(inv[c], p));
        addV(f.map((x) => { const s = Math.round(x * 24) / 24; return Math.abs(x - s) < 0.006 ? s : x; }));
      }
    }
    // 同じ種類（配位数と大きさ）でまとめる
    const kinds = [];
    for (const v of found) {
      let k = kinds.find((x) => x.cn === v.cn && Math.abs(x.r - v.r) < 0.03);
      if (!k) kinds.push(k = { cn: v.cn, r: v.r, hr: v.hr, flat: v.flat, pts: [] });
      k.pts.push(v);
      v.occ = all.find((x) => host != null && x.s !== host && dist(x.p, v.p) < 0.35)?.s;
    }
    return kinds.sort((a, b) => b.r - a.r).slice(0, 6);
  }
  const DIRS = (() => { const d = []; for (const x of [-1, 0, 1]) for (const y of [-1, 0, 1]) for (const z of [-1, 0, 1]) if (x || y || z) d.push(unit([x, y, z])); return d; })();
  // 尾根の途中で止まらないよう、大きな歩幅のときは細かい向きも試す
  const DIRS2 = [...DIRS, ...[...Array(120)].map((_, k) => { const z = 1 - (2 * k + 1) / 120, r = Math.sqrt(1 - z * z); return [r * Math.cos(k * 2.399963), r * Math.sin(k * 2.399963), z]; })];
  const invert = (B) => { const V = dot(cross(B[0], B[1]), B[2]); return [mul(cross(B[1], B[2]), 1 / V), mul(cross(B[2], B[0]), 1 / V), mul(cross(B[0], B[1]), 1 / V)]; };

  /* ---------- 表示する範囲（凸多面体）と切断面 ---------- */
  function makeRegion(B) {
    const inv = invert(B);
    if (C.range === 'hex' && C.def.hex) {
      const a = C.a, c = B[2][2], pl = [{ n: [0, 0, 1], d: c }, { n: [0, 0, -1], d: 0 }];
      for (let k = 0; k < 6; k++) { const t = (30 + 60 * k) / Chem.DEG; pl.push({ n: [Math.cos(t), Math.sin(t), 0], d: a * Math.sqrt(3) / 2 }); }
      const V = [], E = [];
      for (let k = 0; k < 6; k++) { const t = 60 * k / Chem.DEG; V.push([a * Math.cos(t), a * Math.sin(t), 0], [a * Math.cos(t), a * Math.sin(t), c]); }
      for (let k = 0; k < 6; k++) { const j = (k + 1) % 6; E.push([V[2 * k], V[2 * k + 1]], [V[2 * k], V[2 * j]], [V[2 * k + 1], V[2 * j + 1]]); }
      const o = [0, 0, 0], u = [0, 0, c];   // 単位格子（ひし形の柱）も細い線で示す
      const thin = [[o, B[0]], [o, B[1]], [u, add(u, B[0])], [u, add(u, B[1])], [o, u]];
      return { pl, V, E, thin, c: [0, 0, c / 2], lo: [-2, -2, 0], hi: [2, 2, 1] };
    }
    const n = +C.range || 1, V = [], E = [], thin = [], pl = [];
    inv.forEach((g) => { const l = Chem.norm(g), u = mul(g, 1 / l); pl.push({ n: u, d: n / l }, { n: mul(u, -1), d: 0 }); });
    for (const i of [0, n]) for (const j of [0, n]) for (const k of [0, n]) V.push(cart(B, [i, j, k]));
    for (let x = 0; x < 3; x++) for (let i = 0; i <= n; i++) for (let j = 0; j <= n; j++) {
      const s = [0, 0, 0], e = [0, 0, 0]; s[(x + 1) % 3] = e[(x + 1) % 3] = i; s[(x + 2) % 3] = e[(x + 2) % 3] = j; e[x] = n;
      (i % n || j % n ? thin : E).push([cart(B, s), cart(B, e)]);
    }
    return { pl, V, E, thin, c: cart(B, [n / 2, n / 2, n / 2]), lo: [-1, -1, -1], hi: [n, n, n] };
  }
  const inside = (R, p, tol = 1e-3) => R.pl.every((q) => dot(q.n, p) <= q.d + tol);
  // 切断面：法線はミラー指数（逆格子ベクトル）か、画面の向き
  function cutPlane(B, R) {
    let n = C.normal;
    if (!n) { const g = invert(B); n = add(add(mul(g[0], C.hkl[0]), mul(g[1], C.hkl[1])), mul(g[2], C.hkl[2])); if (Chem.norm(n) < 1e-9) n = [0, 0, 1]; n = unit(n); }
    const h = R.V.map((p) => dot(p, n)), lo = Math.min(...h), hi = Math.max(...h);
    return { n, d: (lo + hi) / 2 + C.pos * (hi - lo) / 2, lo, hi };
  }

  /* ---------- 球の網目と切断 ---------- */
  const sphere = (() => {
    const make = (lv) => {
      const t = (1 + Math.sqrt(5)) / 2;
      const P = [[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t], [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]].map(unit);
      let Fc = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]];
      for (let l = 0; l < lv; l++) {
        const mid = new Map(), m = (a, b) => { const k = a < b ? a * 1e5 + b : b * 1e5 + a; if (!mid.has(k)) { mid.set(k, P.length); P.push(unit(add(P[a], P[b]))); } return mid.get(k); };
        Fc = Fc.flatMap(([a, b, c]) => { const x = m(a, b), y = m(b, c), z = m(c, a); return [[a, x, z], [b, y, x], [c, z, y], [x, y, z]]; });
      }
      return { P, F: Fc };
    };
    const cache = {};
    return (lv) => (cache[lv] ||= make(lv));
  })();
  class Buf {
    constructor(color, opacity = 1) { Object.assign(this, { color, opacity, v: [], n: [], f: [] }); }
    room(k) { if (this.v.length + k > 60000) this.flush(); }
    flush() { if (this.f.length) viewer.addCustom({ vertexArr: this.v, normalArr: this.n, faceArr: this.f, color: this.color, opacity: this.opacity }); this.v = []; this.n = []; this.f = []; }
    fan(P, N) { const o = this.v.length; P.forEach((p, i) => { this.v.push(v(p)); this.n.push(v(Array.isArray(N[0]) ? N[i] : N)); }); for (let i = 1; i < P.length - 1; i++) this.f.push(o, o + i, o + i + 1); }
  }
  // 凸多角形を半空間 n·x ≤ d で切る
  function clipPoly(P, n, d) {
    const out = [];
    for (let i = 0; i < P.length; i++) {
      const a = P[i], b = P[(i + 1) % P.length], x = dot(a, n) - d, y = dot(b, n) - d;
      if (x <= 0) out.push(a);
      if ((x < 0 && y > 0) || (x > 0 && y < 0)) out.push(add(a, mul(sub(b, a), x / (x - y))));
    }
    return out;
  }
  function disc(c, n, r, N = 56) {
    const u = unit(Math.abs(n[0]) < 0.9 ? cross(n, [1, 0, 0]) : cross(n, [0, 1, 0])), w = cross(n, u);
    return [...Array(N)].map((_, i) => { const t = 2 * Math.PI * i / N; return add(c, add(mul(u, r * Math.cos(t)), mul(w, r * Math.sin(t)))); });
  }
  // 中心 c・半径 r の球のうち、すべての半空間の内側にある部分を buf に加える。cap は切断面の断面用
  function putSphere(buf, cap, c, r, planes, lv) {
    const act = [];
    for (const q of planes) { const h = dot(q.n, c) - q.d; if (h >= r - 1e-6) return false; if (h > -r + 1e-6) act.push(q); }
    const M = sphere(lv), o = buf.v;
    if (!act.length) {
      buf.room(M.P.length);
      const s = buf.v.length;
      for (const p of M.P) { buf.v.push(v(add(c, mul(p, r)))); buf.n.push(v(p)); }
      for (const f of M.F) buf.f.push(s + f[0], s + f[1], s + f[2]);
      return true;
    }
    const W = M.P.map((p) => add(c, mul(p, r)));
    const out = W.map((p) => act.some((q) => dot(q.n, p) > q.d + 1e-9));
    let any = false;
    for (const f of M.F) {
      let P = [W[f[0]], W[f[1]], W[f[2]]];
      if (out[f[0]] || out[f[1]] || out[f[2]]) { for (const q of act) { P = clipPoly(P, q.n, q.d); if (P.length < 3) break; } }
      if (P.length < 3) continue;
      any = true;
      buf.room(8);
      buf.fan(P, P.map((p) => unit(sub(p, c))));
    }
    for (const q of act) {
      const h = q.d - dot(q.n, c), rr = Math.sqrt(Math.max(0, r * r - h * h));
      let P = disc(add(c, mul(q.n, h)), q.n, rr);
      for (const z of act) { if (z === q) continue; P = clipPoly(P, z.n, z.d); if (P.length < 3) break; }
      if (P.length < 3) continue;
      any = true;
      const b = q.cut ? cap : buf;
      b.room(64); b.fan(P, q.n);
    }
    return any && !!o;
  }
  const mix = (hex, t) => '#' + [1, 3, 5].map((i) => { const x = parseInt(hex.slice(i, i + 2), 16); return Math.round(x + (255 - x) * t).toString(16).padStart(2, '0'); }).join('');

  /* ---------- 描画 ---------- */
  function draw({ fit = false } = {}) {
    if (!C.active) return;
    const B = basis(), R = makeRegion(B), o = R.c;
    C.region = R;
    // 中心を原点に移した範囲・平面で描く
    const pl = R.pl.map((q) => ({ n: q.n, d: q.d - dot(q.n, o) }));
    const cp = C.cut ? cutPlane(B, R) : null;
    let cutQ = null;
    if (cp) { const s = C.flip ? -1 : 1; cutQ = { n: mul(cp.n, s), d: (cp.d - dot(cp.n, o)) * s, cut: true }; }
    const lines = Math.max(...R.V.map((p) => dist(p, o)));
    const im = images(B, R.lo, R.hi);
    viewer.removeAllShapes();
    const thick = Math.max(0.018, lines * 0.006);
    const cyl = (a, b, r, color) => viewer.addCylinder({ start: v(sub(a, o)), end: v(sub(b, o)), radius: r, color, fromCap: 1, toCap: 1 });
    R.E.forEach(([a, b]) => cyl(a, b, thick, '#8e8e93'));
    R.thin.forEach(([a, b]) => cyl(a, b, thick * 0.55, '#8e8e93'));

    const bufs = C.def.sp.map(([e]) => new Buf(Chem.color(e))), caps = C.def.sp.map(([e]) => new Buf(mix(Chem.color(e), 0.45)));
    const ball = C.style === 'ball', ks = ball ? 0.34 : 1;
    const seen = [];
    const planes = [...(C.style === 'cut' ? pl : []), ...(cutQ ? [cutQ] : [])];
    const lv = im.length > 160 ? 2 : 3;
    for (const x of im) {
      if (C.style !== 'cut' && !inside(R, x.p)) continue;
      const c = sub(x.p, o);
      if (putSphere(bufs[x.s], caps[x.s], c, C.r[x.s] * ks, planes, lv)) seen.push({ ...x, c });
    }
    bufs.forEach((b) => b.flush()); caps.forEach((b) => b.flush());
    if (ball) {
      const D = nearest(C.a), many = C.def.sp.filter((_, i) => present(i)).length > 1;
      const lim = (i, j) => { const q = C.def.sp[i][1] * C.def.sp[j][1]; if (many && (i === j || q > 0)) return 0; const m = Math.min(...D[i].filter((_, k) => !many || (k !== i && C.def.sp[i][1] * C.def.sp[k][1] <= 0))); return D[i][j] < m * 1.35 ? D[i][j] * 1.06 : 0; };
      const L = C.def.sp.map((_, i) => C.def.sp.map((__, j) => lim(i, j)));
      const lr = Math.max(0.03, Math.min(...C.r) * 0.1);
      for (let i = 0; i < seen.length; i++) for (let j = i + 1; j < seen.length; j++) {
        const m = L[seen[i].s][seen[j].s] || L[seen[j].s][seen[i].s];
        if (m && dist(seen[i].c, seen[j].c) < m) viewer.addCylinder({ start: v(seen[i].c), end: v(seen[j].c), radius: lr, color: '#a9adb8' });
      }
    }
    // 隙間：最大の内接球と、それを囲む多面体
    if (C.voids || C.guest) {
      const k = C.list[C.vsel];
      if (k) {
        const pts = [];
        for (let x = R.lo[0]; x <= R.hi[0]; x++) for (let y = R.lo[1]; y <= R.hi[1]; y++) for (let z = R.lo[2]; z <= R.hi[2]; z++)
          for (const w of k.pts) { const p = add(w.p, cart(B, [x, y, z])); if (inside(R, p, 0.02)) pts.push({ w, c: sub(p, o) }); }
        const G = new Buf(C.guest ? (C.gr <= k.r + 0.005 ? '#34c759' : '#ff3b30') : '#30d158', C.guest ? 1 : Electron.film(0.35)), GC = new Buf('#b7f0c6');
        const clip = C.style === 'cut' ? planes : cutQ ? [cutQ] : [];
        pts.forEach((p) => putSphere(G, GC, p.c, C.guest ? C.gr : k.r, clip, 2));
        G.flush(); GC.flush();
        const show = pts.filter((p) => !cutQ || dot(cutQ.n, p.c) <= cutQ.d).sort((p, q) => Chem.norm(p.c) - Chem.norm(q.c)).slice(0, 1);
        for (const p of show) {
          const N = p.w.near.map((d) => add(p.c, d)), L = [];
          for (let i = 0; i < N.length; i++) for (let j = i + 1; j < N.length; j++) L.push([dist(N[i], N[j]), N[i], N[j]]);
          const m = Math.min(...L.map((x) => x[0]));
          L.filter((x) => x[0] < m * 1.2).forEach(([, a, b]) => viewer.addCylinder({ start: v(a), end: v(b), radius: thick * 0.8, color: '#30d158', fromCap: 1, toCap: 1 }));
        }
      }
    }
    if (cp) {   // 切断面の輪郭
      const P = section(R, cp).map((p) => sub(p, o));
      P.forEach((p, i) => viewer.addCylinder({ start: v(p), end: v(P[(i + 1) % P.length]), radius: thick * 1.2, color: '#af52de', fromCap: 1, toCap: 1 }));
    }
    C.geo = { B, R, cp };
    if (fit) {
      // 大きさ合わせのために、範囲の頂点に見えない原子を置く
      const pad = C.style === 'full' ? Math.max(...C.r) : 0.2;
      viewer.removeAllModels();
      const m = viewer.addModel();
      m.addAtoms(R.V.map((p) => { const d = sub(p, o); const q = add(d, mul(unit(d), pad)); return { elem: 'He', x: q[0], y: q[1], z: q[2] }; }));
      m.setStyle({}, {});
      look([3, 1.05, 0.95]);
      fitView();
      viewer.setZoomLimits(lines + 6, 4000); viewer.setSlab(-400, 400);
      if (S.spin) viewer.spin('y', 0.6);
    }
    viewer.render();
    renderSection();
  }
  // 視線の向き（手前に向かうベクトル）と z 軸を上にした向きに合わせる
  function look(t) {
    t = unit(t);
    let up = Math.abs(t[2]) > 0.98 ? [0, 1, 0] : [0, 0, 1];
    const r = unit(cross(up, t)); up = cross(t, r);
    const m = [r, up, t], w4 = Math.sqrt(Math.max(0, 1 + m[0][0] + m[1][1] + m[2][2])) / 2;
    let q;
    if (w4 > 1e-3) q = [(m[2][1] - m[1][2]) / (4 * w4), (m[0][2] - m[2][0]) / (4 * w4), (m[1][0] - m[0][1]) / (4 * w4), w4];
    else { const x = Math.sqrt(Math.max(0, 1 + m[0][0] - m[1][1] - m[2][2])) / 2, y = Math.sqrt(Math.max(0, 1 - m[0][0] + m[1][1] - m[2][2])) / 2, z = Math.sqrt(Math.max(0, 1 - m[0][0] - m[1][1] + m[2][2])) / 2; q = [x, y * Math.sign(m[0][1] + m[1][0] || 1), z * Math.sign(m[0][2] + m[2][0] || 1), w4]; }
    const vw = viewer.getView(); viewer.setView([vw[0], vw[1], vw[2], vw[3], ...q]);
  }

  /* ---------- 断面図 ---------- */
  function section(R, cp) {
    const L = Math.max(...R.V.map((p) => dist(p, R.c))) * 4, c = add(R.c, mul(cp.n, cp.d - dot(cp.n, R.c)));
    let P = disc(c, cp.n, L, 4);
    for (const q of R.pl) { P = clipPoly(P, q.n, q.d + 1e-6); if (P.length < 3) return []; }
    // 頂点を通る面では同じ点が重なるので、まとめてから辺を数える
    P = P.filter((p, i) => dist(p, P[(i + 1) % P.length]) > 1e-3);
    P = P.filter((p, i) => { const a = sub(p, P[(i + P.length - 1) % P.length]), b = sub(P[(i + 1) % P.length], p); return Chem.norm(cross(unit(a), unit(b))) > 1e-3; });
    return P.length < 3 ? [] : P;
  }
  function renderSection() {
    const box = $('#cSection');
    if (!C.cut || !C.geo?.cp) { box.innerHTML = ''; return; }
    const { B, R, cp } = C.geo, P = section(R, cp);
    if (P.length < 3) { box.innerHTML = '<div class="sub">切断面が範囲の外にあります。</div>'; return; }
    // 「切り口を正面から見る」と同じ向きに描く
    const n = cp.n, t = mul(n, C.flip ? -1 : 1), u = unit(cross(Math.abs(t[2]) > 0.98 ? [0, 1, 0] : [0, 0, 1], t));
    const w = cross(t, u), at = (p) => { const d = sub(p, R.c); return [dot(d, u), -dot(d, w)]; };
    const Q = P.map(at), xs = Q.map((p) => p[0]), ys = Q.map((p) => p[1]);
    const x0 = Math.min(...xs), y0 = Math.min(...ys), W = Math.max(...xs) - x0, H = Math.max(...ys) - y0, m = Math.max(W, H) * 0.03;
    const cs = images(B, R.lo.map((x) => x - 1), R.hi.map((x) => x + 1)).map((x) => ({ x, h: dot(x.p, n) - cp.d })).filter(({ x, h }) => Math.abs(h) < C.r[x.s] - 1e-3)
      .map(({ x, h }) => { const [a, b] = at(x.p), r = Math.sqrt(C.r[x.s] ** 2 - h * h); return Math.abs(a - x0 - W / 2) < W / 2 + r && Math.abs(b - y0 - H / 2) < H / 2 + r ? { a, b, r, s: x.s, mid: Math.abs(h) < 0.02 } : null; }).filter(Boolean);
    const poly = Q.map((p) => p.map((x) => x.toFixed(3)).join(',')).join(' '), sw = Math.max(W, H) * 0.006;
    box.innerHTML = `<svg viewBox="${(x0 - m).toFixed(3)} ${(y0 - m).toFixed(3)} ${(W + 2 * m).toFixed(3)} ${(H + 2 * m).toFixed(3)}" fill="none"><defs><clipPath id="cClip"><polygon points="${poly}"/></clipPath></defs>
      <g clip-path="url(#cClip)">${cs.map((c) => `<circle cx="${c.a.toFixed(3)}" cy="${c.b.toFixed(3)}" r="${c.r.toFixed(3)}" fill="${mix(Chem.color(C.def.sp[c.s][0]), 0.25)}" stroke="${Chem.color(C.def.sp[c.s][0])}" stroke-width="${sw}"/>${c.mid ? `<circle cx="${c.a.toFixed(3)}" cy="${c.b.toFixed(3)}" r="${(sw * 2.2).toFixed(3)}" fill="#1c1c1e" stroke="none"/>` : ''}`).join('')}</g>
      <polygon points="${poly}" stroke="var(--purple)" stroke-width="${(sw * 1.6).toFixed(3)}"/></svg>`;
    const area = Q.reduce((s, p, i) => { const q = Q[(i + 1) % Q.length]; return s + p[0] * q[1] - q[0] * p[1]; }, 0) / 2;
    box.insertAdjacentHTML('beforeend', `<div class="sub">断面は ${Q.length} 角形、面積 ${Math.abs(area).toFixed(1)} Å²。黒い点は、中心が面の上にある原子。円の大きさは切り口の実寸の比</div>`);
  }

  /* ---------- 数値と考察 ---------- */
  const spName = ([e, q]) => `${e}${q ? `<sup>${Math.abs(q) > 1 ? Math.abs(q) : ''}${q > 0 ? '+' : '−'}</sup>` : ''}`;
  const counts = () => { const c = {}; C.def.at.forEach(([s]) => { const e = C.def.sp[s][0]; c[e] = (c[e] || 0) + 1; }); return c; };
  function stats() {
    const V = vol(basis()), mass = C.def.at.reduce((s, x) => s + weight(C.def.sp[x[0]][0]), 0);
    const fill = C.def.at.reduce((s, x) => s + 4 / 3 * Math.PI * C.r[x[0]] ** 3, 0) / V;
    const D = nearest(C.a), touch = [], over = [];
    D.forEach((row, i) => row.forEach((d, j) => { if (j < i || !isFinite(d)) return; const g = d - C.r[i] - C.r[j]; if (g < -0.02) over.push([i, j, g]); else if (g < 0.012) touch.push([i, j]); }));
    return { V, rho: mass / NA / (V * 1e-24), fill, touch, over };
  }
  function ratioVerdict(st) {
    const sp = C.def.sp, on = sp.map((_, i) => i).filter(present);
    if (on.length !== 2 || !sp[on[0]][1] || !sp[on[1]][1]) return '';
    const [cat, an] = sp[on[0]][1] > 0 ? on : [on[1], on[0]], rc = C.r[cat], ra = C.r[an], x = Math.min(rc, ra) / Math.max(rc, ra);
    const cn = coordination(rc <= ra ? cat : an)?.n, lim = { 8: 0.732, 6: 0.414, 4: 0.225 }[cn];
    const want = x >= 0.732 ? '8 配位（塩化セシウム型）' : x >= 0.414 ? '6 配位（塩化ナトリウム型）' : x >= 0.225 ? '4 配位（閃亜鉛鉱型）' : '3 配位以下';
    const has = (i, j) => st.touch.some(([p, q]) => (p === i && q === j) || (p === j && q === i));
    const big = rc <= ra ? an : cat;
    let s;
    if (has(cat, an) && has(big, big)) s = 'ちょうど<b>限界半径比</b>です。陽イオンと陰イオン、大きいイオンどうしが同時に接しています。';
    else if (has(cat, an)) s = '<span class="ok">陽イオンと陰イオンが接しています。</span>反対符号のイオンが触れ合うので、この構造は安定です。';
    else if (has(big, big)) s = '<span class="ng">大きいイオンどうしが接し、小さいイオンは隙間で浮いています。</span>反発が勝つので、配位数の小さい構造のほうが安定です。';
    else if (st.over.length) s = '<span class="ng">イオンが重なっています。</span>格子定数を大きくするか、半径を小さくしてください。';
    else s = 'どのイオンも接していません。格子定数を小さくできます。';
    return `<div class="item"><div class="hd"><b>半径比 ${x.toFixed(3)}</b><span class="r">${lim ? `限界 ${lim}` : ''}</span></div><div class="sub">${s}<br>半径比だけから予想される構造：${want}${lim && x < lim ? '' : ''}</div></div>`;
  }
  function renderInfoPanel() {
    const d = C.def, st = stats(), sp = d.sp;
    const cn = sp.map((s, i) => { const k = present(i) && coordination(i); return k ? `${spName(s)} の配位数 <b>${k.n}</b>（${spName(sp[k.s])} まで ${k.d.toFixed(3)} Å）` : ''; }).filter(Boolean).join('<br>');
    const cnt = {}; d.at.forEach((x) => { cnt[x[0]] = (cnt[x[0]] || 0) + 1; });
    $('#cInfo').innerHTML = `単位格子の中の粒子：${Object.entries(cnt).map(([s, n]) => `${spName(sp[s])} <b>${n}</b> 個`).join('、')}<br>${cn}<br>格子定数 a ＝ <b>${C.a.toFixed(3)}</b> Å（${(C.a / 10).toFixed(4)} nm）<br>充填率 <b>${st.over.length ? '—' : (st.fill * 100).toFixed(1)}</b> ${st.over.length ? '（球が重なっている）' : '%'}　密度 <b>${st.rho.toFixed(2)}</b> g/cm³`;
    const r = ratioVerdict(st);
    $('#cRatio').innerHTML = r + (st.touch.length ? `<div class="item"><div class="sub" style="margin:0">接している組：${st.touch.map(([i, j]) => `${spName(sp[i])}–${spName(sp[j])}`).join('、')}</div></div>` : '');
    board(st);
  }
  function board(st) {
    if (!C.active) return;
    const d = C.def, one = Object.entries(counts()).reduce((s, [e, n]) => s + weight(e) * n, 0) / (d.Z || 1);
    $('#board').hidden = false; $('#empty').hidden = true;
    $('#bdSub').textContent = '結晶格子';
    const k = $('#bdName'); k.textContent = d.ja; k.className = 'large-title' + (d.ja.length > 14 ? ' long' : '');
    $('#bdEn').textContent = d.type;
    $('#bdFormula').innerHTML = subFormula(d.f);
    $('#bdMw').textContent = one.toFixed(2);
    const c = $('#bdChir'); c.className = 'fact chir'; c.textContent = `a ＝ ${C.a.toFixed(2)} Å・${st.rho.toFixed(2)} g/cm³`;
    $('#stAtoms').textContent = d.at.length; $('#stBonds').textContent = '–'; $('#stStereo').textContent = '–';
    document.title = `${d.ja}の結晶 — Molecule`;
  }
  const kindName = (k) => (k.cn === 6 && k.flat ? 'つぶれた八面体の隙間' : `${SHAPE[k.cn] || `${k.cn} 配位`}の隙間`);
  function renderVoids() {
    C.list = findVoids();
    if (C.vsel >= C.list.length) C.vsel = 0;
    const sp = C.def.sp, on = sp.map((_, i) => i).filter(present);
    $('#cHost').innerHTML = on.length < 2 ? '' : `<div class="presets">${on.map((i) => `<button type="button" class="mini-btn${C.host === i ? ' on' : ''}" data-h="${i}">${spName(sp[i])} がつくる隙間</button>`).join('')}<button type="button" class="mini-btn${C.host === 'all' ? ' on' : ''}" data-h="all">すべての原子の隙間</button></div>`;
    $('#cVoidList').innerHTML = C.list.length ? C.list.map((k, i) => {
      const occ = k.pts.filter((p) => p.occ != null), e = occ[0] && spName(sp[occ[0].occ]);
      return `<div class="item click${i === C.vsel ? ' on' : ''}" data-v="${i}"><div class="hd"><b>${kindName(k)}</b><span class="r">単位格子に ${k.pts.length} 個</span></div>
        <div class="sub">配位数 ${k.cn}・入る球の半径は最大 <b>${k.r.toFixed(3)} Å</b>（まわりの粒子の ${(k.r / k.hr).toFixed(3)} 倍）${C.host !== 'all' && on.length > 1 ? `<br>${occ.length ? `${e} が ${occ.length} 個を占めている${occ.length < k.pts.length ? `（空き ${k.pts.length - occ.length} 個）` : ''}` : '空いている'}` : ''}</div></div>`;
    }).join('') : '<div class="item"><div class="sub" style="margin:0">球の入る隙間はありません。</div></div>';
    renderGuest();
  }
  // 隙間に入れるイオンの大きさの考察
  function renderGuest() {
    const k = C.list[C.vsel], box = $('#cGuest');
    if (!k) { box.innerHTML = ''; $('#cFit').innerHTML = ''; return; }
    const g = C.gr, x = g / k.hr, grow = (k.hr + g) / (k.hr + k.r) - 1, gap = k.r - g;
    const near = GUEST.map((z) => [Math.abs(z[2] - g), z]).sort((a, b) => a[0] - b[0])[0];
    const nm = near[0] < 0.006 ? `${near[1][0]}${near[1][1] ? `<sup>${near[1][1].replace('-', '−')}</sup>` : ''} ` : '';
    box.innerHTML = `<div class="item"><div class="hd"><b>${nm}半径 ${g.toFixed(2)} Å</b><span class="r">${gap >= -0.005 ? '<span class="ok">入る</span>' : '<span class="ng">入らない</span>'}</span></div><div class="sub">${
      Math.abs(gap) <= 0.005 ? '隙間とちょうど同じ大きさで、まわりのすべての粒子に接します。'
        : gap > 0 ? `まわりの粒子との間に ${gap.toFixed(3)} Å の余裕があります。格子は広がりませんが、粒子どうしは触れません。`
          : `まわりの粒子を押しのける必要があります。${k.flat ? '八面体がつぶれているので、短い軸の方向に' : '均等に広げると'}格子は約 ${(grow * 100).toFixed(1)}% 広がります。`}
      <br>半径比 ${x.toFixed(3)}：${x >= 0.732 ? '8 配位の隙間（立方体）が最も合う' : x >= 0.414 ? '6 配位の隙間（八面体）が最も合う' : x >= 0.225 ? '4 配位の隙間（四面体）が最も合う' : 'どの隙間でも浮く'}</div></div>`;
    $('#cFit').innerHTML = `<table class="fit"><thead><tr><th>入れる粒子</th><th>半径</th>${C.list.slice(0, 3).map((q) => `<th>${SHAPE[q.cn] || q.cn + ' 配位'}<br>${q.r.toFixed(2)}</th>`).join('')}</tr></thead><tbody>${GUEST.map(([e, q, r]) =>
      `<tr data-g="${r}"${Math.abs(r - g) < 0.006 ? ' class="on"' : ''}><td>${e}${q ? `<sup>${q}</sup>` : ''}</td><td>${r.toFixed(2)}</td>${C.list.slice(0, 3).map((z) => { const ok = r <= z.r + 0.005, w = ((z.hr + r) / (z.hr + z.r) - 1) * 100; return `<td class="${ok ? 'ok' : w < 5 ? 'mid' : 'ng'}">${ok ? '入る' : `+${w.toFixed(0)}%`}</td>`; }).join('')}</tr>`).join('')}</tbody></table>`;
  }

  /* ---------- 操作パネル ---------- */
  const R_SL = (i) => ({ key: `cr${i}`, label: '', note: '', min: 0.3, max: 2.6, step: 0.01, icon: 'ball', fmt: (x) => `${x.toFixed(2)} Å` });
  function slider(host, d, val, fn) {
    host.insertAdjacentHTML('beforeend', sliderHTML(d, val));
    const r = $(`#s-${d.key}`), o = $(`#v-${d.key}`);
    syncRangeFill(r);
    r.addEventListener('input', () => { o.textContent = d.fmt(+r.value); syncRangeFill(r); fn(+r.value); });
    return (x) => { r.value = x; o.textContent = d.fmt(x); syncRangeFill(r); };
  }
  let raf = 0, setA = null, setPos = null, setG = null;
  const later = (fn) => { cancelAnimationFrame(raf); raf = requestAnimationFrame(fn); };
  function recompute(fit) {
    if (C.autoA) { C.a = contactA(); setA?.(C.a); }
    renderInfoPanel(); renderVoids(); draw({ fit });
  }
  function select(key, def, keep) {
    C.key = key; C.def = def || DB[key];
    if (!keep) { C.r = C.def.sp.map((s) => s[2]); C.host = C.def.host ?? 0; C.vsel = 0; }
    if (!C.def.hex && C.range === 'hex') C.range = '1';
    if (!keep) { C.autoA = !C.def.cell; if (C.def.cell) C.a = C.def.cell[0]; }
    buildRadius();
    $$('#cList [data-k]').forEach((el) => el.classList.toggle('on', el.dataset.k === key));
    const hx = $('#cRange [data-range=hex]'); hx.hidden = !C.def.hex;
    seg('#cRange', 'range', C.range);
    recompute(true);
    renderEditor();
  }
  const seg = (sel, attr, val) => $$(`${sel} button`).forEach((b) => b.classList.toggle('on', b.dataset[attr] === String(val)));
  function buildRadius() {
    const box = $('#cRadius');
    box.innerHTML = '';
    C.def.sp.forEach((s, i) => {
      if (!present(i)) return;
      const d = { ...R_SL(i), label: `${spName(s)} の半径`, note: `もとの値 ${s[2].toFixed(2)} Å` };
      slider(box, { ...d, label: `${s[0]} の半径` }, C.r[i], (x) => { C.r[i] = x; later(() => recompute()); });
      box.lastElementChild.querySelector('.sc-head span').innerHTML = d.label;
      const t = document.createElement('span'); t.className = 'tick'; t.style.setProperty('--tf', (s[2] - d.min) / (d.max - d.min)); $(`#s-${d.key}`).parentElement.appendChild(t);
    });
    setA = slider(box, { key: 'ca', label: '格子定数 a', note: '自動をオフにすると動かせます', min: 2, max: 9, step: 0.01, icon: 'grid', fmt: (x) => `${x.toFixed(2)} Å` }, C.a, (x) => { C.a = x; C.autoA = false; $('#cAuto').checked = false; later(() => recompute()); });
    $('#cAuto').checked = C.autoA;
  }

  /* ---------- 自分で格子を作る ---------- */
  const saved = () => store.get('ml.crystals', []);
  function renderList() {
    const g = {};
    Object.entries(DB).forEach(([k, d]) => { (g[d.g] ||= []).push([k, d]); });
    $('#cList').innerHTML = Object.entries(g).map(([n, L]) => `<h3>${n}</h3><div class="presets left">${L.map(([k, d]) => `<button type="button" class="mini-btn${k === C.key ? ' on' : ''}" data-k="${k}" title="${d.type}">${d.ja}</button>`).join('')}</div>`).join('') +
      (saved().length ? `<h3>作った結晶</h3><div class="presets left">${saved().map((d) => `<button type="button" class="mini-btn${C.key === 'u' + d.id ? ' on' : ''}" data-k="u${d.id}">${esc(d.ja)}</button>`).join('')}</div>` : '');
  }
  const formulaOf = (d) => { const c = {}; d.at.forEach(([s]) => { c[d.sp[s][0]] = (c[d.sp[s][0]] || 0) + 1; }); const n = Object.values(c), gcd = (a, b) => (b ? gcd(b, a % b) : a), k = n.reduce(gcd, 0) || 1; return { f: Object.entries(c).map(([e, x]) => e + (x / k > 1 ? x / k : '')).join(''), Z: k }; };
  // 今の結晶を写して、編集できる形にする
  function toCustom() {
    if (C.def.custom) return;
    const B = basis(), L = B.map(Chem.norm), ang = (x, y) => Chem.DEG * Math.acos(dot(x, y) / Chem.norm(x) / Chem.norm(y));
    const d = JSON.parse(JSON.stringify(C.def));
    delete d.hex; delete d.bcc; delete d.ca; delete d.metal;
    d.sp.forEach((s, i) => { s[2] = C.r[i]; });
    Object.assign(d, { custom: true, id: Date.now(), ja: `${C.def.ja}（編集）`, type: '自分で作った格子', cell: [...L, ang(B[1], B[2]), ang(B[0], B[2]), ang(B[0], B[1])].map((x) => Math.round(x * 1000) / 1000) });
    select('custom', d);
  }
  function renderEditor() {
    const d = C.def, on = !!d.custom;
    $('#cEdit').hidden = !on; $('#cMake').parentElement.hidden = on;
    if (!on) return;
    $('#cName').value = d.ja;
    $('#cCell').innerHTML = ['a', 'b', 'c', 'α', 'β', 'γ'].map((n, i) => `<label class="cellin"><span>${n}</span><input class="inline-input" type="number" step="${i < 3 ? 0.01 : 1}" min="${i < 3 ? 1 : 30}" max="${i < 3 ? 20 : 150}" value="${d.cell[i]}" data-c="${i}"><small>${i < 3 ? 'Å' : '°'}</small></label>`).join('');
    $('#cAtoms').innerHTML = d.at.map(([s, x, y, z], i) => `<div class="item atomrow"><input class="inline-input el" value="${d.sp[s][0]}" maxlength="2" data-i="${i}" data-f="e" aria-label="元素">${[x, y, z].map((t, j) => `<input class="inline-input" value="${+t.toFixed(4)}" data-i="${i}" data-f="${j}" inputmode="decimal" aria-label="${'xyz'[j]}">`).join('')}<button type="button" class="mini-btn danger" data-del="${i}" aria-label="削除">削除</button></div>`).join('');
  }
  function edited(fit) {
    const d = C.def;
    Object.assign(d, formulaOf(d));
    d.sp.forEach((s, i) => { s[2] = C.r[i] ?? s[2]; });
    C.a = d.cell[0]; C.autoA = false;
    if (C.host !== 'all' && !present(C.host)) C.host = d.at[0]?.[0] ?? 0;
    buildRadius(); recompute(fit); renderEditor();
  }
  const num = (s) => { const m = /^\s*(-?[\d.]+)\s*\/\s*([\d.]+)\s*$/.exec(s); return m ? +m[1] / +m[2] : parseFloat(s); };   // 1/3 のような分数も受け付ける

  function bind() {
    C.def = DB.nacl; C.r = C.def.sp.map((s) => s[2]);
    $('#cList').addEventListener('click', (e) => { const b = e.target.closest('[data-k]'); if (!b) return; const k = b.dataset.k; if (k[0] === 'u') { const d = saved().find((x) => 'u' + x.id === k); if (d) select(k, d); } else select(k); });
    const sg = (sel, attr, key, fit) => $(sel).addEventListener('click', (e) => { const b = e.target.closest('button'); if (!b) return; C[key] = b.dataset[attr]; seg(sel, attr, C[key]); draw({ fit }); });
    sg('#cStyle', 'style', 'style'); sg('#cRange', 'range', 'range', true);
    seg('#cStyle', 'style', C.style); seg('#cRange', 'range', C.range);
    $('#cAuto').addEventListener('change', () => { C.autoA = $('#cAuto').checked; recompute(); });
    $('#cReset2').addEventListener('click', () => { if (C.def.custom) return; select(C.key); });

    // 隙間
    const toBall = () => { if (C.style !== 'ball' && !C.cut) { C.style = 'ball'; seg('#cStyle', 'style', 'ball'); } };
    $('#tVoid').addEventListener('change', () => { C.voids = $('#tVoid').checked; if (C.voids) toBall(); draw(); });
    $('#tGuest').addEventListener('change', () => { C.guest = $('#tGuest').checked; if (C.guest) toBall(); draw(); });
    $('#cHost').addEventListener('click', (e) => { const b = e.target.closest('[data-h]'); if (!b) return; C.host = b.dataset.h === 'all' ? 'all' : +b.dataset.h; C.vsel = 0; renderVoids(); draw(); });
    $('#cVoidList').addEventListener('click', (e) => { const b = e.target.closest('[data-v]'); if (!b) return; C.vsel = +b.dataset.v; if (!C.guest && !C.voids) { C.voids = true; $('#tVoid').checked = true; toBall(); } $$('#cVoidList .item').forEach((x) => x.classList.toggle('on', x === b)); renderGuest(); draw(); });
    setG = slider($('#cGuestSl'), { key: 'cg', label: '入れる粒子の半径', note: '隙間の大きさと比べます', min: 0.2, max: 2.2, step: 0.01, icon: 'ball', fmt: (x) => `${x.toFixed(2)} Å` }, C.gr, (x) => { C.gr = x; guestOn(); });
    const guestOn = () => { if (!C.guest) { C.guest = true; $('#tGuest').checked = true; toBall(); } later(() => { renderGuest(); draw(); }); };
    $('#cFit').addEventListener('click', (e) => { const r = e.target.closest('[data-g]'); if (!r) return; C.gr = +r.dataset.g; setG(C.gr); guestOn(); });

    // 切断
    const cutOn = () => { if (!C.cut) { C.cut = true; $('#tCut').checked = true; } };
    const H = () => { $$('#cHkl input').forEach((el, i) => { el.value = C.normal ? '' : C.hkl[i]; el.placeholder = C.normal ? '–' : ''; }); $$('#cMiller button').forEach((b) => b.classList.toggle('on', !C.normal && b.dataset.m === C.hkl.join(','))); cutNote(); };
    // 面を選んだときは、中央にいちばん近い原子の層を通る位置から始める
    const snap = () => {
      const B = basis(), R = makeRegion(B); C.pos = 0;
      const cp = cutPlane(B, R), mid = cp.d, half = (cp.hi - cp.lo) / 2;
      const h = images(B, R.lo, R.hi).filter((x) => inside(R, x.p)).map((x) => dot(x.p, cp.n) - mid).sort((a, b) => Math.abs(a) - Math.abs(b) || a - b)[0];
      if (h != null && Math.abs(h) < half * 0.6) C.pos = h / half;
      setPos?.(C.pos);
    };
    const cutNote = () => { const cp = C.geo?.cp; $('#cCutNote').textContent = !C.cut ? '' : `${C.normal ? `法線 (${C.normal.map((x) => x.toFixed(2)).join(', ')}) の面` : `ミラー指数 (${C.hkl.join(' ')}) の面`}${cp ? `・範囲の端から ${(cp.d - cp.lo).toFixed(2)} Å（全体 ${(cp.hi - cp.lo).toFixed(2)} Å）` : ''}`; };
    $('#tCut').addEventListener('change', () => { C.cut = $('#tCut').checked; if (C.cut && !C.pos && !C.normal) snap(); draw(); H(); });
    $('#tFlip').addEventListener('change', () => { C.flip = $('#tFlip').checked; cutOn(); draw(); });
    $('#cMiller').addEventListener('click', (e) => { const b = e.target.closest('button'); if (!b) return; C.hkl = b.dataset.m.split(',').map(Number); C.normal = null; snap(); cutOn(); draw(); H(); });
    $('#cHkl').addEventListener('change', () => { const x = $$('#cHkl input').map((el) => parseFloat(el.value) || 0); if (!x.some(Boolean)) { toast('面を決められません', 'h k l のどれかを 0 以外にしてください。', 'err'); return; } C.hkl = x; C.normal = null; snap(); cutOn(); draw(); H(); });
    $('#cViewCut').addEventListener('click', () => { C.normal = unit(viewAxes().toward); cutOn(); draw(); H(); });
    $('#cFace').addEventListener('click', () => { if (!C.geo?.cp) { cutOn(); draw(); H(); } look(mul(C.geo.cp.n, C.flip ? -1 : 1)); viewer.render(); });
    setPos = slider($('#cPos'), { key: 'cp', label: '切る位置', note: '面に垂直な向きに動かします', min: -1, max: 1, step: 0.01, icon: 'grid', fmt: (x) => `${x > 0 ? '+' : x < 0 ? '−' : ''}${Math.abs(x * 100).toFixed(0)}%` }, 0, (x) => { C.pos = x; cutOn(); later(() => { draw(); cutNote(); }); });
    H();

    // 作成
    $('#cMake').addEventListener('click', toCustom);
    $('#cName').addEventListener('input', () => { C.def.ja = $('#cName').value || '新しい結晶'; board(stats()); });
    $('#cCell').addEventListener('change', (e) => { const i = +e.target.dataset.c, x = parseFloat(e.target.value), [lo, hi] = i < 3 ? [1, 20] : [30, 150]; if (!(x >= lo && x <= hi)) { e.target.value = C.def.cell[i]; return; } const old = C.def.cell[i]; C.def.cell[i] = x; const B = basis(C.def, C.def.cell[0]); if (vol(B) < 1 || !isFinite(vol(B))) { C.def.cell[i] = old; toast('この角度では格子を作れません', '', 'err'); } edited(true); });
    $('#cAtoms').addEventListener('change', (e) => {
      const { i, f } = e.target.dataset, at = C.def.at[+i];
      if (!at) return;
      if (f === 'e') {
        const t = e.target.value.trim(), el = t ? t[0].toUpperCase() + t.slice(1).toLowerCase() : '';
        if (!ELEMENTS.has(el)) { toast('元素記号ではありません', '', 'err'); renderEditor(); return; }
        let k = C.def.sp.findIndex((s) => s[0] === el);
        if (k < 0) { k = C.def.sp.push([el, 0, Builder.COV[el] || 1.3]) - 1; C.r[k] = C.def.sp[k][2]; }
        at[0] = k;
      } else { const x = num(e.target.value); if (!isFinite(x)) { renderEditor(); return; } at[+f + 1] = ((x % 1) + 1) % 1; }
      edited();
    });
    $('#cAtoms').addEventListener('click', (e) => { const b = e.target.closest('[data-del]'); if (!b) return; if (C.def.at.length < 2) { toast('原子は 1 個以上必要です', '', 'err'); return; } C.def.at.splice(+b.dataset.del, 1); edited(); });
    $('#cAdd').addEventListener('click', () => {
      // まだ何も置いていない所のうち、いちばん広い隙間に置く
      const h = C.host; C.host = 'all'; const v0 = findVoids()[0]; C.host = h;
      C.def.at.push([C.def.at[C.def.at.length - 1][0], ...(v0 ? v0.pts[0].f : [0.5, 0.5, 0.5])]); edited();
    });
    $('#cSave').addEventListener('click', () => { const d = C.def; d.sp.forEach((s, i) => { s[2] = C.r[i]; }); d.cell = d.cell.map((x, i) => (i < 3 ? x * C.a / d.cell[0] : x)); const L = saved().filter((x) => x.id !== d.id); L.unshift(JSON.parse(JSON.stringify(d))); store.set('ml.crystals', L.slice(0, 50)); C.key = 'u' + d.id; renderList(); renderEditor(); toast('結晶を保存しました', d.ja, 'ok'); });
    $('#cDel').addEventListener('click', () => { store.set('ml.crystals', saved().filter((x) => x.id !== C.def.id)); select('nacl'); renderList(); });
    renderList();
  }

  /* ---------- 開く・閉じる ---------- */
  function open() {
    if (C.active) return;
    C.active = true;
    LB.pool.forEach((el) => { el.style.display = 'none'; }); LB.rings.forEach((el) => { el.style.display = 'none'; });
    viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllSurfaces();
    select(C.key, C.def, true);
  }
  function close(restore = true) {
    if (!C.active) return;
    C.active = false;
    viewer.removeAllShapes(); viewer.removeAllModels();
    if (!restore) return;
    if (S.model) { renderModel({ resetView: true }); renderStereoPanel(); renderInfo(); }
    else { $('#board').hidden = true; $('#empty').hidden = false; viewer.render(); document.title = 'Molecule'; }
  }
  return { DB, bind, open, close, draw, select, get active() { return C.active; }, get name() { return `${C.def.ja}の結晶`; }, _C: C, findVoids, stats, coordination };
})();
