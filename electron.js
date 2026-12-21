'use strict';
/* 電子の計算と 3D 表示：価電子・孤立電子対・配位結合・σ/π 結合・共鳴構造の列挙。
   app.js の状態 S と viewer は、呼ばれたときに参照する（読み込み順は app.js より前） */
const Electron = (() => {
  const { sub, add, mul, dot, cross, unit, dist } = Chem;

  // 価電子の数（典型元素だけ。遷移元素は数えない）
  const VE = { H: 1, He: 2, Li: 1, Be: 2, B: 3, C: 4, N: 5, O: 6, F: 7, Ne: 8, Na: 1, Mg: 2, Al: 3, Si: 4, P: 5, S: 6, Cl: 7, Ar: 8,
    K: 1, Ca: 2, Ga: 3, Ge: 4, As: 5, Se: 6, Br: 7, Kr: 8, Sn: 4, Sb: 5, Te: 6, I: 7, Xe: 8 };
  const EN = { H: 2.2, B: 2.0, C: 2.55, N: 3.04, O: 3.44, F: 3.98, Si: 1.9, P: 2.19, S: 2.58, Cl: 3.16, Se: 2.55, Br: 2.96, I: 2.66 };
  const COL = { sigma: '#4aa8ff', piA: '#ff5c7f', piB: '#8583ff', lone: '#30d158', dative: '#ff9f0a' };
  const isMetal = (e) => !VE[e];

  /* ---------- 結合のグラフ（原子・形式電荷・結合次数） ---------- */
  function graph() {
    const m = S.mol, G = { atoms: [], bonds: [] };
    if (m) {
      const n = m.getAllAtoms();
      for (let i = 0; i < n; i++) G.atoms.push({ e: m.getAtomLabel(i), q: m.getAtomCharge(i) });
      for (let b = 0; b < m.getAllBonds(); b++) G.bonds.push({ a: m.getBondAtom(0, b), b: m.getBondAtom(1, b), o: m.getBondOrder(b) || 1 });
    } else {
      S.atoms.forEach((a) => G.atoms.push({ e: a.elem, q: 0 }));
      S.atoms.forEach((a, i) => a.bonds.forEach((j, k) => { if (i < j) G.bonds.push({ a: i, b: j, o: a.bondOrder?.[k] || 1 }); }));
    }
    link(G);
    // 作成中の分子には電荷の情報が無いので、結合の数から形式電荷を補う
    G.atoms.forEach((a, i) => {
      if (a.q || G.adj[i].some((n) => isMetal(G.atoms[n.j].e))) return;
      const s = orderSum(G, i);
      if ((a.e === 'N' && s === 4) || (a.e === 'O' && s === 3)) a.q = 1;
      else if ((a.e === 'B' || a.e === 'Al') && s === 4) a.q = -1;
    });
    return G;
  }
  function link(G) {
    G.adj = G.atoms.map(() => []);
    G.bonds.forEach((b, k) => { G.adj[b.a].push({ j: b.b, k }); G.adj[b.b].push({ j: b.a, k }); });
    return G;
  }
  const orderSum = (G, i, o) => G.adj[i].reduce((s, n) => s + (o ? o[n.k] : G.bonds[n.k].o), 0);

  // 孤立電子対と不対電子。金属に配位している電子対は「配位結合」に使われているので除く
  function lone(G, i, o, q) {
    const { e } = G.atoms[i];
    if (isMetal(e)) return { lp: 0, rad: 0, unknown: true };
    let s = 0, given = 0;
    for (const n of G.adj[i]) if (isMetal(G.atoms[n.j].e)) given++; else s += o ? o[n.k] : G.bonds[n.k].o;
    const nb = VE[e] - (q ? q[i] : G.atoms[i].q) - s - 2 * given;
    return nb <= 0 ? { lp: 0, rad: 0 } : { lp: Math.floor(nb / 2), rad: nb % 2 };
  }

  /* ---------- 配位結合：電子対を出す側 d → 受け取る側 a ---------- */
  function dative(G) {
    const out = [], used = new Set();
    const put = (d, a, k) => { if (!used.has(k)) { used.add(k); out.push({ d, a, k }); } };
    G.bonds.forEach((b, k) => {
      const A = G.atoms[b.a], B = G.atoms[b.b];
      if (isMetal(A.e) !== isMetal(B.e)) { put(isMetal(A.e) ? b.b : b.a, isMetal(A.e) ? b.a : b.b, k); return; }
      if (isMetal(A.e)) return;
      // 陽電荷 1 につき 1 本：硝酸イオンでは N→O が 1 本、残りの O⁻ は共有結合
      const free = (d) => out.filter((x) => x.d === d).length < G.atoms[d].q;
      if (A.q > 0 && B.q < 0) { if (free(b.a)) put(b.a, b.b, k); } else if (B.q > 0 && A.q < 0 && free(b.b)) put(b.b, b.a, k);
    });
    G.atoms.forEach((a, i) => {
      if (out.some((x) => x.d === i || x.a === i)) return;
      const ns = G.adj[i];
      const last = (es) => [...ns].reverse().find((n) => es.includes(G.atoms[n.j].e) && G.bonds[n.k].o === 1);
      if (a.q > 0 && ['N', 'O', 'P', 'S'].includes(a.e)) {
        const multi = ns.some((n) => G.bonds[n.k].o > 1);
        const h = last(['H']) || (multi ? null : last(['C']));
        if (h) put(i, h.j, h.k);
      } else if (a.q < 0 && ['B', 'Al'].includes(a.e) && ns.length === 4) {
        const h = last(['F', 'Cl', 'O', 'H', 'C']);
        if (h) put(h.j, i, h.k);
      }
    });
    return out;
  }

  /* ---------- π 結合の向き（p 軌道の軸） ---------- */
  function piNormals(G, X, orders) {
    const o = orders || G.bonds.map((b) => b.o);
    const res = new Map();
    const multi = G.bonds.map((b, k) => k).filter((k) => o[k] > 1.01);
    const side = (k) => {
      const { a, b } = G.bonds[k], ax = unit(sub(X[b], X[a]));
      let best = null, bl = 0.25;
      for (const [c, other] of [[a, b], [b, a]]) for (const n of G.adj[c]) {
        if (n.j === other) continue;
        const w = cross(ax, unit(sub(X[n.j], X[c]))), l = Chem.norm(w);
        if (l > bl) { bl = l; best = mul(w, 1 / l); }
      }
      return { ax, n: best };
    };
    const rest = [];
    let ref = null;   // 同じ分子の中で表と裏の向きをそろえる
    for (const k of multi) {
      const s = side(k);
      if (!s.n) { rest.push(k); continue; }
      if (ref && dot(ref, s.n) < 0) s.n = mul(s.n, -1);
      ref = ref || s.n;
      res.set(k, o[k] > 2 ? [s.n, cross(s.ax, s.n)] : [s.n]);
    }
    for (let guard = 0; rest.length && guard < 50; guard++) {
      const i = Math.max(0, rest.findIndex((k) => [G.bonds[k].a, G.bonds[k].b].some((c) => G.adj[c].some((n) => n.k !== k && res.has(n.k)))));
      const k = rest.splice(i, 1)[0], { a, b } = G.bonds[k], ax = unit(sub(X[b], X[a]));
      let n = null;
      for (const c of [a, b]) for (const m of G.adj[c]) if (m.k !== k && res.has(m.k)) n = n || cross(ax, res.get(m.k)[0]);   // sp 炭素：隣の π と直交
      if (!n || Chem.norm(n) < 0.2) n = Math.abs(ax[1]) < 0.9 ? cross(cross(ax, [0, 1, 0]), ax) : cross(ax, [0, 0, 1]);
      n = unit(n);
      res.set(k, o[k] > 2 ? [n, cross(ax, n)] : [n]);
    }
    return res;
  }

  // 平面三方の N など：孤立電子対が隣の π 結合と共役しているか
  const conjugated = (G, i, o) => !G.adj[i].some((n) => (o ? o[n.k] : G.bonds[n.k].o) > 1) &&
    G.adj[i].some((n) => G.adj[n.j].some((m) => m.j !== i && (o ? o[m.k] : G.bonds[m.k].o) > 1));

  /* ---------- 孤立電子対の向き（電子対どうしの反発が最小になる向き） ---------- */
  function loneDirs(G, X, i, count, normals) {
    if (!count) return [];
    const us = G.adj[i].map((n) => unit(sub(X[n.j], X[i])));
    const pi = G.adj[i].map((n) => normals.get(n.k)).find(Boolean);
    if (us.length === 1 && count === 2 && pi && pi.length === 1) {       // C=O の O：分子面の中に ±120°
      const w = cross(pi[0], us[0]);
      return [1, -1].map((s) => unit(add(mul(us[0], -0.5), mul(w, 0.866 * s))));
    }
    if (us.length === 2 && count === 2) {                                // 水の O：二等分面の上下
      const b = add(us[0], us[1]), n = cross(us[0], us[1]);
      if (Chem.norm(b) > 0.2 && Chem.norm(n) > 0.2) return [1, -1].map((s) => unit(add(mul(unit(b), -0.58), mul(unit(n), 0.82 * s))));
    }
    if (us.length === 3 && count === 1) {
      const s = us.reduce(add, [0, 0, 0]);
      return [Chem.norm(s) > 0.25 ? unit(mul(s, -1)) : unit(cross(sub(us[1], us[0]), sub(us[2], us[0])))];
    }
    const D = [];
    for (let k = 0; k < count; k++) { const z = 1 - (2 * k + 1) / count, r = Math.sqrt(1 - z * z); D.push(unit([r * Math.cos(k * 2.4) + 0.01, r * Math.sin(k * 2.4) + 0.02, z + 0.03])); }
    for (let it = 0; it < 300; it++) {
      for (let k = 0; k < count; k++) {
        let f = [0, 0, 0];
        for (const u of [...us, ...D.filter((_, j) => j !== k)]) { const d = sub(D[k], u), l = Math.max(0.05, Chem.norm(d)); f = add(f, mul(d, 1 / l ** 3)); }
        D[k] = unit(add(D[k], mul(f, 0.05)));
      }
    }
    return D;
  }

  /* ---------- 半透明の立体（電子雲） ---------- */
  // 形は p 軌道の式（z·e^(−ζr)）とその和から決める。ψ が一定の値になる面を、中心から放射状に探して網目にする
  const ZETA = 2.2;
  const pOrb = (c, n, w, sq = 0.5, ze = ZETA) => (p) => {      // c：原子、n：軌道の軸、w：横に細くする向き（省けば軸のまわりに等しく）、sq：細くする度合い
    const d = sub(p, c), z = dot(d, n), t = w ? dot(d, w) ** 2 : dot(d, d) - z * z;
    return z * Math.exp(-ze * Math.sqrt(dot(d, d) + sq * t));
  };
  const plus = (L) => (p) => { let s = 0; for (const f of L) s += f(p); return s; };
  const DIR = (() => {
    const P = [], F = [], N = 22, M = 32;
    for (let i = 0; i <= N; i++) for (let j = 0; j < M; j++) { const t = Math.PI * i / N, p = 2 * Math.PI * j / M; P.push([Math.sin(t) * Math.cos(p), Math.sin(t) * Math.sin(p), Math.cos(t)]); }
    for (let i = 0; i < N; i++) for (let j = 0; j < M; j++) {
      const a = i * M + j, b = i * M + (j + 1) % M, c = a + M, d = b + M;
      if (i) F.push([a, c, b]);
      if (i < N - 1) F.push([b, c, d]);
    }
    return { P, F };
  })();
  const perp = (d) => unit(Math.abs(d[1]) < 0.9 ? cross(d, [0, 1, 0]) : cross(d, [1, 0, 0]));
  // 不透明度の値は「電子雲」の印（app.js の描画の設定を参照）。k は濃さ 0〜1
  const film = (k) => 0.931 + 0.018 * k;
  class Mesh {
    constructor(color, k) { Object.assign(this, { color, op: k == null ? 1 : film(k), v: [], n: [], f: [] }); }
    room(k) { if (this.v.length + k > 60000) this.show(); }
    lobe(c, z, f, iso) {   // f > iso の領域のうち、点 c を含むひとかたまり
      this.room(DIR.P.length);
      const o = this.v.length, u = perp(z), w = cross(z, u), h = 1e-3;
      for (const q of DIR.P) {
        const d = add(add(mul(u, q[0]), mul(w, q[1])), mul(z, q[2]));
        let a = 0, b = 0.1;
        while (b < 3 && f(add(c, mul(d, b))) > iso) { a = b; b += 0.1; }
        for (let k = 0; k < 12; k++) { const m = (a + b) / 2; if (f(add(c, mul(d, m))) > iso) a = m; else b = m; }
        const p = add(c, mul(d, a)), g = [0, 1, 2].map((i) => { const x = p.slice(), y = p.slice(); x[i] += h; y[i] -= h; return f(y) - f(x); });
        this.v.push(v(p)); this.n.push(v(Chem.norm(g) > 1e-12 ? unit(g) : d));
      }
      for (const t of DIR.F) this.f.push(o + t[0], o + t[1], o + t[2]);
    }
    spindle(a, b, r) {     // σ 結合：核と核を結ぶ軸のまわりに対称な雲
      this.room(DIR.P.length);
      const o = this.v.length, c = mul(add(a, b), 0.5), d = sub(b, a), z = unit(d), l = Chem.norm(d) / 2, u = perp(z), w = cross(z, u);
      for (const q of DIR.P) {
        this.v.push(v(add(c, add(add(mul(u, q[0] * r), mul(w, q[1] * r)), mul(z, q[2] * l)))));
        this.n.push(v(unit(add(add(mul(u, q[0] / r), mul(w, q[1] / r)), mul(z, q[2] / l)))));
      }
      for (const t of DIR.F) this.f.push(o + t[0], o + t[1], o + t[2]);
    }
    iso(f, iso, pts, pad, h = 0.17) {   // 環全体に広がる雲：格子で調べて等しい値の面を張る（立方体を 6 個の四面体に分ける）
      const lo = [0, 1, 2].map((i) => Math.min(...pts.map((p) => p[i])) - pad), hi = [0, 1, 2].map((i) => Math.max(...pts.map((p) => p[i])) + pad);
      const N = lo.map((x, i) => Math.ceil((hi[i] - x) / h) + 1), at = (i, j, k) => [lo[0] + i * h, lo[1] + j * h, lo[2] + k * h];
      const id = (i, j, k) => (i * N[1] + j) * N[2] + k, V = new Float32Array(N[0] * N[1] * N[2]);
      for (let i = 0; i < N[0]; i++) for (let j = 0; j < N[1]; j++) for (let k = 0; k < N[2]; k++) V[id(i, j, k)] = f(at(i, j, k)) - iso;
      const T = [[0, 5, 1, 6], [0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6]];
      const O = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
      let mem = new Map();
      const e = 1e-3, vert = (A, B) => {
        const key = A.i < B.i ? A.i * V.length + B.i : B.i * V.length + A.i;
        let x = mem.get(key);
        if (x == null) {
          const p = add(A.p, mul(sub(B.p, A.p), A.s / (A.s - B.s)));
          const g = [0, 1, 2].map((q) => { const m = p.slice(), n = p.slice(); m[q] += e; n[q] -= e; return f(n) - f(m); });
          x = this.v.length; this.v.push(v(p)); this.n.push(v(unit(g))); mem.set(key, x);
        }
        return x;
      };
      const tri = (a, b, c) => {
        const q = [a, b, c].map((x) => [this.v[x].x, this.v[x].y, this.v[x].z]), g = this.n[a], n = cross(sub(q[1], q[0]), sub(q[2], q[0]));
        if (n[0] * g.x + n[1] * g.y + n[2] * g.z >= 0) this.f.push(a, b, c); else this.f.push(a, c, b);
      };
      for (let i = 0; i < N[0] - 1; i++) {
        if (this.v.length > 50000) { this.show(); mem = new Map(); }
        for (let j = 0; j < N[1] - 1; j++) for (let k = 0; k < N[2] - 1; k++) {
          let m = 0;
          for (const o of O) if (V[id(i + o[0], j + o[1], k + o[2])] > 0) m++;
          if (!m || m === 8) continue;
          const C = O.map((o) => { const x = [i + o[0], j + o[1], k + o[2]]; return { i: id(...x), s: V[id(...x)], p: at(...x) }; });
          for (const t of T) {
            const I = t.map((x) => C[x]).filter((x) => x.s > 0), E = t.map((x) => C[x]).filter((x) => x.s <= 0);
            if (I.length === 1) tri(vert(I[0], E[0]), vert(I[0], E[1]), vert(I[0], E[2]));
            else if (I.length === 3) tri(vert(E[0], I[0]), vert(E[0], I[1]), vert(E[0], I[2]));
            else if (I.length === 2) { const a = vert(I[0], E[0]), b = vert(I[0], E[1]), c = vert(I[1], E[1]), d = vert(I[1], E[0]); tri(a, b, c); tri(a, c, d); }
          }
        }
      }
    }
    lathe(c, z, prof, M = 36) {   // 軸のまわりに輪郭 [軸方向の位置, 半径] を回した立体。角では面を分けて稜線を立てる
      this.room(prof.length * M * 2);
      const u = perp(z), w = cross(z, u);
      const seg = prof.slice(1).map((q, i) => { const p = prof[i], l = Math.hypot(q[0] - p[0], q[1] - p[1]) || 1; return [-(q[1] - p[1]) / l, (q[0] - p[0]) / l]; });   // [軸方向, 半径方向]
      const soft = (i) => i > 0 && i < seg.length && seg[i - 1][0] * seg[i][0] + seg[i - 1][1] * seg[i][1] > 0.8;
      const avg = (i) => { const x = seg[i - 1][0] + seg[i][0], y = seg[i - 1][1] + seg[i][1], l = Math.hypot(x, y); return [x / l, y / l]; };
      seg.forEach((s, i) => {
        const o = this.v.length;
        [[prof[i], soft(i) ? avg(i) : s], [prof[i + 1], soft(i + 1) ? avg(i + 1) : s]].forEach(([q, n]) => {
          for (let j = 0; j < M; j++) { const t = 2 * Math.PI * j / M, e = add(mul(u, Math.cos(t)), mul(w, Math.sin(t))); this.v.push(v(add(add(c, mul(z, q[0])), mul(e, q[1])))); this.n.push(v(unit(add(mul(z, n[0]), mul(e, n[1]))))); }
        });
        for (let j = 0; j < M; j++) { const a = o + j, b = o + (j + 1) % M; this.f.push(a, b, a + M, b, b + M, a + M); }
      });
    }
    show() {
      if (this.f.length) {
        const s = viewer.addCustom({ vertexArr: this.v, normalArr: this.n, faceArr: this.f, color: this.color, opacity: this.op });
        // 膜どうしが奥の膜を消さないよう、奥行きは比べるだけで書き込まない
        if (this.op < 1) { const g = s.globj; s.globj = function (t) { g.call(this, t); this.renderedShapeObj?.children.forEach((c) => { if (c.material) c.material.depthWrite = false; }); }; }
      }
      this.v = []; this.n = []; this.f = [];
    }
  }
  // 配位結合の矢印：電子対を出す原子の表面から、受け取る原子の表面まで
  function arrow(M, a, b, k = 1) {
    const z = unit(sub(b, a)), L = dist(a, b), h = Math.min(0.36 * k, 0.5 * L), r = 0.062 * k, R = Math.min(0.165 * k, h * 0.52), y = L - h;
    M.lathe(a, z, [[0, 0], [0, r], [y + 0.05, r], [y + 0.012, R * 0.9], [y + 0.012, R * 0.97], [y + 0.022, R], [y + 0.04, R * 0.965], [L - 0.02, 0.016], [L, 0]]);
  }
  // 矢印にする結合は、もとの棒を描かない（重ねて描くと棒の端がはみ出す）
  function replaceSticks() {
    for (const a of S.atoms) if (a.bondStyles) delete a.bondStyles;
    if (!S.set.dative || !['ballstick', 'stick'].includes(S.set.style)) return;
    const G = graph();
    if (G.atoms.length !== S.atoms.length) return;
    for (const x of dative(G)) for (const [p, q] of [[x.a, x.d], [x.d, x.a]]) {
      const at = S.atoms[p], i = at.bonds.indexOf(S.atoms[q].index);
      if (i >= 0) (at.bondStyles ||= [])[i] = { iswire: true };
    }
  }

  // 電子の色：どの原子から出た電子かを元素の色で示す
  const eColor = (e) => ({ H: '#64d2ff', C: '#8e8e93' }[e] || Chem.color(e));

  /* ---------- 3D に描く（drawShapes から呼ばれる） ---------- */
  let live = null;   // 共鳴のアニメーション中の結合次数・電荷
  function draw() {
    if (!S.atoms.length) return;
    const st = S.set, X = S.X;
    const orb = live ? 'pi' : st.orb;
    if (orb === 'none' && !st.lone && !st.pairs && !st.dative) return;
    const G = graph();
    if (G.atoms.length !== X.length) return;
    const hid = (i) => !st.showH && G.atoms[i].e === 'H';
    const base = live ? live.o : G.bonds.map((b) => b.o), q = live ? live.q : null;
    const normals = piNormals(G, X, base);
    const dat = dative(G);

    if (orb === 'sigma' || orb === 'both') {
      const M = new Mesh(COL.sigma, 0.4);
      for (const b of G.bonds) if (!hid(b.a) && !hid(b.b)) M.spindle(X[b.a], X[b.b], 0.33);
      M.show();
    }
    if (orb === 'pi' || orb === 'both') {
      const A = new Mesh(COL.piA, 0.85), B = new Mesh(COL.piB, 0.85);
      const inRing = new Set();
      if (!live && st.piStyle === 'cloud') {
        // 原子を共有する芳香環はひと続きの雲にまとめる
        const sys = [];
        S.rings.filter((r) => r.aromatic).forEach((r) => {
          r.atoms.forEach((a, k) => { const n = G.adj[a].find((m) => m.j === r.atoms[(k + 1) % r.size]); if (n) inRing.add(n.k); });
          const hit = sys.filter((s) => r.atoms.some((a) => s.has(a))), one = new Set([...r.atoms, ...hit.flatMap((s) => [...s])]);
          hit.forEach((s) => sys.splice(sys.indexOf(s), 1)); sys.push(one);
        });
        for (const s of sys) {
          const at = [...s], P = at.map((i) => X[i]);
          let n = Chem.fitPlane(P).n;
          const k0 = [...normals.keys()].find((k) => s.has(G.bonds[k].a) && s.has(G.bonds[k].b));
          if (k0 != null && dot(normals.get(k0)[0], n) < 0) n = mul(n, -1);
          const f = plus(P.map((p) => pOrb(p, n, null, 0, 2.6)));
          A.iso(f, 0.083, P, 1.3); B.iso((p) => -f(p), 0.083, P, 1.3);
        }
      }
      const done = [];
      for (const [k, ns] of normals) {
        if (inRing.has(k)) continue;
        const { a, b } = G.bonds[k], ax = unit(sub(X[b], X[a])), mid = mul(add(X[a], X[b]), 0.5);
        ns.forEach((n) => {
          if (st.piStyle === 'p' && !live) {   // p 軌道：各原子に上下 1 組
            for (const c of [a, b]) {
              if (done.some((x) => x.c === c && Math.abs(dot(x.n, n)) > 0.8)) continue;
              done.push({ c, n });
              const f = pOrb(X[c], n, null, 1.5);
              A.lobe(add(X[c], mul(n, 0.5)), n, f, 0.094); B.lobe(add(X[c], mul(n, -0.5)), mul(n, -1), (p) => -f(p), 0.094);
            }
          } else {
            const w = cross(ax, n), f = plus([pOrb(X[a], n, w), pOrb(X[b], n, w)]);
            A.lobe(add(mid, mul(n, 0.6)), ax, f, 0.125); B.lobe(add(mid, mul(n, -0.6)), ax, (p) => -f(p), 0.125);
          }
        });
      }
      B.show(); A.show();
    }
    if (st.lone || live) {
      const M = new Mesh(COL.lone, 0.35);
      G.atoms.forEach((at, i) => {
        if (hid(i)) return;
        const { lp, rad } = lone(G, i, live?.o, q);
        const r = dispRadius(at.e);
        loneDirs(G, X, i, lp + rad, normals).forEach((d, k) => {
          const u = unit(Math.abs(d[1]) < 0.9 ? cross(d, [0, 1, 0]) : cross(d, [1, 0, 0])), g = pOrb(add(X[i], mul(d, r * 0.35)), d);
          if (k < lp) M.lobe(add(X[i], mul(d, r * 0.35 + 0.5)), d, g, 0.11);
          const c = add(X[i], mul(d, r + 0.36));
          (k < lp ? [0.1, -0.1] : [0]).forEach((s) => viewer.addSphere({ center: v(add(c, mul(u, s))), radius: 0.065, color: eColor(at.e) }));
        });
      });
      M.show();
    }
    if (st.pairs) {
      const src = new Map(dat.map((x) => [x.k, x]));
      const toward = viewAxes().toward;
      G.bonds.forEach((b, k) => {
        if (hid(b.a) || hid(b.b)) return;
        const d = sub(X[b.b], X[b.a]), ax = unit(d), ra = dispRadius(G.atoms[b.a].e), rb = dispRadius(G.atoms[b.b].e);
        const mid = add(X[b.a], mul(ax, (ra + Chem.norm(d) - rb) / 2));
        let u = normals.get(k)?.[0] || cross(ax, toward);
        u = Chem.norm(u) > 0.1 ? unit(u) : unit(cross(ax, [0.3, 1, 0.2]));
        const off = (st.style === 'line' ? 0.08 : st.stick) + 0.1, dv = src.get(k);
        for (let p = 0; p < base[k]; p++) {
          const c = add(mid, mul(ax, (p - (base[k] - 1) / 2) * 0.2));
          const own = dv && p === 0 ? [dv.d, dv.d] : [b.a, b.b];
          [1, -1].forEach((s, j) => viewer.addSphere({ center: v(add(c, mul(u, s * off))), radius: 0.075, color: eColor(G.atoms[own[j]].e) }));
        }
      });
    }
    if (st.dative) {
      const M = new Mesh(COL.dative);
      for (const x of dat) {
        if (hid(x.a) || st.style === 'sphere') continue;
        const ax = unit(sub(X[x.a], X[x.d])), rd = dispRadius(G.atoms[x.d].e), ra = dispRadius(G.atoms[x.a].e), n = base[x.k];
        const p = add(X[x.d], mul(ax, rd * 0.9)), q = sub(X[x.a], mul(ax, ra + 0.035));
        if (n < 2 || st.style === 'line') { arrow(M, p, q, st.style === 'line' ? 0.5 : 1); continue; }
        // 三重結合のうち 1 本だけが配位結合のとき（CO）：残りは棒で描き、矢印を横に並べる
        const u = normals.get(x.k)?.[0] || perp(ax), off = (j) => mul(u, (j - (n - 1) / 2) * 0.19), m = mul(add(X[x.a], X[x.d]), 0.5);
        for (let j = 0; j < n - 1; j++) for (const i of [x.d, x.a]) viewer.addCylinder({ start: v(add(X[i], off(j))), end: v(add(m, off(j))), radius: 0.052, color: Chem.color(G.atoms[i].e) });
        arrow(M, add(p, off(n - 1)), add(q, off(n - 1)), 0.72);
      }
      M.show();
    }
  }

  /* ---------- 結合の集計 ---------- */
  function summary(G) {
    let sigma = 0, pi = 0, lp = 0;
    G.bonds.forEach((b) => { sigma++; pi += Math.max(0, b.o - 1); });
    G.atoms.forEach((_, i) => { lp += lone(G, i).lp; });
    return { sigma, pi, lp, dat: dative(G) };
  }
  function hybrid(G, i) {
    const { e } = G.atoms[i];
    if (e === 'H' || isMetal(e)) return '';
    const n = G.adj[i].length + lone(G, i).lp;
    if (n === 4 && conjugated(G, i) && lone(G, i).lp) return 'sp²（孤立電子対が共役）';
    return { 2: 'sp', 3: 'sp²', 4: 'sp³', 5: '5 組の電子対', 6: '6 組の電子対' }[n] || '';
  }

  /* ---------- 共鳴構造の列挙 ---------- */
  // 電子対を隣へ 1 組ずつ動かしてできる構造を、原子の位置と σ 結合を変えずにすべて調べる
  function resonance(G, rings) {
    const start = { o: G.bonds.map((b) => b.o), q: G.atoms.map((a) => a.q) };
    const key = (s) => s.o.join('') + '|' + s.q.join(',');
    const tot = (s) => s.q.reduce((x, y) => x + Math.abs(y), 0);
    const seen = new Map([[key(start), start]]), queue = [start];
    const limit = tot(start) + 2;
    const cyc = (rings || []).filter((r) => r.size === 6 || r.size === 10).map((r) => r.atoms.map((a, k) => G.adj[a].find((n) => n.j === r.atoms[(k + 1) % r.size])?.k)).filter((r) => r.every((k) => k != null));
    const push = (s, ch) => {
      const t = { o: s.o.slice(), q: s.q.slice() };
      ch(t);
      if (tot(t) > limit || t.o.some((x) => x < 1 || x > 3) || t.q.some((x) => Math.abs(x) > 1)) return;
      const k = key(t);
      if (!seen.has(k)) { seen.set(k, t); queue.push(t); }
    };
    while (queue.length && seen.size < 160) {
      const s = queue.shift();
      for (const r of cyc) {
        if (!r.every((k, i) => s.o[k] + s.o[r[(i + 1) % r.length]] === 3)) continue;
        push(s, (t) => r.forEach((k) => { t.o[k] = 3 - t.o[k]; }));
      }
      G.atoms.forEach((a, x) => {
        if (a.e === 'H' || isMetal(a.e)) return;
        const L = lone(G, x, s.o, s.q);
        const empty = s.q[x] === 1 && L.lp === 0 && orderSum(G, x, s.o) === 3 && (a.e === 'C' || a.e === 'Si');
        for (const n of G.adj[x]) {
          const y = n.j;
          if (isMetal(G.atoms[y].e)) continue;
          if (empty && lone(G, y, s.o, s.q).lp && s.q[y] < 1) push(s, (t) => { t.o[n.k]++; t.q[x]--; t.q[y]++; });
          for (const m of G.adj[y]) {
            const z = m.j;
            if (z === x || s.o[m.k] < 2) continue;
            if (L.lp && s.q[x] < 1 && !['F', 'Cl', 'Br', 'I'].includes(a.e)) push(s, (t) => { t.o[n.k]++; t.o[m.k]--; t.q[x]++; t.q[z]--; });
            if (empty) push(s, (t) => { t.o[n.k]++; t.o[m.k]--; t.q[x]--; t.q[z]++; });
          }
        }
      });
    }
    let list = [...seen.values()];
    // 寄与の大きさ：電荷の分離が少なく、負電荷が電気陰性度の大きい原子にあるものを主な構造とする
    const cost = (s) => tot(s) * 10 + s.q.reduce((x, q, i) => x + (q < 0 ? 4 - (EN[G.atoms[i].e] || 2) : q > 0 ? ((EN[G.atoms[i].e] || 2) - 2) * 0.5 : 0), 0);
    list.forEach((s) => { s.cost = cost(s); });
    const min = Math.min(...list.map((s) => s.cost));
    list.forEach((s) => { s.major = s.cost < min + 0.05; });
    // 隣り合う原子が同じ符号の電荷をもつ構造と、電荷の配置が不利すぎる構造は除く
    list = list.filter((s) => s.major || (s.q.every((q, i) => q >= 0 || G.atoms[i].e !== 'C' || tot(s) <= tot(start) + 2) &&
      G.bonds.every((b) => s.q[b.a] * s.q[b.b] <= 0)));
    list.sort((a, b) => a.cost - b.cost);
    return list;
  }
  // となり合う構造の違いが小さくなるように並べる（アニメーションの順番）
  function walk(list) {
    const diff = (a, b) => a.o.reduce((s, x, i) => s + Math.abs(x - b.o[i]), 0) + a.q.reduce((s, x, i) => s + Math.abs(x - b.q[i]), 0);
    const rest = list.slice(), out = [rest.shift()];
    while (rest.length) {
      let bi = 0, bd = Infinity;
      rest.forEach((s, i) => { const d = diff(out[out.length - 1], s); if (d < bd) { bd = d; bi = i; } });
      out.push(rest.splice(bi, 1)[0]);
    }
    return out;
  }
  // 構造 s → t で動く電子対。出どころ（結合か原子の孤立電子対）と行き先の組を返す
  function moves(G, s, t) {
    const src = [], dst = [];
    G.bonds.forEach((b, k) => { const d = t.o[k] - s.o[k]; for (let i = 0; i < Math.abs(d); i++) (d < 0 ? src : dst).push({ k }); });
    G.atoms.forEach((_, i) => { const d = lone(G, i, t.o, t.q).lp - lone(G, i, s.o, s.q).lp; for (let j = 0; j < Math.abs(d); j++) (d < 0 ? src : dst).push({ i }); });
    if (src.length !== dst.length || !src.length) return null;
    const ends = (x) => (x.k != null ? [G.bonds[x.k].a, G.bonds[x.k].b] : [x.i]);
    const ok = (x, y) => ends(x).some((a) => ends(y).includes(a));
    const mate = Array(dst.length).fill(-1);
    const go = (i, vis) => { for (let j = 0; j < dst.length; j++) { if (vis.has(j) || !ok(src[i], dst[j])) continue; vis.add(j); if (mate[j] < 0 || go(mate[j], vis)) { mate[j] = i; return true; } } return false; };
    for (let i = 0; i < src.length; i++) if (!go(i, new Set())) return null;
    return dst.map((d, j) => ({ from: src[mate[j]], to: d }));
  }

  return { replaceSticks, arrow, Mesh, film, VE, COL, graph, link, lone, dative, piNormals, loneDirs, draw, summary, hybrid, resonance, walk, moves, isMetal, eColor, orderSum, setLive(x) { live = x; } };
})();
