'use strict';
/* 結合の腕と共鳴（3D）。
   ・球棒・棒のモデルの結合を描く：σ 結合を 1 本の棒、π 結合をそれに寄り添う細い腕とする
   ・共鳴：電子対が動く先へ、π 結合の腕そのものが振れて移る。孤立電子対からは腕が伸び、孤立電子対へは縮んで戻る
   ・共鳴混成体：平均した結合次数の太さで腕を描き、電子が共役した原子の表と裏を飛びまわる
   原子の位置は変えない。動きは電子対の数え方の違いを見せるためのもので、分子が実際に行き来しているわけではない */
const Flow = (() => {
  const { add, mul, sub, dot, unit, norm, cross } = Chem;
  const F = { mode: 'off', play: false, k: 0, to: 0, ph: 'hold', u: 0, mv: null, key: '', m: null, P: [], raf: 0, last: 0, trail: [], turn: 0 };
  const TIME = { hold: 0.9, show: 0.8, move: 1.3, rest: 0.45 };
  let cv, ctx;
  const ease = (t) => t * t * (3 - 2 * t);
  const mixv = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
  const mixC = (a, b, t) => '#' + [1, 3, 5].map((i) => Math.round(parseInt(a.slice(i, i + 2), 16) * (1 - t) + parseInt(b.slice(i, i + 2), 16) * t).toString(16).padStart(2, '0')).join('');
  const AMBER = '#ffb52e';
  const turn = (a, b, t) => { const c = Math.max(-1, Math.min(1, dot(a, b))), w = Math.acos(c); if (w < 1e-3 || w > 3.1) return unit(add(mixv(a, b, t), [0, 1e-4, 0])); const s = Math.sin(w); return add(mul(a, Math.sin((1 - t) * w) / s), mul(b, Math.sin(t * w) / s)); };

  // 途中の陽イオン（orient.js）を動かすときは、原子の位置と構造をそちらから受け取る
  const X3 = () => (F.ov ? F.ov.X : S.X);

  /* ---------- 共鳴構造 ---------- */
  function model() {
    if (!S.model) return null;
    if (F.ov) { if (F.ov.base === S.X) return F.m; F.ov = null; F.key = ''; }
    const G = Electron.graph(), key = `${S.token}|${S.X.length}|${S.set.minor}|${JSON.stringify(G.bonds)}`;
    if (F.key === key) { if (F.m && F.X !== S.X) place(); return F.m; }
    F.key = key; F.m = null; F.P = []; F.mode = 'off'; F.play = false; F.k = F.to = 0; F.ph = 'hold'; F.u = 0; F.mv = null; F.trail = [];
    if (G.atoms.length !== S.X.length || G.atoms.length > 120 || G.atoms.some((a) => Electron.isMetal(a.e))) return null;
    const all = Electron.resonance(G, S.rings), L0 = S.set.minor ? all : all.filter((s) => s.major), L = Electron.walk(L0.slice(0, 12));
    return build(G, L0, L);
  }
  function build(G, L0, L) {
    const base = Math.min(...L0.map((s) => s.cost)), W0 = L0.map((s) => Math.exp(-(s.cost - base) / 9)), W = W0.reduce((a, b) => a + b, 0);
    const lp = L0.map((s) => G.atoms.map((_, i) => Electron.lone(G, i, s.o, s.q).lp)), low = G.atoms.map((_, i) => Math.min(...lp.map((x) => x[i])));
    const avg = (f) => L0.reduce((t, s, n) => t + f(s, n) * W0[n] / W, 0);
    const o = G.bonds.map((_, k) => avg((s) => s.o[k])), q = G.atoms.map((_, i) => avg((s) => s.q[i])), max = G.bonds.map((_, k) => Math.max(...L0.map((s) => s.o[k])));
    // 原子ごとの、動ける π 電子の数
    const rho = G.atoms.map((_, i) => avg((s, n) => G.adj[i].reduce((t, x) => t + s.o[x.k] - 1, 0) + 2 * (lp[n][i] - low[i])));
    const nb = G.atoms.map(() => []); G.bonds.forEach((b) => { if (rho[b.a] > 0.02 && rho[b.b] > 0.02) { nb[b.a].push(b.b); nb[b.b].push(b.a); } });
    F.m = { G, L, total: L0.length, o, q, max, rho, nb, low, who: new Set(G.atoms.map((_, i) => i).filter((i) => rho[i] > 0.02 || L0.some((s) => s.q[i] !== G.atoms[i].q))) };
    place();
    return F.m;
  }
  function place() {
    const m = F.m; F.X = S.X; m.dirs = new Map(); m.ax = null;
    const N = Electron.piNormals(m.G, X3(), m.max);
    m.n = m.G.atoms.map((_, i) => { let s = null; m.G.adj[i].forEach((e) => { const x = N.get(e.k)?.[0]; if (x) s = s ? add(s, dot(s, x) < 0 ? mul(x, -1) : x) : x; }); return s && norm(s) > 0.1 ? unit(s) : [0, 0, 1]; });
    m.G.bonds.forEach((b) => { if (dot(m.n[b.a], m.n[b.b]) < 0) m.n[b.b] = mul(m.n[b.b], -1); });
  }
  function over(o) {
    if (!o && !F.ov) return;
    F.mode = 'off'; F.play = false; F.k = F.to = 0; F.ph = 'hold'; F.u = 0; F.mv = null; F.trail = []; F.key = ''; F.m = null; F.ov = null; cv.hidden = true; cancelAnimationFrame(F.raf);
    if (o) { F.ov = { X: o.X, base: S.X, guide: o.guide }; F.key = 'ov'; build(o.G, o.L, o.L); }
  }
  const ready = () => { const m = model(); return !!m && m.L.length > 1; };
  const active = () => F.mode !== 'off' && !!F.m;

  /* ---------- 結合の腕 ---------- */
  // 棒の位置（棒の太さに対する比）と太さ。σ は 1 本目、π の腕は 2 本目から
  const SIG = { 1: [0, 1], 2: [-0.95, 0.5], 3: [0, 0.4] }, ARM = { 2: [[0.95, 0.5]], 3: [[1.25, 0.4], [-1.25, 0.4]] };
  const gap3 = () => (F.ov?.guide ? 1.55 : 1);   // 手の動きを説明する間は、二重結合の棒の間を広げる
  const lerp = (a, b, t) => a + (b - a) * t;
  const own = () => !!S.model && S.X.length <= 200 && (['ballstick', 'stick'].includes(S.set.style) || (active() && S.set.style === 'line'));
  // 結合の座標系：z 軸の向き、π の腕を並べる向き（環では内側、そのほかは隣の原子の側）
  function frames(G, X, max) {
    const N = Electron.piNormals(G, X, max), mid = new Map();
    S.rings.forEach((r) => { const c = Chem.centroid(r.atoms.map((i) => X[i])); r.atoms.forEach((a, x) => { const n = G.adj[a].find((y) => y.j === r.atoms[(x + 1) % r.size]); if (n && (!mid.has(n.k) || r.aromatic)) mid.set(n.k, c); }); });
    return G.bonds.map((b, k) => {
      const z = unit(sub(X[b.b], X[b.a])), n = N.get(k);
      if (!n) return { z };
      let w = cross(z, n[0]); const c = mul(add(X[b.a], X[b.b]), 0.5);
      let ref = mid.get(k); if (!ref) { const L = [...G.adj[b.a], ...G.adj[b.b]].map((x) => X[x.j]); ref = Chem.centroid(L); }
      if (dot(w, sub(ref, c)) < -1e-3) w = mul(w, -1);
      return { z, n, w };
    });
  }
  // 孤立電子対の向き。構造ごとに求めて覚えておく
  function dirs(s, i) {
    const m = F.m, k = `${m.L.indexOf(s)}|${i}`;
    if (!m.dirs.has(k)) { const N = Electron.piNormals(m.G, X3(), s.o); m.dirs.set(k, Electron.loneDirs(m.G, X3(), i, Electron.lone(m.G, i, s.o, s.q).lp, N)); }
    return m.dirs.get(k);
  }
  // 2 つの構造の孤立電子対を、近い向きどうしで組にする。余りが、出ていく対と入ってくる対
  function pairUp(A, B) {
    const L = []; A.forEach((a, i) => B.forEach((b, j) => L.push([dot(a, b), i, j]))); L.sort((x, y) => y[0] - x[0]);
    const ua = new Set(), ub = new Set(), keep = [];
    L.forEach(([, i, j]) => { if (!ua.has(i) && !ub.has(j)) { ua.add(i); ub.add(j); keep.push([A[i], B[j]]); } });
    return { keep, out: A.filter((_, i) => !ua.has(i)), into: B.filter((_, i) => !ub.has(i)) };
  }
  const now = () => { const m = F.m, A = m.L[F.k] || m.L[0], B = m.L[F.to] || A; return { A, B, e: F.ph === 'move' ? ease(F.u) : F.ph === 'rest' ? 1 : 0 }; };

  function draw() {
    F.beads = [];
    if (!own()) return;
    const st = S.set, on = active() && model() && active(), m = F.m, G = on ? m.G : Electron.graph(), X = X3();
    if (G.atoms.length !== X.length) return;
    const R = st.style === 'line' ? 0.045 : st.stick, hid = (i) => !st.showH && G.atoms[i].e === 'H', M = new Map(), mesh = (c) => { if (!M.has(c)) M.set(c, new Electron.Mesh(c)); return M.get(c); };
    const single = !on && (!st.multi || st.orb === 'pi' || st.orb === 'both'), res = X.length > 60 ? 10 : 16;
    const ords = G.bonds.map((b) => (single ? 1 : b.o)), fr = frames(G, X, on ? m.max : ords), col = (i) => G.atoms[i].c || Chem.color(G.atoms[i].e);
    const skip = new Set(!on && st.dative && !Orient.active ? Electron.dative(G).map((x) => x.k) : []);
    const stick = (p, q, ca, cb, r, round) => {
      const d = sub(q, p), l = norm(d); if (l < 1e-3 || r < 0.004) return;
      const z = mul(d, 1 / l), cap = round ? [[-r, 0], [-0.7 * r, 0.71 * r]] : [];
      mesh(ca).lathe(p, z, [...cap, [0, r], [l / 2, r]], res); mesh(cb).lathe(q, mul(z, -1), [...cap, [0, r], [l / 2, r]], res);
    };
    const slot = (k, o, j) => (j < 0 ? SIG[o] : ARM[o]?.[j] || [ARM[2][0][0], 0]);
    const bar = (k, [y, r]) => { const b = G.bonds[k], o = fr[k].w ? mul(fr[k].w, y * R * gap3()) : [0, 0, 0]; stick(add(X[b.a], o), add(X[b.b], o), col(b.a), col(b.b), r * R); };
    const mix2 = (a, b, t) => [lerp(a[0], b[0], t), lerp(a[1], b[1], t)];
    if (!on) {
      G.bonds.forEach((b, k) => { if (skip.has(k) || hid(b.a) || hid(b.b)) return; const o = Math.min(3, ords[k]); for (let j = -1; j < o - 1; j++) bar(k, slot(k, o, j)); });
      M.forEach((x) => x.show()); return;
    }
    if (F.mode === 'mix') {   // 共鳴混成体：平均の結合次数だけ、腕を太らせる
      const ghost = new Electron.Mesh('#ff5f86', 0.75, '#ffc36b');
      G.bonds.forEach((b, k) => {
        if (hid(b.a) || hid(b.b)) return;
        const o = m.o[k], lo = Math.min(2, Math.floor(o + 1e-6)), f = Math.min(1, o - lo), full = Math.abs(f) < 0.02 || f > 0.98;
        bar(k, mix2(SIG[lo], SIG[lo + 1], f));
        for (let j = 0; j < 2; j++) {
          const w = Math.min(1, o - 1 - j); if (w < 0.02) continue;
          const y = lerp((slot(k, lo, j) || [0.95])[0], slot(k, lo + 1, j)[0], f) * R, r = R * 0.52 * Math.sqrt(w), off = mul(fr[k].w, y * 1.15);
          if (full && w > 0.98) bar(k, slot(k, Math.round(o), j)); else ghost.lathe(add(X[b.a], off), fr[k].z, [[0, r], [norm(sub(X[b.b], X[b.a])), r]], 14);
        }
      });
      clouds(fr, (k, j) => Math.max(0, Math.min(1, m.o[k] - 1 - j)));
      M.forEach((x) => x.show()); ghost.show(); return;
    }
    // 構造 A から B へ：動かない腕は寄せ直し、動く腕は共有する原子を支点に振る
    const { A, B, e } = now(), mv = F.to === F.k ? [] : F.mv, fading = F.to !== F.k && !mv;
    const gone = (k) => (mv || []).filter((x) => x.from.k === k).length, came = (k) => (mv || []).filter((x) => x.to.k === k).length, guide = F.ov?.guide, moving = mv && (e > 0 || (guide && F.ph === 'show'));   // guide：動く手を、動く前から色を変えて示す
    G.bonds.forEach((b, k) => {
      if (hid(b.a) || hid(b.b)) return;
      const oa = A.o[k], ob = B.o[k];
      bar(k, mix2(SIG[oa], SIG[ob], e));
      const stay = moving ? oa - 1 - gone(k) : Math.max(oa, ob) - 1;
      for (let j = 0; j < stay; j++) { const a = j < oa - 1 ? slot(k, oa, j) : [slot(k, ob, j)[0], 0], z = j < ob - 1 ? slot(k, ob, j) : [slot(k, oa, j)[0], 0]; bar(k, moving || fading || oa === ob ? mix2(a, z, e) : a); }
    });
    // 孤立電子対：動くものは粒として走らせ、残りは点で示す
    const seat = (i, d) => { const u = Electron.perp(d), c = add(X[i], mul(d, dispRadius(G.atoms[i].e) + 0.3)); return { c, u }; }, balls = mesh(AMBER), outs = new Map(), ins = new Map();
    m.who.forEach((i) => {
      if (hid(i)) return;
      const { keep, out, into } = pairUp(dirs(A, i), dirs(B, i)); outs.set(i, out); ins.set(i, into);
      const put = (d, r) => { const s = seat(i, d); [0.12, -0.12].forEach((y) => balls.ball(add(s.c, mul(s.u, y)), r)); };
      keep.forEach(([a, z]) => put(turn(a, z, e), 0.075));
      if (!moving) out.forEach((d) => put(d, 0.075 * (fading ? 1 - e : 1)));
      if (fading) into.forEach((d) => put(d, 0.075 * e));
    });
    const use = new Map(), take = (Map1, i) => { const L = Map1.get(i) || [], n = use.get(Map1 === outs ? 'o' + i : 'i' + i) || 0; use.set(Map1 === outs ? 'o' + i : 'i' + i, n + 1); return L[n] || m.n[i]; };
    const nth = new Map(), idx = (key, base) => { const n = nth.get(key) || 0; nth.set(key, n + 1); return base + n; };
    (mv || []).forEach((x) => {
      const f = x.from, t = x.to;
      const seg = (y, s, dir, io) => {   // その席での腕の両端（原子の番号つき）・太さ・粒の間隔
        if (y.k != null) { const b = G.bonds[y.k], o = s.o[y.k], sl = slot(y.k, o, Math.max(0, Math.min(o - 2, io))), off = mul(fr[y.k].w, sl[0] * R * gap3()); return { at: [b.a, b.b], off, r: sl[1] * R, k: y.k }; }
        return { i: y.i, d: dir };
      };
      const a = seg(f, A, f.i != null ? take(outs, f.i) : null, f.k != null ? idx('a' + f.k, A.o[f.k] - 1 - gone(f.k)) : 0), z = seg(t, B, t.i != null ? take(ins, t.i) : null, t.k != null ? idx('b' + t.k, B.o[t.k] - 1 - came(t.k)) : 0);
      let c, p, q, r, gap, ca, cb;
      const glow = guide ? 1 : Math.sin(Math.PI * e) ** 0.7 * 0.9;
      if (a.at && z.at) {   // 結合 → となりの結合：共有する原子を支点に振れる
        c = a.at.find((i) => z.at.includes(i));
        const i0 = a.at.find((i) => i !== c), i1 = z.at.find((i) => i !== c), d0 = sub(X[i0], X[c]), d1 = sub(X[i1], X[c]), off = mixv(a.off, z.off, e);
        const lift = mul(m.n[c], Math.sin(Math.PI * e) * 0.35);
        p = add(X[c], off); q = add(add(X[c], mul(turn(unit(d0), unit(d1), e), lerp(norm(d0), norm(d1), e))), add(off, lift)); r = lerp(a.r, z.r, e); gap = [0.3, 0.7]; ca = col(c); cb = e < 0.5 ? col(i0) : col(i1);
      } else if (a.at || z.at) {   // 孤立電子対 ⇄ 結合：腕が伸びる・縮む
        const B1 = a.at ? a : z, L1 = a.at ? z : a, g = a.at ? 1 - e : e, i = L1.i, j = B1.at.find((y) => y !== i) ?? B1.at[1], s = seat(i, L1.d);
        let h = sub(X[j], X[i]); h = sub(h, mul(L1.d, dot(h, L1.d))); h = norm(h) > 0.1 ? unit(h) : s.u;
        p = mixv(sub(s.c, mul(h, 0.12)), add(X[i], B1.off), g); q = mixv(add(s.c, mul(h, 0.12)), add(X[j], B1.off), g); r = B1.r * Math.min(1, g * 1.6); gap = [lerp(0, 0.3, g), lerp(1, 0.7, g)]; ca = col(i); cb = col(j);
      } else return;
      if (moving) stick(p, q, mixC(ca, AMBER, glow), mixC(cb, AMBER, glow), r * (guide ? 1.3 : 1), true);
      F.beads.push(gap.map((y) => mixv(p, q, y)));
      const mid = (y) => (y.at ? add(Chem.centroid(y.at.map((i) => X[i])), y.off) : seat(y.i, y.d).c);
      (F.path ||= new Map()).set(x, [mid(a), mid(z), c ?? a.i ?? z.i]);
    });
    clouds(fr, (k, j) => lerp(Math.max(0, Math.min(1, A.o[k] - 1 - j)), Math.max(0, Math.min(1, B.o[k] - 1 - j)), e));
    M.forEach((x) => x.show());
  }
  // π 電子の雲も、腕と一緒に濃い所を移す
  function clouds(fr, w) {
    if (!S.set.resoCloud || F.ov?.guide) return;   // 手の動きを見せるときは、雲で隠さない
    const set = Electron.piMeshes(0.3), G = F.m.G;
    G.bonds.forEach((b, k) => (fr[k].n || []).forEach((n, j) => { const s = Math.sqrt(w(k, j)); if (s > 0.12) Electron.piLobe(set, X3()[b.a], X3()[b.b], n, s, j); }));
    set.forEach((x) => x.show());
  }
  const charge = (i) => (!active() ? 0 : F.mode === 'mix' ? F.m.q[i] : (now().e > 0.5 ? now().B : now().A).q[i]);
  const badge = (i) => { const q = charge(i); return Math.abs(q) < 0.05 ? '' : `<span class="fq ${q > 0 ? 'p' : 'm'}">${F.mode === 'mix' && Math.abs(q) < 0.95 ? 'δ' : ''}${q > 0 ? '+' : '−'}</span>`; };

  /* ---------- 自由に動く電子（混成体） ---------- */
  const rnd = () => Math.random() * 6.283;
  const pick = (L, f) => { let r = Math.random() * L.reduce((s, x) => s + f(x), 0); for (const x of L) { r -= f(x); if (r <= 0) return x; } return L[L.length - 1]; };
  function seed() {
    const m = F.m, tot = Math.round(m.rho.reduce((a, b) => a + b, 0)), idx = m.rho.map((r, i) => i).filter((i) => m.rho[i] > 0.02);
    F.P = idx.length ? Array.from({ length: Math.min(48, tot) }, (_, k) => { const i = pick(idx, (j) => m.rho[j]); return { i, j: i, u: 1, wait: Math.random(), s: k % 2 ? 1 : -1, a: rnd(), v: 1.5 + Math.random() * 0.8, tr: [] }; }) : [];
  }
  // 原子 i の表（s=1）か裏（s=−1）で、小さく円を描く位置
  function hover(i, s, a, r = 0.26) {
    const n = F.m.n[i], h = unit(cross(n, Math.abs(n[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0])), k = cross(n, h);
    return add(add(X3()[i], mul(n, 0.9 * s)), add(mul(h, r * Math.cos(a)), mul(k, r * Math.sin(a))));
  }
  function stepFree(dt) {
    const m = F.m;
    F.P.forEach((p) => {
      p.a += dt * 3 * p.s;
      if (p.u < 1) { p.u = Math.min(1, p.u + dt * p.v); if (p.u === 1) { p.i = p.j; p.wait = 0.05 + Math.random() * 0.35; } } else if ((p.wait -= dt) < 0) {
        const L = m.nb[p.i];
        if (L.length) { const j = pick([...L, p.i], (x) => m.rho[x] * (x === p.i ? 0.25 : 1)); if (j !== p.i) { p.j = j; p.u = 0; } else p.wait = 0.2; }
      }
      p.x = p.i === p.j ? hover(p.i, p.s, p.a) : mixv(hover(p.i, p.s, p.a), hover(p.j, p.s, p.a), ease(p.u));
      p.tr.push(p.x); if (p.tr.length > 24) p.tr.shift();
    });
  }

  /* ---------- 粒と矢印（重ねて描く層） ---------- */
  function size() {
    const r = cv.getBoundingClientRect(), d = Math.min(2, devicePixelRatio || 1);
    if (cv.width !== Math.round(r.width * d) || cv.height !== Math.round(r.height * d)) { cv.width = Math.round(r.width * d); cv.height = Math.round(r.height * d); }
    ctx.setTransform(d, 0, 0, d, 0, 0); ctx.clearRect(0, 0, r.width, r.height);
    return r;
  }
  function spark(e, R, col, a, core) {
    const g = ctx.createRadialGradient(e.x, e.y, 0, e.x, e.y, R);
    g.addColorStop(0, `rgba(${col},${0.9 * a})`); g.addColorStop(0.35, `rgba(${col},${0.35 * a})`); g.addColorStop(1, `rgba(${col},0)`);
    ctx.fillStyle = g; ctx.beginPath(); ctx.arc(e.x, e.y, R, 0, 7); ctx.fill();
    ctx.fillStyle = `rgba(255,255,255,${a})`; ctx.beginPath(); ctx.arc(e.x, e.y, core, 0, 7); ctx.fill();
  }
  function paint() {
    const off = size(), dark = getComputedStyle(document.documentElement).colorScheme === 'dark', at = (P) => viewer.modelToScreen(P.map(v)).map((p) => ({ x: p.x - off.left - scrollX, y: p.y - off.top - scrollY }));
    const X = viewAxes(), [e0, e1] = at([X.center, add(X.center, X.right)]), Z = Math.max(0.45, Math.min(1.1, Math.hypot(e1.x - e0.x, e1.y - e0.y) / 85));   // 粒と矢印は、分子の見かけの大きさに合わせる
    const col = F.mode === 'mix' ? (dark ? '110,205,255' : '0,105,255') : dark ? '255,190,80' : '245,130,0';
    ctx.lineCap = 'butt'; ctx.globalCompositeOperation = dark ? 'lighter' : 'source-over';
    const tail = (P, w) => { for (let i = 1; i < P.length; i++) { const f = i / P.length; ctx.strokeStyle = `rgba(${col},${(0.6 * f * f).toFixed(3)})`; ctx.lineWidth = 1 + w * f; ctx.beginPath(); ctx.moveTo(P[i - 1].x, P[i - 1].y); ctx.lineTo(P[i].x, P[i].y); ctx.stroke(); } };
    if (F.mode === 'mix') { F.P.forEach((p) => { if (p.tr.length < 2) return; const P = at(p.tr); tail(P, 5 * Z); spark(P.at(-1), 19 * Z, col, 0.95, 3.8 * Z); }); return; }
    if (F.ph === 'hold' || F.to === F.k || !F.mv) return;
    const pop = F.ph === 'show' ? ease(Math.min(1, F.u * 2.2)) : F.ph === 'rest' ? 1 - ease(F.u) : 1, B = F.beads.flat();
    if (B.length) {
      F.trail.push(B); if (F.trail.length > 16) F.trail.shift();
      if (F.ph === 'move') B.forEach((_, i) => tail(at(F.trail.filter((x) => x.length === B.length).map((x) => x[i])), 6 * Z));
      at(B).forEach((p) => spark(p, 22 * pop * Z, col, pop, 4.6 * pop * Z));
    }
    // 電子対の行き先を示す曲がった矢印
    const a = F.ph === 'show' ? 1 : F.ph === 'move' ? Math.max(0, 1 - F.u * (F.ov?.guide ? 1.4 : 2.6)) : 0; if (a <= 0) return;
    const g0 = F.ph === 'show' ? ease(Math.max(0, Math.min(1, (F.u - 0.2) / 0.7))) : 1, C = at([Chem.centroid([...F.m.who].map((i) => X3()[i]))])[0];
    ctx.lineCap = 'round'; ctx.globalCompositeOperation = 'source-over'; ctx.lineJoin = 'round';
    const nm = F.mv.length, seq = F.ov?.guide && nm > 1, At = seq ? at(X3()) : [];
    F.mv.forEach((x, no) => {
      const g = seq && F.ph === 'show' ? ease(Math.max(0, Math.min(1, (F.u * nm * 1.12 - no - 0.1) / 0.75))) : g0;
      const w = F.path?.get(x); if (!w || g < 0.05) return;
      const [p, q] = at(w.slice(0, 2)), dx = q.x - p.x, dy = q.y - p.y, l = Math.hypot(dx, dy) || 1, mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2;
      let nx = -dy / l, ny = dx / l; if (nx * (mx - C.x) + ny * (my - C.y) < 0) { nx = -nx; ny = -ny; }
      const h = 26 * Z + l * 0.35, c = { x: mx + nx * h, y: my + ny * h }, P = [];
      for (let i = 0; i <= 24; i++) { const t = 0.08 + 0.84 * g * i / 24, u = 1 - t; P.push([u * u * p.x + 2 * u * t * c.x + t * t * q.x, u * u * p.y + 2 * u * t * c.y + t * t * q.y]); }
      const e = P[24], b = P[21], an = Math.atan2(e[1] - b[1], e[0] - b[0]), hd = (r, z) => [e[0] + r * Math.cos(an + z), e[1] + r * Math.sin(an + z)];
      for (const [c0, lw] of [[dark ? `rgba(0,0,0,${0.35 * a})` : `rgba(255,255,255,${0.8 * a})`, 6 * Z], [`rgba(${dark ? '255,205,110' : '225,105,0'},${a})`, 2.6 * Z]]) {
        ctx.strokeStyle = ctx.fillStyle = c0; ctx.lineWidth = lw; ctx.beginPath(); P.slice(0, 23).forEach((z, i) => ctx[i ? 'lineTo' : 'moveTo'](...z)); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(...hd(5 * Z, 0)); ctx.lineTo(...hd(11 * Z, 2.62)); ctx.lineTo(...hd(11 * Z, -2.62)); ctx.closePath(); ctx.fill(); if (c0.includes('255,255,255') || c0.startsWith('rgba(0,0,0')) { ctx.lineWidth = 3 * Z; ctx.stroke(); }
      }
      if (seq) {   // 順番の番号
        const far = (y) => Math.min(...At.map((z) => Math.hypot(z.x - y[0], z.y - y[1]))), [bx, by] = [12, 9, 15, 6, 17].map((k) => P[k]).reduce((m, y) => (far(m) > 22 * Z || far(y) <= far(m) ? m : y)).map((y, i) => y + (Z < 0.7 ? 9 * [nx, ny][i] : 0)), R = Math.max(7.5, 10.5 * Z);   // 原子名と重ならない所
        ctx.fillStyle = `rgba(${dark ? '255,170,40' : '225,105,0'},${a})`; ctx.beginPath(); ctx.arc(bx, by, R, 0, 7); ctx.fill(); ctx.strokeStyle = `rgba(255,255,255,${0.9 * a})`; ctx.lineWidth = 1.5; ctx.stroke();
        ctx.font = `800 ${R * 1.25}px -apple-system, sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillStyle = `rgba(255,255,255,${a})`; ctx.fillText(String(no + 1), bx, by + 0.5);
      }
    });
  }

  /* ---------- 再生 ---------- */
  // 動く電子対を、押す側から押される側への順に並べる。矢印の番号と説明はこの順
  function chain(mv, G) {
    if (!mv || mv.length < 2) return mv;
    const ends = (y) => (y.k != null ? [G.bonds[y.k].a, G.bonds[y.k].b] : [y.i]), hit = (x, y) => x !== y && ends(x.to).some((i) => ends(y.from).includes(i));
    const rest = mv.slice(), out = []; let c = rest.find((y) => !rest.some((x) => hit(x, y))) || rest[0];
    while (c) { out.push(c); rest.splice(rest.indexOf(c), 1); c = rest.find((y) => hit(out.at(-1), y)) || rest[0]; }
    return out;
  }
  function aim(to) {   // 構造 k から to への準備
    const m = F.m; F.to = (to + m.L.length) % m.L.length; F.mv = F.to === F.k || m.L[F.to].back ? null : chain(Electron.moves(m.G, m.L[F.k], m.L[F.to]), m.G); F.path = new Map(); F.trail = [];
  }
  function redraw() { drawShapes(); viewer.render(); LB.dirty = true; }
  const blocked = () => !S.model || Rx.active || Crystal.active || Flat.covering || document.body.classList.contains('lab-on');
  function tick(t) {
    if (!active()) return;
    F.raf = requestAnimationFrame(tick);
    const all = Math.min(0.1, (t - (F.last || t)) / 1000), dt = all * (S.set.resoSpeed || 1); F.last = t;
    if (blocked() || !model() || !active()) { size(); return; }
    if (F.mode === 'mix') { const n = Math.max(1, Math.round(all * 60)); for (let i = 0; i < n; i++) stepFree(dt / n); paint(); return; }
    const run = F.play || F.ph !== 'hold';
    if (run) {
      F.u += dt / (F.ov?.guide && F.mv ? { hold: 0.9, show: 0.5 + 0.95 * F.mv.length, move: 1.9, rest: 0.6 } : TIME)[F.ph];
      let next = false;
      if (F.u >= 1) {
        F.u = 0; next = true;
        if (F.ph === 'hold') { if (F.to === F.k) aim(F.k + 1); F.ph = 'show'; }
        else if (F.ph === 'show') F.ph = 'move'; else if (F.ph === 'move') F.ph = 'rest';
        else { F.k = F.to; F.mv = null; F.ph = 'hold'; F.trail = []; }
        bar();
      }
      if (next || F.ph === 'move') redraw();
    }
    paint();
  }
  // 始めるときに、動く結合の面が見える向きへ回し、小さな分子は少し近づける
  const TILT = 0.62;
  const plane = () => { let n = [0, 0, 0]; F.m.who.forEach((i) => { const x = F.m.n[i]; n = add(n, dot(n, x) < 0 ? mul(x, -1) : x); }); return n; };
  function face(n = plane(), alive = active, extra = [], lean = 0) {   // extra：分子の外に描く印の位置。これも画面に収める。lean：面を手前へ倒し、面の上に付くものを横から見せる角度
    if (norm(n) < 0.1) return;
    const q = viewer.getView().slice(4);
    let s = rotq(q, unit(n)); if (s[2] < 0) s = mul(s, -1);
    const g = lean ? [0, Math.sin(lean), Math.cos(lean)] : [0, 0, 1], a = Math.acos(Math.min(1, dot(s, g))), th = Math.max(0, a - (lean ? 0.12 : TILT)), ax = th > 0.02 ? unit(cross(s, g)) : [1, 0, 0];
    const box = $('#visArea').getBoundingClientRect(), h0 = th / 2, X = viewAxes(), P = [...S.X, ...extra].map((p) => rotq([...mul(ax, Math.sin(h0)), Math.cos(h0)], rotq(q, sub(p, X.center))));
    const [u0, u1] = viewer.modelToScreen([v(X.center), v(add(X.center, X.right))]), ppa = Math.hypot(u1.x - u0.x, u1.y - u0.y);
    const sp = (k) => Math.max(1, ppa * 2 * Math.max(...P.map((p) => Math.abs(p[k])))), fit = Math.min((box.width - (box.width < 500 ? 56 : 90)) / sp(0), (box.height - (box.height < 260 ? 34 : 84)) / sp(1)), z = fit < 1 ? Math.max(0.5, fit) : Math.min(105 / ppa > 1 ? 105 / ppa : 1, fit);
    if (th < 0.02 && Math.abs(z - 1) < 0.03) return;
    const t0 = performance.now(), tok = ++F.turn; let done = 0;
    const go = (t) => {
      if (tok !== F.turn || !alive() || blocked()) return;
      const e = ease(Math.max(0, Math.min(1, (t - t0) / 650))), d = e - done; done = e;
      const c = viewer.getView(), h = th * d / 2, r = [...mul(ax, Math.sin(h)), Math.cos(h)], b = c.slice(4);
      viewer.setView([c[0], c[1], c[2], c[3], r[3] * b[0] + r[0] * b[3] + r[1] * b[2] - r[2] * b[1], r[3] * b[1] - r[0] * b[2] + r[1] * b[3] + r[2] * b[0], r[3] * b[2] + r[0] * b[1] - r[1] * b[0] + r[2] * b[3], r[3] * b[3] - r[0] * b[0] - r[1] * b[1] - r[2] * b[2]]);
      if (Math.abs(z - 1) > 0.03) viewer.zoom(z ** d); viewer.render();
      if (e < 1) requestAnimationFrame(go);
    };
    requestAnimationFrame(go);
  }
  // 見える領域からはみ出した分子を、収まる大きさまで縮める（拡大はしない）
  function tuck() {
    if (!S.model || blocked()) return;
    const b = $('#visArea').getBoundingClientRect(), cx = (b.left + b.right) / 2, cy = (b.top + b.bottom) / 2, P = viewer.modelToScreen(S.X.map(v)), m = (f) => Math.max(1, ...P.map(f));
    const z = Math.min((b.width / 2 - 40) / m((p) => Math.abs(p.x - scrollX - cx)), (b.height / 2 - 34) / m((p) => Math.abs(p.y - scrollY - cy)));
    if (z < 0.98) { viewer.zoom(Math.max(0.4, z), 250); LB.dirty = true; }
  }
  // 共鳴の表示を始める・終える。mode：step（構造ごと）、mix（共鳴混成体）、off
  function set(mode, o = {}) {
    if (mode !== 'off' && !ready()) return;
    if (mode !== 'off') { if (Flat.covering) $('#eStage [data-stage="3d"]').click(); if (S.set.style === 'sphere') { $('#styleSeg [data-style=ballstick]').click(); } }
    const was = F.mode; F.mode = mode; F.play = mode === 'step' && o.play !== false;
    if (o.k != null) { F.k = Math.max(0, Math.min(F.m.L.length - 1, o.k)); }
    if (mode !== was || o.k != null) { F.to = F.k; F.mv = null; F.ph = 'hold'; F.u = 0.35; F.trail = []; }
    if (mode === 'mix') seed();
    cv.hidden = mode === 'off'; cancelAnimationFrame(F.raf); F.last = 0;
    if (mode !== 'off') F.raf = requestAnimationFrame(tick);
    applyStyle(); bar();
    if (was === 'off' && mode !== 'off' && !o.still) face();
  }
  function step(d) {   // 1 つ先・前の構造へ動かして止まる
    if (F.mode !== 'step') set('step', { play: false });
    if (F.ph !== 'hold') { F.k = F.to; }
    F.play = false; F.ph = 'show'; F.u = 0; aim(F.k + d); redraw(); bar();
  }
  const play = () => { if (F.mode !== 'step') set('step'); else { F.play = !F.play; bar(); } };

  /* ---------- 画面下の操作 ---------- */
  function say() {
    const G = F.m.G, n = (i) => S.names[i], nm = (x) => (x.k != null ? `${n(G.bonds[x.k].a)}–${n(G.bonds[x.k].b)}` : `${n(x.i)} の孤立電子対`);
    if (F.mode === 'mix') return '実際の分子の姿。電子は全体に広がる';
    if (F.ph === 'hold' || !F.mv) return F.m.L[F.k].major ? '寄与の大きい構造' : '寄与の小さい構造';
    return F.mv.length > 2 ? `π 電子 ${F.mv.length} 組がとなりへ移る` : F.mv.map((x) => `${nm(x.from)} → ${nm(x.to)}`).join('、');
  }
  function bar() {
    const el = $('#resoBar'); if (!el) return;
    const pane = $('.pane.on')?.dataset.pane, show = !blocked() && !['build', 'reaction', 'gas', 'cell', 'crystal'].includes(pane) && !Orient.active && ready();
    el.hidden = !show; document.body.classList.toggle('has-reso', show || Orient.active);
    const on = active(); document.body.classList.toggle('reso-on', (show && on) || Orient.active); Orient.bar();
    if (show) {
      $('#rbOn').hidden = on; $('#rbC').hidden = !on; $('#rbN').textContent = `${F.m.total} つの構造`;
      if (on) {
        $('#rbT').textContent = F.mode === 'mix' ? '共鳴混成体' : F.ph === 'hold' || F.to === F.k ? `構造 ${F.k + 1} / ${F.m.L.length}` : `構造 ${F.k + 1} → ${F.to + 1}`;
        $('#rbS').textContent = say();
        el.querySelector('[data-rb=play] use').setAttribute('href', F.mode === 'step' && F.play ? '#i-pause' : '#i-play');
        el.querySelector('[data-rb=play]').setAttribute('aria-label', F.mode === 'step' && F.play ? '止める' : '動かす');
        el.querySelector('[data-rb=mix]').classList.toggle('on', F.mode === 'mix');
      }
    }
    const b = $('#resoPlay'); if (!b) return;
    b.disabled = !ready(); b.querySelector('span').textContent = on && F.mode === 'step' && F.play ? '止める' : '共鳴を動かす'; b.querySelector('use').setAttribute('href', on && F.play ? '#i-pause' : '#i-play');
    $$('#resoList .item').forEach((x) => x.classList.toggle('on', on && x.dataset.r === (F.mode === 'mix' ? 'h' : String(F.k))));
  }
  // 分子・タブ・画面が変わったとき
  function sync() {
    Orient.sync();
    const was = F.key, on = active(); model();
    if (on && F.key !== was) { cv.hidden = true; cancelAnimationFrame(F.raf); if (S.model && !Rx.active && !Crystal.active) applyStyle(); }
    if (F.mode === 'mix' && !F.P.length && F.m) seed();
    bar();
  }
  function bind() {
    cv = $('#flow'); ctx = cv.getContext('2d');
    $('#rbOn').addEventListener('click', () => set('step'));
    $('#resoBar').addEventListener('click', (e) => { const k = e.target.closest('[data-rb]')?.dataset.rb; if (k === 'off') set('off'); else if (k === 'play') play(); else if (k === 'prev') step(-1); else if (k === 'next') step(1); else if (k === 'mix') set(F.mode === 'mix' ? 'step' : 'mix', { play: false }); });
    $('#resoPlay').addEventListener('click', play);
  }
  return { bind, sync, model, ready, over, face, tuck, chain, draw, own, set, step, play, badge, charge, bar, get active() { return active(); }, _F: F };
})();
