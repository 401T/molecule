'use strict';
/* 「反応」タブ：react.js が作った反応の動きを 3D で再生し、反応式・生成物・結合の組み変えを示す */
const Rx = (() => {
  const { sub, add, mul, dot, cross, norm, unit } = Chem;
  const K = { active: false, tab: false, g: null, X: null, list: [], id: null, choice: 0, site: 0, sites: [], film: null, t: 0, play: false, speed: 1, last: 0, raf: 0, model: null, names: null, err: '', graph: 'path' };
  const CUT = '#ff453a', NEW = '#30c758', MOVE = '#bf5af2';

  /* ---------- 今の分子 ---------- */
  function read() {
    K.g = null; K.list = []; K.err = '';
    if (!S.model || !S.X.length) return;
    const g = Electron.graph();
    if (g.atoms.length !== S.X.length) return;
    if (g.atoms.length > 90) { K.err = '原子が 90 個より多い分子では、反応を起こせません。'; return; }
    K.g = Reaction.copy(g); K.X = S.X.map((p) => p.slice());
    K.list = Reaction.available(K.g, K.X);
  }
  // 反応の部品から分子を作って、今の分子にする
  function toMolecule(g, X, info) {
    const m = OCL.Molecule.fromMolfile(Reaction.toOCL(g, X).toMolfile());
    const f = m.getMolecularFormula(), smi = m.getCompactCopy();
    smi.removeExplicitHydrogens();
    ++S.token;
    setBusy(false);
    $('#cands').hidden = true;
    setMolecule(m, null, { cid: null, ja: info.ja || null, desc: info.desc || '', p: { Title: info.ja || Reaction.hillText(g).replace(/\^.*/, ''), MolecularFormula: f.formula, MolecularWeight: f.relativeWeight, SMILES: smi.toSmiles() }, source: 'generated' });
  }

  /* ---------- 反応を選ぶ ---------- */
  // src：主役の分子 g・X と、当てはまる規則 list、相手の分子 alt、反応しない分子 rest。null なら今の分子だけ
  const now = () => K.src || K;
  function choose(id, choice = 0, site = 0, src = K.src) {
    const it = (src || K).list.find((x) => x.rule.id === id);
    if (!it) return;
    K.src = src;
    K.id = id; K.choice = choice; K.site = site;
    withBusy('反応の動きを計算中', async () => {
      K.sites = Reaction.plan(it.rule, now().g, now().X, choice, now().alt);
      const s = K.sites[Math.min(site, K.sites.length - 1)];
      const r = $('#visArea').getBoundingClientRect();
      K.film = Reaction.film(s, r.height > r.width * 1.15);
      K.film.site = s; if (src?.rest?.length) aside(K.film, src.rest); K.eq = Reaction.equation(s); K.heat = Reaction.heat(s);
      K.thermo = Energy.thermo(s);
      K.prof = Energy.curve(Energy.profile(s, K.thermo ? K.thermo.dH : K.heat.dH));
      K.names = [Reaction.parts(K.film.g0), Reaction.parts(K.film.g1)].map((L, k) => L.map((c) => { const n = Reaction.nameOf(Reaction.pick(k ? K.film.g1 : K.film.g0, c)); return { c, text: s.rule.poly && k ? n.poly || '重合体の一部' : n.ja || Reaction.fmt(n.f), html: !n.ja }; }));
      open(); render(); start(0);
      let box = $('#rNow'); while (box && box.scrollHeight <= box.clientHeight + 1 || box && getComputedStyle(box).overflowY === 'visible') box = box.parentElement;
      if (box && box !== document.documentElement && box !== document.body) box.scrollTop = 0;
    });
  }
  /* ビーカーの分子を並べる。広い画面では横長に、縦長の画面では縦に積む */
  function pack(L, wide, gap = 1.5) {
    const box = L.map((x) => [0, 1].map((d) => { const a = x.X.map((p) => p[d]); return [Math.min(...a) - 0.9, Math.max(...a) + 0.9]; }));
    const w = box.map((b) => b[0][1] - b[0][0]), h = box.map((b) => b[1][1] - b[1][0] + 0.9);
    const W = Math.max(...w, Math.sqrt(w.reduce((s, x, i) => s + (x + gap) * (h[i] + gap), 0) * wide)), rows = [];
    let row = null;
    L.forEach((_, i) => { if (!row || row.w + w[i] > W * 1.02) rows.push(row = { w: 0, h: 0, L: [] }); row.L.push(i); row.w += w[i] + gap; row.h = Math.max(row.h, h[i]); });
    const H = rows.reduce((s, r) => s + r.h + gap, -gap), at = [];
    let y = H / 2;
    rows.forEach((r) => { let x = -(r.w - gap) / 2; r.L.forEach((i) => { at[i] = [x - box[i][0][0], y - r.h / 2 - (box[i][1][0] + box[i][1][1]) / 2, 0]; x += w[i] + gap; }); y -= r.h + gap; });
    return { at, H, W: Math.max(...rows.map((r) => r.w - gap)) };
  }
  // 反応に加わらない分子を、動きの下に並べて添える
  function aside(f, rest) {
    let n = f.g0.atoms.length;
    const L = rest.filter((x) => (n += x.g.atoms.length) <= 240); if (!L.length) return;
    const all = f.ph.flatMap((p) => p.X.flat()), lo = Math.min(...all.map((p) => p[1])), xs = all.map((p) => p[0]), c = (Math.min(...xs) + Math.max(...xs)) / 2;
    const { at, H } = pack(L, 5), Y = L.flatMap((x, i) => x.X.map((p) => [p[0] + at[i][0] + c, p[1] + at[i][1] + lo - H / 2 - 2.2, p[2]]));
    const memo = new Map(), join = (g) => { if (!memo.has(g)) memo.set(g, Reaction.combine([{ g, X: [] }, ...L.map((x) => ({ g: x.g, X: [] }))]).g); return memo.get(g); };
    f.ph.forEach((p) => { p.X = p.X.map((X) => [...X, ...Y]); p.a = join(p.a); p.b = join(p.b); });
    f.g0 = join(f.g0); f.g1 = join(f.g1);
  }
  // 反応の前：ビーカーに入れたものを 3D に並べる。新しく入れたものは上から落ちてくる
  function stage(items) {
    let n = 0;
    const L = items.filter((x) => (n += x.g.atoms.length) <= 320), r = $('#visArea').getBoundingClientRect(), { at } = pack(L, Math.max(0.5, Math.min(2.4, r.width / r.height)));
    const g = Reaction.combine(L.map((x) => ({ g: x.g, X: [] }))).g, was = K.seat || new Map(), P1 = [], P0 = [], names = [], seat = new Map();
    let o = 0;
    L.forEach((x, i) => {
      const from = was.get(x.id) || add(at[i], [0, 7, 0]);
      x.X.forEach((p) => { P1.push(add(p, at[i])); P0.push(add(p, from)); });
      names.push({ c: x.X.map((_, k) => o + k), text: x.ja }); o += x.X.length; seat.set(x.id, at[i]);
    });
    const still = L.every((x, i) => was.has(x.id) && Chem.dist(was.get(x.id), at[i]) < 0.01), N = 14;
    K.seat = seat; K.id = null; K.src = null; K.prof = null; K.names = [names, names];
    K.film = { stage: true, ph: [{ X: Array.from({ length: N + 1 }, (_, t) => { const u = 1 - (1 - t / N) ** 3; return P1.map((p, i) => add(mul(P0[i], 1 - u), mul(p, u))); }), a: g, b: g, cap: '', sec: 0.6, step: -1 }], g0: g, g1: g, fresh: new Set(), sec: 0.6, site: { steps: [], rule: {} } };
    open(); if (still) { K.t = 0.6; draw(); } else start(0);
    const nm = $('#bdName'); nm.textContent = '実験台'; nm.className = 'large-title'; $('#bdSub').textContent = 'ビーカーの中身'; $('#bdEn').textContent = '';
    const F = [...new Set(L.map((x) => Reaction.fmt(Reaction.nameOf(x.g).f)))]; $('#bdFormula').innerHTML = F.slice(0, 4).join(' ＋ ') + (F.length > 4 ? ` ＋ ほか ${F.length - 4} 種` : ''); $('#bdMw').parentElement.hidden = true; $('#bdChir').className = 'fact chir'; $('#bdChir').textContent = '';
    if (n > 320) toast('一部の分子は 3D に出していません', '原子が多いので、入れた順に表示しています。判定には含めています。');
  }
  // 反応が起こらないときの動き：近づいて、もとの分子のまま離れる。終わると自動で元の表示に戻る
  function miss(site) {
    withBusy('動きを計算中', async () => {
      const r = $('#visArea').getBoundingClientRect();
      K.id = null; K.src = null; K.film = Reaction.film(site, r.height > r.width * 1.15);
      K.film.site = site; K.prof = null; K.thermo = null;
      K.names = [K.film.g0, K.film.g1].map((G) => Reaction.parts(G).map((c) => { const n = Reaction.nameOf(Reaction.pick(G, c)); return { c, text: n.ja || Reaction.fmt(n.f), html: !n.ja }; }));
      open(); start(0);
    });
  }
  function open() {
    if (!K.film.stage) K.seat = null;
    if (!K.active) {
      K.active = true;
      LB.rings.forEach((el) => { el.style.display = 'none'; });
      viewer.removeAllSurfaces();
    }
    fit();
  }
  // 反応を終えて、もとの分子の表示に戻す
  function close(restore = true, keep = false, quiet = false) {
    if (!keep) Bench.clear();
    if (!K.active) return;
    K.active = false; K.play = false; K.id = null; K.film = null; K.src = null; K.seat = null;
    cancelAnimationFrame(K.raf);
    $('#modeHint').hidden = true;
    $('#bdMw').parentElement.hidden = false;
    viewer.removeAllShapes(); viewer.removeAllModels(); K.model = null;
    LB.pool.forEach((el) => { el.style.display = 'none'; });
    if (restore && S.model) { renderModel({ resetView: true }); renderStereoPanel(); renderInfo(); }
    if (K.tab) { render(); if (restore && !quiet) Bench.stage(); }
  }
  // 反応の始めから終わりまで、すべての原子が収まる大きさにする
  function fit() {
    const P = K.film.ph, ends = K.film.stage ? [P[0].X.at(-1)] : [P[0].X[0], P[P.length - 1].X.at(-1), ...P.map((p) => p.X[Math.floor(p.X.length / 2)])];
    viewer.removeAllModels(); viewer.removeAllShapes();
    const m = viewer.addModel();
    m.addAtoms(ends.flat().map((p) => ({ elem: 'He', x: p[0], y: p[1], z: p[2] })));
    m.setStyle({}, {});
    const w = viewer.getView(), a = 0.2;
    viewer.setView([w[0], w[1], w[2], w[3], Math.sin(a / 2), 0, 0, Math.cos(a / 2)]);
    fitView(); if (K.film.stage) viewer.zoom(0.84);
    const c = Chem.centroid(ends.flat());
    viewer.setZoomLimits(Math.max(...ends.flat().map((p) => Chem.dist(p, c))) + 5, 4000); viewer.setSlab(-200, 200);
    viewer.removeAllModels();
    K.model = viewer.addModel();
    K.model.addAtoms(K.film.g0.atoms.map((x, i) => ({ elem: x.e, x: P[0].X[0][i][0], y: P[0].X[0][i][1], z: P[0].X[0][i][2], bonds: [], bondOrder: [], serial: i })));
    K.at = K.model.selectedAtoms({});
    if (S.spin) viewer.spin('y', 0.6);
    draw();
  }

  /* ---------- 描画 ---------- */
  // 時刻 t（秒）の座標・段・進み具合
  function pose(t) {
    const P = K.film.ph;
    let k = 0;
    while (k < P.length - 1 && t > P[k].sec) { t -= P[k].sec; k++; }
    const p = P[k], u = Math.min(1, Math.max(0, t / p.sec)), f = u * (p.X.length - 1), i = Math.min(p.X.length - 2, Math.floor(f)), h = f - i;
    const X = p.X[i].map((q, j) => { const z = p.X[i + 1][j]; return [q[0] + (z[0] - q[0]) * h, q[1] + (z[1] - q[1]) * h, q[2] + (z[2] - q[2]) * h]; });
    return { k, p, u, X, s: p.w ? p.w[i] + (p.w[i + 1] - p.w[i]) * h : 0 };
  }
  const mixC = (a, b, t) => '#' + [1, 3, 5].map((i) => Math.round(parseInt(a.slice(i, i + 2), 16) * (1 - t) + parseInt(b.slice(i, i + 2), 16) * t).toString(16).padStart(2, '0')).join('');
  const SLOT = { 1: [[0], [1]], 2: [[-0.95, 0.95], [0.5, 0.5]], 3: [[-1.25, 1.25, 0], [0.4, 0.4, 0.4]] };   // 結合次数ごとの棒の位置と太さ（棒の太さに対する比）
  const slot = (o, k) => (o && k < o ? [SLOT[o][0][k], SLOT[o][1][k]] : [o ? SLOT[o][0][0] : 0, 0]);
  function draw() {
    if (!K.active || !K.model) return;
    const q = K.q = pose(K.t), { X, p, s } = q, st = S.set, G = K.film.g0, R = st.style === 'line' ? 0.035 : st.stick;
    K.at.forEach((a, i) => { a.x = X[i][0]; a.y = X[i][1]; a.z = X[i][2]; });
    for (const e of new Set(G.atoms.map((a) => a.e))) K.model.setStyle({ elem: e }, { sphere: { radius: Math.max(dispRadius(e), st.style === 'stick' ? R : 0), colorscheme: 'Jmol' } });
    viewer.removeAllShapes();
    const M = new Map(), mesh = (c) => { if (!M.has(c)) M.set(c, new Electron.Mesh(c)); return M.get(c); };
    const adj = (i) => [...p.a.adj[i], ...p.b.adj[i]];
    const pair = (a, b, oa, ob) => {
      const A = X[a], B = X[b], d = sub(B, A), l = norm(d);
      if (l < 1e-3) return;
      const z = unit(d);
      // 多重結合の棒は、となりの原子と同じ平面に並べる
      let w = null;
      if (Math.max(oa, ob) > 1) for (const [i, j] of [[a, b], [b, a]]) { for (const n of adj(i)) { if (n.j === j) continue; const x = cross(z, sub(X[n.j], X[i])); if (norm(x) > 0.25) { w = unit(cross(x, z)); break; } } if (w) break; }
      if (!w) w = unit(cross(z, Math.abs(z[2]) < 0.9 ? [0, 0, 1] : [0, 1, 0]));
      const kind = p.react ? (ob > oa ? NEW : ob < oa ? CUT : null) : K.film.fresh.has(a < b ? `${a}-${b}` : `${b}-${a}`) && q.k === K.film.ph.length - 1 && q.u < 0.55 ? NEW : null;
      const fade = !kind ? 0 : p.react ? Math.min(1, Math.round(Math.min(1, q.u * 6) * 4) / 4) : Math.round((1 - q.u / 0.55) * 4) / 4;
      for (let k = 0; k < Math.max(oa, ob, 1); k++) {
        const [ya, ra] = slot(oa, k), [yb, rb] = slot(ob, k), r = R * (ra + (rb - ra) * s), y = R * (ya + (yb - ya) * s);
        if (r < R * 0.04) continue;
        const o = mul(w, y), H = [[A, a], [B, b]];
        H.forEach(([c, i], n) => {
          const col = Chem.color(G.atoms[i].e), hex = kind && (!p.react || k >= Math.min(oa, ob)) ? mixC(col, kind, fade * 0.9) : col;
          const from = add(c, o), dir = n ? mul(z, -1) : z;
          mesh(hex).lathe(from, dir, [[0, r], [l / 2, r]], G.atoms.length > 40 ? 10 : 16);
        });
      }
    };
    const seen = new Set();
    p.a.bonds.forEach((b) => { const o = Reaction.bondOf(p.b, b.a, b.b); seen.add(`${Math.min(b.a, b.b)}-${Math.max(b.a, b.b)}`); pair(b.a, b.b, b.o, o ? o.o : 0); });
    if (p.b !== p.a) p.b.bonds.forEach((b) => { if (!seen.has(`${Math.min(b.a, b.b)}-${Math.max(b.a, b.b)}`)) pair(b.a, b.b, 0, b.o); });
    if (p.mv && p.mv.length && (p.hold || q.u < 0.3)) arrows(mesh, q);
    M.forEach((m) => m.show());
    viewer.render();
    labels(viewer.getView()); LB.dirty = false;
    caption();
  }
  // 電子対の動きを、出どころから行き先への曲がった矢印で示す（電子 1 個の動きは細い矢印）
  function arrows(mesh, q) {
    const { X, p } = q, at = viewAxes().toward, grow = p.hold ? Math.min(1, q.u / 0.55) : 1, thin = p.hold ? 1 : 1 - q.u / 0.3, G = K.film.g0, M = mesh(MOVE);
    const mid = (L) => mul(L.reduce((s, i) => add(s, X[i]), [0, 0, 0]), 1 / L.length), used = [];
    const all = Chem.centroid([...new Set(p.mv.flatMap((m) => [...m.from, ...m.to]))].map((i) => X[i]));
    p.mv.forEach((m) => {
      const k = m.one ? 0.62 : 1, r = 0.05 * k * Math.sqrt(thin), sh = m.from.find((i) => m.to.includes(i));
      // 孤立電子対は原子の表面から、結合の電子は結合の中ほどから出る
      const other = (L) => L.find((i) => i !== sh) ?? sh, R = (i) => dispRadius(G.atoms[i].e);
      let a, b;
      if (m.from.length === 1) { const d = unit(sub(X[other(m.to)], X[sh])); a = add(X[sh], mul(d, R(sh) * 0.7)); } else a = mid(m.from);
      if (m.to.length === 1) b = X[sh]; else b = m.from.length === 1 ? add(X[other(m.to)], mul(unit(sub(X[sh], X[other(m.to)])), R(other(m.to)) + 0.12)) : mid(m.to);
      const d = sub(b, a), l = norm(d);
      let n = cross(at, l > 0.05 ? d : [0.4, 1, 0.1]); n = norm(n) < 0.05 ? unit(cross(at, [0.31, 0.95, 0.1])) : unit(n);
      const c = mul(add(a, b), 0.5), hit = used.filter((u) => Chem.dist(u, c) < 0.5).length;
      if (dot(n, sub(c, all)) < 0) n = mul(n, -1);
      if (hit % 2) n = mul(n, -1);
      used.push(c);
      const h = 0.45 + 0.42 * l, front = mul(at, 0.42), P0 = add(a, add(mul(front, 0.8), mul(n, 0.1))), P2 = m.to.length === 1 ? add(b, add(front, mul(n, R(sh) + 0.05))) : add(b, add(mul(front, 0.8), mul(n, 0.12))), P1 = add(c, add(mul(front, 1.6), mul(n, h + (m.to.length === 1 ? 0.35 : 0))));
      const B = (t) => add(add(mul(P0, (1 - t) * (1 - t)), mul(P1, 2 * t * (1 - t))), mul(P2, t * t)), N = 14, head = 0.24 * k, pts = Array.from({ length: N + 1 }, (_, i) => B(grow * i / N));
      let end = N; while (end > 1 && Chem.dist(pts[end], pts[N]) < head * 0.8) end--;
      for (let i = 0; i < end; i++) { const z = sub(pts[i + 1], pts[i]), len = norm(z); if (len > 1e-4) M.lathe(pts[i], unit(z), [[0, 0], [0, r], [len + r * 0.4, r], [len + r * 0.4, 0]], 8); }
      const z = sub(pts[N], pts[end]), len = norm(z);
      if (len > 1e-3) M.lathe(pts[end], unit(z), [[0, 0], [0, r * 2.7], [len, 0.004], [len, 0]], 12);
      if (m.from.length === 1 && p.hold) { const u = unit(cross(sub(P1, P0), at)); (m.one ? [0] : [0.1, -0.1]).forEach((s) => viewer.addSphere({ center: v(add(P0, mul(u, s))), radius: 0.07, color: MOVE })); }
    });
  }
  function caption() {
    const n = K.film.site.steps.length, st = K.q.p.step, txt = (n > 1 && st >= 0 && st < n ? `${st + 1}／${n}　` : '') + K.q.p.cap;
    const el = $('#modeHint'), sp = $('#modeHint span');
    if (K.film.stage) { el.hidden = true; return; }
    if (sp.textContent !== txt) { $('#modeHint use').setAttribute('href', '#i-flask'); sp.textContent = txt; }
    el.hidden = false;
    const r = $('#rTime'), v0 = Math.round(K.t / K.film.sec * 1000);
    if (r && +r.value !== v0) { r.value = v0; syncRangeFill(r); }
    const dot = $('#rDot');
    if (dot && K.prof) {
      const q = K.q, x = q.p.step < 0 ? 0 : q.p.react ? q.p.step + q.s : Math.min(n, q.p.step), pr = K.prof.p, y = pr.net ? x / n : x;
      dot.setAttribute('cx', K.prof.X(y).toFixed(1)); dot.setAttribute('cy', K.prof.Y(Energy.at(pr, Math.min(pr.n, y))).toFixed(1));
    }
  }
  const Q = (q) => (q ? `<sup>${Math.abs(q) > 1 ? Math.abs(q) : ''}${q > 0 ? '+' : '−'}</sup>` : '');
  // 元素記号・電荷・分子の名前
  function labels(view) {
    if (!K.q) return;
    const st = S.set, { X, p, s, k: ph, u } = K.q, G = s > 0.5 ? p.b : p.a, qv = [view[4], view[5], view[6], view[7]], mg = [view[0], view[1], view[2]];
    const right = rotq([-qv[0], -qv[1], -qv[2], qv[3]], [1, 0, 0]), big = st.style === 'ballstick' || st.style === 'sphere';
    const pts = []; X.forEach((x, i) => { pts.push(v(x), v(add(x, mul(right, dispRadius(G.atoms[i].e))))); });
    const sc = viewer.modelToScreen(pts), off = $('#labels').getBoundingClientRect();
    const A = X.map((x, i) => { const a = sc[2 * i], b = sc[2 * i + 1]; return { i, x: a.x - off.left - scrollX, y: a.y - off.top - scrollY, r: Math.hypot(b.x - a.x, b.y - a.y), d: rotq(qv, add(x, mg))[2] }; }).sort((a, b) => b.d - a.d);
    let k = 0;
    const put = (html, cls, x, y, fs, z) => {
      const el = labelEl(k++);
      if (el.className !== cls) el.className = cls;
      if (el._h !== html) { el.innerHTML = html; el._h = html; }
      el.style.fontSize = fs.toFixed(1) + 'px'; el.style.zIndex = z; el.style.display = '';
      el.style.transform = `translate(${x.toFixed(1)}px, ${y.toFixed(1)}px) translate(-50%, -50%)`;
    };
    A.forEach((a, n) => {
      const { e, q } = G.atoms[a.i];
      if (st.labels === 'none' && !q) return;
      for (let j = 0; j < n; j++) if ((A[j].x - a.x) ** 2 + (A[j].y - a.y) ** 2 < (Math.max(4, A[j].r) * 0.88) ** 2) return;
      const fs = (big ? Math.max(7, Math.min(16, a.r * 0.62)) : 10) * st.labelScale;
      if (big && fs < 7.5 && e === 'H' && !q) return;
      put(e + Q(q), 'lb' + (big ? (Chem.isLight(Chem.color(e)) ? ' dark' : '') : ' pill'), a.x, a.y - (big ? 0 : a.r + 8), fs, 1000 + Math.round(a.d * 10));
    });
    // 分子の名前：始めと終わりだけ、それぞれの分子の下に出す
    const L = K.film.stage || (ph === 0 && u < 0.35) ? K.names[0] : ph === K.film.ph.length - 1 && u > 0.7 ? K.names[1] : null;
    if (L) {
      const by = new Map(A.map((a) => [a.i, a])), box = [];
      L.forEach((m) => {
        const P = m.c.map((i) => by.get(i)), x = P.reduce((t, a) => t + a.x, 0) / P.length;
        let y = Math.max(...P.map((a) => a.y + a.r)) + 14;
        const t0 = m.text.replace(/<[^>]+>/g, ''), w = [...t0].reduce((s, c) => s + (/[ -~]/.test(c) ? 7 : 12), 18);
        // 同じ名前が近くにあれば 1 つにまとめ、ほかの名前とは縦にずらす
        if (!K.film.stage && box.some((b) => b.t === m.text && Math.hypot(b.x - x, b.y - y) < 150)) return;
        for (let t = 0; t < 6 && box.some((b) => Math.abs(b.x - x) < (b.w + w) / 2 && Math.abs(b.y - y) < 24); t++) y += 25;
        box.push({ x, y, w, t: m.text });
        put(m.html ? m.text : esc(m.text), 'lb pill rx-name', x, y, 12, 4000);
      });
    }
    for (; k < LB.pool.length; k++) if (LB.pool[k].style.display !== 'none') LB.pool[k].style.display = 'none';
  }

  /* ---------- 再生 ---------- */
  function start(t) { if (t != null) K.t = t; K.play = true; K.last = performance.now(); cancelAnimationFrame(K.raf); K.raf = requestAnimationFrame(tick); playBtn(); }
  function stop() { K.play = false; cancelAnimationFrame(K.raf); playBtn(); }
  function tick(now) {
    if (!K.active || !K.play) return;
    K.t += Math.min(0.1, (now - K.last) / 1000) * K.speed; K.last = now;
    if (K.t >= K.film.sec) { K.t = K.film.sec; draw(); stop(); if (K.film.site.none) setTimeout(() => { if (K.active && K.film.site.none && !K.play) close(true, true); }, 900); return; }
    draw();
    K.raf = requestAnimationFrame(tick);
  }
  function playBtn() {
    const b = $('#rPlay');
    if (!b) return;
    const end = K.film && K.t >= K.film.sec - 1e-6;
    b.querySelector('use').setAttribute('href', K.play ? '#i-pause' : '#i-play');
    b.querySelector('span').textContent = K.play ? '一時停止' : end ? 'もう一度見る' : '再生';
  }

  /* ---------- パネル ---------- */
  const bondName = (k) => k.replace(/^((?!C[-=#])[A-Z][a-z]?)([-=#])C$/, 'C$2$1').replace('-', '–').replace('=', '＝').replace('#', '≡');
  const mainOf = (s) => { const G = s.steps.at(-1).b, L = Reaction.species(G).sort((a, b) => b.g.atoms.length - a.g.atoms.length), o = L.find((x) => x.g.atoms.some((a) => a.e === 'C')) || L[0]; return o; };
  function render() {
    const it = K.active && K.id && now().list.find((x) => x.rule.id === K.id);
    $('#rNow').hidden = !it;
    if (it) {
      const r = it.rule, pick = r.pick || (r.p || []).slice(1).find((q) => q.pick)?.pick, s = K.film.site;
      $('#rTitle').textContent = r.ja;
      $('#rEq').innerHTML = `<div class="rx-eq">${K.eq.html}</div><div class="rx-cond">${esc(r.cond)}</div>${s.note ? `<div class="rx-note">${esc(s.note)}</div>` : ''}`;
      $('#rMech').innerHTML = s.kind === 'net' ? '' : s.steps.map((x, i) => `<button type="button" class="item click" data-s="${i}"><div class="hd"><i class="rx-n">${i + 1}</i><span class="rx-st">${esc(x.cap)}${Energy.RDS[r.id] === i && s.steps.length > 1 ? '<em>最も遅い段階</em>' : ''}</span></div></button>`).join('');
      $('#rMechH').hidden = s.kind === 'net'; $('#rMechH').textContent = s.kind === 'stage' ? '反応の段階' : '反応機構';
      $('#rMechN').textContent = s.kind === 'mech' ? '紫の矢印は電子対の動きです。細い矢印は電子 1 個の動きを表します。段を押すと、そこから再生します。' : s.kind === 'stage' ? '途中にできるものの順です。電子の細かい動きは省いています。' : '';
      energy();
      $('#rPick').innerHTML = !pick || now().alt ? '' : pick.map(([n], i) => `<button type="button" class="mini-btn${i === K.choice ? ' on' : ''}" data-c="${i}">${esc(n)}</button>`).join('');
      const nm = K.sites.map((x) => { const o = mainOf(x); return o.ja || Reaction.fmt(o.f); }), top = K.sites[0]?.score, split = K.sites.some((x) => x.score < top - 0.5);
      $('#rSite').innerHTML = K.sites.length < 2 ? '' : nm.map((n, i) => `<button type="button" class="mini-btn${K.sites[i] === s ? ' on' : ''}" data-i="${i}">${n}${nm.filter((x) => x === n).length > 1 ? `（${nm.slice(0, i + 1).filter((x) => x === n).length}）` : ''}${split && K.sites[i].score >= top - 0.5 ? '・主' : ''}</button>`).join('');
      $('#rSiteH').hidden = K.sites.length < 2;
      const G = K.film.g1, was = Reaction.species(K.film.g0), L = Reaction.species(G).map((x) => ({ ...x, n0: was.find((y) => Reaction.idOf(y.g) === Reaction.idOf(x.g))?.n || 0 })).sort((a, b) => (b.n > b.n0) - (a.n > a.n0) || b.g.atoms.length - a.g.atoms.length);
      $('#rOut').innerHTML = r.poly ? `<div class="item"><div class="hd"><b>${esc(K.eq.R[0].ja)}</b></div><div class="sub">単量体 3 個分を表示しています。</div></div>`
        : L.map((x, i) => { const can = x.g.atoms.length > 1 && !x.g.atoms.some((a) => Electron.isMetal(a.e)), d = x.n - x.n0; return `<div class="item"><div class="hd"><b>${x.ja ? esc(x.ja) : Reaction.fmt(x.f)}</b><span class="r">${can && d > 0 ? `<button type="button" class="mini-btn" data-p="${i}">この分子にする</button>` : ''}</span></div><div class="sub"><span class="formula">${Reaction.fmt(x.f)}</span>${d > 1 ? `　${d} 個` : ''}${d <= 0 ? '　反応の前後で変わらない' : ''}</div></div>`; }).join('');
      K.out = L; K.nx = L.filter((x) => x.n > x.n0 && x.g.atoms.length > 1 && x.g.atoms.length <= 90 && !x.g.atoms.some((a) => Electron.isMetal(a.e)));
      if (K.nx.some((x) => x.g.atoms.some((a) => a.e === 'C') && x.g.atoms.length > 3)) K.nx = K.nx.filter((x) => x.g.atoms.some((a) => a.e === 'C') && x.g.atoms.length > 3);
      $('#rNextG').hidden = !K.nx.length || !!r.poly;
      const h = K.heat, row = (o) => Object.entries(o).map(([k, x]) => `${bondName(k)} × ${x.n}${h.dH != null ? `<small>（${x.v}）</small>` : ''}`).join('、') || 'なし';
      $('#rHeat').innerHTML = `<div><i class="rx-dot" style="background:${CUT}"></i>切れる結合　${row(h.cut)}</div><div><i class="rx-dot" style="background:${NEW}"></i>できる結合　${row(h.made)}</div>`;
      $('#rHeatN').textContent = h.dH == null ? '' : 'かっこの中は平均の結合エネルギー（kJ/mol）です。';
      board(r); playBtn(); syncRangeFill($('#rTime'));
    }
    $('#rList').innerHTML = !S.model ? '<div class="item"><div class="sub" style="margin:0">分子を検索するか、下の例を選んでください。</div></div>'
      : K.err ? `<div class="item"><div class="sub" style="margin:0">${K.err}</div></div>`
        : K.list.length ? K.list.map(({ rule: r }) => `<button type="button" class="item click${it && r.id === K.id ? ' on' : ''}" data-r="${r.id}"><div class="hd"><b>${esc(r.ja)}</b><span class="r">${r.type}</span></div><div class="sub">${esc(r.cond)}</div></button>`).join('')
          : '<div class="item"><div class="sub" style="margin:0">この分子に当てはまる反応は登録されていません。</div></div>';
    Bench.render();
    $('#rListH').textContent = S.model && S.cur ? `${S.cur.ja || S.cur.p.Title || 'この分子'}の反応` : '起こせる反応';
  }
  // エネルギーのグラフ。生成エンタルピーのデータがあればそれを、なければ結合エネルギーの概算を使う
  function energy() {
    const t = K.thermo, h = K.heat, p = K.prof.p, dH = t ? t.dH : h.dH, zero = dH != null && Math.abs(dH) < (t ? 0.05 : 15);
    const ok = { path: true, form: !!t, bond: !!h.tot && !zero || !!h.tot && !t };
    if (!ok[K.graph]) K.graph = 'path';
    $$('#rGraph button').forEach((b) => { b.disabled = !ok[b.dataset.g]; b.classList.toggle('on', b.dataset.g === K.graph); });
    $('#rDH').innerHTML = dH == null ? '反応エンタルピーは、データがないため出せません。' : `<b>ΔH ${t ? '=' : '≒'} ${!t && zero ? '0' : Energy.sign(dH)} kJ</b>　${zero ? '出入りする熱はほとんどない' : dH < 0 ? '発熱反応' : '吸熱反応'}`;
    $('#rEn').innerHTML = K.graph === 'path' ? K.prof.svg : K.graph === 'form' ? Energy.form(t) : Energy.bond(h, K.eq);
    $('#rEn').classList.toggle('path', K.graph === 'path');
    $('#rEnN').textContent = K.graph === 'form' ? '25 ℃、1.013×10⁵ Pa での標準生成エンタルピーから求めた値です。灰色は、単体から各物質ができるときの値（kJ）です。反応式の係数の数だけ反応したときの熱を表し、段の間隔は実際の比ではありません。'
      : K.graph === 'bond' ? `平均の結合エネルギーから求めた、すべて気体としたときの概算です。赤は結合を切るのに要る熱、緑は結合ができて出る熱（kJ）です。${t ? '液体や固体になる熱を含まないので、生成エンタルピーから求めた値とはずれます。' : ''}段の間隔は実際の比ではありません。`
        : `${p.net ? '途中の経路は省いて、点線で 1 つの山にまとめています。' : `${p.n > 1 ? '谷の点は中間体、山は遷移状態です。' : '山の頂上が遷移状態です。'}`}${p.ea ? `点線は${p.ea[3]}のとき（約 ${p.ea[1]} kJ）。活性化エネルギーは代表的な値で、ほかの山と谷の高さは模式です。` : '山と谷の高さは模式で、実測値ではありません。'}${p.known ? '' : '生成物の高さも、データがないので模式です。'}`;
    if (K.q && K.graph === 'path') caption();
  }
  // グラフをなぞると、その位置の反応の様子に移る
  function seek(e) {
    const b = $('#rEn svg').getBoundingClientRect(), pr = K.prof, N = K.film.site.steps.length, x = pr.inv((e.clientX - b.left) / b.width * 340) * (pr.p.net ? N : 1);
    let t = 0;
    for (const p of K.film.ph) { if (p.react && x <= p.step + 1) { const u = Math.max(0, x - p.step), i = p.w.findIndex((w) => w >= u); t += p.sec * Math.max(0, i) / (p.w.length - 1); break; } t += p.sec; }
    stop(); K.t = Math.min(t, K.film.sec); draw(); playBtn();
  }
  function board(r) {
    $('#bdSub').textContent = { 電離: '電離', 配位: '配位結合の生成', 酸化還元: '酸化還元反応' }[r.type] || `${r.type}反応`;
    const k = $('#bdName'); k.textContent = r.ja; k.title = r.ja; k.className = 'large-title' + (r.ja.length > 14 ? ' xlong' : r.ja.length > 10 ? ' long' : '');
    $('#bdEn').textContent = r.cond;
    $('#bdFormula').innerHTML = K.eq.html;
    $('#bdMw').parentElement.hidden = true;
    const c = $('#bdChir'); c.className = 'fact chir'; c.textContent = '';
    document.title = `${r.ja} — Molecule`;
  }

  /* ---------- つなぎ込み ---------- */
  function onTab(on) {
    K.tab = on;
    if (!on) { close(); return; }
    read(); render(); Bench.stage();
  }
  // 別の分子が読み込まれたら、反応を終えて一覧を作り直す
  function leave() { if (K.active) close(false); }
  function changed() { if (K.tab) { read(); Bench.changed(); render(); } }
  function bind() {
    Bench.bind();
    const on = (sel, attr, fn) => $(sel).addEventListener('click', (e) => { const b = e.target.closest(`[data-${attr}]`); if (b) fn(b.dataset[attr], b); });
    on('#rList', 'r', (id) => { if (K.active) close(true, false, true); choose(id, 0, 0, null); });
    on('#rPick', 'c', (i) => choose(K.id, +i));
    on('#rSite', 'i', (i) => choose(K.id, K.choice, +i));
    on('#rOut', 'p', (i) => {
      const x = K.out[+i], Z = K.film.ph.at(-1).X.at(-1);
      toMolecule(x.g, x.c.map((j) => Z[j]), x);
    });
    $('#rPlay').addEventListener('click', () => { if (K.play) stop(); else start(K.t >= K.film.sec - 1e-6 ? 0 : null); });
    $('#rNext').addEventListener('click', () => { const Z = K.film.ph.at(-1).X.at(-1); Bench.next(K.nx.map((x) => ({ g: x.g, X: x.c.map((j) => Z[j]), ja: x.ja })), K.src?.rest); });
    $('#rBack').addEventListener('click', () => close());
    on('#rMech', 's', (i) => { let t = 0; for (const p of K.film.ph) { if (p.step === +i) break; t += p.sec; } start(t); });
    on('#rGraph', 'g', (g, b) => { if (b.disabled) return; K.graph = g; energy(); });
    let drag = false;
    $('#rEn').addEventListener('pointerdown', (e) => { if (K.graph !== 'path' || !K.film) return; drag = true; $('#rEn').setPointerCapture(e.pointerId); seek(e); });
    $('#rEn').addEventListener('pointermove', (e) => { if (drag) seek(e); });
    ['pointerup', 'pointercancel'].forEach((k) => $('#rEn').addEventListener(k, () => { drag = false; }));
    $('#rTime').addEventListener('input', (e) => { if (!K.film) return; stop(); K.t = +e.target.value / 1000 * K.film.sec; syncRangeFill(e.target); draw(); playBtn(); });
    $('#rSpeed').addEventListener('click', (e) => { const b = e.target.closest('button'); if (!b) return; K.speed = +b.dataset.sp; $$('#rSpeed button').forEach((x) => x.classList.toggle('on', x === b)); });
  }
  return { bind, onTab, leave, changed, draw, close, miss, toMolecule, fit, labels, choose, stage, get active() { return K.active; }, get staged() { return K.active && !!K.film?.stage; }, get name() { return now().list.find((x) => x.rule.id === K.id)?.rule.ja || '実験台'; }, _K: K, start, stop, pose };
})();
