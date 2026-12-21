'use strict';
/* 単結合の回転とエネルギー：二面角を少しずつ変え、ほかの部分を MMFF94s で緩和してエネルギーの曲線を作る。
   表示は「構造式」タブ（ニューマン・のこぎり台）と「配座」タブで共通。 */
const Torsion = (() => {
  const { sub, add, mul, dot, cross, unit, norm } = Chem;
  const KJ = 4.184, RAD = Math.PI / 180, STEP = 10, wrap = (x) => ((x + 180) % 360 + 360) % 360 - 180;

  /* ---------- 計算（画面には触れない） ---------- */
  const read = (m) => { const X = []; for (let i = 0; i < m.getAllAtoms(); i++) X.push([m.getAtomX(i), m.getAtomY(i), m.getAtomZ(i)]); return X; };
  // 力場の各項（fc：エネルギー、gc：勾配を足す）。同梱の OpenChemLib の内部を使うので、形が違えば null（緩和なしで計算する）
  function field(m) {
    const all = new OCL.ForceFieldMMFF94(m, 'MMFF94s', {}).a?.a?.a;
    if (!Array.isArray(all) || !all.length || !all.every((t) => typeof t.fc === 'function' && typeof t.gc === 'function')) return null;
    // 項は 結合角・結合長・静電気・面外・伸縮と変角・ねじれ・ファンデルワールス の順に並ぶ（静電気だけは種類を表すオブジェクトを持つ）
    const kinds = []; for (const t of all) { const p = Object.getPrototypeOf(t); if (kinds.at(-1) !== p) kinds.push(p); }
    const of = (p) => all.filter((t) => Object.getPrototypeOf(t) === p), tor = of(kinds.at(-2)), vdw = of(kinds.at(-1)), ele = all.filter((t) => typeof t.e === 'object');
    const E = (L, x) => { let e = 0; for (const t of L) e += t.fc(x); return e; };
    return {
      E: (x) => E(all, x), split: (x) => { const t = E(tor, x), v = E(vdw, x), q = E(ele, x); return [t, v, q, E(all, x) - t - v - q]; },
      G: (x) => { const g = new Array(x.length).fill(0); for (const t of all) t.gc(x, g); return g; }
    };
  }
  // 二面角 q[0]-q[1]-q[2]-q[3] と、その座標についての微分
  function dihG(x, q, g, k) {
    const p = q.map((i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]]), b1 = sub(p[1], p[0]), b2 = sub(p[2], p[1]), b3 = sub(p[3], p[2]);
    const n1 = cross(b1, b2), n2 = cross(b2, b3), L = norm(b2), A = dot(n1, n1) || 1e-9, B = dot(n2, n2) || 1e-9;
    const d0 = mul(n1, -L / A), d3 = mul(n2, L / B), s = dot(b1, b2) / (L * L), t = dot(b3, b2) / (L * L);
    const d1 = add(mul(d0, -1 - s), mul(d3, t)), d2 = add(mul(d3, -1 - t), mul(d0, s));
    [d0, d1, d2, d3].forEach((d, i) => { for (let c = 0; c < 3; c++) g[3 * q[i] + c] += k * d[c]; });
  }
  // 二面角を target に保ったまま、残りを緩和する（L-BFGS。二面角には強いばねを付け、最後にちょうどの角度へ合わせる）
  function relax(F, X, q, target, twist, iters = 260) {
    const K = 400, P = (x) => [0, 1, 2, 3].map((k) => [x[3 * q[k]], x[3 * q[k] + 1], x[3 * q[k] + 2]]);
    const dev = (x) => wrap(Chem.dihedral(...P(x)) - target) * RAD, f = (x) => { const d = dev(x); return F.E(x) + K * d * d; };
    const G = (x) => { const g = F.G(x); dihG(x, q, g, 2 * K * dev(x)); return g; };
    const dp = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
    let x = X.flat(), e = f(x), g = G(x); const H = []; let still = 0;
    for (let it = 0; it < iters; it++) {
      if (Math.sqrt(dp(g, g) / x.length) < 0.004) break;
      let d = g.slice(); const al = [];
      for (let k = H.length - 1; k >= 0; k--) { const h = H[k], a = dp(h.s, d) / h.r; al[k] = a; for (let i = 0; i < d.length; i++) d[i] -= a * h.y[i]; }
      const h = H.at(-1), sc = h ? h.r / dp(h.y, h.y) : 1 / Math.max(200, Math.sqrt(dp(g, g)) * 10);
      for (let i = 0; i < d.length; i++) d[i] *= sc;
      H.forEach((z, k) => { const b = dp(z.y, d) / z.r; for (let i = 0; i < d.length; i++) d[i] += (al[k] - b) * z.s[i]; });
      let sl = -dp(g, d); if (sl >= 0) { d = g.map((v) => v / 200); sl = -dp(g, d); H.length = 0; }
      let t = Math.min(1, 0.25 / Math.max(...d.map(Math.abs))), y, en, n = 0;
      do { y = x.map((v, i) => v - t * d[i]); en = f(y); t *= 0.4; } while (!(en <= e + 1e-4 * t * sl) && ++n < 14);
      if (n >= 14) break;
      const gn = G(y), s = y.map((v, i) => v - x[i]), w = gn.map((v, i) => v - g[i]), r = dp(s, w);
      if (r > 1e-10) { H.push({ s, y: w, r }); if (H.length > 8) H.shift(); }
      const de = e - en; x = y; e = en; g = gn;
      still = de < 1e-6 ? still + 1 : 0;
      if (still > 2) break;
    }
    const Z = []; for (let i = 0; i < x.length; i += 3) Z.push([x[i], x[i + 1], x[i + 2]]);
    return twist(Z, target);
  }
  // 結合 a–b の奥側（mv）を回して、二面角 q を target にする
  function twister([, a, b], q, mv) {
    return (X, target) => {
      const d = wrap(target - Chem.dihedral(...q.map((i) => X[i]))) * RAD, ax = unit(sub(X[b], X[a])), Z = X.map((p) => p.slice()), try1 = (w) => {
        const c = Math.cos(w), s = Math.sin(w);
        for (const i of mv) { const p = sub(X[i], X[a]); Z[i] = add(X[a], add(add(mul(p, c), mul(cross(ax, p), s)), mul(ax, dot(ax, p) * (1 - c)))); }
        return Math.abs(wrap(Chem.dihedral(...q.map((i) => Z[i])) - target)) < 0.05;
      };
      if (!try1(d)) try1(-d);
      return Z;
    };
  }
  // 1 回転ぶんのエネルギー（kJ/mol、最も安定な形を 0 とする）。yieldFn を渡すと、途中で画面に処理を返す
  async function scan(m, q, mv, yieldFn) {
    const F = field(m), X0 = read(m), tw = twister(q, q, mv), N = 360 / STEP, phi = [], G = new Array(N);
    const E = (X) => F ? F.E(X.flat()) : (() => { X.forEach((p, i) => { m.setAtomX(i, p[0]); m.setAtomY(i, p[1]); m.setAtomZ(i, p[2]); }); return new OCL.ForceFieldMMFF94(m, 'MMFF94s', {}).getTotalEnergy(); })();
    for (let i = 0; i < N; i++) phi.push(-180 + i * STEP);
    const put = (i, X) => { const Z = F ? relax(F, X, q, phi[i], tw) : tw(X, phi[i]), e = E(Z); if (!G[i] || e < G[i].e - 1e-3) G[i] = { X: Z, e }; };
    for (let i = 0; i < N; i++) { put(i, tw(X0, phi[i])); if (yieldFn && await yieldFn(i / N * 0.6)) return null; }
    // 隣の形から始めたほうが低くなるなら、そちらを使う（曲線の途切れをなくす）
    if (F) for (const dir of [1, -1]) for (let k = 0; k < N; k++) {
      const i = dir > 0 ? k : N - 1 - k, j = (i - dir + N) % N;
      if (G[j].e < G[i].e + 3 || Math.abs(G[i].e - G[j].e) > 2) put(i, tw(G[j].X, phi[i]));
      if (yieldFn && await yieldFn(0.6 + 0.2 * (dir > 0 ? 0 : 1) + 0.2 * k / N)) return null;
    }
    if (!F) X0.forEach((p, i) => { m.setAtomX(i, p[0]); m.setAtomY(i, p[1]); m.setAtomZ(i, p[2]); });
    const parts = F && G.map((g) => F.split(g.X.flat()).map((v) => v * KJ));
    const e = G.map((g) => g.e * KJ), lo = Math.min(...e);
    let low = 0; const E0 = e.map((v) => v - lo);
    for (let x = -180; x < 180; x += 0.5) low = Math.min(low, interp(E0, x));   // 格子の間に谷があれば、そこを 0 にする
    return { phi, X: G.map((g) => g.X), E: E0.map((v) => v - low), parts, imin: e.indexOf(lo), relaxed: !!F, tw };
  }
  // 周期的な 3 次補間
  function interp(A, x) {
    const N = A.length, u = (wrap(x) + 180) / 360 * N, i = Math.floor(u), t = u - i, p = (k) => A[((i + k) % N + N) % N];
    return p(0) + 0.5 * t * (p(1) - p(-1) + t * (2 * p(-1) - 5 * p(0) + 4 * p(1) - p(2) + t * (3 * (p(0) - p(1)) + p(2) - p(-1))));
  }
  // 山と谷。谷には、25 °C でその形をとる分子の割合を付ける
  function stationary(s) {
    const n = 720, y = Array.from({ length: n }, (_, i) => interp(s.E, -180 + i / 2)), P = [], RT = 8.314e-3 * 298.15;
    const span = Math.max(...y);
    for (let i = 0; i < n; i++) {
      const a = y[(i + n - 1) % n], b = y[(i + 1) % n];
      if (y[i] < a && y[i] <= b) P.push({ x: -180 + i / 2, e: y[i], min: true, i }); else if (y[i] > a && y[i] >= b) P.push({ x: -180 + i / 2, e: y[i], min: false, i });
    }
    // 0.4 kJ/mol より浅いくぼみは数えない
    for (;;) {
      if (P.length <= 2) break;
      let k = -1, d = Math.max(0.4, span * 0.02);
      P.forEach((p, i) => { const w = Math.abs(p.e - P[(i + 1) % P.length].e); if (w < d) { d = w; k = i; } });
      if (k < 0) break;
      const l = (k + 1) % P.length; P.splice(Math.max(k, l), 1); P.splice(Math.min(k, l), 1);
    }
    const Z = y.reduce((t, e) => t + Math.exp(-e / RT), 0);
    P.forEach((p, k) => {
      if (!p.min) return;
      const L = P[(k + P.length - 1) % P.length].i, R = P[(k + 1) % P.length].i; let t = 0;
      if (P.length < 2) t = Z; else for (let i = L; i !== R; i = (i + 1) % n) t += Math.exp(-y[i] / RT);
      p.pop = t / Z;
    });
    return { P, max: span };
  }

  /* ---------- 形の名前 ---------- */
  const sp2 = (G, i) => G.bonds.some((b) => (b.a === i || b.b === i) && b.o > 1);
  function nameOf(G, q, x, pre = '', post = '') {
    const d = Math.abs(wrap(x)), near = (t, w = 18) => Math.abs(d - t) <= w, H = [q[0], q[3]].some((i) => G.atoms[i].e === 'H'), two = [q[1], q[2]].filter((i) => sp2(G, i)).length;
    const dbl = (i, j) => G.bonds.some((b) => b.o > 1 && ((b.a === i && b.b === j) || (b.a === j && b.b === i)));
    let t = '';
    if (two === 2) t = near(0) || near(180) ? (dbl(q[0], q[1]) && dbl(q[2], q[3]) && !S.rings.some((r) => r.aromatic && (r.atoms.includes(q[1]) || r.atoms.includes(q[2]))) ? (d < 90 ? 's-シス形' : 's-トランス形') : '平面形') : near(90, 12) ? '直交形' : 'ねじれた形';
    else if (two === 1) t = '';
    else if ([q[1], q[2]].every((i) => G.adj[i].length === 2)) t = near(0) ? 'シス形' : near(180) ? 'トランス形' : 'ねじれた形';
    else if (H) t = near(0) || near(120) ? '重なり形' : near(60) || near(180) ? 'ねじれ形' : '中間の形';
    else t = near(0) ? 'シン形（重なり形）' : near(120) ? '重なり形' : near(60) ? 'ゴーシュ形' : near(180) ? 'アンチ形' : '中間の形';
    return t && pre + (pre ? t.replace(/（.*）/, '') : t) + post;
  }

  /* ---------- 画面 ---------- */
  // 実測の回転障壁・エネルギー差（kJ/mol、気体）。SMILES で引く
  const EXP = { CC: '実測の障壁は約 12 kJ/mol です。', CCC: '実測の障壁は約 14 kJ/mol です。', CO: '実測の障壁は約 4.5 kJ/mol です。', CN: '実測の障壁は約 8 kJ/mol です。', CCCC: '実測では、ゴーシュ形はアンチ形より約 3.8 kJ/mol 高くなります。' };
  const EX = [['エタン', 6324], ['プロパン', 6334], 'butane', 'dce', ['メタノール', 887], ['エチレングリコール', 174], ['1,3-ブタジエン', 7845], ['過酸化水素', 784], ['ビフェニル', 7095]];
  const PARTS = ['結合のねじれ', '原子どうしの反発と引力', '電荷の間の力', '結合角と結合長のゆがみ'];
  const deg = (x) => `${Math.round(x) < 0 ? '−' : ''}${Math.abs(Math.round(x))}°`, num = (v) => { const t = Math.abs(v).toFixed(1); return (v < 0 && +t ? '−' : '') + t; };
  const same = (A, B) => A && B && A.length === B.length && A.every((p, i) => Math.abs(p[0] - B[i][0]) + Math.abs(p[1] - B[i][1]) + Math.abs(p[2] - B[i][2]) < 2e-3);
  let box = null, C = null, token = 0, raf = 0;   // C：いま扱っている結合
  const el = (s) => box?.querySelector(s), shown = () => !!box && box.isConnected && !!box.offsetParent;

  // 結合の選択・グラフ・表を box に作る
  function panel(b0) {
    stop(); box = b0; const id = ++token; C = null;
    if (!S.mol || !S.model) { box.innerHTML = ''; return; }
    const G = Electron.graph(), R = Flat.rot, conf = box.id === 'tConf', all = R.bonds(G), L = conf ? all.filter((b) => R.side(G, b)) : all;
    const H = conf ? '<h3>単結合の回転とエネルギー</h3>' : '';
    if (!L.length) { box.innerHTML = `${H}<div class="verdict">回せる単結合がありません。</div>`; return; }
    let b = R.current(G); if (!L.some((x) => x.k === b.k)) { b = L[0]; R.pick(b); }
    const chips = L.length > 1 || !conf ? `${conf ? '' : '<h3>見る結合</h3>'}<div class="presets left">${L.map((x) => `<button type="button" class="mini-btn${x.k === b.k ? ' on' : ''}" data-b="${x.a},${x.b}">${S.names[x.a]}–${S.names[x.b]}</button>`).join('')}</div>` : '';
    const mv = R.side(G, b);
    if (!mv) { box.innerHTML = `${chips}<p class="footnote">環の中の結合なので、回せません。</p>`; tap(); return; }
    const A = R.around(G, b), q = [A.F[0], b.a, b.b, A.B[0]];
    C = { G, b, mv, q, nF: A.F.length, nB: A.B.length, mol: S.mol, base: read(S.mol), last: null, scan: null, x: Chem.dihedral(...[A.F[0], b.a, b.b, A.B[0]].map((i) => S.X[i])) };
    C.last = C.base; C.tw = twister(q, q, mv);
    box.innerHTML = `${H}${chips}${conf ? '' : '<h3>結合の回転とエネルギー</h3>'}
      <div class="size-list"><div class="size-card tor">
        <div class="sc-head"><span>${S.names[q[0]]}–${S.names[b.a]}–${S.names[b.b]}–${S.names[q[3]]}</span><small data-r="n"></small></div><output class="sc-value" data-r="x"></output>
        <div class="tor-g"></div>
        <input type="range" min="-180" max="180" step="1" value="${Math.round(C.x)}" aria-label="二面角">
        <div class="tor-ic">${[-180, -120, -60, 0, 60, 120, 180].map((x) => `<button type="button" data-a="${x}" aria-label="${deg(x)}">${icon(x)}<span>${deg(x)}</span></button>`).join('')}</div>
      </div></div>
      <div class="group actions"><button class="row action" type="button" data-r="play"><svg><use href="#i-play"/></svg><span>1 回転させる</span></button></div>
      <div class="list" data-r="pts"></div>
      <div data-r="parts"></div>
      <p class="footnote" data-r="note"></p>
      ${conf ? '' : '<h3>例：結合の回転</h3><div class="presets left" id="torEx"></div>'}`;
    tap(); if (!conf) Extras.chips('#torEx', EX);
    const s = el('input'); syncRangeFill(s); s.addEventListener('input', () => { stop(); turn(+s.value); });
    el('.tor-ic').addEventListener('click', (e) => { const t = e.target.closest('button'); if (t) glide(+t.dataset.a); });
    el('[data-r=play]').addEventListener('click', () => (raf ? stop() : glide(C.x + 360, 7000)));
    const g = el('.tor-g');
    const drag = (e) => { if (!C?.g) return; const r = g.getBoundingClientRect(); stop(); turn(Math.max(-180, Math.min(180, C.g.inv(e.clientX - r.left)))); };
    g.addEventListener('pointerdown', (e) => { g.setPointerCapture(e.pointerId); drag(e); });
    g.addEventListener('pointermove', (e) => { if (g.hasPointerCapture(e.pointerId)) drag(e); });
    show(); run(id);
  }
  function tap() { box.querySelectorAll('[data-b]').forEach((t) => t.addEventListener('click', () => { const [a, b] = t.dataset.b.split(',').map(Number), h = box; Flat.rot.pick({ a, b }); if (Flat.on) Flat.refresh(); if (box === h && h.id === 'tConf') panel(h); })); }

  // 小さなニューマン図。青が手前、橙が奥の、二面角を測る結合
  function icon(x) {
    const set = (n, i) => (n === 3 ? [0, 120, 240] : n === 2 ? (sp2(C.G, i) ? [0, 180] : [0, 120]) : [0]), p = (a, r) => `${(18 + r * Math.sin(a * RAD)).toFixed(1)} ${(18 - r * Math.cos(a * RAD)).toFixed(1)}`;
    const F = set(C.nF, C.q[1]), B = set(C.nB, C.q[2]).map((a) => a + x), hit = B.some((a) => F.some((f) => Math.abs(wrap(a - f)) < 12)) ? 13 : 0;
    const ln = (a, r0, r1, c, w) => `<path d="M${p(a, r0)}L${p(a, r1)}" stroke="${c}" stroke-width="${w}"/>`;
    return `<svg viewBox="0 0 36 36" aria-hidden="true">${B.map((a, k) => ln(a + hit, 8, 15.5, k ? 'currentColor' : 'var(--orange)', k ? 1.3 : 2.6)).join('')}<circle cx="18" cy="18" r="8"/>${F.map((a, k) => ln(a, 0, 15.5, k ? 'currentColor' : 'var(--blue)', k ? 1.3 : 2.6)).join('')}</svg>`;
  }

  async function run(id) {
    const c = C, w = document.createElement('div'); w.className = 'tor-wait'; w.textContent = 'エネルギーを計算中'; el('.tor-g').append(w);
    let t = performance.now();
    await new Promise((r) => setTimeout(r, 30));
    if (token !== id) return;
    try {
      const m = c.mol.getCompactCopy(); m.ensureHelperArrays(OCL.Molecule.cHelperNeighbours);
      const s = await scan(m, c.q, c.mv, async () => { if (performance.now() - t > 24) { await new Promise((r) => setTimeout(r, 0)); t = performance.now(); } return token !== id; });
      if (!s || token !== id) return;
      // 手前の部分が動いて見えないように、どの角度の形も手前の原子で重ねる
      const mvS = new Set(c.mv), fix = c.base.map((_, i) => i).filter((i) => !mvS.has(i)).concat(c.q[2]);
      s.X = s.X.map((X) => superpose(X, c.base, fix)); c.scan = s; c.st = stationary(s);
      if (shown()) { draw(); table(); show(); }
    } catch (e) { console.warn('torsion', e); if (token === id) w.textContent = 'この分子は MMFF94s では計算できません'; }
  }

  // グラフ（横軸はスライダーのつまみの動く範囲にそろえる）
  function draw() {
    const g = el('.tor-g'); if (!g || !C?.scan) return;
    const W = g.clientWidth || 292, H = 150, L = 22, T = 22, B = 14, top = C.st.max, step = [0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500].find((v) => top / v <= 4.2) || 1000, hi = Math.max(top * 1.04, step);
    const X = (x) => L + (W - 2 * L) * (x + 180) / 360, Y = (e) => H - B - (H - T - B) * e / hi; let s = '', d = '';
    for (let v = 0; v <= hi + 1e-6; v += step) s += `<path class="gr" d="M${L} ${Y(v).toFixed(1)}H${W - L}"/><text x="${L - 5}" y="${(Y(v) + 3.5).toFixed(1)}" text-anchor="end">${v}</text>`;
    for (let x = -180; x <= 180; x += 2) d += `${d ? 'L' : 'M'}${X(x).toFixed(1)} ${Y(Math.max(0, interp(C.scan.E, x))).toFixed(1)}`;
    s += `<text x="0" y="9">kJ/mol</text><path class="fl" d="${d}L${X(180)} ${Y(0)}L${X(-180)} ${Y(0)}Z"/><path class="cv" d="${d}"/>`;
    for (const p of C.st.P) for (const x of p.x < -179.4 ? [-180, 180] : [p.x]) { const y = Y(p.e); s += `<circle class="${p.min ? 'mn' : 'mx'}" cx="${X(x)}" cy="${y.toFixed(1)}" r="2.8"/>`; if (!p.min && Math.abs(x) < 175) s += `<text class="pk" x="${X(x)}" y="${(y - 7).toFixed(1)}" text-anchor="middle">${num(p.e)}</text>`; }
    s += `<path class="gd" data-r="gd"/><circle class="now" data-r="now" r="6"/>`;
    g.innerHTML = `<svg viewBox="0 0 ${W} ${H}" style="height:${H}px" role="img" aria-label="二面角とエネルギーのグラフ">${s}</svg>`;
    C.g = { X, Y, H, B, inv: (px) => (px - L) / (W - 2 * L) * 360 - 180 };
  }
  // 安定な形と、回るときに越える山。鏡像の関係にある形（±の角度）はまとめる
  function table() {
    const K = []; for (const p of C.st.P) { const n = nameOf(C.G, C.q, p.x), k = K.find((z) => z.min === p.min && z.n === n && Math.abs(z.e - p.e) < 0.4); if (k) { k.x.push(p.x); k.pop += p.pop || 0; } else K.push({ min: p.min, n, e: p.e, x: [p.x], pop: p.pop || 0 }); }
    K.sort((a, b) => (b.min - a.min) || a.e - b.e);
    const ang = (L) => { const A = L.map((x) => Math.round(Math.abs(x))), o = []; A.forEach((a, i) => { if (o.some((z) => Math.abs(z.a - a) <= 2)) o.find((z) => Math.abs(z.a - a) <= 2).pm = true; else o.push({ a, pm: false, s: L[i] }); }); return o.sort((p, r) => p.a - r.a).map((z) => (z.a >= 179 || z.a <= 1 ? deg(z.a >= 179 ? 180 : 0) : z.pm ? `±${z.a}°` : deg(z.s))).join('、'); };
    el('[data-r=pts]').innerHTML = K.map((k) => `<button type="button" class="item click" data-a="${k.x.find((x) => x >= 0) ?? k.x[0]}"><div class="hd"><span class="sw-c" style="background:var(--${k.min ? 'blue' : 'orange'})"></span><b>${k.n || (k.min ? '安定な形' : '不安定な形')}</b><span class="r">${k.e < 0.05 ? '0' : '+' + num(k.e)} kJ/mol</span></div><div class="sub">${ang(k.x)}　${k.min ? `25 °C で${k.pop < 0.01 ? ' 1% 未満' : `約 ${k.pop > 0.995 ? 100 : Math.round(k.pop * 100)}%`}` : '回るときに越える山'}</div></button>`).join('');
    el('[data-r=pts]').onclick = (e) => { const t = e.target.closest('[data-a]'); if (t) glide(+t.dataset.a); };
    const smi = (() => { try { return C.mol.toSmiles(); } catch (e) { return ''; } })();
    el('[data-r=note]').textContent = `${C.scan.relaxed ? '二面角のほかは MMFF94s で最適化した、分子 1 個の計算値です。' : 'ほかの部分を動かさずに計算した値です。'}ほかの単結合の向きは、今の形に近いものを使います。${EXP[smi] || ''}`;
  }

  // 角度 x の形（計算した形の間は、なめらかにつなぐ）
  function shape(x) {
    const s = C.scan; if (!s) return C.tw(C.base, wrap(x));
    const N = s.X.length, u = (wrap(x) + 180) / STEP, i = Math.floor(u) % N, t = u - Math.floor(u), A = C.tw(s.X[i], wrap(x)); if (t < 1e-6) return A;
    const B = C.tw(s.X[(i + 1) % N], wrap(x)); return C.tw(A.map((p, k) => add(mul(p, 1 - t), mul(B[k], t))), wrap(x));
  }
  function turn(x) {
    if (!C || C.mol !== S.mol) return;
    if (!same(read(S.mol), C.last)) { check(); return; }
    C.x = x; const X = shape(x); setXYZ(S.mol, X); C.last = read(S.mol);
    S.confActive = -1; S.Elabel = `二面角 ${deg(wrap(x))}${C.scan?.relaxed ? '（ほかの部分は最適化）' : '（未最適化）'}`;
    quickRender(); if (Flat.on) Flat.refresh(); show();
  }
  function show() {
    if (!C || !el('[data-r=x]')) return;
    const x = Math.abs(C.x) <= 180 ? C.x : wrap(C.x), s = el('input'), n = nameOf(C.G, C.q, x); s.value = Math.round(x); syncRangeFill(s);
    const e = C.scan && Math.max(0, interp(C.scan.E, x));
    el('[data-r=x]').textContent = deg(x);
    el('[data-r=n]').textContent = [n.replace(/（.*）/, ''), C.scan ? (e < 0.05 ? '最も安定' : `最も安定な形より +${num(e)} kJ/mol`) : ''].filter(Boolean).join('　') || '\u00a0';
    box.querySelectorAll('.tor-ic button').forEach((t) => t.classList.toggle('on', Math.abs(+t.dataset.a - x) < 5));
    if (C.g) { const px = C.g.X(x), y = C.g.Y(e); el('[data-r=now]').setAttribute('cx', px); el('[data-r=now]').setAttribute('cy', y); el('[data-r=gd]').setAttribute('d', `M${px} ${y}V${C.g.H}`); }
    const P = C.scan?.parts; if (!P) return;
    const v = PARTS.map((_, k) => interp(P.map((p) => p[k]), x) - P[C.scan.imin][k]), mx = Math.max(5, ...P.flatMap((p) => p.map((z, k) => Math.abs(z - P[C.scan.imin][k])))), h = el('[data-r=parts]');
    if (!h.firstChild) h.innerHTML = `<h3>エネルギー差の内訳</h3><div class="mres">${PARTS.map((t) => `<div class="mrow tor-p"><span>${t}</span><i><u></u></i><b></b></div>`).join('')}</div>`;
    h.querySelectorAll('.tor-p').forEach((r, k) => { const w = 50 * Math.min(1, Math.abs(v[k]) / mx), u = r.querySelector('u'); u.style.cssText = `width:${w}%;left:${v[k] < 0 ? 50 - w : 50}%;background:var(--${v[k] < 0 ? 'blue' : 'orange'})`; r.querySelector('b').textContent = (v[k] > 0.05 ? '+' : '') + num(v[k]); });
  }
  // なめらかに回す
  function glide(to, ms = 500) {
    stop(); if (!C) return;
    const c = C, from = C.x, d = ms > 1000 ? to - from : to - from, t0 = performance.now(), b = el('[data-r=play]');
    if (ms > 1000) { b.querySelector('span').textContent = '止める'; b.querySelector('use').setAttribute('href', '#i-pause'); }
    const f = (now) => {
      if (C !== c || !shown() || S.mol !== c.mol) { raf = 0; return; }
      const u = Math.min(1, Math.max(0, (now - t0) / ms)), k = ms > 1000 ? u : u * u * (3 - 2 * u), x = from + d * k;
      raf = u < 1 ? requestAnimationFrame(f) : 0; turn(ms > 1000 ? wrap(x) : x); if (!raf) stop();
    };
    raf = requestAnimationFrame(f);
  }
  function stop() { cancelAnimationFrame(raf); raf = 0; const b = el('[data-r=play]'); if (b) { b.querySelector('span').textContent = '1 回転させる'; b.querySelector('use').setAttribute('href', '#i-play'); } }
  // ほかの操作で形が変わっていたら、計算し直す
  function check() { if (C && shown() && (C.mol !== S.mol || !same(read(S.mol), C.last))) panel(box); }
  function onTab(tab) { if (tab === 'conf') panel($('#tConf')); else if (tab === 'formula') { const b = $('#fCtl'); if (b.querySelector('.tor, [data-b]')) panel(b); } else { stop(); token++; } }
  function onModel() { if ($('.pane.on')?.dataset.pane === 'conf') { if (box?.id === 'tConf' && C && C.mol === S.mol && same(read(S.mol), C.last)) return; panel($('#tConf')); } else check(); }

  return { scan, interp, stationary, wrap, STEP, nameOf, panel, check, onTab, onModel, get _C() { return C; } };
})();
