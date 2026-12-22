'use strict';
/* 配向性：ベンゼン環の置換基を、電子を与える／引きつけるはたらきで分類し、
   環のどこの電子が濃くなり、陽イオンの性質をもつ試薬（E⁺）がどこに付きやすいかを、3D の分子の上に示す。
   位置を選ぶと E⁺ が付き、途中の陽イオンの共鳴を flow.js で動かす。
   数値 d は、オルト・メタ・パラの電子の濃さを表す目安（−1〜1）。向きと大小だけに意味がある */
const Orient = (() => {
  const { group } = Flat.kit;
  // [名前, 共鳴（+ 与える／− 引く）, 誘起（+／−）, 配向性, [オルト, メタ, パラ], 説明]
  const KIND = {
    om: ['–O⁻', 2, 1, 'op', [0.95, 0.35, 1], '負電荷をもつ O の電子対が、環へ強く流れ込みます。'],
    nh2: ['アミノ基', 2, -1, 'op', [0.85, 0.22, 0.95], 'N の孤立電子対が環へ流れ込みます。共鳴の効果が、N の電気陰性度による効果を大きく上回ります。'],
    oh: ['ヒドロキシ基', 2, -1, 'op', [0.75, 0.14, 0.85], 'O の孤立電子対が環へ流れ込みます。触媒がなくても臭素水と反応するほど、環の反応性が高くなります。'],
    or: ['アルコキシ基', 2, -1, 'op', [0.68, 0.12, 0.8], 'O の孤立電子対が環へ流れ込みます。'],
    nac: ['アシルアミノ基', 1, -1, 'op', [0.42, 0.1, 0.55], 'N の孤立電子対が環へ流れ込みますが、一部は C=O の側にも引かれるので、–NH₂ より穏やかです。'],
    oac: ['アシルオキシ基', 1, -1, 'op', [0.26, 0, 0.36], 'O の孤立電子対は環へ流れ込みますが、一部は C=O の側に引かれます。'],
    alk: ['アルキル基', 0, 1, 'op', [0.35, 0.12, 0.42], '孤立電子対はありませんが、C–H や C–C の σ 電子が環の側へ少し寄り、オルト位・パラ位の電子を増やします。'],
    aryl: ['フェニル基など', 1, -1, 'op', [0.2, 0, 0.28], 'となりの π 電子が環と共役し、途中にできる陽イオンを安定にします。'],
    hal: ['ハロゲン', 1, -1, 'op', [-0.2, -0.42, -0.14], '電気陰性度が大きいので環全体の電子を引きつけ、反応は遅くなります。一方、孤立電子対の共鳴でオルト位とパラ位だけは電子の減り方が小さいため、オルト・パラ配向性になります。'],
    cx3: ['トリフルオロメチル基など', 0, -2, 'm', [-0.66, -0.4, -0.66], '電気陰性度の大きいハロゲンが、σ 結合を通して環の電子を強く引きつけます。'],
    no2: ['ニトロ基', -2, -2, 'm', [-0.95, -0.6, -0.95], '環の π 電子が N=O の側へ引き出されます。オルト位とパラ位の電子が特に少なくなり、残ったメタ位が相対的に反応しやすくなります。'],
    co: ['カルボニル基', -1, -1, 'm', [-0.62, -0.38, -0.62], '環の π 電子が C=O の側へ引き出されます。'],
    cn: ['シアノ基', -1, -1, 'm', [-0.72, -0.48, -0.72], '環の π 電子が C≡N の側へ引き出されます。'],
    so3: ['スルホ基', -1, -2, 'm', [-0.72, -0.48, -0.72], '正に分極した S が環の電子を引きつけます。'],
    np: ['正電荷をもつ窒素', 0, -2, 'm', [-0.95, -0.68, -0.95], '正電荷が σ 結合を通して環の電子を強く引きつけます。孤立電子対がないので、与えるはたらきはありません。'],
    n2: ['ジアゾニオ基', -2, -2, 'm', [-1, -0.72, -1], '正電荷をもち、環の電子を強く引きつけます。']
  };
  // モノニトロ化の生成比（o, m, p の %）と、ベンゼンを 1 としたニトロ化の速さ（代表的な実験値）
  const DATA = { 'Cc1ccccc1': [[59, 4, 37], 25, 'トルエン'], 'COc1ccccc1': [[44, 0, 56], null, 'アニソール'], 'Oc1ccccc1': [[50, 0, 50], 1000, 'フェノール'], 'CC(=O)Nc1ccccc1': [[19, 2, 79], null, 'アセトアニリド'], 'Clc1ccccc1': [[35, 1, 64], 0.033, 'クロロベンゼン'], 'Brc1ccccc1': [[37, 1, 62], 0.03, 'ブロモベンゼン'], 'O=[N+]([O-])c1ccccc1': [[6, 93, 1], 6e-8, 'ニトロベンゼン'], 'OC(=O)c1ccccc1': [[19, 80, 1], null, '安息香酸'], 'O=Cc1ccccc1': [[19, 72, 9], null, 'ベンズアルデヒド'], 'CCOC(=O)c1ccccc1': [[28, 68, 4], 0.0037, '安息香酸エチル'], 'CC(C)(C)c1ccccc1': [[12, 8, 80], null, 'tert-ブチルベンゼン'], 'N#Cc1ccccc1': [[17, 81, 2], null, 'ベンゾニトリル'], 'C[N+](C)(C)c1ccccc1': [[0, 89, 11], 1.2e-8, null], 'OS(=O)(=O)c1ccccc1': [[21, 72, 7], null, 'ベンゼンスルホン酸'], 'FC(F)(F)c1ccccc1': [[6, 91, 3], 2.6e-5, null], 'c1ccccc1': [null, 1, 'ベンゼン'] };
  const EX = [['トルエン', 'Cc1ccccc1'], ['フェノール', 'Oc1ccccc1'], ['アニリン', 'Nc1ccccc1'], ['アニソール', 'COc1ccccc1'], ['アセトアニリド', 'CC(=O)Nc1ccccc1'], ['クロロベンゼン', 'Clc1ccccc1'], ['ニトロベンゼン', 'O=[N+]([O-])c1ccccc1'], ['安息香酸', 'OC(=O)c1ccccc1'], ['ベンズアルデヒド', 'O=Cc1ccccc1'], ['ベンゼンスルホン酸', 'OS(=O)(=O)c1ccccc1'], ['p-ニトロトルエン', 'Cc1ccc(cc1)[N+](=O)[O-]'], ['m-ニトロトルエン', 'Cc1cccc(c1)[N+](=O)[O-]'], ['サリチル酸', 'OC(=O)c1ccccc1O'], ['m-キシレン', 'Cc1cccc(C)c1']];
  const O = { on: false, r: null, key: '', raf: 0, last: 0, at: -1, ph: '', hid: -1, parts: [], told: null, i: 0, w: 0, play: true };

  /* ---------- 分類 ---------- */
  function classify(G, c, j) {
    const at = (i) => G.atoms[i], a = at(j), ns = G.adj[j].filter((n) => n.j !== c), ord = (n) => G.bonds[n.k].o, isCO = (i) => at(i).e === 'C' && G.adj[i].some((n) => at(n.j).e === 'O' && ord(n) === 2);
    if (a.e === 'O') return a.q < 0 ? 'om' : ns.some((n) => at(n.j).e === 'H') ? 'oh' : ns.some((n) => isCO(n.j)) ? 'oac' : 'or';
    if (a.e === 'S') return ns.some((n) => at(n.j).e === 'O') ? 'so3' : 'or';
    if (a.e === 'N') {
      if (a.q > 0) return ns.filter((n) => at(n.j).e === 'O').length === 2 ? 'no2' : ns.some((n) => ord(n) === 3) ? 'n2' : 'np';
      if (ns.some((n) => ord(n) > 1)) return 'aryl';
      return ns.some((n) => isCO(n.j)) ? 'nac' : 'nh2';
    }
    if (['F', 'Cl', 'Br', 'I'].includes(a.e)) return 'hal';
    if (a.e === 'C') {
      if (isCO(j)) return 'co';
      if (ns.some((n) => at(n.j).e === 'N' && ord(n) === 3)) return 'cn';
      if (ns.some((n) => ord(n) > 1)) return 'aryl';
      if (ns.filter((n) => ['F', 'Cl'].includes(at(n.j).e)).length >= 3) return 'cx3';
      return 'alk';
    }
    return null;
  }
  // 環 1 つについて、置換基と各位置の電子の濃さ・付きやすさを求める
  function analyze() {
    if (!S.model) return null;
    const G = Electron.graph(), inR = new Set(S.rings.flatMap((r) => r.atoms));
    const rings = S.rings.filter((r) => r.aromatic && r.size === 6 && r.atoms.every((i) => G.atoms[i].e === 'C'));
    if (!rings.length) return { none: 'ベンゼン環をもつ分子を表示すると、配向性を調べられます。' };
    const free = rings.filter((r) => r.atoms.every((i) => G.adj[i].every((n) => r.atoms.includes(n.j) || !S.rings.some((x) => x !== r && x.atoms.includes(i)))));
    if (!free.length) return { none: 'ナフタレンのように環がつながった分子には、オルト・メタ・パラの考え方をそのまま使えません。' };
    const cnt = (r) => r.atoms.reduce((s, i) => s + G.adj[i].filter((n) => !r.atoms.includes(n.j) && G.atoms[n.j].e !== 'H').length, 0);
    const ring = free.sort((a, b) => cnt(b) - cnt(a))[0];
    let A = ring.atoms.slice();
    const sub = (i) => G.adj[i].find((n) => !A.includes(n.j) && G.atoms[n.j].e !== 'H');
    const list = A.map((i) => { const n = sub(i); return n ? { j: n.j, k: classify(G, i, n.j) } : null; });
    if (list.some((x) => x && !x.k)) return { none: 'この置換基は、はたらきを判定できません。' };
    // いちばん強くはたらく置換基を上に置く
    const pw = (x) => (x ? KIND[x.k][4][2] + 2 : -1), top = list.reduce((b, x, i) => (pw(x) > pw(list[b]) ? i : b), 0);
    A = [...A.slice(top), ...A.slice(0, top)];
    const L = [...list.slice(top), ...list.slice(0, top)];
    L.forEach((x, i) => { if (x) { x.t = (group(G, x.j, A[i]) || 'R').replace('SO2OH', 'SO3H'); x.i = i; x.d = KIND[x.k]; } });
    const subs = L.filter(Boolean), d = Array(6).fill(0), op = subs.some((x) => x.d[3] === 'op' && x.k !== 'hal');
    // 電子を与える基があれば、向ける位置はその基が主に決める（引く基は全体を下げるはたらきだけが残る）
    const val = (x, k) => { const [, m] = x.d[4], y = x.d[4][k]; return x.d[3] === 'm' && op ? m + (y - m) * 0.3 : y; };
    L.forEach((x, i) => { if (x) for (let p = 1; p < 6; p++) d[(i + p) % 6] += val(x, [0, 0, 1, 2, 1, 0][p]); });
    // 両どなりがふさがった位置は、混み合うので付きにくい
    const fit = d.map((v, i) => (L[i] ? -9 : v - (L[(i + 1) % 6] && L[(i + 5) % 6] ? 0.3 : 0)));
    const best = Math.max(...fit);
    const good = fit.map((v) => subs.length && v > -9 && v >= best - 0.165);
    return { G, A, L, subs, d, fit, good, open: fit.some((v) => v > -9), one: subs.length === 1 };
  }
  const tagOf = (r, i) => (r.one ? ['', 'o', 'm', 'p', 'm', 'o'][i] : String(i + 1));
  const donor = (x) => ['om', 'nh2', 'oh', 'or', 'nac', 'oac', 'hal'].includes(x.k), taker = (x) => ['no2', 'co', 'cn', 'so3', 'n2'].includes(x.k);
  const gives = (x) => x.d[3] === 'op' && x.k !== 'hal';

  /* ---------- 3D の表示 ---------- */
  const { add, mul, sub, dot, unit, norm, cross } = Chem;
  const BLUE = '#2f6bff', RED = '#ff2f63', MID = '#d5dbea', EC = '#ff9f0a', RE = 0.4;
  const ease = (t) => t * t * (3 - 2 * t), mix = (a, b, t) => [0, 1, 2].map((i) => a[i] + (b[i] - a[i]) * t);
  let cv, ctx;
  const wanted = () => S.set.eStage === 'orient' && !!S.model && $('.pane.on')?.dataset.pane === 'electron' && !Rx.active && !Crystal.active && !document.body.classList.contains('lab-on');
  const active = () => O.on && !!O.r && !O.r.none;
  const redraw = () => { drawShapes(); viewer.render(); LB.dirty = true; };

  // 環の中心・面の向き・各炭素から外へ向かう向き・付いている H
  function place() {
    const r = O.r, X = S.X, P = r.A.map((i) => X[i]);
    O.c = Chem.centroid(P); O.n = Chem.fitPlane(P).n; O.cloud = null;
    O.out = P.map((p) => { const d = sub(p, O.c); return unit(sub(d, mul(O.n, dot(d, O.n)))); });
    O.h = r.A.map((i) => r.G.adj[i].find((n) => r.G.atoms[n.j].e === 'H')?.j ?? -1);
  }
  // 表示を始める・終える。分子やタブが変わるたびに呼ばれる
  function sync() {
    const want = wanted();
    if (!want) { if (O.on) stop(); return; }
    const G = Electron.graph(), key = `${S.token}|${JSON.stringify(G.bonds)}`;
    if (O.on && O.key === key && O.X === S.X) return;
    const fresh = O.key !== key || !O.on;
    // 読み込みが終わって分子や座標が差し替わっても、見ている動きを続ける。位置の指定は、同じ構造のときだけ引き継ぐ
    const bonds = key.slice(key.indexOf('|')), same = O.on && O.key.slice(O.key.indexOf('|')) === bonds, keep = O.on && (O.at === -2 || (O.at >= 0 && same)) ? { at: O.at, i: same ? O.i : 0, play: O.play } : null;
    clear(); O.on = true; O.key = key; O.X = S.X; O.parts = []; O.r = analyze();
    if (S.set.style === 'sphere') { S.set.style = 'ballstick'; $$('#styleSeg button').forEach((b) => b.classList.toggle('on', b.dataset.style === 'ballstick')); }
    if (active()) { place(); if (fresh && !keep) Flow.face(O.n, active, r0()); }
    cv.hidden = !active(); O.last = 0; cancelAnimationFrame(O.raf); if (active()) O.raf = requestAnimationFrame(frame);
    if (keep && active()) { attack(keep.at); if (O.at === keep.at) { O.play = keep.play; if (keep.i) run(keep.i); else bar(); } }
    applyStyle();
  }
  const r0 = () => O.r.A.map((i, k) => add(S.X[i], mul(O.out[k], O.r.L[k] ? 0 : 2.15)));   // 位置の印が入る場所
  function clear() { O.at = -1; O.ph = ''; O.hid = -1; Flow.over(null); }
  function stop() { clear(); O.on = false; O.key = ''; O.r = null; cancelAnimationFrame(O.raf); cv.hidden = true; if (S.model && !Rx.active && !Crystal.active) { applyStyle(); setTimeout(Flow.tuck, 380); } }

  // 環の電子雲：厚さと色で、電子の濃い所（青）とうすい所（赤）を示す
  function cloud() {
    const r = O.r, P = r.A.map((i) => S.X[i]);
    if (!O.cloud) {
      // 位置ごとの差が見えるように、平均からの違いを強める（濃い・うすいの向きは変えない）
      const open = r.d.filter((_, i) => !r.L[i]), mean = open.reduce((a, b) => a + b, 0) / (open.length || 1), D = r.d.map((x) => { const y = mean * 0.55 + (x - mean) * 1.5; return x > 0 ? Math.max(0, y) : x < 0 ? Math.min(0, y) : 0; });
      const f = P.map((p) => Electron.pOrb(p, O.n, null, 0, 2.6)), wt = D.map((x) => 1 + 0.42 * Math.max(-1, Math.min(1, x)));
      const F = (p) => f.reduce((s, g, i) => s + g(p) * wt[i], 0);
      const tone = (p) => { let a = 0, b = 0; P.forEach((c, i) => { const d = sub(p, c), w = Math.exp(-dot(d, d) / 0.8); a += w * D[i]; b += w; }); const x = b ? a / b : 0; return 0.5 + 0.5 * Math.sign(x) * Math.min(1, Math.abs(x) * 1.15) ** 0.62; };
      const C = [RED, MID, BLUE].map((c) => $3Dmol.CC.color(c)), sh = Array.from({ length: 33 }, (_, i) => { const t = i / 16, [a, b] = t < 1 ? [C[0], C[1]] : [C[1], C[2]], u = t < 1 ? t : t - 1; return { r: a.r + (b.r - a.r) * u, g: a.g + (b.g - a.g) * u, b: a.b + (b.b - a.b) * u }; });
      O.cloud = [1, -1].map((s) => { const m = new Electron.Mesh(BLUE, 0.75, MID); m.shade = sh; m.iso((p) => s * F(p), 0.092, P, 1.35, 0.15, tone); return { v: m.v, n: m.n, f: m.f, c: m.c, sh }; });
    }
    O.cloud.forEach((k) => { const m = new Electron.Mesh(BLUE, 0.75, MID); Object.assign(m, { v: k.v, n: k.n, f: k.f, c: k.c, shade: k.sh }); m.show(); });
  }
  function draw() {
    if (!active()) return;
    if (!O.ph) { cloud(); return; }
    if (O.ph !== 'on') return;   // E⁺ が付くまでの電子対の移動は flow.js が描く
    viewer.addSphere({ center: v(O.C.X.at(-1)), radius: RE, color: EC });
    if (S.set.showH) viewer.addSphere({ center: v(O.C.X[O.hid]), radius: dispRadius('H'), color: Chem.color('H') });
  }

  /* ---------- 電子対の移動と、途中の陽イオン ---------- */
  const mod = (i) => (i + 12) % 6;
  // 位置 a の炭素が結合を 1 本ふやしたときの構造。正電荷は a+1・a+3・a+5 の炭素に現れ、孤立電子対をもつ基のとなりでは 1 つ増える
  function forms(a) {
    const r = O.r, G = r.G, kOf = (p, q) => G.adj[p].find((n) => n.j === q).k, base = G.bonds.map((b) => b.o), q0 = G.atoms.map((x) => x.q);
    r.A.forEach((p, i) => { base[kOf(p, r.A[mod(i + 1)])] = 1; });
    const db = { 1: [[2, 3], [4, 5]], 3: [[1, 2], [4, 5]], 5: [[1, 2], [3, 4]] }, L = [];
    [1, 3, 5].forEach((k) => {
      const c = mod(a + k), o = base.slice(), q = q0.slice(), x = r.L[c]; let cost = 10;
      db[k].forEach(([s, t]) => { o[kOf(r.A[mod(a + s)], r.A[mod(a + t)])] = 2; });
      q[r.A[c]] += 1;
      if (x) cost += x.k === 'alk' || x.k === 'aryl' ? -4 : donor(x) ? 0 : 14;
      L.push({ o, q, cost, major: cost < 12, x, kind: !x ? '' : x.k === 'alk' || x.k === 'aryl' ? 'good' : donor(x) ? 'near' : 'bad' });
      if (x && donor(x)) { const o2 = o.slice(), q2 = q.slice(); o2[kOf(r.A[c], x.j)] = 2; q2[r.A[c]] -= 1; q2[x.j] += 1; L.push({ o: o2, q: q2, cost: x.k === 'hal' ? 5 : 0, major: true, x, kind: 'best' }); }
    });
    return L;
  }
  const minus = (t, i) => { const q = t.q.slice(); q[O.r.A[i]] -= 1; return { o: t.o, q, cost: 0, major: true, c: i }; };   // 位置 i に電子対をもつ構造
  // 電子を引く基が、多重結合で電子対を受け取れるときの相手の原子
  const sink = (x) => (['no2', 'co', 'cn'].includes(x.k) ? O.r.G.adj[x.j].find((n) => n.j !== O.r.A[x.i] && O.r.G.bonds[n.k].o > 1 && O.r.G.atoms[n.j].e !== 'C') : null);
  function pulled(i, x, y) {   // 基 x に電子対が引き出され、位置 i が＋になった構造
    const { G, A } = O.r, best = forms(i).find((z) => (z.x === x)), o = best.o.slice(), q = G.atoms.map((z) => z.q);
    o[G.adj[A[x.i]].find((n) => n.j === x.j).k] = 2; o[y.k] -= 1; q[y.j] -= 1; q[A[i]] += 1;
    return { o, q, cost: 0, major: true, c: -1, p: i };
  }
  // 電子の動きだけを見る順路。E⁺ も位置も決めず、電子対が 1 つおきの炭素をめぐって基へ戻るまでを、向きを変えて往復する
  function tour() {
    const { G, A, subs } = O.r, k = A.map((p, i) => G.adj[p].find((n) => n.j === A[mod(i + 1)]).k), q0 = G.atoms.map((x) => x.q);
    const kek = (e) => { const o = G.bonds.map((b) => b.o); k.forEach((n, i) => { o[n] = i % 2 === e ? 2 : 1; }); return { o, q: q0.slice(), cost: 0, major: true, c: -1 }; };
    let e = G.bonds[k[0]].o === 2 ? 0 : 1;
    const L = subs.map((x) => ({ x, y: donor(x) ? null : sink(x) })).filter((z) => z.y || donor(z.x)), P = [{ ...kek(e), kind: 'start', L }];
    if (!L.length) { [1 - e, e].forEach((f) => P.push({ ...kek(f), kind: 'flip' })); return P; }
    (L.length % 2 ? [...L, ...L] : L).forEach(({ x, y }) => {
      const s = x.i % 2 === e ? 1 : -1;   // 基の付いた炭素から、二重結合でつながる側へ
      [1, 3, 5].forEach((n) => { const i = mod(x.i + s * n); P.push({ ...(y ? pulled(i, x, y) : minus(forms(i).find((t) => t.kind === 'best' && t.x === x), i)), kind: y ? 'plus' : 'minus', x }); });
      e = 1 - e; P.push({ ...kek(e), kind: 'home', x, y });
    });
    return P;
  }
  // E⁺ が来るまで：押し出された電子対が、位置 a の炭素に孤立電子対として現れるまでの構造を順に並べる
  function route(a) {
    const r = O.r, G = r.G, two = (i, j) => G.bonds[G.adj[r.A[mod(i)]].find((n) => n.j === r.A[mod(j)]).k].o === 2;
    const P = [{ o: G.bonds.map((b) => b.o), q: G.atoms.map((x) => x.q), cost: 0, major: true, c: -1 }], L = forms(a);
    const best = L.filter((t) => t.kind === 'best').sort((x, y) => x.cost - y.cost)[0];
    if (best) {   // 置換基の孤立電子対が環に入る。電子対は 1 つおきの炭素（オルト → パラ → もう一方のオルト）に現れる
      const c = best.x.i, s = two(c, c + 1) ? 1 : -1;
      for (let k = 1; k <= 5; k += 2) { const i = mod(c + s * k); P.push(minus(i === a ? best : forms(i).find((t) => t.kind === 'best' && t.x === best.x), i)); if (i === a) break; }
      return { P, t: best, x: best.x };
    }
    // 電子を引く基：環の電子対が基へ引き出され、オルト位・パラ位が＋になる。メタ位は＋にならない
    const x = r.one ? r.subs[0] : null, y = x && sink(x);
    if (y) {
      const s = two(0, 1) ? 1 : -1, meta = a % 2 === 0;
      for (let k = 1; k <= (meta ? 3 : 5); k += 2) {
        const i = mod(s * k); P.push(pulled(i, x, y)); if (i === a) break;
      }
      P.push({ ...P[0], back: true });
    }
    const rank = { good: 0, '': 1, near: 2, bad: 3 }, n = (t) => Electron.moves(G, P[0], minus(t, a))?.length ?? 9;
    const t = L.map((y) => [rank[y.kind], n(y), y]).sort((x, y) => x[0] - y[0] || x[1] - y[1])[0][2];
    P.push(minus(t, a));
    return { P, t, x: null };
  }
  const toE = (i) => add(mul(O.out[i], 0.5), mul(O.n, 0.866 * O.side));   // 炭素 i から E へ向かう向き。孤立電子対もこの向きに出す
  function cation(a, t) {
    const r = O.r, G0 = r.G, G = { atoms: [...G0.atoms.map((x) => ({ ...x })), { e: 'E', q: 0, c: EC }], bonds: [...G0.bonds.map((b) => ({ ...b })), { a: r.A[a], b: G0.atoms.length, o: 1 }] };
    Electron.link(G);
    const L = [t, ...forms(a).filter((y) => y.kind !== t.kind || y.x !== t.x || y.o.some((o, k) => o !== t.o[k]))].map((y) => ({ ...y, o: [...y.o, 1], q: [...y.q, 0] }));
    const X = S.X.slice(), p = S.X[r.A[a]];
    O.h0 = S.X[O.h[a]]; O.h1 = add(p, mul(add(mul(O.out[a], 0.62), mul(O.n, -0.785 * O.side)), 1.09));
    X.push(add(p, mul(toE(a), 1.62)));
    return { G, L: Electron.walk(L), X };
  }
  // 位置を選ぶ：電子対が環の中を移って孤立電子対になり、それが E⁺ と結合し、残った正電荷が環の中を移る
  function attack(a) {
    if (!active()) return;
    if (a === -1 || (a >= 0 && a === O.at)) { clear(); applyStyle(); bar(); return; }   // 「動き」をもう一度押したときは、消さずに最初から流す
    if (a === -2) {   // 電子の動きだけ
      clear(); O.at = a; O.parts = []; O.play = true; O.side = dot(viewAxes().toward, O.n) >= 0 ? 1 : -1; O.C = null; O.R = { P: tour() };
      Flow.face(mul(O.n, O.side), active, O.r.A.map((i, k) => add(S.X[i], mul(O.out[k], 1.2))), 0.85);
      O.caps = tourCaptions(); run(0); return;
    }
    if (O.h[a] < 0) { toast('ここには付けられません', 'この炭素には H がありません。', 'err'); return; }
    clear(); O.at = a; O.parts = []; O.play = true; O.side = dot(viewAxes().toward, O.n) >= 0 ? 1 : -1; O.R = route(a); O.C = cation(a, O.R.t);
    Flow.face(mul(O.n, O.side), active, [...r0(), O.C.X.at(-1), add(S.X[O.r.A[a]], mul(O.n, 2.6 * O.side))], 0.95);
    O.caps = captions(); run(0);
  }
  // 画面のボタンから選ぶ。オルト位は 2 か所あるので、置換基の付いた炭素と二重結合でつながる側にする
  function pick(a) {
    const r = O.r;
    if (a > 0 && r?.one && (O.at === a || O.at === 6 - a)) a = O.at;
    else if (a === 1 && r?.one && O.h[5] >= 0 && r.G.bonds[r.G.adj[r.A[0]].find((n) => n.j === r.A[5]).k].o === 2) a = 5;
    attack(a);
  }
  function push(k) {   // 構造 k から動かし始める
    O.ph = 'push'; O.t = 0; O.hid = -1; O.spot = null;
    Flow.over({ G: O.r.G, L: O.R.P, X: S.X, guide: true });
    O.R.P.forEach((p, n) => { if (p.c >= 0) Flow._F.m.dirs.set(`${n}|${O.r.A[p.c]}`, [toE(p.c)]); });
    Flow.set('step', { k, play: false, still: true });
  }
  function land(k = 0) {
    O.ph = 'on'; O.t = k ? 0.99 : 0; O.fl = k ? 1 : 0; O.w = 0; O.hid = O.h[O.at];
    Flow.over({ G: O.C.G, L: O.C.L, X: O.C.X, guide: true }); Flow.set('step', { k, play: false, still: true });
    bar();
  }
  // 段階 i を動かす。0〜：電子対の移動、n：E⁺ との結合、n+1〜：＋の移動。最後まで行くと、はじめに戻って繰り返す
  const total = () => O.R.P.length + (O.C?.L.length || 0);
  function run(i) {
    const F = Flow._F, n = O.R.P.length, at = (ph, k) => O.ph === ph && F.ph === 'hold' && F.k === k;
    O.i = i; O.w = 0;
    if (i < n) { if (!i || !at('push', i - 1)) push(Math.max(0, i - 1)); if (i) Flow.step(1); }
    else if (i === n) { if (!at('push', n - 1)) push(n - 1); O.ph = 'in'; O.t = 0; }
    else { if (!at('on', i - n - 1)) land(i - n - 1); Flow.step(1); }
    bar();
  }
  const jump = (d) => { O.play = false; run((O.i + d + total()) % total()); };
  const cap = () => O.caps[O.ph === 'on' && O.i === O.R.P.length ? 'land' : O.i];
  // どの電子対（結合の手）がどう動くか
  const NO = '①②③④⑤⑥';
  function say(G, A, B) {
    const mv = Flow.chain(Electron.moves(G, A, B), G) || [], N = (y) => [G.bonds[y.k].a, G.bonds[y.k].b];
    return mv.map((m, n) => {
      const f = m.from, t = m.to, pre = mv.length > 1 ? `${NO[n]} ` : '';
      if (f.k == null) return `${pre}${S.names[f.i]} の電子対が ${S.names[N(t).find((j) => j !== f.i)]} との手になる`;
      const [p, q] = N(f).map((j) => S.names[j]);
      if (t.k != null) return `${pre}${p}–${q} の手が ${N(t).map((j) => S.names[j]).join('–')} へ移る`;
      const full = n && mv[n - 1].to.k != null ? N(mv[n - 1].to).find((j) => N(f).includes(j) && j !== t.i) : null;
      return `${pre}${full != null ? `${G.atoms[full].e} の手は 4 本までなので、` : ''}${p}–${q} の手が 1 本外れ、電子対が ${S.names[t.i]} に残る`;
    }).join('　');
  }
  function tourCaptions() {
    const { G, A } = O.r, { P } = O.R, nm = (i) => S.names[A[mod(i)]], list = (x, L) => L.map((k) => mod(x.i + k)).sort((a, b) => a - b).map(nm).join('・');
    return P.map((p, k) => {
      if (p.kind === 'start') return ['はじめの構造', p.L.length ? p.L.map(({ x, y }) => (y ? `${S.names[x.j]} の側が環の電子を引く` : `${S.names[x.j]} に、結合に使っていない電子対がある`)).join('。') + '。ここから手が順に動く' : '環の二重結合が、となりへ順に移っていく'];
      const t = say(G, P[k - 1], p);
      if (p.kind === 'flip') return ['二重結合が 1 つずつとなりへ', `${t}。実際はこの 2 つの中間で、6 本の結合は同じ長さ`];
      if (p.kind === 'home') return [p.y ? '電子対が環へ戻る' : `電子対が ${S.names[p.x.j]} へ戻る`, `${t}。${list(p.x, [2, 4])} ${p.y ? 'は＋にならない' : 'には現れない'}`];
      return [p.kind === 'plus' ? `${nm(p.p)} の電子が減り、＋になる` : `${nm(p.c)} に電子対が現れ、−になる`, t];
    });
  }
  // 段階ごとの見出しと説明
  function captions() {
    const r = O.r, G0 = r.G, { P, x } = O.R, L = O.C.L, nm = (i) => S.names[r.A[mod(i)]], a = nm(O.at), sub = r.subs[0];
    const plus = (s) => { const i = s.q.findIndex((q, j) => q > (G0.atoms[j]?.q || 0)); return { i, n: S.names[i], q: s.q[i] }; };
    const C = P.map((p, k) => {
      if (!k) return ['はじめの構造', x ? `${S.names[x.j]} に、結合に使っていない電子対がある。これが環へ入っていく` : r.one && taker(sub) ? `${S.names[sub.j]} の側が環の電子を引く。どの炭素の電子が減るかを見る` : '環の二重結合の電子対が、E⁺ と結ぶ手のもとになる'];
      const t = say(G0, P[k - 1], p);
      if (p.back) return ['もとの構造に戻る', O.at % 2 ? `${a} は＋になりやすいので、＋の E⁺ は近づきにくい。それでも付くときの動きを見る` : `＋になるのはオルト位とパラ位だけ。${a}（メタ位）は＋にならず、電子が残りやすい`];
      if (p.p != null) return [`${nm(p.p)} の電子が減り、＋になる`, t];
      const w = plus(p).n, y = O.R.t;
      return [`${nm(p.c)} に電子対が現れ、−になる`, t + (x ? '' : y.kind === 'good' ? `。＋になった ${w} は、となりの基が支える` : r.subs.some(donor) ? `。置換基の電子対は ${a} に届かず、${w} が＋になってしまう` : `。かわりに ${w} が＋になる`)];
    });
    C.push([`${a} が E⁺ と手をつなぐ`, `E⁺ は電子が足りない。${a} の電子対を 2 つの原子で共有し、新しい結合の手にする`]);
    const tail = (s) => ({ best: 'どの原子もオクテットのままで、特に安定', good: 'となりの基が＋を支えるので安定', near: 'となりの孤立電子対が流れ込める', bad: '電子を引く基のとなりなので不安定' }[s.kind] || '');
    const p0 = plus(L[0]);
    C.land = [`${a}–E の手ができた`, L[0].kind === 'best' ? `${p0.q > 0 ? `＋は ${p0.n} が受けもつ` : '電荷は打ち消される'}。${tail(L[0])}。だからこの位置に付きやすい` : `電子対を手に使ったので、＋が ${p0.n} に残る${tail(L[0]) ? `。${tail(L[0])}` : ''}`];
    for (let k = 1; k < L.length; k++) { const p = plus(L[k]); C.push([p.q > 0 ? `＋が ${p.n} へ移る` : '電荷が打ち消される', say(O.C.G, L[k - 1], L[k]) + (tail(L[k]) ? `。${tail(L[k])}` : '')]); }
    return C;
  }

  /* ---------- 重ねて描く層：位置の印、電子の粒、E⁺ ---------- */
  function spawn(r) {
    const L = r.subs.filter((x) => donor(x) || taker(x) || x.k === 'alk'), X = S.X, up = Math.random() < 0.5 ? 1 : -1, C = (i, h = 0.75, k = 0) => add(add(X[r.A[(i + 12) % 6]], mul(O.n, h * up)), mul(O.out[(i + 12) % 6], k));
    if (L.length && Math.random() < 0.8) {
      const x = L[Math.floor(Math.random() * L.length)], s = Math.random() < 0.5 ? 1 : -1, far = Math.random() < 0.4 ? 3 : 1, P = [add(X[x.j], mul(O.n, 0.6 * up))];
      for (let k = 0; k <= far; k++) P.push(C(x.i + s * k));
      const give = !taker(x) && !(x.k === 'hal' && Math.random() < 0.5);
      return { P: give ? P : P.reverse(), t: 0, v: 1.2 + Math.random() * 0.5, c: give ? 'b' : 'r' };
    }
    const i = Math.floor(Math.random() * 6), s = Math.random() < 0.5 ? 1 : -1;   // 環の中をまわる π 電子
    return { P: Array.from({ length: 5 }, (_, k) => C(i + s * k, 0.9, -0.15)), t: 0, v: 1.6, c: 'w' };
  }
  const along = (P, t) => { const k = Math.min(P.length - 2, Math.floor(t)); return mix(P[k], P[k + 1], Math.min(1, t - k)); };
  function pace(dt) {   // 説明を読める長さだけ止まってから、次の段階へ
    if (O.ph === 'in' || Flow._F.ph !== 'hold') return true;
    if (!O.w) bar();
    O.w += dt; const len = cap().join('').length, first = !O.i || (O.C && O.i === O.R.P.length);
    if (!O.play || O.w <= (first ? 1 + len / 20 : 0.8 + len / 40) + (O.C && O.i === total() - 1 ? 0.8 : 0)) return true;
    run((O.i + 1) % total()); return false;
  }
  function frame(now) {
    if (!O.on) return;
    O.raf = requestAnimationFrame(frame);
    const r = O.r, box = cv.getBoundingClientRect(), d = Math.min(2, devicePixelRatio || 1), W = Math.round(box.width * d), Hh = Math.round(box.height * d);
    if (cv.width !== W || cv.height !== Hh) { cv.width = W; cv.height = Hh; }
    ctx.setTransform(d, 0, 0, d, 0, 0); ctx.clearRect(0, 0, box.width, box.height);
    if (!active() || !wanted()) return;
    const real = Math.min(0.05, (now - (O.last || now)) / 1000), dt = real * (S.set.resoSpeed || 1); O.last = now;
    const dark = getComputedStyle(document.documentElement).colorScheme === 'dark', vw = viewAxes(), vis = $('#visArea').getBoundingClientRect();
    const at = (P) => viewer.modelToScreen(P.map(v)).map((p) => ({ x: p.x - box.left - scrollX, y: p.y - box.top - scrollY }));
    const [o0, o1] = at([O.c, add(O.c, vw.right)]), ppa = Math.hypot(o1.x - o0.x, o1.y - o0.y), Z = Math.max(0.5, Math.min(1.15, ppa / 75));
    const COL = { b: dark ? '120,175,255' : '20,80,255', r: dark ? '255,110,140' : '235,20,70', w: dark ? '255,255,255' : '70,80,110' };
    const text = (t, x, y, s, f, w = 700) => { ctx.font = `${w} ${s}px -apple-system, "Hiragino Sans", sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillStyle = f; ctx.fillText(t, x, y); };
    const pill = (t, x, y, bg) => {
      const s = Math.max(10.5, 12.5 * Math.min(1, Z)); ctx.font = `600 ${s}px -apple-system, "Hiragino Sans", sans-serif`;
      const w = ctx.measureText(t).width + s * 1.5, h = s * 1.95, X = Math.max(vis.left - box.left + w / 2 + 6, Math.min(vis.right - box.left - w / 2 - 6, x));
      ctx.save(); ctx.shadowColor = 'rgba(0,0,0,.28)'; ctx.shadowBlur = 10; ctx.shadowOffsetY = 3; ctx.fillStyle = bg; ctx.beginPath(); ctx.roundRect(X - w / 2, y - h / 2, w, h, h / 2); ctx.fill(); ctx.restore(); text(t, X, y + 0.5, s, '#fff', 600);
    };
    const ball = (p, R, t, a = 1) => {
      ctx.globalAlpha = a; const g = ctx.createRadialGradient(p.x - R * 0.35, p.y - R * 0.4, R * 0.08, p.x, p.y, R);
      g.addColorStop(0, '#ffe2a8'); g.addColorStop(0.35, EC); g.addColorStop(1, '#c96a00'); ctx.fillStyle = g; ctx.beginPath(); ctx.arc(p.x, p.y, R, 0, 7); ctx.fill(); text(t, p.x, p.y + 0.5, R * 0.95, '#fff', 800); ctx.globalAlpha = 1;
    };
    // どの位置に付きやすいか
    if (r.subs.length && O.ph !== 'on' && O.at !== -2) r.L.forEach((x, i) => {
      if (x) return;
      const [p] = at([add(S.X[r.A[i]], mul(O.out[i], 1.78))]), R = 12.5 * Z, ok = r.good[i];
      if (ok) { const u = (now / 1600) % 1; ctx.strokeStyle = `rgba(48,209,88,${(0.7 * (1 - u)).toFixed(3)})`; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(p.x, p.y, R + 11 * Z * u, 0, 7); ctx.stroke(); }
      ctx.fillStyle = ok ? '#28b84d' : dark ? 'rgba(70,74,90,.88)' : 'rgba(255,255,255,.92)'; ctx.beginPath(); ctx.arc(p.x, p.y, R, 0, 7); ctx.fill();
      if (!ok) { ctx.strokeStyle = dark ? 'rgba(255,255,255,.28)' : 'rgba(0,0,0,.18)'; ctx.lineWidth = 1; ctx.stroke(); }
      text(tagOf(r, i), p.x, p.y + (r.one ? -0.5 : 0.5), 14.5 * Z, ok ? '#fff' : dark ? '#d8dbe6' : '#555b6b');
    });
    if (!O.ph) {
      r.subs.forEach((x) => { const [p] = at([S.X[x.j]]), y = p.y - dispRadius(S.atoms[x.j].elem) * ppa - 20; pill(x.k === 'hal' ? '電子を引く・共鳴で与える' : gives(x) ? '電子を与える' : '電子を引く', p.x, y, gives(x) ? '#2f6bff' : x.k === 'hal' ? '#7a5af0' : '#f0325f'); });
      if (O.parts.length < 13 && Math.random() < 0.18) O.parts.push(spawn(r));
      ctx.globalCompositeOperation = dark ? 'lighter' : 'source-over'; ctx.lineCap = 'butt';
      O.parts = O.parts.filter((q) => {
        q.t += dt * q.v; const T = q.P.length - 1; if (q.t >= T) return false;
        const a = Math.min(1, q.t * 4, (T - q.t) * 4), c = COL[q.c], P = at(Array.from({ length: 13 }, (_, k) => along(q.P, Math.max(0, q.t - (12 - k) * 0.035)))), e = P[12];
        for (let k = 1; k < 13; k++) { ctx.strokeStyle = `rgba(${c},${(0.55 * a * (k / 12) ** 2).toFixed(3)})`; ctx.lineWidth = 1 + 4 * Z * k / 12; ctx.beginPath(); ctx.moveTo(P[k - 1].x, P[k - 1].y); ctx.lineTo(P[k].x, P[k].y); ctx.stroke(); }
        const R = (q.c === 'w' ? 11 : 17) * Z, g = ctx.createRadialGradient(e.x, e.y, 0, e.x, e.y, R); g.addColorStop(0, `rgba(${c},${0.85 * a})`); g.addColorStop(0.4, `rgba(${c},${0.3 * a})`); g.addColorStop(1, `rgba(${c},0)`);
        ctx.fillStyle = g; ctx.beginPath(); ctx.arc(e.x, e.y, R, 0, 7); ctx.fill(); ctx.fillStyle = `rgba(255,255,255,${a})`; ctx.beginPath(); ctx.arc(e.x, e.y, (q.c === 'w' ? 2.4 : 3.5) * Z, 0, 7); ctx.fill();
        return true;
      });
      ctx.globalCompositeOperation = 'source-over';
      return;
    }
    if (!pace(dt) || O.ph === 'push') return;
    const end = O.C.X.at(-1), ca = S.X[r.A[O.at]], seat = add(ca, mul(toE(O.at), dispRadius('C') + 0.3)), c0 = dark ? '255,190,80' : '245,130,0';
    const glow = (p, R, a) => { const g = ctx.createRadialGradient(p.x, p.y, 0, p.x, p.y, R); g.addColorStop(0, `rgba(255,255,255,${a})`); g.addColorStop(0.25, `rgba(${c0},${0.8 * a})`); g.addColorStop(1, `rgba(${c0},0)`); ctx.fillStyle = g; ctx.beginPath(); ctx.arc(p.x, p.y, R, 0, 7); ctx.fill(); };
    if (O.ph === 'in') {   // 現れた孤立電子対へ E⁺ が近づき、結合になる
      O.t += dt / 2.5;
      const e = ease(Math.min(1, O.t / 0.92)), from = add(add(ca, mul(O.n, (vis.height < 300 ? 2.4 : 3.4) * O.side)), mul(O.out[O.at], 1.3)), [p, q, a] = at([mix(from, end, e), seat, ca]), l = Math.hypot(p.x - q.x, p.y - q.y) || 1;
      glow(q, (15 + 5 * Math.sin(now / 130)) * Z, 0.55);
      ball(p, RE * ppa, 'E⁺', Math.min(1, O.t * 5));
      const R = RE * ppa + 5 * Z, w = Math.min(1, O.t * 4);
      if (l > R + 18 * Z) {   // 電子対から E⁺ への曲がった矢印
        const ux = (p.x - q.x) / l, uy = (p.y - q.y) / l, E = { x: p.x - ux * R, y: p.y - uy * R }, h = 10 * Z + l * 0.16, m = { x: (q.x + E.x) / 2 - uy * h, y: (q.y + E.y) / 2 + ux * h }, an = Math.atan2(E.y - m.y, E.x - m.x), hd = (z) => [E.x - 12 * Z * Math.cos(an + z), E.y - 12 * Z * Math.sin(an + z)];
        ctx.lineCap = 'round'; ctx.strokeStyle = ctx.fillStyle = `rgba(${dark ? '255,205,110' : '225,105,0'},${w})`; ctx.lineWidth = 2.8 * Z;
        ctx.beginPath(); ctx.moveTo(q.x + ux * 9 * Z, q.y + uy * 9 * Z); ctx.quadraticCurveTo(m.x, m.y, E.x - 6 * Z * Math.cos(an), E.y - 6 * Z * Math.sin(an)); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(E.x, E.y); ctx.lineTo(...hd(0.45)); ctx.lineTo(...hd(-0.45)); ctx.closePath(); ctx.fill();
      }
      if (!O.spot || O.t < 0.05) {   // 札は、原子や E⁺ の通り道に重なりにくい所へ置く
        const A = at(S.X), way = at([0, 0.35, 0.7, 1].map((u) => mix(from, end, u))), D = dispRadius('C') * ppa + 24, W = 82, C = [[W + 18, -14], [-W - 18, -14], [0, D], [0, -D], [W + 30, D * 0.8], [-W - 30, D * 0.8], [W + 30, -D], [-W - 30, -D]];
        const cost = ([x, y], k) => { const X = q.x + x, Y = (y === D ? a.y : q.y) + y, hit = (z, R) => Math.max(0, 1 - Math.max(Math.abs(z.x - X) - W, Math.abs(z.y - Y) - 12) / R); return A.reduce((m, z) => m + Math.min(1.5, hit(z, 14)), 0) + way.reduce((m, z) => m + 2 * Math.min(1.5, hit(z, RE * ppa)), 0) + (X + W > vis.right - box.left || X - W < vis.left - box.left ? 9 : 0) + k * 0.02; };
        const [x, y] = C.map((z, k) => [cost(z, k), z]).sort((m, z) => m[0] - z[0])[0][1]; O.spot = [x, (y === D ? a.y - q.y : 0) + y];
      }
      pill(`${S.names[r.A[O.at]]} に現れた孤立電子対`, q.x + O.spot[0], q.y + O.spot[1], '#d97800');
      if (O.t >= 1) land();
      return;
    }
    if (O.fl < 1) { O.fl += real / 0.7; const [p] = at([seat]); glow(p, 46 * Z * (0.5 + O.fl / 2), Math.max(0, 1 - O.fl)); }
    if (O.t < 1) { O.t = Math.min(1, O.t + real / 0.35); const p = S.X[r.A[O.at]], h = mix(O.h0, O.h1, ease(O.t)); O.C.X[O.hid] = add(p, mul(unit(sub(h, p)), 1.09)); redraw(); }
    if (dot(sub(end, O.c), vw.toward) > -2.4 && dot(O.n, vw.toward) * O.side > -0.1) { const [p] = at([end]); text('E', p.x, p.y + 0.5, RE * ppa * 0.95, '#fff', 800); }
  }

  /* ---------- 画面の下の操作 ---------- */
  const spots = (r) => (r.one ? [[1, 'オルト'], [2, 'メタ'], [3, 'パラ']] : r.subs.length ? r.L.map((x, i) => [i, `${i + 1} 番`]).filter(([i]) => !r.L[i]) : [[0, 'E⁺ を付ける']]);
  function bar() {
    const el = $('#oBar'), r = O.r; el.hidden = !active(); document.body.classList.toggle('o-on', active());
    if (el.hidden) return;
    const html = `<button type="button" data-at="-1"><span><u>電子の</u>偏り</span></button><button type="button" data-at="-2"><span><u>電子の</u>動き</span></button>` + spots(r).map(([i, t]) => `<button type="button" data-at="${i}">${r.subs.length && r.good[i] ? '<i></i>' : ''}${t}</button>`).join('');
    if (O.html !== html) { O.html = html; $('#oSeg').innerHTML = html; }
    const same = (i) => (r.one && O.at > 3 ? 6 - O.at : O.at) === +i;
    $$('#oSeg button, #oAt button, .o-go').forEach((b) => b.classList.toggle('on', same(b.dataset.at)));
    const run1 = !!O.ph, n = O.R?.P.length, [t, u] = run1 ? cap() : r.subs.length ? ['緑の位置に付きやすい', '青は電子が濃い、赤はうすい。「電子の動き」で、手の動きを見られます'] : ['電子の濃さは、どこも同じ', '「電子の動き」で、手の動きを見られます'];
    $('#obCtl').hidden = !run1; $('#obPlay use').setAttribute('href', O.play ? '#i-pause' : '#i-play'); $('#obPlay').setAttribute('aria-label', O.play ? '止める' : '動かす');
    $('#obN').textContent = run1 ? `${O.i + 1} / ${total()}` : ''; $('#obT').textContent = t; $('#obS').textContent = u; $('#obSay').setAttribute('aria-live', run1 && O.play ? 'off' : 'polite');
    $$('#oPre .item').forEach((b) => b.classList.toggle('on', run1 && +b.dataset.p === O.i));
    $$('#oStr .item').forEach((b) => b.classList.toggle('on', run1 && O.ph === 'on' && +b.dataset.k === O.i - n));
    if (O.told !== O.at) { O.told = O.at; explain(); }
  }
  const steps = (L) => L.map(([t, u], k) => `<div class="item click" data-p="${k}"><div class="hd"><b>${k + 1}　${t}</b></div><div class="sub">${u}</div></div>`).join('');
  // パネルの説明：付いた位置ごとの、陽イオンの安定さ
  function explain() {
    const box = $('#oAr'), r = O.r; if (!box) return;
    if (O.at === -2) {
      box.innerHTML = `<h3>電子の動き</h3><div class="list" id="oPre">${steps(O.caps)}</div><p class="footnote">段階を押すと、その動きだけを見られます。本当の分子はこれらの構造を行き来しているのではなく、すべてを重ね合わせた 1 つの姿です。電子がどこに多く集まるかを読み取るための図です。</p>`; return;
    }
    if (O.at < 0) { box.innerHTML = '<div class="verdict">位置を選ぶと、二重結合の電子対がその炭素へ移り、E⁺ と結合するまでを 3D の分子で見られます。</div>'; return; }
    const { P, x: gx } = O.R, a = S.names[r.A[O.at]], op = (y) => (O.at - y.i + 6) % 2 === 1 || mod(O.at - y.i) === 3;
    const why = gx ? `${S.names[gx.j]} の孤立電子対が環に入り、押し出された二重結合の電子対が ${a} に<b>孤立電子対</b>として現れます。この電子対が E⁺ と結合します。${gx.k === 'hal' ? 'ただしハロゲンは電子を引く力も強いので、反応はベンゼンより遅くなります。' : ''}`
      : `環の二重結合の電子対が ${a} に移り、E⁺ と結合します。${r.subs.some((y) => taker(y) && op(y)) ? 'ただし、電子を引く基のために、この位置の電子は特に少なくなっています。' : r.subs.some((y) => y.k === 'alk' && op(y)) ? 'アルキル基が電子を少し押し出すので、この位置の電子はベンゼンより多くなっています。' : r.subs.some(donor) ? '置換基の孤立電子対は、この位置には届きません。' : r.subs.some(taker) ? '電子は基に引かれていますが、減り方はオルト位・パラ位より小さくてすみます。' : ''}`;
    const pre = O.caps.slice(0, P.length + 1);
    const L = O.C.L, has = (k) => L.some((s) => s.kind === k), x = r.subs[0];
    const note = !r.subs.length ? '正電荷は、付いた炭素から見てオルト位とパラ位にあたる 3 つの炭素に広がります。'
      : has('best') ? '正電荷が置換基の付いた炭素に来たとき、孤立電子対が流れ込んだもう 1 つの構造ができます。すべての原子が希ガス型の電子配置になるので、特に安定です。'
        : has('good') ? '正電荷が置換基の付いた炭素に来た構造を、置換基が安定にします。' : has('bad') ? '電子を引く基のとなりに正電荷が来る、不安定な構造が含まれます。このため、この位置への置換は不利です。'
          : r.one && x.d[3] === 'm' ? '正電荷は置換基の付いた炭素に来ません。不安定な構造がないので、オルト位・パラ位より有利です。' : '正電荷が置換基の付いた炭素に来ないので、置換基による安定化を受けられません。';
    box.innerHTML = `<div class="verdict">${why}</div><div class="list" id="oPre">${steps(pre)}</div><p class="footnote">段階を押すと、その動きだけを見られます。実際には、電子対が移りきってから反応するのではなく、E⁺ が近づくにつれて一続きに起こります。</p><h3>結合したあとの陽イオン</h3><div class="verdict">${note}${has('bad') && has('best') ? 'ただし、電子を引く基のとなりに正電荷が来る構造も含まれます。' : ''}</div><div class="list" id="oStr">${L.map((s, k) => { const i = s.q.findIndex((q, j) => q > (r.G.atoms[j]?.q || 0)); return `<div class="item click" data-k="${k}"><div class="hd"><b>構造 ${k + 1}</b>${s.kind ? `<span class="r"><span class="tag" style="background:${s.kind === 'bad' ? 'var(--red)' : 'var(--green)'}">${{ best: '特に安定', good: '安定', near: '安定', bad: '不安定' }[s.kind]}</span></span>` : ''}</div><div class="sub">${s.q[i] > 0 ? `正電荷：${S.names[i]}` : '環の正電荷は打ち消される'}${s.x && s.kind !== 'best' ? '（置換基の付いた炭素）' : ''}</div></div>`; }).join('')}</div>`;
  }

  /* ---------- パネル ---------- */
  const eff = (v, w) => (v ? `<span class="o-e ${v > 0 ? 'give' : 'take'}">${w}：${Math.abs(v) > 1 ? '強く' : ''}${v > 0 ? '与える' : '引く'}</span>` : `<span class="o-e">${w}：なし</span>`);
  const speed = (v) => (v >= 1 ? `約 ${v} 倍` : v >= 0.001 ? `約 ${v} 倍` : `約 ${(v / 10 ** Math.floor(Math.log10(v))).toFixed(1).replace('.0', '')}×10<sup>−${-Math.floor(Math.log10(v))}</sup> 倍`);
  function panel() {
    const box = $('#oPanel');
    if (!box) return;
    const r = O.r = analyze();
    if (!r || r.none) { box.innerHTML = `<div class="verdict">${r ? r.none : '分子を選んでください。'}</div>`; return; }
    if (!r.subs.length) { box.innerHTML = '<div class="verdict">置換基がないので、6 か所の炭素はすべて同じです。</div>'; return; }
    const kinds = [...new Map(r.subs.map((x) => [x.k + x.t, x])).values()], fmt = (t) => Reaction.fmt(t.replace(/\^\{([^}]*)\}/g, (_, c) => `^${c.replace('−', '-')}`));
    const cards = kinds.map((x) => `<div class="item"><div class="hd"><b>–${fmt(x.t)}</b><span class="r"><span class="tag" style="background:${x.d[3] === 'op' ? 'var(--blue)' : 'var(--red)'}">${x.d[3] === 'op' ? 'オルト・パラ配向性' : 'メタ配向性'}</span></span></div><div class="o-es">${eff(x.d[1], '共鳴')}${eff(x.d[2], '誘起')}</div><div class="sub">${x.d[5]}</div></div>`).join('');
    const pos = r.good.map((g, i) => (g ? i : -1)).filter((i) => i >= 0);
    let sum;
    if (r.one) { const k = r.subs[0].d[3], fast = r.subs[0].d[4][2] > 0; sum = `次の置換基は、主に<b>${k === 'op' ? 'オルト位とパラ位' : 'メタ位'}</b>に入ります。反応の速さは、ベンゼンより<b>${fast ? '速く' : '遅く'}</b>なります。`; } else {
      const same = new Set(r.subs.flatMap((x) => { const L = [1, 2, 3, 4, 5].filter((p) => (x.d[3] === 'op' ? p !== 2 && p !== 4 : p === 2 || p === 4)).map((p) => (x.i + p) % 6).filter((i) => !r.L[i]).sort(); return [L.join()]; }));
      sum = !r.open ? '空いている位置がありません。' : `<b>${pos.map((i) => i + 1).join('・')}</b> 番の位置に入りやすくなります。${same.size > 1 ? '置換基ごとに向ける位置が違うときは、電子を強く与える基のはたらきが優先されます。' : '置換基の向ける位置がそろっています。'}${r.fit.some((v, i) => v > -9 && r.L[(i + 1) % 6] && r.L[(i + 5) % 6]) ? '両どなりがふさがった位置は、混み合うので入りにくくなります。' : ''}`;
    }
    const smi = S.cur?.p?.SMILES, id = smi && idOf(smi), hit = Object.entries(DATA).find(([k]) => idOf(k) === id)?.[1];
    const bars = hit?.[0] ? `<h3>ニトロ化でできる割合</h3><div class="verdict o-bars">${['オルト', 'メタ', 'パラ'].map((n, i) => `<div><span>${n}</span><i><u style="width:${hit[0][i]}%;background:${hit[0][i] > 15 ? 'var(--green)' : 'var(--gray)'}"></u></i><b>${hit[0][i]}%</b></div>`).join('')}${hit[1] ? `<p>反応の速さ（ベンゼン＝1）　<b>${speed(hit[1])}</b></p>` : ''}</div><p class="footnote">代表的な実験値です。割合は温度や試薬で変わります。オルト位とメタ位は 2 か所ずつ、パラ位は 1 か所です。</p>` : '';
    box.innerHTML = `<div class="verdict">${sum}</div><button class="row action o-go" type="button" data-at="-2"><svg><use href="#i-play"/></svg><span>電子の動きだけを見る</span></button><h3>E⁺ を付ける位置</h3><div class="seg" id="oAt">${spots(r).map(([i, t]) => `<button type="button" data-at="${i}">${t}</button>`).join('')}</div><div id="oAr"></div><h3>置換基のはたらき</h3><div class="list">${cards}</div>${bars}
      <div class="group actions"><button class="row action" type="button" id="oReso"><svg><use href="#i-electron"/></svg><span>電子対の動きを構造ごとに見る</span></button><button class="row action" type="button" id="oNitro"><svg><use href="#i-flask"/></svg><span>この分子をニトロ化してみる</span></button></div>`;
    $('#oAt').addEventListener('click', (e) => { const b = e.target.closest('[data-at]'); if (b) pick(+b.dataset.at); });
    O.told = null; bar();
    $('#oReso').addEventListener('click', () => { if (!S.set.minor) $('#tMinor').click(); $('#eStage [data-stage="3d"]').click(); Flow.set('step'); });
    $('#oNitro').addEventListener('click', () => { $('.tab[data-tab=reaction]').click(); Bench.go('no2'); });
  }
  const ids = new Map();
  const idOf = (s) => { if (!ids.has(s)) { let k = s; try { k = OCL.Molecule.fromSmiles(s).getIDCode(); } catch (e) { /* 読めない式はそのまま */ } ids.set(s, k); } return ids.get(s); };
  function bind() {
    cv = $('#orient'); ctx = cv.getContext('2d');
    $('#oSeg').addEventListener('click', (e) => { const b = e.target.closest('[data-at]'); if (b) pick(+b.dataset.at); });
    $('#obPlay').addEventListener('click', () => { O.play = !O.play; bar(); });
    $('#obPrev').addEventListener('click', () => jump(-1)); $('#obNext').addEventListener('click', () => jump(1));
    $('#oPanel').addEventListener('click', (e) => { if (e.target.closest('.o-go')) { attack(-2); return; } const g = e.target.closest('#oPre [data-p]'); if (g && O.ph) { O.play = false; run(+g.dataset.p); return; } const b = e.target.closest('#oStr [data-k]'); if (b && O.ph) { O.play = false; run(O.R.P.length + +b.dataset.k); } });
    $('#oEx').innerHTML = EX.map(([n, s]) => `<button type="button" class="mini-btn" data-s="${esc(s)}">${n}</button>`).join('');
    $('#oEx').addEventListener('click', (e) => {
      const b = e.target.closest('[data-s]'); if (!b || S.busy) return;
      Bench.load(b.dataset.s, b.textContent);
      if (S.set.eStage !== 'orient') $('#eStage [data-stage=orient]').click();
      $('.panes').scrollTo({ top: 0, behavior: 'smooth' });
    });
  }
  return { bind, panel, sync, draw, bar, attack, pick, route, tour, analyze, get active() { return active(); }, get telling() { return active() && !!O.ph; }, get hid() { return O.hid; }, KIND, DATA, EX, _O: O };
})();
