'use strict';
/* 極性：結合ごとの電荷のかたよりをベクトルで表し、その和として分子全体の極性を求める。
   向きは δ+ → δ−。大きさは結合モーメントの代表値 [D] で、和は概算。実測値のある分子では大きさに実測値を使う */
const Polar = (() => {
  const { sub, add, mul, dot, cross, norm, unit } = Chem;
  const COL = { bond: '#00a3b4', mol: '#ff2d92' }, SCALE = 0.8;   // 1 D を 0.8 Å の長さで描く
  const EN = { H: 2.20, Li: 0.98, Be: 1.57, B: 2.04, C: 2.55, N: 3.04, O: 3.44, F: 3.98, Na: 0.93, Mg: 1.31, Al: 1.61, Si: 1.90, P: 2.19, S: 2.58, Cl: 3.16, K: 0.82, Ca: 1.00, Ge: 2.01, As: 2.18, Se: 2.55, Br: 2.96, Sn: 1.96, Sb: 2.05, Te: 2.10, I: 2.66 };
  // 結合モーメントの代表値。左が δ+、右が δ−
  const BM = { 'H-O': 1.51, 'H-N': 1.31, 'H-C': 0.4, 'H-F': 1.83, 'H-Cl': 1.11, 'H-Br': 0.83, 'H-I': 0.45, 'H-S': 0.68, 'C-O': 0.74, 'C=O': 2.2, 'C-N': 0.22, 'C=N': 0.9, 'C#N': 2.9, 'C-F': 1.41, 'C-Cl': 1.46, 'C-Br': 1.38, 'C-I': 1.19, 'C-S': 0.9, 'S=O': 1.6, 'P-Cl': 0.8, 'N-O': 0.3, 'N=O': 2 };
  // 気体の分子の双極子モーメントの実測値 [D]
  const EXP = 'O 1.85;N 1.47;Cl 1.11;F 1.83;Br 0.83;I 0.45;[C-]#[O+] 0.11;C=O 2.33;CO 1.70;CCO 1.69;CC(C)=O 2.88;CC=O 2.75;ClC(Cl)Cl 1.04;ClCCl 1.60;CCl 1.89;CBr 1.82;CF 1.86;CI 1.62;O=S=O 1.63;S 0.97;C#N 2.98;CC#N 3.92;FN(F)F 0.23;ClP(Cl)Cl 0.97;[O-][O+]=O 0.53;[O-][N+](=O)c1ccccc1 4.22;Clc1ccccc1 1.69;Cc1ccccc1 0.37;Nc1ccccc1 1.13;C=CC 0.37;CC(=O)O 1.70;COC 1.30;CCOCC 1.15;OO 1.57;O[N+](=O)[O-] 2.17;C=CCl 1.45;CN 1.31;NC=O 3.73;OC=O 1.41;ClC=CCl 1.90?';
  let book = null;
  // 「?」はシス形だけの値（この表はシスとトランスを区別しないため、和が 0 に近いトランス形には使わない）
  const known = (g, est) => { if (!book) book = new Map(EXP.split(';').map((l) => { const [s, d] = l.split(' '); return [Reaction.smiId(s), d]; })); const d = book.get(Reaction.idOf(g)); return d === undefined || (d.endsWith('?') && est < 0.5) ? undefined : parseFloat(d); };

  // 結合 1 本：正の側・負の側の原子と、大きさ
  function bondDip(G, b) {
    const [x, y] = [G.atoms[b.a], G.atoms[b.b]], o = '-=#'[b.o - 1];
    if (EN[x.e] === undefined || EN[y.e] === undefined) return null;
    if (x.e + y.e === 'CO' || x.e + y.e === 'OC') if (b.o === 3) return { p: x.e === 'O' ? b.a : b.b, n: x.e === 'C' ? b.a : b.b, d: 0.11 };
    if (x.q * y.q < 0) { const p = x.q > 0 ? b.a : b.b, n = x.q > 0 ? b.b : b.a, e = [G.atoms[p].e, G.atoms[n].e].join(''); return { p, n, d: e === 'NO' ? 3.6 : e === 'OO' ? 0.5 : 3.5 }; }
    if (x.e === y.e) return x.e === 'O' && (x.q > 0 || y.q > 0) ? { p: x.q > 0 ? b.a : b.b, n: x.q > 0 ? b.b : b.a, d: 0.5 } : null;
    const [p, n] = EN[x.e] < EN[y.e] || (EN[x.e] === EN[y.e]) ? [b.a, b.b] : [b.b, b.a], P = G.atoms[p], N = G.atoms[n];
    if (P.e === 'N' && N.e === 'O' && P.q > 0) return { p, n, d: b.o === 2 ? 3.6 : 0.3 };
    const d = BM[`${P.e}${o}${N.e}`] ?? (EN[N.e] - EN[P.e]) * [1, 1.4, 2][b.o - 1];
    return d < 0.05 ? null : { p, n, d };
  }
  let key = null, last = null;
  function calc() {
    const G = Electron.graph();
    if (!S.model || !G.atoms.length || G.atoms.length !== S.X.length) return null;
    if (key === S.X && last) return last;
    const X = S.X, B = G.bonds.map((b) => bondDip(G, b)).filter(Boolean), q = G.atoms.reduce((s, a) => s + a.q, 0);
    const one = Reaction.parts(Reaction.link({ atoms: G.atoms, bonds: G.bonds.map((b) => ({ ...b })) })).length === 1, metal = G.atoms.some((a) => EN[a.e] === undefined);
    let V = B.reduce((s, b) => add(s, mul(unit(sub(X[b.n], X[b.p])), b.d)), [0, 0, 0]);
    // となり合わない正負の電荷（双性イオン）は、離れた電荷がつくる分を加える
    const far = G.atoms.map((a, i) => (a.q && !G.adj[i].some((n) => G.atoms[n.j].q * a.q < 0) ? i : -1)).filter((i) => i >= 0);
    if (!q && far.reduce((s, i) => s + G.atoms[i].q, 0) === 0) far.forEach((i) => { V = add(V, mul(X[i], -4.8 * G.atoms[i].q)); });
    const est = norm(V), ex = known(Reaction.copy(G), est);
    const why = q ? 'ion' : !one ? 'mix' : metal ? 'metal' : G.atoms.length < 2 ? 'atom' : null;
    const zero = est < 0.05 && !(ex > 0.05), mu = zero ? 0 : ex ?? est;
    const strong = B.filter((b) => b.d >= 0.6 || G.atoms[b.p].e !== 'H'), show = strong.length ? strong : B;
    const de = G.atoms.map(() => 0);
    B.forEach((b) => { if (G.atoms[b.p].e === 'H' && G.atoms[b.n].e === 'C') return; de[b.p] += b.d; de[b.n] -= b.d; });
    key = S.X;
    return (last = { G, B, show, V, est, ex, mu, why, zero, dir: est > 0.03 ? unit(V) : null, de, sum: B.length });
  }
  function draw() {
    const st = S.set;
    if (!st.bondDip && !st.molDip) return;
    const D = calc();
    if (!D) return;
    const X = S.X, hid = (i) => !st.showH && S.atoms[i].elem === 'H', R = (i) => (st.style === 'line' ? 0.05 : dispRadius(S.atoms[i].elem)), at = viewAxes().toward, cen = Chem.centroid(X);
    if (st.bondDip) {
      const M = new Electron.Mesh(COL.bond);
      for (const b of D.show) {
        if (hid(b.p) || hid(b.n)) continue;
        const z = unit(sub(X[b.n], X[b.p])), m = mul(add(X[b.n], X[b.p]), 0.5), L = Math.max(0.3, b.d * SCALE);
        // 分子の外側で、画面で見える向きにずらす
        let w = cross(at, z); w = norm(w) < 0.1 ? unit(cross(z, [0.3, 1, 0.2])) : unit(w);
        const room = (s) => Math.min(...X.map((p, i) => (i === b.p || i === b.n ? 9 : Chem.dist(p, add(m, mul(w, s * 0.7))))));
        if (room(-1) > room(1) + 0.05 || (Math.abs(room(-1) - room(1)) <= 0.05 && (Math.abs(dot(w, sub(m, cen))) > 0.05 ? dot(w, sub(m, cen)) < 0 : dot(w, viewAxes().up) + 0.01 * dot(w, viewAxes().right) < 0))) w = mul(w, -1);
        const c = add(m, mul(w, Math.max(R(b.p), R(b.n), 0.2) + 0.14));
        Electron.arrow(M, sub(c, mul(z, L / 2)), add(c, mul(z, L / 2)), 0.8);
      }
      M.show();
    }
    if (st.molDip && !D.why && !D.zero && D.dir) {
      const z = D.dir, L = Math.max(0.3, D.mu * SCALE), M = new Electron.Mesh(COL.mol);
      // 分子のわきの、いちばん近くに置ける向きを探す
      const u = unit(Math.abs(z[1]) < 0.9 ? cross(z, [0, 1, 0]) : cross(z, [1, 0, 0])), w = cross(z, u);
      let best = null;
      for (let k = 0; k < 24; k++) {
        const t = Math.PI * k / 12, d = add(mul(u, Math.cos(t)), mul(w, Math.sin(t)));
        const far = Math.max(...X.map((p, i) => dot(sub(p, cen), d) + R(i))) + Math.abs(dot(d, at)) * 0.8 + (st.bondDip ? 0.5 : 0);
        if (!best || far < best.far - 1e-6) best = { far, d };
      }
      const c = add(cen, mul(best.d, best.far + 0.35));
      Electron.arrow(M, sub(c, mul(z, L / 2)), add(c, mul(z, L / 2)), 1.5);
      M.show();
    }
  }
  // δ+ と δ− のラベル。k は使い終わったラベルの数
  function labels(k, scr, rad, dep, shown) {
    if (!S.set.delta) return k;
    const D = calc();
    if (!D || D.de.length !== scr.length) return k;
    D.de.forEach((d, i) => {
      if (Math.abs(d) < 0.3 || !shown(i) || D.G.atoms[i].q) return;
      const el = labelEl(k++), t = d > 0 ? 'δ+' : 'δ−', r = Math.max(9, rad[i] * 0.8);
      el.className = 'lb delta' + (d > 0 ? '' : ' neg');
      if (el._h !== t) { el.textContent = t; el._h = t; }
      el.style.fontSize = 11 * S.set.labelScale + 'px';
      el.style.transform = `translate(${(scr[i][0] + r).toFixed(1)}px, ${(scr[i][1] - r).toFixed(1)}px) translate(-50%, -50%)`;
      el.style.zIndex = 2500 + Math.round(dep[i] * 10); el.style.display = '';
    });
    return k;
  }
  const f = (x) => x.toFixed(x < 0.1 && x > 0 ? 2 : x < 10 ? 2 : 1);
  function panel() {
    const D = calc(), sum = $('#pSum'), list = $('#pList');
    if (!D) { sum.innerHTML = '分子を表示すると、極性の有無が出ます。'; list.innerHTML = ''; return; }
    const lone = S.X.length === 4 && D.ex === 0.23 ? '<br>N の孤立電子対のかたよりが N–F の極性と逆向きなので、和はごく小さくなります。' : '';
    sum.innerHTML = D.why === 'ion' ? '<b>イオン</b><br>全体が電荷をもつので、分子の極性は決められません。結合の極性だけを示します。'
      : D.why === 'mix' ? '複数の粒子が含まれているので、分子の極性は求めません。' : D.why === 'metal' ? '金属を含むので、分子の極性は求めません。' : D.why === 'atom' ? '<b>単原子分子</b>　極性はありません。'
        : D.zero ? `<b>無極性分子</b><br>${D.sum ? '結合に極性はありますが、ベクトルの和が 0 になり、打ち消し合います。' : '結合に極性がありません。'}`
          : `<b>${D.mu < 0.5 ? '極性はごく小さい' : '極性分子'}</b>　双極子モーメント ${D.ex != null ? '' : '約 '}<b>${f(D.mu)}</b> D<small>（${D.ex != null ? '実測値' : 'ベクトルの和による概算'}）</small>${lone}`;
    const T = new Map();
    D.B.forEach((b) => { const P = D.G.atoms[b.p].e, N = D.G.atoms[b.n].e, k = `${P}→${N} ${b.d}`; if (!T.has(k)) T.set(k, { P, N, d: b.d, n: 0 }); T.get(k).n++; });
    list.innerHTML = [...T.values()].sort((a, b) => b.d - a.d).slice(0, 10).map((x) => `<div class="item"><div class="hd"><span class="sw-c" style="background:${COL.bond}"></span><b>${x.P}<sup>δ+</sup> → ${x.N}<sup>δ−</sup></b><span class="r">${x.n} 本・約 ${f(x.d)} D</span></div><div class="sub">電気陰性度　${x.P} ${EN[x.P].toFixed(2)}、${x.N} ${EN[x.N].toFixed(2)}${EN[x.P] > EN[x.N] ? '。電気陰性度の差とは逆向き' : ''}</div></div>`).join('') + (D.show !== D.B && D.show.length < D.B.length && D.show.length ? '<div class="item"><div class="sub" style="margin:0">C–H 結合の極性は小さいので、矢印を省いています。</div></div>' : '');
  }
  const EX = [['水', 962], ['二酸化炭素', 280], ['アンモニア', 222], ['三フッ化ホウ素', 6356], ['塩化水素', 313], ['メタン', 297], ['クロロメタン', 6327], ['クロロホルム', 6212], ['四塩化炭素', 5943], ['ホルムアルデヒド', 712], ['シス-1,2-ジクロロエチレン', 643833], ['トランス-1,2-ジクロロエチレン', 638186]];
  function bind() {
    const T = [['#tBondDip', 'bondDip'], ['#tMolDip', 'molDip'], ['#tDelta', 'delta']];
    // 電子式や共鳴の画面のままでは見えないので、矢印を出したら立体に切り替える
    const solid = () => { if (S.set.eStage !== '3d' && (!S.set.split || S.set.eStage === 'orient')) $('#eStage [data-stage="3d"]').click(); };
    const go = () => { saveSettings(); applyStyle(); LB.dirty = true; };
    T.forEach(([id, k]) => { const el = $(id); el.checked = S.set[k]; el.addEventListener('change', () => { S.set[k] = el.checked; if (el.checked) solid(); go(); }); });
    Extras.chips('#eEx4', EX);
    // 例を選んだときに何も表示していなければ、矢印を出す
    $('#eEx4').addEventListener('click', (e) => { if (!e.target.closest('button')) return; solid(); if (S.set.bondDip || S.set.molDip) return; S.set.bondDip = S.set.molDip = true; T.forEach(([id, k]) => { $(id).checked = S.set[k]; }); go(); }, true);
  }
  return { bind, draw, labels, panel, calc, bondDip, COL, EN, known };
})();
