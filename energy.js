'use strict';
/* 反応とエネルギー：反応エンタルピーの計算と、2 種類のグラフ（反応の進み方・エンタルピー図） */
const Energy = (() => {
  /* 標準生成エンタルピー ΔfH°（25 ℃, 1.013×10⁵ Pa）[kJ/mol]。「SMILES 状態 値」。状態は g＝気 l＝液 s＝固 a＝aq
     水溶液中のイオンは H⁺aq を 0 とした値。同じ物質が 2 つあるときは、先に書いたほうを標準とする */
  const TABLE = `[H][H] g 0;O=O g 0;N#N g 0;ClCl g 0;BrBr l 0;II s 0;II g 62.4;O l -285.8;O g -241.8;OO l -187.8;N g -45.9;N a -80.3;Cl g -92.3;Cl a -167.2;Br g -36.3;Br a -121.6;I g 26.5;C#N g 135.1;[O-][O+]=O g 142.7;O=C=O g -393.5;[C-]#[O+] g -110.5;O[N+](=O)[O-] l -174.1;OS(=O)(=O)O l -814.0;OC(=O)[O-] a -692.0;[OH-] a -230.0;[OH3+] a -285.8;[NH4+] a -132.5;FB(F)F g -1136.0;O=[Zn] s -350.5;[O-]N=O a -104.6;
C g -74.6;CC g -84.0;CCC g -103.8;CCCC g -125.7;CC(C)C g -134.2;CCCCC l -173.5;CCCCCC l -198.7;C1CCCCC1 l -156.4;C=C g 52.4;C=CC g 20.0;C=CCC g 0.1;CC(C)=C g -16.9;C1=CCCCC1 l -38.5;C=CC=C g 110.0;C#C g 227.4;CC#C g 184.9;
CCl g -81.9;ClCCl l -124.2;ClC(Cl)Cl l -134.1;ClC(Cl)(Cl)Cl l -128.2;CCCl g -112.1;CCBr l -90.5;CBr g -35.4;ClCCCl l -166.8;BrCCBr l -79.2;C=CCl g 37.2;C=CC#N l 147.1;
CO l -239.2;CCO l -277.6;CCCO l -302.6;CC(O)C l -318.1;CCCCO l -327.3;CCC(C)O l -342.6;CC(C)(C)O l -359.2;OC1CCCCC1 l -348.1;OCCO l -460.0;OCC(O)CO l -669.6;COC g -184.1;CCOCC l -279.5;
C=O g -108.6;CC=O l -192.2;CC(C)=O l -248.4;OC=O l -425.0;CC(=O)O l -484.3;CC(=O)O a -485.8;CC(=O)[O-] a -486.0;[O-]C=O a -425.6;CC(=O)OC(C)=O l -624.4;OC(=O)c1ccccc1C(=O)O s -782.0;O=C1OC(=O)c2ccccc12 s -460.1;O=C1C=CC(=O)O1 s -469.8;CCOC(C)=O l -479.3;COC(C)=O l -445.9;
c1ccccc1 l 49.1;Cc1ccccc1 l 12.4;CCc1ccccc1 l -12.3;C=Cc1ccccc1 l 103.8;CC(C)c1ccccc1 l -41.1;[O-][N+](=O)c1ccccc1 l 12.5;Nc1ccccc1 l 31.6;Clc1ccccc1 l 11.1;Brc1ccccc1 l 60.9;Oc1ccccc1 s -165.1;OC(=O)c1ccccc1 s -385.2;OC(=O)c1ccccc1O s -589.9;NCC(=O)O s -528.5;CN g -22.5`;
  const ATOMS = { 'Na0': ['s', 0], 'Na1': ['a', -240.1], 'K1': ['a', -252.4], 'Cl-1': ['a', -167.2], 'Br-1': ['a', -121.6], 'I-1': ['a', -55.2], 'Ag1': ['a', 105.6], 'Ag0': ['s', 0], 'Cu2': ['a', 64.8], 'Zn2': ['a', -153.9], 'Zn0': ['s', 0], 'Ag1H6N21': ['a', -111.3], 'Cu1H12N42': ['a', -348.5], 'H12N4Zn12': ['a', -533.5] };
  const ST = { g: '(気)', l: '(液)', s: '(固)', a: 'aq' };
  let book = null;
  function data() {
    if (book) return book;
    book = new Map(Object.entries(ATOMS).map(([k, x]) => [k, [x]]));
    TABLE.replace(/\n/g, '').split(';').forEach((l) => { const [s, st, h] = l.split(' '), id = Reaction.smiId(s); if (!book.has(id)) book.set(id, []); book.get(id).push([st, +h]); });
    return book;
  }

  /* ---------- 反応エンタルピー ---------- */
  // 生成エンタルピーから：ΔH ＝（生成物の和）−（反応物の和）。1 つでもデータがなければ null
  function thermo(site) {
    const N = Reaction.net(site), r = site.rule;
    if (r.poly) return null;
    const G1 = N.steps.at(-1).b, A = Reaction.species(N.g), B = Reaction.species(G1);
    const wet = r.id !== 'ion' && ([...A, ...B].some((x) => x.q) || /水溶液|塩酸|アンモニア水/.test(r.cond));
    const get = (x, L) => {
      const D = data().get(Reaction.idOf(x.g));
      if (!D) return null;
      const want = wet ? 'a' : r.id === 'hx0' && L === A && x.f === 'I2' ? 'g' : r.id === 'ion' && x.f === 'CH3COOH' ? 'a' : null;
      const d = D.find((y) => y[0] === want) || D[0];
      return { n: x.n, f: x.f, q: x.q, st: d[0], h: d[1] };
    };
    const L = A.map((x) => get(x, A)), R = Reaction.order(B).map((x) => get(x, B));
    if ([...L, ...R].some((x) => !x)) return null;
    const sum = (Y) => Y.reduce((s, x) => s + x.n * x.h, 0), c = Builder.counts(N.g);
    return { L, R, hL: sum(L), hR: sum(R), dH: sum(R) - sum(L), wet, elems: elements(c, [...L, ...R].some((x) => x.q)) };
  }
  const EL = { C: ['C', '(黒鉛)', 1], H: ['H2', '(気)', 2], O: ['O2', '(気)', 2], N: ['N2', '(気)', 2], Cl: ['Cl2', '(気)', 2], Br: ['Br2', '(液)', 2], I: ['I2', '(固)', 2], F: ['F2', '(気)', 2], S: ['S', '(固)', 1], B: ['B', '(固)', 1] };
  const coef = (n, d) => (n % d ? `${n}/${d} ` : n / d > 1 ? `${n / d}` : '');
  const elements = (c, ion) => (ion ? '成分元素の単体（H<sup>+</sup>aq を 0 とする）' : ['C', 'H', ...Object.keys(c).filter((e) => e !== 'C' && e !== 'H')].filter((e) => c[e]).map((e) => { const [f, s, k] = EL[e] || [e, '(固)', 1]; return `${coef(c[e], k)}${Reaction.fmt(f)}${s}`; }).join(' ＋ '));
  const side = (L) => L.map((x) => `${x.n > 1 ? x.n : ''}${Reaction.fmt(x.f)}${ST[x.st]}`).join(' ＋ ');
  const sign = (x) => { const r = Math.abs(x) < 100 ? Math.round(x * 10) / 10 : Math.round(x); return `${r > 0 ? '+' : r < 0 ? '−' : ''}${Math.abs(r)}`; };

  /* ---------- 反応の進み方 ---------- */
  // 律速段階（一般に最も遅いとされる段階）。確かなものだけを書く
  const RDS = { no2: 2, aq: 0, hx: 0, arx: 1, dehy: 1, sn1: 0, sap: 0, este: 1, esta: 1, hyd: 1, nh3: 0, h2o2: 0, oxal: 1, chi3: 0 };
  // 活性化エネルギーの代表的な値 [kJ/mol]：[図の経路, もう一方の経路, 図の経路の名前, もう一方の名前]
  const EA = { nh3: [96, 234, '触媒（鉄）あり', '触媒なし'], h2o2: [57, 75, '触媒（I⁻）あり', '触媒なし'], hx0: [174, 49, '触媒なし', '触媒（白金）あり'] };
  function profile(site, dH) {
    const n = site.steps.length, r = site.rule, net = site.kind === 'net', known = dH != null, rev = typeof r.rev === 'function' ? r.rev(site.choice, site.g) : r.rev;
    const D = known ? dH : rev ? -8 : -60, ea = r.id === 'hx0' && site.choice !== 2 ? null : EA[r.id] || null;
    if (net) return { n: 1, E: [0, D], T: [Math.max(0, D) + 70 * Math.max(1, Math.abs(D) / 300)], net, known, ea: null, D };
    const G = [site.g, ...site.steps.map((s) => s.b)], big = Math.max(1, Math.abs(D) / 250);
    // 中間体の高さの目安：不安定なもの（陽イオン・ラジカル・四面体形の中間体）ほど高く描く
    const pen = (g) => g.atoms.reduce((s, a, i) => {
      const o = Reaction.osum(g, i), ar = g.adj[i].some((x) => g.bonds[x.k].o > 1);
      if (a.e === 'C') {
        if (a.q === 1 && o === 3) return s + (ar ? 62 : [0, 44, 54, 66][Math.min(3, Reaction.nH(g, i) + 1)] || 60);
        if (o + Math.abs(a.q) < 4) return s + 34;
        if (a.q === -1 && o === 3) return s + 30;
        if (o === 4 && g.adj[i].length === 4 && g.adj[i].filter((x) => 'ON'.includes(g.atoms[x.j].e)).length >= 2) return s + 30;
      }
      const v = { H: 1, O: 2, Cl: 1, Br: 1, I: 1 }[a.e];
      if (v && a.q === 0 && o < v) return s + 34 * (v - o);
      if ('Cl Br'.includes(a.e) && a.q === 1) return s + 48;
      if ((a.e === 'N' && a.q === 1 && g.adj[i].length === 2 && g.adj[i].every((x) => g.atoms[x.j].e === 'O')) || (a.e === 'S' && a.q === 1)) return s + 25;   // NO₂⁺、HSO₃⁺
      if (a.e === 'O' && a.q === 1 && !(g.adj[i].length === 3 && Reaction.nH(g, i) === 3)) return s + 12;
      return s;
    }, 0);
    const ions = G.map((g) => Reaction.parts(g).reduce((s, c) => s + Math.abs(c.reduce((t, i) => t + g.atoms[i].q, 0)), 0)), P = G.map((g, k) => pen(g) + 7 * Math.max(0, ions[k] - Math.max(ions[0], ions[n]))), rad = (g) => g.atoms.some((a, i) => (a.e === 'C' && Reaction.osum(g, i) + Math.abs(a.q) < 4) || ({ H: 1, O: 2, Cl: 1, Br: 1, I: 1 }[a.e] && !a.q && Reaction.osum(g, i) < { H: 1, O: 2, Cl: 1, Br: 1, I: 1 }[a.e]));
    // 不安定な中間体ができている間は、まだ生成物の側へはあまり下がっていないとみなす
    const E = G.map((g, k) => D * k / n * (k < n && P[k] - P[0] > 8 && !rad(g) && D < 0 ? 0.15 : 1) + Math.max(k && k < n ? 4 : 0, P[k] - P[0] - (P[n] - P[0]) * k / n) * big);
    E[0] = 0; E[n] = D;
    if (r.id === 'hx0' && site.choice === 2) E[1] = 151;
    if (ea && r.id !== 'hx0') for (let k = 1; k < n; k++) E[k] = Math.min(E[k], D * k / n + 14);
    const rd = RDS[r.id] < n ? RDS[r.id] : -1;
    const T = site.steps.map((s, k) => {
      const made = s.b.bonds.filter((x) => !Reaction.bondOf(s.a, x.a, x.b)), cut = s.a.bonds.some((x) => { const y = Reaction.bondOf(s.b, x.a, x.b); return !y || y.o < x.o; });
      const c = (x) => s.a.atoms[x].e === 'C', multi = s.a.bonds.filter((x) => { const y = Reaction.bondOf(s.b, x.a, x.b); return !y && (c(x.a) || c(x.b)); }).length > 1, easy = !multi && made.length && made.every((x) => !c(x.a) && !c(x.b)), join = made.length && !cut;
      return Math.max(E[k], E[k + 1]) + (!made.length ? 6 : join ? 5 : easy ? 11 : 26) * big;
    });
    if (rd >= 0) T[rd] = Math.max(T[rd], ...T.map((x, k) => (k === rd ? 0 : x + 14 * big)));
    if (ea) { const at = r.id === 'hx0' ? 1 : 0; T[at] = ea[0]; T.forEach((x, k) => { if (k !== at) T[k] = Math.min(x, Math.max(E[k], E[k + 1]) + 12); }); }
    return { n, E, T, rd, known, ea, D };
  }
  // 反応の進み x（0〜n）での高さ。谷と山を、なめらかな曲線でつなぐ
  function at(p, x) {
    const k = Math.min(p.n - 1, Math.floor(x)), u = x - k, c = (1 - Math.cos(Math.PI * Math.min(1, (u < 0.5 ? u : 1 - u) * 2))) / 2;
    return (u < 0.5 ? p.E[k] : p.E[k + 1]) * (1 - c) + p.T[k] * c;
  }
  const W = 340, H = 236, PL = 26, PR = 12, PT = 50, PB = 34;
  function curve(p) {
    const hi = Math.max(...p.T, ...(p.ea ? [p.ea[1]] : [])), lo = Math.min(...p.E), sx = 40, wide = W - PL - PR - 2 * sx;
    const X = (x) => PL + sx + wide * x / p.n, Y = (e) => PT + (H - PT - PB) * (hi - e) / (hi - lo || 1);
    let d = `M${PL + 6} ${Y(0).toFixed(1)}`;
    for (let i = 0; i <= 40 * p.n; i++) d += `L${X(i / 40).toFixed(1)} ${Y(at(p, i / 40)).toFixed(1)}`;
    d += `L${W - PR} ${Y(p.E[p.n]).toFixed(1)}`;
    const y0 = Y(0), y1 = Y(p.D), xe = W - PR - 9, up = p.D > 0, top = p.T.indexOf(Math.max(...p.T)), ar = (x, a, b, c) => { const s = b > a ? 1 : -1; return Math.abs(b - a) < 7 ? '' : `<path d="M${x} ${a}V${b - s * 5}" stroke="${c}" stroke-width="2"/><path d="M${x - 4} ${b - s * 7}L${x} ${b}L${x + 4} ${b - s * 7}Z" style="fill:${c};stroke:none"/>`; };
    let s = `<path class="ax" d="M${PL - 8} ${H - 14}V12"/><path class="axh" d="M${PL - 12} 18L${PL - 8} 9L${PL - 4} 18Z"/><path class="ax" d="M${PL - 8} ${H - 14}H${W - 8}"/><path class="axh" d="M${W - 13} ${H - 18}L${W - 4} ${H - 14}L${W - 13} ${H - 10}Z"/>`;
    s += `<text x="${PL + 2}" y="16">エンタルピー H</text><text x="${W - 8}" y="${H - 1}" text-anchor="end">反応の進む向き</text>`;
    s += `<path class="lv" d="M${PL} ${y0}H${W - PR}"/>`;
    if (p.ea) {
      const c = X(p.n / 2 * 1.0), yy = Y(p.ea[1]);
      s += `<path class="alt" d="M${X(0)} ${y0}C${X(p.n * 0.25)} ${y0} ${X(p.n * 0.3)} ${yy} ${c} ${yy}S${X(p.n * 0.75)} ${y1} ${X(p.n)} ${y1}"/>`;
    }
    s += `<path class="cv${p.net ? ' dash' : ''}" d="${d}"/>`;
    // ΔH
    s += ar(xe, y0, y1, 'var(--blue)');
    // 活性化エネルギー
    if (!p.net) { const xt = X(top + 0.5), yt = Y(p.T[top]); s += `<path class="lv" d="M${xt} ${yt}H${xt}"/>${ar(xt, y0, yt + 2, 'var(--orange)')}<text x="${xt}" y="${yt - 7}" text-anchor="middle" class="ea">${p.ea ? `E<tspan class="sm" dy="2">a</tspan><tspan dy="-2"> 約 ${p.ea[0]}</tspan>` : '遷移状態'}</text>`; }
    // 中間体の番号
    if (p.n > 1) for (let k = 1; k < p.n; k++) s += `<circle class="md" cx="${X(k)}" cy="${Y(p.E[k])}" r="2.6"/>`;
    s += `<text x="${PL + 2}" y="${y0 + (up || Math.abs(y1 - y0) < 14 ? 15 : -7)}">反応物</text><text x="${W - PR}" y="${y1 + (y1 + 16 > H - 18 ? -7 : 15)}" text-anchor="end" class="pr">生成物</text>`;
    s += `<circle class="now" id="rDot" r="6"/>`;
    return { svg: `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="反応の進み方とエンタルピーのグラフ">${s}</svg>`, X, Y, inv: (px) => Math.max(0, Math.min(p.n, (px - PL - sx) / wide * p.n)), p };
  }

  /* ---------- エンタルピー図（段と矢印） ---------- */
  // L: [{h, html, name}]、A: [{a, b, x, v, c}]。高さは順番と大小だけを合わせ、文字が重ならない間隔をとる
  function ladder(L, A) {
    const S1 = L.map((x, i) => ({ ...x, i })).sort((a, b) => b.h - a.h), gap = 74, y = {}, span = S1[0].h - S1.at(-1).h || 1;
    // 矢印が通る段では、文字をその左に収める。幅が足りなければ折り返すので、その分だけ間隔を広げる
    const pos = new Map(S1.map((x, k) => [x.i, k])), room = S1.map((x, k) => Math.max(0, ...A.map((r) => { const [t, b] = [pos.get(r.a), pos.get(r.b)].sort((m, n) => m - n); return t < k && k <= b ? r.x + 14 : 0; })));
    const lines = S1.map((x, k) => Math.ceil((x.html.replace(/<[^>]+>/g, '').replace(/ /g, '').length * 9.4 + 46) / (278 - room[k])));
    let at = 12 + 18 * lines[0];
    S1.forEach((x, k) => { if (k) at += Math.max(gap, 34 + 18 * lines[k]) + 50 * (S1[k - 1].h - x.h) / span; y[x.i] = at; });
    const hgt = at + 16;
    const rows = S1.map((x, k) => `<div class="en-lv" style="top:${y[x.i].toFixed(0)}px"><div class="en-t" style="right:${room[k]}px"><b>${x.name}</b><span>${x.html}</span></div></div>`).join('');
    const arrows = A.map((r) => {
      const a = y[r.a], b = y[r.b], up = b < a, t = Math.min(a, b), h = Math.abs(a - b);
      return h < 1 ? '' : `<div class="en-ar${up ? ' up' : ''}" style="top:${t.toFixed(0)}px;height:${h.toFixed(0)}px;right:${r.x}px;--c:${r.c}"><span>${r.v}</span></div>`;
    }).join('');
    return `<div class="en-lad" style="height:${hgt.toFixed(0)}px">${rows}${arrows}</div>`;
  }
  function form(t) {
    const same = (x) => Math.abs(x) < 0.05, L = [{ h: t.hL, html: side(t.L), name: '反応物' }, { h: t.hR, html: side(t.R), name: '生成物' }], A = [{ a: 0, b: 1, x: 8, v: `ΔH = ${sign(t.dH)}`, c: 'var(--blue)' }];
    const z = [t.L, t.R].findIndex((S2) => S2.every((x) => x.h === 0));
    if (z >= 0) L[z].name += '（単体）';
    else if (!same(t.hL) && !same(t.hR)) { L.push({ h: 0, html: t.elems, name: '単体' }); A.push({ a: 2, b: 0, x: 150, v: sign(t.hL), c: 'var(--label2)' }, { a: 2, b: 1, x: 92, v: sign(t.hR), c: 'var(--label2)' }); }
    if (same(t.dH)) L[1].h -= 1e-6;
    return ladder(L, A);
  }
  function bond(h, eq) {
    const [a, b] = h.tot, c = h.atoms, txt = (S2) => S2.map((x) => `${x.n > 1 ? x.n : ''}${Reaction.fmt(x.f)}(気)`).join(' ＋ ');
    return ladder([{ h: -a, html: txt(eq.L), name: '反応物' }, { h: -b, html: txt(eq.R), name: '生成物' }, { h: 0, html: Object.keys(c).map((e) => `${c[e] > 1 ? c[e] : ''}${e}(気)`).join(' ＋ '), name: '原子' }],
      [{ a: 0, b: 1, x: 8, v: `ΔH ≒ ${sign(b === a ? 0 : a - b)}`, c: 'var(--blue)' }, { a: 0, b: 2, x: 150, v: `+${Math.round(a)}`, c: '#ff453a' }, { a: 2, b: 1, x: 92, v: `−${Math.round(b)}`, c: '#30c758' }]);
  }
  return { thermo, profile, curve, at, form, bond, sign, side, data, EA, RDS };
})();
