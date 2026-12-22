'use strict';
/* 「気体」タブ：入試でよく問われる気体の考察を、動く粒子とグラフで見せる。
   単位は P：10⁵ Pa、V：L、T：K、n：mol。気体定数 R = 0.0831（×10⁵ Pa·L/(K·mol)） */
const Gas = (() => {
  const { text, rr, ball, arrow, graph, Swarm, sig, C } = Lab, R = 0.08314, T0 = 273;
  const box = () => $('#gCtl');
  let cur = 'law', tab = false;
  const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
  const ease = (o, k, to, dt, sp = 6) => { o[k] = o[k] == null ? to : o[k] + (to - o[k]) * Math.min(1, dt * sp); return o[k]; };
  const cel = (t) => `${Math.round(t - T0)} ℃`;

  /* ---------- 飽和蒸気圧（アントワン式、mmHg → 10⁵ Pa） ---------- */
  const SUB = { water: ['水', (t) => (t < 100 ? [8.07131, 1730.63, 233.426] : [8.14019, 1810.94, 244.485]), '#3f9bff'], eth: ['エタノール', () => [8.20417, 1642.89, 230.3], '#b070ff'], ether: ['ジエチルエーテル', () => [6.92032, 1064.07, 228.8], '#ff8a3d'] };
  const psat = (T, s = 'water') => { const t = T - T0, [a, b, c] = SUB[s][1](t); return 10 ** (a - b / (c + t)) * 133.322 / 1e5; };

  /* ---------- 共通の絵 ---------- */
  // ピストン付きの容器。v：0〜1 の高さ。返り値は気体が入る範囲
  function cylinder(g, x, y, w, h, v, o = {}) {
    const top = y + (h - 16) * (1 - v), H = y + h - top - 4;
    g.fillStyle = C.dark ? 'rgba(255,255,255,.035)' : 'rgba(255,255,255,.4)'; rr(x, y, w, h, 14); g.fill();
    if (o.heat) { const c = g.createLinearGradient(0, y + h, 0, top); c.addColorStop(0, o.heat); c.addColorStop(1, 'rgba(0,0,0,0)'); g.fillStyle = c; rr(x + 3, top, w - 6, H, 10); g.fill(); }
    if (o.fixed) { g.fillStyle = C.metal; rr(x - 3, y + (h - 16) * (1 - v) - 10, w + 6, 10, 4); g.fill(); } else {
      g.fillStyle = C.metal; rr(x + 3, top - 14, w - 6, 14, 4); g.fill(); g.globalAlpha = 0.75; g.fillRect(x + w / 2 - 5, Math.min(top - 14, y - 26), 10, Math.max(0, top - 14 - Math.min(top - 14, y - 26))); rr(x + w / 2 - 26, y - 34, 52, 9, 4); g.fill(); g.globalAlpha = 1;
      const f = o.force || 0; if (f > 0) { const n = clamp(f, 0.12, 1.6); arrow(x + w / 2 - 44, y - 34 - 0, x + w / 2 - 44, y - 34 + 22 + 34 * Math.min(1, n), C.orange, 2 + 3 * Math.min(1.2, n)); arrow(x + w / 2 + 44, y - 34, x + w / 2 + 44, y - 34 + 22 + 34 * Math.min(1, n), C.orange, 2 + 3 * Math.min(1.2, n)); }
    }
    g.strokeStyle = C.glass; g.lineWidth = 3; g.beginPath(); g.moveTo(x, y - 4); g.lineTo(x, y + h - 12); g.arcTo(x, y + h, x + 12, y + h, 12); g.lineTo(x + w - 12, y + h); g.arcTo(x + w, y + h, x + w, y + h - 12, 12); g.lineTo(x + w, y - 4); g.stroke();
    return { x: x + 4, y: top, w: w - 8, h: H };
  }
  // 画面を「装置」と「グラフ」に分ける（横長なら左右、縦長なら上下）
  const split = (w, h, k = 0.46) => (w > 520 ? { a: [16, 56, w * k - 32, h - 96], b: [w * k + 4, 20, w * (1 - k) - 16, Math.min(h - 40, w * 0.62)] } : { a: [14, 46, w * 0.42 - 20, h - 62], b: [w * 0.42 + 4, 6, w * 0.58 - 10, h - 14] });
  const heat = (T) => { const k = clamp((T - 290) / 320, -0.6, 1); return k > 0 ? `rgba(255,110,40,${(0.32 * k).toFixed(3)})` : `rgba(60,140,255,${(-0.4 * k).toFixed(3)})`; };
  const line = (k, v) => `<div class="g-r"><span>${k}</span><b>${v}</b></div>`;

  /* ---------- 場面 ---------- */
  const SC = {};
  // 1. ボイル・シャルルの法則
  SC.law = {
    ja: '気体の法則', en: 'ボイル・シャルルの法則と状態方程式', st: { m: 'boyle', n: 1, P: 1, V: 24.9, T: 300 }, sw: new Swarm(), a: {},
    ctl: [{ seg: 'm', o: [['boyle', 'T 一定'], ['charles', 'P 一定'], ['iso', 'V 一定']] },
      { k: 'V', label: '体積 V', note: 'ピストンを押す・引く', min: 8, max: 60, step: 0.5, fmt: (v) => `${v.toFixed(1)} L`, if: (s) => s.m === 'boyle' }, { k: 'V', label: '体積 V', min: 8, max: 60, step: 0.5, fmt: (v) => `${v.toFixed(1)} L`, if: (s) => s.m === 'iso' },
      { k: 'P', label: '圧力 P', note: 'ピストンにかける力', min: 0.5, max: 3, step: 0.05, fmt: (v) => `${v.toFixed(2)}×10<sup>5</sup> Pa`, if: (s) => s.m === 'charles' },
      { k: 'T', label: '温度 T', note: '加熱する・冷やす', min: 150, max: 600, step: 1, fmt: (v) => `${v} K（${cel(v)}）` }, { k: 'n', label: '物質量 n', note: '気体を加える・抜く', min: 0.2, max: 2, step: 0.05, fmt: (v) => `${v.toFixed(2)} mol` }, { out: 'gOut' }],
    read(s) {
      if (s.m === 'charles') s.V = s.n * R * s.T / s.P; else s.P = s.n * R * s.T / s.V;
      const law = { boyle: ['ボイルの法則', 'PV', s.P * s.V * 1e5, '温度と物質量が同じなら、P と V の積は一定です。体積を半分にすると、壁にぶつかる回数が 2 倍になり、圧力も 2 倍になります。'], charles: ['シャルルの法則', 'V/T', s.V / s.T, '圧力と物質量が同じなら、V は絶対温度 T に比例します。分子が速くなった分だけ、ピストンが押し上げられます。'], iso: ['圧力と温度の比例', 'P/T', s.P * 1e5 / s.T, '体積と物質量が同じなら、P は絶対温度 T に比例します。分子が速くなり、壁に強く、多くぶつかります。'] }[s.m];
      return `<b>${law[0]}</b><p>${law[3]}</p>${line(`${law[1]} の値`, sig(law[2]))}${line('PV/(nT)', '8.31×10<sup>3</sup>')}`;
    },
    val: (s) => `P = ${sig(s.P * 1e5)} Pa　V = ${s.V.toFixed(1)} L　T = ${s.T} K`,
    draw(g, w, h, dt) {
      const s = this.st, a = this.a, { a: A, b: B } = split(w, h); ease(a, 'V', s.V, dt, 9); ease(a, 'T', s.T, dt); ease(a, 'P', s.P, dt);
      const [x, y, W, H] = A, r = cylinder(g, x + 8, y + 10, Math.min(W - 16, 260), H - 10, clamp(a.V / 64, 0.06, 1), { heat: heat(a.T), force: s.m === 'iso' ? 0 : a.P / 3, fixed: s.m === 'iso' });
      this.sw.set(s.n * 55).step(dt, r.w, r.h, 62 * Math.sqrt(a.T / 100)).draw(r.x, r.y, r.w, r.h, w > 520 ? 4 : 2.8, C.blue);
      const G = { boyle: { x: [0, 64], y: [0, 5], xl: 'V〔L〕', yl: 'P〔10⁵ Pa〕' }, charles: { x: [0, 620], y: [0, 64], xl: 'T〔K〕', yl: 'V〔L〕' }, iso: { x: [0, 620], y: [0, 5], xl: 'T〔K〕', yl: 'P〔10⁵ Pa〕' } }[s.m], q = graph(...B, G);
      if (s.m === 'boyle') { [200, 300, 450, 600].forEach((T) => { q.line((v) => s.n * R * T / v, C.gray, { from: 1, w: 1.3, a: 0.55 }); const v = Math.max(9, s.n * R * T / 4.4); text(`${T} K`, q.X(Math.min(58, v + 3)), q.Y(Math.min(4.7, s.n * R * T / (v + 1))), { s: 10, a: 'left' }); }); q.line((v) => s.n * R * s.T / v, C.blue, { from: 1, w: 3 }); q.dot(a.V, a.P, C.blue); } else {
        const f = s.m === 'charles' ? (T) => s.n * R * T / s.P : (T) => s.n * R * T / s.V; q.line(f, C.blue, { to: 150, dash: [4, 6], w: 2 }); q.line(f, C.blue, { from: 150, w: 3 }); q.dot(a.T, f(a.T), C.blue); text('0 K（−273 ℃）で 0 になる', q.X(10), q.Y(0) - 12, { s: 11, a: 'left' });
      }
    }
  };
  // 2. 混合気体と分圧、燃焼
  const G2 = { H2: ['H₂', 2, '#ff6b5e'], O2: ['O₂', 32, '#3f9bff'], N2: ['N₂', 28, '#8e8e93'], CH4: ['CH₄', 16, '#30b85a'], CO: ['CO', 28, '#b070ff'], He: ['He', 4, '#ffb340'], CO2: ['CO₂', 44, '#c08a4a'], H2O: ['H₂O', 18, '#6cc9ff'] };
  const FUEL = { H2: [0.5, 0, 1, '2H₂ ＋ O₂ → 2H₂O'], CH4: [2, 1, 2, 'CH₄ ＋ 2O₂ → CO₂ ＋ 2H₂O'], CO: [0.5, 1, 0, '2CO ＋ O₂ → 2CO₂'] };
  SC.mix = {
    ja: '混合気体と分圧', en: 'コックで仕切った 2 つの容器', st: { A: 'H2', B: 'O2', PA: 1, VA: 3, PB: 1.5, VB: 2, T: 300, open: false, burn: false }, sA: new Swarm(), sB: new Swarm(), a: { k: 0, f: 0 },
    ctl: [{ h: '左の容器' }, { chips: 'A', o: [['H2', 'H₂'], ['CH4', 'CH₄'], ['CO', 'CO'], ['He', 'He'], ['N2', 'N₂']] }, { k: 'PA', label: '圧力', min: 0.2, max: 3, step: 0.1, fmt: (v) => `${v.toFixed(1)}×10<sup>5</sup> Pa` }, { k: 'VA', label: '体積', min: 1, max: 5, step: 0.5, fmt: (v) => `${v.toFixed(1)} L` },
      { h: '右の容器' }, { chips: 'B', o: [['O2', 'O₂'], ['N2', 'N₂'], ['He', 'He'], ['CO2', 'CO₂']] }, { k: 'PB', label: '圧力', min: 0.2, max: 3, step: 0.1, fmt: (v) => `${v.toFixed(1)}×10<sup>5</sup> Pa` }, { k: 'VB', label: '体積', min: 1, max: 5, step: 0.5, fmt: (v) => `${v.toFixed(1)} L` },
      { h: '操作' }, { k: 'T', label: '温度', note: '両方の容器とも同じ', min: 280, max: 400, step: 1, fmt: (v) => `${v} K（${cel(v)}）` },
      { btn: (s) => (s.open ? 'はじめに戻す' : 'コックを開く'), icon: 'i-swap', on: (s) => { s.open = !s.open; s.burn = false; build(); } },
      { btn: '点火して燃やす', icon: 'i-flame', if: (s) => s.open && !s.burn && FUEL[s.A] && s.B === 'O2', on: (s) => { s.burn = true; SC.mix.a.f = 1; build(); } }, { out: 'gOut' }],
    calc(s) {
      const nA = s.PA * s.VA / R / s.T, nB = s.PB * s.VB / R / s.T, V = s.VA + s.VB, n = {}; n[s.A] = nA; n[s.B] = (n[s.B] || 0) + nB; let liq = 0;
      if (s.burn) { const [o, c, a] = FUEL[s.A], x = Math.min(nA, nB / o); n[s.A] = nA - x; n.O2 = nB - o * x; if (c) n.CO2 = c * x; if (a) { const all = a * x, mx = psat(s.T) * V / R / s.T; n.H2O = Math.min(all, mx); liq = all - n.H2O; } }
      return { n, V, liq, all: (n.H2O || 0) + liq };
    },
    read(s) {
      const c = this.calc(s), P = (n) => n * R * s.T / c.V, tot = Object.values(c.n).reduce((a, b) => a + b, 0);
      if (!s.open) return `<b>コックを閉じた状態</b><p>コックを開くと、それぞれの気体が両方の容器に広がります。混ざる前後で、それぞれの気体の物質量は変わりません。</p>${line(`${G2[s.A][0]} の物質量`, `${sig(c.n[s.A] - (s.A === s.B ? s.PB * s.VB / R / s.T : 0))} mol`)}${line(`${G2[s.B][0]} の物質量`, `${sig(s.PB * s.VB / R / s.T)} mol`)}`;
      const rows = Object.entries(c.n).filter(([, n]) => n > 1e-6).map(([k, n]) => line(`${G2[k][0]} の分圧`, `${sig(P(n) * 1e5)} Pa`)).join('');
      const w = s.burn && c.all > 0 ? (c.liq > 1e-6 ? `<p>生じた水がすべて気体だとすると ${sig(P(c.all) * 1e5)} Pa になり、${cel(s.T)} の飽和蒸気圧 ${sig(psat(s.T) * 1e5)} Pa を超えます。したがって<b>一部は液体</b>になり、水蒸気の分圧は飽和蒸気圧に等しくなります。</p>` : `<p>生じた水がすべて気体だとすると ${sig(P(c.all) * 1e5)} Pa で、飽和蒸気圧 ${sig(psat(s.T) * 1e5)} Pa より小さいので、<b>すべて気体</b>です。</p>`) : '';
      return `<b>${s.burn ? '燃焼後' : '混合後'}</b>${s.burn ? `<p>${FUEL[s.A][3]}</p>` : '<p>分圧は、その気体だけが容器全体を占めたときの圧力です。体積が広がった分だけ、もとの圧力より下がります。</p>'}${w}${rows}${line('全圧', `${sig(P(tot) * 1e5)} Pa`)}${c.liq > 1e-6 ? line('液体の水', `${sig(c.liq)} mol`) : ''}`;
    },
    val(s) { const c = this.calc(s); return s.open ? `全圧 ${sig(Object.values(c.n).reduce((a, b) => a + b, 0) * R * s.T / c.V * 1e5)} Pa　体積 ${c.V.toFixed(1)} L` : `${G2[s.A][0]} ${s.PA.toFixed(1)}×10<sup>5</sup> Pa・${s.VA} L　${G2[s.B][0]} ${s.PB.toFixed(1)}×10<sup>5</sup> Pa・${s.VB} L`; },
    draw(g, w, h, dt, t) {
      const s = this.st, a = this.a, c = this.calc(s); ease(a, 'VA', s.VA, dt); ease(a, 'VB', s.VB, dt); a.k = clamp(a.k + (s.open ? dt * 0.6 : -dt * 3), 0, 1); a.f = Math.max(0, a.f - dt * 0.8);
      const gh = clamp(h * 0.34, 74, 190), H = h - gh - 26, u = Math.min((w - 110) / 10, (H - 40) / 5.6), cy = 16 + H / 2, wA = u * a.VA, wB = u * a.VB, hh = Math.min(H - 30, u * 4.6), x0 = (w - wA - wB - 54) / 2, xB = x0 + wA + 54, y0 = cy - hh / 2;
      const cell = (x, W) => { g.fillStyle = C.dark ? 'rgba(255,255,255,.04)' : 'rgba(255,255,255,.45)'; rr(x, y0, W, hh, 22); g.fill(); g.strokeStyle = C.glass; g.lineWidth = 3; g.stroke(); };
      cell(x0, wA); cell(xB, wB);
      g.fillStyle = C.dark ? 'rgba(255,255,255,.06)' : 'rgba(255,255,255,.6)'; g.fillRect(x0 + wA - 1, cy - 9, 56, 18); g.strokeStyle = C.glass; g.lineWidth = 3; g.beginPath(); g.moveTo(x0 + wA, cy - 10); g.lineTo(xB, cy - 10); g.moveTo(x0 + wA, cy + 10); g.lineTo(xB, cy + 10); g.stroke();
      const mx = x0 + wA + 27; g.save(); g.translate(mx, cy); ball(0, 0, 14, C.metal); g.rotate(s.open ? 0 : Math.PI / 2); g.fillStyle = s.open ? C.green : C.red; rr(-13, -4, 26, 8, 4); g.fill(); g.restore();
      // 粒子は「左」「右」どちらかの箱にいる。開くと体積に比例して分かれる
      const K = 24 * 9, list = Object.entries(c.n).filter(([, n]) => n > 1e-6), sp = 58 * Math.sqrt(s.T / 100), sw = (this.sw ||= {}), big = w > 520 ? 4.6 : 3.2;
      Object.keys(sw).forEach((k) => { if (!c.n[k]) delete sw[k]; });
      list.forEach(([k, n]) => {
        const q = (sw[k] ||= new Swarm()); q.set(n * K, () => ({ r: Math.random(), d: Math.random() })); const home = (p) => { if (!s.open && k === s.A && k !== s.B) return 0; if (!s.open && k === s.B && k !== s.A) return 1; const side = k === s.A && !s.burn ? 0 : k === s.B && !s.burn ? 1 : null, f = a.VA / (a.VA + a.VB), goal = p.r < f ? 0 : 1; return side == null || a.k > 0.15 + p.d * 0.8 ? goal : side; };
        q.step(dt, wA + 60, hh, sp / Math.sqrt(G2[k][1] / 14)); q.p.forEach((p) => { const b = home(p); ball((b ? xB : x0) + 8 + p.x * ((b ? wB : wA) - 16), y0 + 8 + p.y * (hh - 16), big * (G2[k][1] > 10 ? 1 : 0.75), G2[k][2]); });
      });
      if (c.liq > 1e-6) { [[x0, wA], [xB, wB]].forEach(([x, W]) => { g.fillStyle = C.water; rr(x + 3, y0 + hh - 12, W - 6, 9, 5); g.fill(); for (let i = 0; i < 4; i++) ball(x + W * (0.2 + 0.2 * i), y0 + 14 + ((i * 53) % Math.max(30, hh - 50)), 3.2, '#6cc9ff', 0.8); }); }
      if (a.f > 0) { const q = g.createRadialGradient(w / 2, cy, 10, w / 2, cy, w * 0.5); q.addColorStop(0, `rgba(255,200,80,${a.f})`); q.addColorStop(0.5, `rgba(255,110,30,${a.f * 0.55})`); q.addColorStop(1, 'rgba(255,90,20,0)'); g.fillStyle = q; g.fillRect(0, 0, w, H + 30); }
      text(`${s.VA.toFixed(1)} L`, x0 + wA / 2, y0 - 11, { s: 13, w: 600 }); text(`${s.VB.toFixed(1)} L`, xB + wB / 2, y0 - 11, { s: 13, w: 600 });
      // 分圧の積み重ね
      const by = h - gh, bw = Math.min(w - 40, 560), bx = (w - bw) / 2; g.fillStyle = C.card; rr(bx, by, bw, gh - 8, 20); g.fill();
      const P = s.open ? list.map(([k, n]) => [k, n * R * s.T / c.V]) : null, mxP = Math.max(s.PA, s.PB, 0.1) * 1.08;
      const bar = (y, L, lab) => { text(lab, bx + 16, y + 9, { a: 'left', s: 12, w: 600 }); let x = bx + 74; const W = bw - 90; g.save(); rr(x, y, W, 18, 9); g.clip(); g.fillStyle = C.fill3; g.fillRect(x, y, W, 18); L.forEach(([k, p]) => { g.fillStyle = G2[k][2]; g.fillRect(x, y, W * p / mxP, 18); if (W * p / mxP > 54) text(`${G2[k][0]} ${p.toFixed(2)}`, x + W * p / mxP / 2, y + 9.5, { s: 11, c: '#fff', w: 700 }); x += W * p / mxP; }); g.restore(); };
      const st = (gh - 8) / 3.1; if (P) { bar(by + st * 0.55, P, '全圧'); let x = bx + 16; const y = by + st * 1.75; P.forEach(([k, p]) => { ball(x + 6, y, 5, G2[k][2]); text(`${G2[k][0]}　${p.toFixed(2)}`, x + 17, y, { a: 'left', s: 13, w: 600, c: C.label }); x += Math.max(98, bw / 5); }); text('分圧〔10⁵ Pa〕', bx + 16, by + st * 2.6, { a: 'left', s: 11 }); } else { bar(by + st * 0.5, [[s.A, s.PA]], '左'); bar(by + st * 1.45, [[s.B, s.PB]], '右'); text('圧力〔10⁵ Pa〕', bx + 16, by + st * 2.65, { a: 'left', s: 11 }); }
    }
  };
  // 3. 蒸気圧と液化
  SC.vapor = {
    ja: '蒸気圧と液化', en: '気体か、一部が液体かを判定する', st: { m: 'V', s: 'water', n: 0.04, N: 0.05, V: 10, P: 1, T: 350 }, a: {}, sv: new Swarm(), sn: new Swarm(),
    ctl: [{ seg: 'm', o: [['V', '体積一定'], ['P', '圧力一定'], ['T', '温度一定で圧縮']] }, { chips: 's', o: [['water', '水'], ['eth', 'エタノール'], ['ether', 'エーテル']] },
      { k: 'T', label: '温度 T', note: '冷やしていくと、どこで液体が現れるか', min: 274, max: 400, step: 1, fmt: (v) => `${v} K（${cel(v)}）` }, { k: 'V', label: '体積 V', min: 2, max: 25, step: 0.1, fmt: (v) => `${v.toFixed(1)} L`, if: (s) => s.m !== 'P' }, { k: 'P', label: '全圧 P', min: 0.3, max: 2, step: 0.01, fmt: (v) => `${v.toFixed(2)}×10<sup>5</sup> Pa`, if: (s) => s.m === 'P' },
      { k: 'n', label: '液化しうる物質', min: 0.005, max: 0.2, step: 0.005, fmt: (v) => `${v.toFixed(3)} mol` }, { k: 'N', label: '窒素（液化しない）', min: 0, max: 0.2, step: 0.01, fmt: (v) => `${v.toFixed(2)} mol` }, { out: 'gOut' }],
    calc(s, T = s.T, V0 = s.V) {
      const ps = psat(T, s.s); let V = V0, hyp, p, nv;
      if (s.m === 'P') { hyp = s.P * s.n / (s.n + s.N); if (hyp <= ps) { p = hyp; nv = s.n; V = (s.n + s.N) * R * T / s.P; } else { p = ps; V = s.N ? s.N * R * T / (s.P - ps) : 0; nv = s.N ? ps * V / R / T : 0; } } else { hyp = s.n * R * T / V; p = Math.min(hyp, ps); nv = p * V / R / T; }
      return { ps, hyp, p, nv, liq: Math.max(0, s.n - nv), V, pN: V > 0 ? s.N * R * T / V : 0, gas: hyp <= ps };
    },
    read(s) {
      const c = this.calc(s), nm = SUB[s.s][0], tot = s.m === 'P' ? s.P : c.p + c.pN;
      const none = s.m === 'P' && c.V === 0;
      return `<b>${c.gas ? 'すべて気体' : none ? 'すべて液体' : '気体と液体が共存'}</b><p>${nm}がすべて気体だと仮定すると、分圧は ${sig(c.hyp * 1e5)} Pa。${cel(s.T)} の飽和蒸気圧 ${sig(c.ps * 1e5)} Pa ${c.gas ? '以下なので、仮定は正しく、すべて気体です。' : `を超えるので、仮定は誤りです。${none ? '全圧が飽和蒸気圧より大きく、ほかの気体もないので、気体の部分がなくなります。' : '分圧は飽和蒸気圧に等しくなり、残りは液体です。'}`}</p>${line(`${nm}の分圧`, none ? '—' : `${sig(c.p * 1e5)} Pa`)}${s.N ? line('窒素の分圧', `${sig((s.m === 'P' ? s.P - c.p : c.pN) * 1e5)} Pa`) : ''}${line('全圧', `${sig(tot * 1e5)} Pa`)}${line('液体の量', c.liq > 1e-7 ? `${sig(c.liq)} mol` : 'なし')}${s.m === 'P' ? line('気体の体積', `${sig(c.V)} L`) : ''}`;
    },
    val(s) { const c = this.calc(s); return `分圧 ${sig(c.p * 1e5)} Pa　飽和蒸気圧 ${sig(c.ps * 1e5)} Pa`; },
    draw(g, w, h, dt, t) {
      const s = this.st, a = this.a, c = this.calc(s), { a: A, b: B } = split(w, h), [x, y, W, H] = A, col = SUB[s.s][2]; ease(a, 'V', c.V, dt, 8); ease(a, 'l', c.liq, dt, 5);
      const mx = s.m === 'P' ? 22 : 27, r = cylinder(g, x + 8, y + 10, Math.min(W - 16, 260), H - 10, clamp(a.V / mx, 0.05, 1), { heat: heat(s.T), fixed: s.m === 'V', force: s.m === 'P' ? s.P / 3 : s.m === 'T' ? (c.p + c.pN) / 3 : 0 });
      const lh = Math.min(r.h - 4, a.l > 1e-5 ? 7 + a.l * 260 : 0), gh = Math.max(4, r.h - lh);
      if (lh > 0) { g.fillStyle = col; g.globalAlpha = 0.5; g.beginPath(); g.moveTo(r.x, r.y + r.h); for (let i = 0; i <= 20; i++) g.lineTo(r.x + r.w * i / 20, r.y + r.h - lh + Math.sin(i * 0.9 + t * 2) * 1.2); g.lineTo(r.x + r.w, r.y + r.h); g.fill(); g.globalAlpha = 1; for (let i = 0; i < 7; i++) if (gh > 40) ball(i % 2 ? r.x + 5 : r.x + r.w - 5, r.y + 12 + (i * 37 + t * 6) % (gh - 24), 2.6 + (i % 3), col, 0.55); }
      const sp = 58 * Math.sqrt(s.T / 100), k = w > 520 ? 4.4 : 3; this.sn.set(s.N * 500).step(dt, r.w, gh, sp).draw(r.x, r.y, r.w, gh, k, C.gray); this.sv.set(c.nv * 500).step(dt, r.w, gh, sp).draw(r.x, r.y, r.w, gh, k, col);
      if (s.m === 'T') {
        const q = graph(...B, { x: [0, 26], y: [0, Math.max(0.2, c.ps * 1.9)], xl: 'V〔L〕', yl: '分圧〔10⁵ Pa〕' }), Vc = s.n * R * s.T / c.ps;
        q.line((v) => s.n * R * s.T / v, C.gray, { from: 0.5, dash: [5, 5], w: 1.8 }); q.line((v) => Math.min(c.ps, s.n * R * s.T / v), col, { from: 0.5, w: 3.2 }); q.dot(s.V, c.p, col); text('飽和蒸気圧で一定（液体と共存）', q.l + 8, q.Y(c.ps) - 12, { s: 11, a: 'left', halo: 1 }); if (Vc < 24 && Vc > 1) { g.setLineDash([3, 4]); g.strokeStyle = C.label3; g.lineWidth = 1.5; g.beginPath(); g.moveTo(q.X(Vc), q.Y(c.ps)); g.lineTo(q.X(Vc), q.b); g.stroke(); g.setLineDash([]); text('液化が始まる', q.X(Vc) + 4, q.b - 10, { s: 11, a: 'left', halo: 1 }); } return;
      }
      const top = s.m === 'P' ? Math.max(0.5, s.P * 1.15) : Math.max(0.3, s.n * R * 400 / s.V * 1.5), q = graph(...B, { x: [270, 402], y: [0, top], xl: 'T〔K〕', yl: '分圧〔10⁵ Pa〕' }), f = (T) => this.calc(s, T);
      q.line((T) => psat(T, s.s), C.orange, { w: 2.2 }); q.line((T) => f(T).hyp, C.gray, { dash: [5, 5], w: 1.8 }); q.line((T) => f(T).p, col, { w: 3.4 }); q.dot(s.T, c.p, col);
      let Tc = 270; while (Tc < 400 && f(Tc).hyp > f(Tc).ps) Tc += 0.5;
      if (Tc > 274 && Tc < 398) { g.setLineDash([3, 4]); g.strokeStyle = C.label3; g.lineWidth = 1.5; g.beginPath(); g.moveTo(q.X(Tc), q.Y(f(Tc).p)); g.lineTo(q.X(Tc), q.b); g.stroke(); g.setLineDash([]); text(`${Tc.toFixed(0)} K で液化が始まる`, q.X(Tc) + (Tc < 340 ? 5 : -5), q.b - 10, { s: 11, a: Tc < 340 ? 'left' : 'right', halo: 1 }); }
      [['飽和蒸気圧', C.orange], ['すべて気体と仮定した分圧', C.gray], ['実際の分圧', col]].forEach(([n, k1], i) => { ball(q.l + 12, q.t + 10 + i * 16, 4, k1); text(n, q.l + 21, q.t + 10 + i * 16, { s: 11, a: 'left', halo: 1 }); });
    }
  };
  // 4. 実在気体（ファンデルワールスの状態方程式）。a：10⁵ Pa·L²/mol²、b：L/mol
  const VDW = { H2: ['H₂', 0.2476, 0.02661, '#ff6b5e'], N2: ['N₂', 1.37, 0.0387, '#8e8e93'], CH4: ['CH₄', 2.303, 0.0431, '#30b85a'], CO2: ['CO₂', 3.658, 0.0429, '#c08a4a'], NH3: ['NH₃', 4.225, 0.0371, '#3f9bff'] };
  // Z³ − (1+B)Z² + AZ − AB = 0 の実数解のうち、安定な（フガシティーの小さい）ほう
  function Zof(P, T, a, b) {
    const A = a * P / (R * T) ** 2, B = b * P / R / T; if (P < 1e-6) return 1;
    const f = (z) => ((z - 1 - B) * z + A) * z - A * B, roots = []; let z0 = B + 1e-9, f0 = f(z0); const M = 3 + B * 2, N = 260;
    for (let i = 1; i <= N; i++) { const z1 = B + (M - B) * (i / N) ** 2 + 1e-9, f1 = f(z1); if (f0 * f1 <= 0) { let l = z0, r = z1; for (let k = 0; k < 40; k++) { const m = (l + r) / 2; if (f(l) * f(m) <= 0) r = m; else l = m; } roots.push((l + r) / 2); } z0 = z1; f0 = f1; }
    if (!roots.length) return 1; const G = (z) => z - 1 - Math.log(Math.max(1e-12, z - B)) - A / z; return roots.reduce((x, y) => (G(y) < G(x) ? y : x));
  }
  SC.real = {
    ja: '理想気体と実在気体', en: '分子の大きさと分子間力の影響', st: { s: 'CO2', T: 350, P: 100, vol: true, att: true }, a: {}, sw: new Swarm(), memo: {},
    ctl: [{ chips: 's', o: Object.entries(VDW).map(([k, x]) => [k, x[0]]) }, { k: 'P', label: '圧力 P', min: 1, max: 1000, step: 1, fmt: (v) => `${sig(v * 1e5)} Pa` }, { k: 'T', label: '温度 T', min: 250, max: 800, step: 5, fmt: (v) => `${v} K` },
      { h: '理想気体からのずれの原因' }, { tog: 'vol', label: '分子自身の体積' }, { tog: 'att', label: '分子間力' }, { out: 'gOut' }],
    ab(s, k = s.s) { return [s.att ? VDW[k][1] : 0, s.vol ? VDW[k][2] : 0]; },
    read(s) {
      const Z = Zof(s.P, s.T, ...this.ab(s)), V = Z * R * s.T / s.P;
      const why = !s.vol && !s.att ? '分子の体積も分子間力もないと考えた、理想気体です。どんな温度・圧力でも PV/(nRT) = 1 になります。' : Z < 0.98 ? '分子間力で引き合う影響が大きく、理想気体より体積が小さくなっています。' : Z > 1.02 ? '分子自身の体積の影響が大きく、理想気体より体積が大きくなっています。' : '理想気体とほとんど同じふるまいです。';
      return `<b>PV/(nRT) = ${Z.toFixed(3)}</b><p>${why}</p>${line('1 mol の体積', `${sig(V)} L`)}${line('理想気体なら', `${sig(R * s.T / s.P)} L`)}<p>高温では分子の運動が激しくて分子間力の影響が小さく、低圧では分子どうしが離れていて両方の影響が小さいので、理想気体に近づきます。</p>`;
    },
    val(s) { return `PV/(nRT) = ${Zof(s.P, s.T, ...this.ab(s)).toFixed(3)}`; },
    curve(s, k) { const key = [k, s.T, s.vol, s.att].join(); if (!this.memo[key]) { if (Object.keys(this.memo).length > 60) this.memo = {}; this.memo[key] = Array.from({ length: 101 }, (_, i) => [i * 10, Zof(i * 10, s.T, ...this.ab(s, k))]); } return this.memo[key]; },
    draw(g, w, h, dt) {
      const s = this.st, { a: A, b: B } = split(w, h, 0.4), [x, y, W, H] = A, Z = Zof(s.P, s.T, ...this.ab(s)), V = Z * R * s.T / s.P, v = ease(this.a, 'v', clamp(0.2 + 0.3 * Math.log10(V / 0.03), 0.16, 1), dt), r = cylinder(g, x + 8, y + 10, Math.min(W - 16, 230), H - 10, v, { heat: heat(s.T), force: s.P / 700 });
      const D = s.vol ? { H2: 5, N2: 6.4, CH4: 7, CO2: 7.2, NH3: 6.2 }[s.s] * (w > 520 ? 1 : 0.7) : 2; this.sw.set(44).step(dt, r.w, r.h, 34 * Math.sqrt(s.T / 100));
      const P = this.sw.p.map((p) => [r.x + D + p.x * (r.w - 2 * D), r.y + D + p.y * Math.max(0, r.h - 2 * D)]);
      if (s.att) { const lim = 40, str = VDW[s.s][1] / 4.2 * clamp(350 / s.T, 0.3, 1.4); g.lineWidth = 2; for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) { const d = Math.hypot(P[i][0] - P[j][0], P[i][1] - P[j][1]); if (d < lim) { g.strokeStyle = C.orange; g.globalAlpha = (1 - d / lim) * 0.85 * str; g.beginPath(); g.moveTo(...P[i]); g.lineTo(...P[j]); g.stroke(); } } g.globalAlpha = 1; }
      P.forEach((p) => ball(p[0], p[1], D, VDW[s.s][3]));
      const q = graph(...B, { x: [0, 1000], y: [0, 2.6], xl: 'P〔10⁵ Pa〕', yl: 'PV/(nRT)' }); q.line(() => 1, C.label2, { dash: [6, 6], w: 1.8 }); text('理想気体', q.r - 4, q.Y(1) + 12, { s: 11, a: 'right', halo: 1 });
      Object.keys(VDW).forEach((k) => { if (k !== s.s) q.line(this.curve(s, k), VDW[k][3], { w: 1.6, a: 0.45 }); }); q.line(this.curve(s, s.s), VDW[s.s][3], { w: 3.4 }); q.dot(s.P, Z, VDW[s.s][3]);
      Object.entries(VDW).forEach(([k, x1], i) => { ball(q.l + 12, q.t + 10 + i * 16, 4, x1[3], k === s.s ? 1 : 0.5); text(x1[0], q.l + 21, q.t + 10 + i * 16, { s: 11, a: 'left', w: k === s.s ? 700 : 500 }); });
    }
  };
  // 5. 分子の速さの分布
  SC.speed = {
    ja: '分子の速さの分布', en: 'マクスウェル分布', st: { s: 'N2', T: 600, c: 1000 }, a: {}, sw: new Swarm(),
    ctl: [{ chips: 's', o: [['He', 'He'], ['CH4', 'CH₄'], ['N2', 'N₂'], ['O2', 'O₂'], ['CO2', 'CO₂']] }, { k: 'T', label: '温度 T', note: '300 K の分布と比べます', min: 200, max: 1200, step: 10, fmt: (v) => `${v} K` }, { k: 'c', label: '反応に必要な速さ', note: 'これより速い分子だけが反応できると考える', min: 200, max: 2500, step: 50, fmt: (v) => `${v} m/s` }, { out: 'gOut' }],
    f(v, T, M) { const a = M / 1000 / (2 * 8.314 * T); return 4 * Math.PI * (a / Math.PI) ** 1.5 * v * v * Math.exp(-a * v * v); },
    over(T, M, c) { let s = 0; for (let v = c; v < c + 9000; v += 10) s += this.f(v + 5, T, M) * 10; return s; },
    read(s) { const M = G2[s.s][1], m = (T) => Math.sqrt(3 * 8.314 * T / (M / 1000)), a = this.over(s.T, M, s.c), b = this.over(300, M, s.c), p = (x) => (x < 1e-4 ? sig(x * 100) : (x * 100).toFixed(x < 0.01 ? 2 : 1)); return `<b>二乗平均速度 ${Math.round(m(s.T))} m/s</b><p>温度が高いほど、また分子量が小さいほど、分布は速い側へ広がります。平均の運動エネルギーは絶対温度だけで決まり、気体の種類によりません。</p>${line('300 K のとき', `${Math.round(m(300))} m/s`)}${line(`${s.c} m/s を超える分子（${s.T} K）`, `${p(a)}%`)}${line(`${s.c} m/s を超える分子（300 K）`, `${p(b)}%`)}<p>温度を少し上げただけで反応が速くなるのは、衝突の回数が増えるからではなく、エネルギーの大きい分子の割合が急に増えるからです。</p>`; },
    val(s) { return `${G2[s.s][0]}　T = ${s.T} K`; },
    draw(g, w, h, dt) {
      const s = this.st, M = G2[s.s][1], gh = clamp(h * 0.56, 130, 400), H = h - gh - 28, xm = M < 10 ? 5000 : 2600, bx = 16, bw = w - 32; ease(this.a, 'T', s.T, dt);
      g.fillStyle = C.dark ? 'rgba(255,255,255,.04)' : 'rgba(255,255,255,.45)'; rr(bx, 8, bw, H, 18); g.fill(); g.strokeStyle = C.glass; g.lineWidth = 2.5; g.stroke();
      // 粒ごとの速さを、分布に従って割り当てる（3 方向の正規分布の合成）
      const nm = () => Math.sqrt(-2 * Math.log(Math.random() || 1e-9)) * Math.cos(6.283 * Math.random()), u = Math.sqrt(8.314 * this.a.T / (M / 1000));
      this.sw.set(w > 520 ? 130 : 60, () => ({ z: Math.hypot(nm(), nm(), nm()), k: 1 })); this.sw.step(dt, bw, H, (q) => q.z * u * 0.13).draw(bx + 2, 10, bw - 4, H - 4, w > 520 ? 4.6 : 3.4, (q) => (q.z * u > s.c ? C.red : C.blue));
      const q = graph(16, h - gh - 8, w - 32, gh, { x: [0, xm], y: [0, 1.12 * this.f(Math.sqrt(2 * 8.314 * Math.min(300, s.T) / (M / 1000)), Math.min(300, s.T), M) * 1000], xl: '分子の速さ〔m/s〕', yl: '分子の割合（相対値）' });
      const cur1 = (T) => (v) => this.f(v, T, M) * 1000; q.line(cur1(300), C.gray, { w: 2, dash: [5, 5] }); const from = clamp(s.c, 0, xm); q.line(cur1(this.a.T), 'rgba(0,0,0,0)', { from, fill: C.red + '55' }); q.line(cur1(this.a.T), C.blue, { w: 3.2 });
      g.strokeStyle = C.red; g.lineWidth = 2; g.setLineDash([4, 4]); g.beginPath(); g.moveTo(q.X(from), q.t); g.lineTo(q.X(from), q.b); g.stroke(); g.setLineDash([]);
      [[`${s.T} K`, C.blue], ['300 K', C.gray], ['反応できる分子', C.red]].forEach(([n, c1], i) => { ball(q.r - 104, q.t + 10 + i * 17, 4.5, c1); text(n, q.r - 94, q.t + 10 + i * 17, { s: 12, a: 'left' }); });
    }
  };
  // 6. ヘンリーの法則。1.013×10⁵ Pa で水 1 L に溶ける体積（標準状態に換算した mL）
  const SOL = { O2: [[0, 49], [20, 31], [40, 23], [60, 19]], N2: [[0, 24], [20, 16], [40, 12], [60, 10]], H2: [[0, 21], [20, 18], [40, 16], [60, 16]], CO2: [[0, 1710], [20, 880], [40, 530], [60, 360]] };
  SC.henry = {
    ja: '気体の溶解度', en: 'ヘンリーの法則', st: { s: 'O2', P: 1, t: 20, L: 1 }, a: {}, sg: new Swarm(), sl: new Swarm(),
    ctl: [{ chips: 's', o: [['O2', 'O₂'], ['N2', 'N₂'], ['H2', 'H₂'], ['CO2', 'CO₂']] }, { k: 'P', label: 'その気体の圧力', note: 'ピストンで押す', min: 0.5, max: 5, step: 0.1, fmt: (v) => `${v.toFixed(1)}×10<sup>5</sup> Pa` }, { k: 't', label: '水の温度', min: 0, max: 60, step: 1, fmt: (v) => `${v} ℃` }, { k: 'L', label: '水の量', min: 0.5, max: 3, step: 0.5, fmt: (v) => `${v.toFixed(1)} L` }, { out: 'gOut' }],
    k(s, t = s.t) { const L = SOL[s.s], i = Math.min(2, Math.floor(t / 20)), [a, x] = L[i], [b, y] = L[i + 1]; return x + (y - x) * (t - a) / (b - a); },
    read(s) { const n = this.k(s) / 22400 * s.P / 1.013 * s.L, V = n * R * (s.t + T0) / s.P, M = G2[s.s][1]; return `<b>${sig(n)} mol 溶ける</b><p>溶ける気体の<b class="in">物質量（質量）</b>は、その気体の圧力に比例します。圧力を 2 倍にすると 2 倍溶けますが、同じ圧力で測った<b class="in">体積</b>は変わりません。</p>${line('溶ける質量', `${sig(n * M)} g`)}${line('その圧力で測った体積', `${sig(V * 1000)} mL`)}${line('標準状態に換算した体積', `${sig(n * 22400)} mL`)}<p>温度が高いほど、分子の運動が激しくなって水から飛び出しやすく、溶ける量は減ります。${s.s === 'CO2' ? 'CO₂ は水と少し反応しますが、圧力があまり高くなければ、ほぼこの法則に従います。' : ''}${'NH₃ や HCl のように水によく溶ける気体には、この法則は成り立ちません。'}</p>`; },
    val(s) { return `${G2[s.s][0]}　${s.P.toFixed(1)}×10<sup>5</sup> Pa・${s.t} ℃`; },
    draw(g, w, h, dt, t) {
      const s = this.st, { a: A, b: B } = split(w, h), [x, y, W, H] = A, lh = (0.2 + 0.13 * s.L), v = ease(this.a, 'v', clamp(lh + 0.5 / Math.sqrt(s.P * 1.3), 0, 0.97), dt), Wc = Math.min(W - 16, 260), r = cylinder(g, x + 8, y + 10, Wc, H - 10, v, { heat: heat(s.t + 283), force: s.P / 4 }), wl = Math.min(r.h - 12, lh * (H - 26)), gh = r.h - wl;
      g.fillStyle = C.water; g.fillRect(r.x, r.y + gh, r.w, wl); g.strokeStyle = C.blue; g.globalAlpha = 0.6; g.lineWidth = 1.5; g.beginPath(); for (let i = 0; i <= 24; i++) g.lineTo(r.x + r.w * i / 24, r.y + gh + Math.sin(i + t * 2) * 1.3); g.stroke(); g.globalAlpha = 1;
      const c = G2[s.s][2], k = w > 520 ? 4.4 : 3, q0 = s.s === 'CO2' ? 0.05 : 1; this.sg.set(46).step(dt, r.w, gh, 95).draw(r.x, r.y, r.w, gh, k, c); this.sl.set(this.k(s) * q0 * s.P * s.L * 0.42).step(dt, r.w, wl, 22).draw(r.x, r.y + gh, r.w, wl, k, c);
      const top = this.k(s, 0) / 22400 * 5.2 / 1.013 * 1e3, q = graph(...B, { x: [0, 5.2], y: [0, top], xl: '圧力〔10⁵ Pa〕', yl: '水 1 L に溶ける量〔mmol〕' });
      [0, 20, 40, 60].forEach((T) => { const f = (p) => this.k(s, T) / 22400 * p / 1.013 * 1e3; q.line(f, C.gray, { w: 1.5, a: 0.6 }); text(`${T} ℃`, q.X(4.95), q.Y(f(4.95)) - 9, { s: 10, a: 'right', halo: 1 }); }); const f = (p) => this.k(s) / 22400 * p / 1.013 * 1e3; q.line(f, C.blue, { w: 3 }); q.dot(s.P, f(s.P), C.blue);
    }
  };
  // 7. 水上置換
  SC.over = {
    ja: '水上置換', en: '捕集した気体の分圧と水面の高さ', st: { V: 0.5, T: 300, d: 0, s: 'O2', p0: 1.013 }, a: {}, sw: new Swarm(), sv: new Swarm(),
    ctl: [{ chips: 's', o: [['O2', 'O₂'], ['H2', 'H₂'], ['N2', 'N₂']] }, { k: 'V', label: '捕集した体積', min: 0.1, max: 0.9, step: 0.01, fmt: (v) => `${v.toFixed(2)} L` }, { k: 'd', label: '水面の高さの差', note: '筒の中の水面が、外より何 cm 高いか', min: -10, max: 30, step: 1, fmt: (v) => `${v < 0 ? '−' : ''}${Math.abs(v)} cm` }, { k: 'T', label: '温度', min: 280, max: 340, step: 1, fmt: (v) => `${v} K（${cel(v)}）` }, { k: 'p0', label: '大気圧', min: 0.95, max: 1.05, step: 0.001, fmt: (v) => `${v.toFixed(3)}×10<sup>5</sup> Pa` }, { out: 'gOut' }],
    calc(s) { const h = s.d * 98.07e-5, w = psat(s.T), p = s.p0 - h - w; return { h, w, p, n: p * s.V / R / s.T }; },
    read(s) { const c = this.calc(s), M = G2[s.s][1]; return `<b>${G2[s.s][0]} は ${sig(c.n)} mol</b><p>筒の中の気体は、捕集した気体と水蒸気の混合気体です。${s.d === 0 ? '水面の高さがそろっているので、筒の中の全圧は大気圧に等しくなります。' : s.d > 0 ? '中の水面が高い分だけ、筒の中の全圧は大気圧より小さくなります。' : '中の水面が低い分だけ、筒の中の全圧は大気圧より大きくなります。'}</p>${line('大気圧', `${sig(s.p0 * 1e5, 4)} Pa`)}${line('水面の差による圧力', s.d ? `${s.d < 0 ? '＋' : '−'} ${sig(Math.abs(c.h) * 1e5)} Pa` : 'なし')}${line('水の飽和蒸気圧', `− ${sig(c.w * 1e5)} Pa`)}${line(`${G2[s.s][0]} の分圧`, `${sig(c.p * 1e5, 4)} Pa`)}${line('捕集した質量', `${sig(c.n * M)} g`)}`; },
    val(s) { return `分圧 ${sig(this.calc(s).p * 1e5)} Pa　${sig(this.calc(s).n)} mol`; },
    draw(g, w, h, dt, t) {
      const s = this.st, a = this.a, u = Math.min(w > 520 ? 1 : 0.8, w / 560), tw = Math.min(w * 0.72, 430), tx = (w - tw) / 2 - (w > 520 ? 70 * u : 0), ty = h * 0.62, tb = h - 20, cw = 118 * u, cx = tx + tw / 2 - cw / 2, ct1 = 26; ease(a, 'V', s.V, dt); ease(a, 'd', s.d, dt);
      const yo = ty + 18, lo = tb - 18, inY = clamp(yo - a.d * (h > 420 ? 4.4 : 2.4), ct1 + 30, lo - 8), topY = Math.max(ct1, inY - a.V * Math.max(60, yo - ct1 - 30));
      g.fillStyle = C.water; rr(tx + 2, yo, tw - 4, tb - yo - 2, 14); g.fill(); g.strokeStyle = C.glass; g.lineWidth = 3; g.beginPath(); g.moveTo(tx, ty); g.lineTo(tx, tb - 14); g.arcTo(tx, tb, tx + 14, tb, 14); g.lineTo(tx + tw - 14, tb); g.arcTo(tx + tw, tb, tx + tw, tb - 14, 14); g.lineTo(tx + tw, ty); g.stroke();
      g.fillStyle = C.dark ? '#10131b' : '#f4f7fc'; if (inY > yo) g.fillRect(cx, yo, cw, inY - yo); g.fillStyle = C.dark ? 'rgba(255,255,255,.05)' : 'rgba(255,255,255,.6)'; rr(cx, topY, cw, Math.max(4, inY - topY), 12); g.fill(); g.fillStyle = C.water; if (inY < yo) g.fillRect(cx, inY, cw, yo - inY);
      this.sw.set(this.calc(s).n * 2300).step(dt, cw, inY - topY, 90).draw(cx + 3, topY + 3, cw - 6, inY - topY - 5, 4 * u, G2[s.s][2]); this.sv.set(Math.max(2, this.calc(s).w * s.V * 100)).step(dt, cw, inY - topY, 100).draw(cx + 3, topY + 3, cw - 6, inY - topY - 5, 3.6 * u, '#6cc9ff');
      g.strokeStyle = C.glass; g.lineWidth = 3.5; g.beginPath(); g.moveTo(cx, lo - 4); g.lineTo(cx, topY + 14); g.arcTo(cx, topY, cx + 14, topY, 14); g.lineTo(cx + cw - 14, topY); g.arcTo(cx + cw, topY, cx + cw, topY + 14, 14); g.lineTo(cx + cw, lo - 4); g.stroke();
      if (Math.abs(a.d) > 0.5) { const X = cx - 22; g.strokeStyle = C.orange; g.lineWidth = 1.5; g.setLineDash([3, 4]); g.beginPath(); g.moveTo(X - 10, inY); g.lineTo(cx, inY); g.moveTo(X - 10, yo); g.lineTo(cx, yo); g.stroke(); g.setLineDash([]); arrow(X, yo, X, inY, C.orange, 2); text(`${Math.abs(s.d)} cm`, X - 8, (yo + inY) / 2, { a: 'right', c: C.orange, w: 700 }); }
      [0.14, 0.86].forEach((k) => arrow(tx + tw * k, ty - 34, tx + tw * k, yo - 6, C.purple, 3)); text('大気圧', tx + tw * 0.14, ty - 46, { c: C.purple, w: 700 });
      if (w > 520) { const c = this.calc(s), bx = tx + tw + 44, bh = h * 0.72, by = h * 0.14, k = bh / 1.08, bar = (x, L) => { let y = by + bh; L.forEach(([n, v, c1]) => { const H = Math.max(0, v * k); g.fillStyle = c1; g.fillRect(x, y - H, 44, H); if (H > 16) text(n, x + 22, y - H / 2, { s: 11, c: '#fff', w: 700 }); y -= H; }); }; bar(bx, [['大気圧', s.p0, C.purple]]); bar(bx + 62, [[G2[s.s][0], c.p, G2[s.s][2]], ['水蒸気', c.w, '#4aa8e8'], ['水の柱', Math.max(0, c.h), C.orange]]); text('外', bx + 22, by + bh + 15); text('筒の中', bx + 84, by + bh + 15); }
    }
  };

  /* ---------- つなぎ込み ---------- */
  const KEY = Object.keys(SC);
  function refresh() { const s = SC[cur]; const o = $('#gOut'), h = s.read(s.st); if (o) o.innerHTML = h; Lab.value(s.val(s.st)); }
  function build() {
    const s = SC[cur]; $$('#gScene button').forEach((b) => b.classList.toggle('on', b.dataset.g === cur));
    s.read(s.st); Lab.controls(box(), s.ctl, s.st, (k, big) => { const re = big && s.ctl.some((c) => c.if); if (cur === 'mix' && ['A', 'B', 'PA', 'PB', 'VA', 'VB'].includes(k) && s.st.burn) { s.st.burn = false; s.read(s.st); build(); return; } if (re) { s.read(s.st); build(); } else refresh(); });
    refresh();
  }
  function go(k) { cur = k; const s = SC[k]; if (tab) Lab.open({ sub: '気体の実験', name: s.ja, en: s.en, draw: (...a) => s.draw(...a) }); build(); }
  function onTab(on) { tab = on; if (on) go(cur); }
  function bind() {
    $('#gScene').innerHTML = KEY.map((k) => `<button type="button" data-g="${k}"><svg><use href="#${{ law: 'i-gas', mix: 'i-bubbles', vapor: 'i-drop', real: 'i-cat', speed: 'i-gauge', henry: 'i-flask', over: 'i-tube' }[k]}"/></svg>${{ law: '気体の法則', mix: '混合と分圧', vapor: '蒸気圧', real: '実在気体', speed: '速さの分布', henry: '溶解度', over: '水上置換' }[k]}</button>`).join('');
    $('#gScene').addEventListener('click', (e) => { const b = e.target.closest('[data-g]'); if (b) go(b.dataset.g); });
  }
  return { bind, onTab, go, SC, psat, Zof };
})();
