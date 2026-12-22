'use strict';
/* 気体・電池のタブで使う、平面の実験画面。分子の 3D の代わりに 1 枚のキャンバスを出し、
   場面ごとの操作部品（スライダー・切り替え・ボタン）、粒子、グラフを共通の形で描く */
const Lab = (() => {
  const L = { cur: null, raf: 0, last: 0, w: 0, h: 0, t: 0 };
  let cv, g, C = {}, ct = 0;
  const FONT = '-apple-system, BlinkMacSystemFont, "SF Pro Text", "Hiragino Sans", "Noto Sans JP", sans-serif';

  /* ---------- 色（テーマに合わせる） ---------- */
  function colors(now) {
    if (now - ct < 400 && C.label) return;
    ct = now;
    const s = getComputedStyle(document.documentElement), q = (k) => s.getPropertyValue('--' + k).trim();
    ['blue', 'green', 'orange', 'red', 'purple', 'pink', 'teal', 'cyan', 'yellow', 'gray', 'label', 'label2', 'label3', 'separator', 'cell', 'fill3', 'indigo'].forEach((k) => { C[k] = q(k); });
    C.dark = s.colorScheme === 'dark'; C.water = C.dark ? 'rgba(80,150,235,.34)' : 'rgba(70,150,240,.26)'; C.metal = C.dark ? '#a8adb6' : '#8a9099'; C.glass = C.dark ? 'rgba(255,255,255,.5)' : 'rgba(40,60,90,.42)'; C.card = C.dark ? 'rgba(255,255,255,.055)' : 'rgba(255,255,255,.62)';
  }

  /* ---------- 画面の出し入れ ---------- */
  // o：{ sub, name, en, value, draw(g, w, h, dt, t) }
  function open(o) {
    L.cur = o; document.body.classList.add('lab-on'); cv.hidden = false;
    $('#board').hidden = false; board();
    $('#modeHint').hidden = true;
    cancelAnimationFrame(L.raf); L.last = 0; L.raf = requestAnimationFrame(tick);
  }
  function close() {
    if (!L.cur) return;
    L.cur = null; cancelAnimationFrame(L.raf); cv.hidden = true;
    document.body.classList.remove('lab-on');
    $('#bdMw').parentElement.hidden = false;
    if (S.model) renderInfo(); else { $('#board').hidden = true; $('#empty').hidden = false; }
  }
  const put = (el, h) => { if (el._l !== h) { el.innerHTML = h; el._l = h; } };
  function board() {
    const o = L.cur; if (!o) return;
    $('#bdSub').textContent = o.sub; const n = $('#bdName'); n.textContent = o.name; n.title = o.name; n.className = 'large-title' + (o.name.length > 14 ? ' xlong' : o.name.length > 10 ? ' long' : '');
    $('#bdEn').textContent = o.en || ''; $('#bdMw').parentElement.hidden = true;
    const c = $('#bdChir'); c.className = 'fact chir'; c.textContent = '';
    $('#bdFormula').innerHTML = o.value || ''; document.title = `${o.name} — Molecule`;
  }
  const value = (html) => { if (L.cur && L.cur.value !== html) { L.cur.value = html; $('#bdFormula').innerHTML = html; } };
  function tick(now) {
    if (!L.cur) return;
    L.raf = requestAnimationFrame(tick);
    const r = cv.getBoundingClientRect(), d = Math.min(2, devicePixelRatio || 1);
    if (r.width < 20 || r.height < 20) return;
    if (cv.width !== Math.round(r.width * d) || cv.height !== Math.round(r.height * d)) { cv.width = Math.round(r.width * d); cv.height = Math.round(r.height * d); }
    colors(now);
    const dt = Math.min(0.05, (now - (L.last || now)) / 1000); L.last = now; L.t += dt; L.w = r.width; L.h = r.height;
    g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, r.width, r.height); g.lineCap = 'round'; g.lineJoin = 'round';
    try { L.cur.draw(g, r.width, r.height, dt, L.t); } catch (e) { console.error(e); cancelAnimationFrame(L.raf); }
  }
  function savePNG() {
    const o = document.createElement('canvas'); o.width = cv.width; o.height = cv.height; const x = o.getContext('2d');
    x.fillStyle = C.dark ? '#0b0c11' : '#ffffff'; x.fillRect(0, 0, o.width, o.height); x.drawImage(cv, 0, 0);
    const a = document.createElement('a'); a.download = `${L.cur.name}.png`; a.href = o.toDataURL('image/png'); a.click();
  }

  /* ---------- 描く部品 ---------- */
  const text = (s, x, y, o = {}) => {
    g.font = `${o.w || 500} ${o.s || 13}px ${FONT}`; g.fillStyle = o.c || C.label2; g.textAlign = o.a || 'center'; g.textBaseline = o.b || 'middle';
    if (o.halo) { g.lineWidth = 4; g.strokeStyle = C.dark ? 'rgba(8,9,14,.85)' : 'rgba(255,255,255,.9)'; g.strokeText(s, x, y); }
    g.fillText(s, x, y);
  };
  const rr = (x, y, w, h, r) => { g.beginPath(); g.roundRect(x, y, Math.max(0, w), Math.max(0, h), r); };
  const ball = (x, y, r, c, a = 1) => {
    g.globalAlpha = a; g.fillStyle = c; g.beginPath(); g.arc(x, y, r, 0, 7); g.fill();
    if (r > 2.4) { g.fillStyle = 'rgba(255,255,255,.55)'; g.beginPath(); g.arc(x - r * 0.3, y - r * 0.32, r * 0.32, 0, 7); g.fill(); }
    g.globalAlpha = 1;
  };
  const arrow = (x0, y0, x1, y1, c, w = 2.5) => {
    const a = Math.atan2(y1 - y0, x1 - x0), h = 4 + w * 2; g.strokeStyle = c; g.fillStyle = c; g.lineWidth = w;
    g.beginPath(); g.moveTo(x0, y0); g.lineTo(x1 - Math.cos(a) * h * 0.7, y1 - Math.sin(a) * h * 0.7); g.stroke();
    g.beginPath(); g.moveTo(x1, y1); g.lineTo(x1 - h * Math.cos(a - 0.45), y1 - h * Math.sin(a - 0.45)); g.lineTo(x1 - h * Math.cos(a + 0.45), y1 - h * Math.sin(a + 0.45)); g.fill();
  };
  // 目盛りの間隔を 1・2・5 の倍数にそろえる
  const nice = (span, n) => { const p = 10 ** Math.floor(Math.log10(span / n)), q = span / n / p; return p * (q < 1.5 ? 1 : q < 3.5 ? 2 : q < 7.5 ? 5 : 10); };
  // グラフの枠。返り値の X, Y で座標に変える
  function graph(x, y, w, h, o) {
    g.fillStyle = C.card; rr(x, y, w, h, 20); g.fill();
    const small = h < 200, l = x + 46, r = x + w - 16, t = y + (small ? 22 : 30), b = y + h - (small ? 26 : 38), X = (v) => l + (v - o.x[0]) / (o.x[1] - o.x[0]) * (r - l), Y = (v) => b - (v - o.y[0]) / (o.y[1] - o.y[0]) * (b - t);
    g.lineWidth = 1; g.strokeStyle = C.separator;
    const sx = nice(o.x[1] - o.x[0], w < 260 ? 3 : 5), sy = nice(o.y[1] - o.y[0], small ? 3 : 5), f = (v, s) => String(+v.toFixed(Math.max(0, -Math.floor(Math.log10(s)))));
    for (let v = Math.ceil(o.x[0] / sx) * sx; v <= o.x[1] + 1e-9; v += sx) { g.beginPath(); g.moveTo(X(v), t); g.lineTo(X(v), b); g.stroke(); text(f(v, sx), X(v), b + 11, { s: 11 }); }
    for (let v = Math.ceil(o.y[0] / sy) * sy; v <= o.y[1] + 1e-9; v += sy) { g.beginPath(); g.moveTo(l, Y(v)); g.lineTo(r, Y(v)); g.stroke(); text(f(v, sy), l - 7, Y(v), { s: 11, a: 'right' }); }
    text(o.yl, x + 14, y + (small ? 11 : 15), { s: 12, a: 'left', w: 600 }); text(o.xl, r, b + (small ? 20 : 26), { s: 12, a: 'right', w: 600 });
    const line = (F, c, s = {}) => {   // F：関数か点の列
      g.save(); g.beginPath(); g.rect(l, t - 2, r - l, b - t + 4); g.clip(); g.strokeStyle = c; g.lineWidth = s.w || 2.5; g.setLineDash(s.dash || []); g.globalAlpha = s.a ?? 1; g.beginPath();
      const P = Array.isArray(F) ? F : Array.from({ length: 121 }, (_, i) => { const v = (s.from ?? o.x[0]) + ((s.to ?? o.x[1]) - (s.from ?? o.x[0])) * i / 120; return [v, F(v)]; });
      let pen = false; P.forEach(([a, c1]) => { if (!isFinite(c1)) { pen = false; return; } if (pen) g.lineTo(X(a), Y(c1)); else g.moveTo(X(a), Y(c1)); pen = true; }); g.stroke();
      if (s.fill) { g.setLineDash([]); g.lineTo(X(P[P.length - 1][0]), Y(o.y[0])); g.lineTo(X(P[0][0]), Y(o.y[0])); g.fillStyle = s.fill; g.fill(); }
      g.restore();
    };
    const dot = (a, c1, c) => { const p = X(Math.max(o.x[0], Math.min(o.x[1], a))), q = Y(Math.max(o.y[0], Math.min(o.y[1], c1))); g.fillStyle = c; g.globalAlpha = 0.25; g.beginPath(); g.arc(p, q, 11, 0, 7); g.fill(); g.globalAlpha = 1; g.beginPath(); g.arc(p, q, 5.5, 0, 7); g.fill(); g.lineWidth = 2; g.strokeStyle = '#fff'; g.stroke(); };
    return { X, Y, l, r, t, b, line, dot };
  }

  /* ---------- 動きまわる粒子 ---------- */
  // それぞれの粒は 0〜1 の座標をもち、箱の大きさが変わっても中に収まる
  class Swarm {
    constructor() { this.p = []; }
    set(n, make) { n = Math.max(0, Math.round(n)); while (this.p.length > n) this.p.splice(Math.floor(Math.random() * this.p.length), 1); while (this.p.length < n) { const a = Math.random() * 6.283; this.p.push({ x: Math.random(), y: Math.random(), a: Math.cos(a), b: Math.sin(a), k: 0.6 + Math.random() * 0.8, ...(make ? make(this.p.length) : {}) }); } return this; }
    step(dt, w, h, sp) {
      const f = typeof sp === 'function' ? sp : () => sp;
      this.p.forEach((q) => { const v = f(q) * q.k * dt; q.x += q.a * v / Math.max(20, w); q.y += q.b * v / Math.max(20, h); if (q.x < 0) { q.x = -q.x; q.a = Math.abs(q.a); } if (q.x > 1) { q.x = 2 - q.x; q.a = -Math.abs(q.a); } if (q.y < 0) { q.y = -q.y; q.b = Math.abs(q.b); } if (q.y > 1) { q.y = 2 - q.y; q.b = -Math.abs(q.b); } q.x = Math.min(1, Math.max(0, q.x)); q.y = Math.min(1, Math.max(0, q.y)); });
      return this;
    }
    draw(x, y, w, h, r, c) { const f = typeof c === 'function' ? c : () => c, q0 = typeof r === 'function' ? r : () => r; this.p.forEach((q) => { const s = q0(q); ball(x + s + q.x * Math.max(0, w - 2 * s), y + s + q.y * Math.max(0, h - 2 * s), s, f(q)); }); }
  }

  /* ---------- 操作部品 ---------- */
  // spec：[{ h: 見出し } | { k, label, note, min, max, step, fmt } | { seg: k, o: [[値, 名前]…] } | { chips: k, o } | { tog: k, label } | { btn: 名前, icon, on(st) } | { out: id }]
  function controls(box, spec, st, change) {
    let html = '', run = '';
    const flush = () => { if (run) { html += `<div class="size-list">${run}</div>`; run = ''; } };
    const show = (c) => !c.if || c.if(st);
    spec.forEach((c, i) => {
      if (!show(c)) return;
      if (c.k) { run += `<div class="size-card"><div class="sc-head"><span>${c.label}</span>${c.note ? `<small>${c.note}</small>` : ''}</div><input type="range" data-c="${i}" min="${c.min}" max="${c.max}" step="${c.step}" value="${st[c.k]}" aria-label="${c.label.replace(/<[^>]+>/g, '')}"><output class="sc-value" data-v="${i}">${c.fmt(st[c.k])}</output></div>`; return; }
      flush();
      if (c.h) html += `<h3>${c.h}</h3>`;
      if (c.seg) html += `<div class="seg" data-c="${i}">${c.o.map(([v, n]) => `<button type="button" data-o="${v}"${String(st[c.seg]) === String(v) ? ' class="on"' : ''}>${n}</button>`).join('')}</div>`;
      if (c.chips) html += `<div class="presets left" data-c="${i}">${c.o.map(([v, n]) => `<button type="button" class="mini-btn${String(st[c.chips]) === String(v) ? ' on' : ''}" data-o="${v}">${n}</button>`).join('')}</div>`;
      if (c.tog) html += `<div class="group"><label class="row tg"><span>${c.label}</span><input type="checkbox" data-c="${i}"${st[c.tog] ? ' checked' : ''}><span class="sw"></span></label></div>`;
      if (c.btn) html += `<button class="btn filled block" type="button" data-c="${i}"><svg><use href="#${c.icon}"/></svg><span>${typeof c.btn === 'function' ? c.btn(st) : c.btn}</span></button>`;
      if (c.out) html += `<div class="verdict lab-out" id="${c.out}"></div>`;
      if (c.foot) html += `<p class="footnote">${c.foot}</p>`;
    });
    flush();
    box.innerHTML = html;
    box.querySelectorAll('input[type=range]').forEach((el) => { syncRangeFill(el); el.addEventListener('input', () => { const c = spec[+el.dataset.c]; st[c.k] = +el.value; box.querySelector(`[data-v="${el.dataset.c}"]`).innerHTML = c.fmt(st[c.k]); syncRangeFill(el); change(c.k, false); }); });
    box.querySelectorAll('input[type=checkbox]').forEach((el) => el.addEventListener('change', () => { const c = spec[+el.dataset.c]; st[c.tog] = el.checked; change(c.tog, true); }));
    box.querySelectorAll('.seg, .presets').forEach((el) => { el.addEventListener('click', (e) => { const b = e.target.closest('[data-o]'); if (!b) return; const c = spec[+el.dataset.c], k = c.seg || c.chips, was = c.o.find(([v]) => String(v) === b.dataset.o)[0]; if (st[k] === was) return; st[k] = was; el.querySelectorAll('button').forEach((x) => x.classList.toggle('on', x === b)); change(k, true); }); if (el.classList.contains('seg')) LiquidGlass.attachLens?.(el); });
    box.querySelectorAll('.btn[data-c]').forEach((el) => el.addEventListener('click', () => { const c = spec[+el.dataset.c]; c.on(st); if (typeof c.btn === 'function') el.querySelector('span').textContent = c.btn(st); }));
  }
  function bind() { cv = $('#lab'); g = cv.getContext('2d'); }
  // 有効数字をそろえた表示。大きい・小さい値は ×10^n
  const sig = (v, n = 3) => { if (!isFinite(v)) return '—'; if (v === 0) return '0'; const a = Math.abs(v); if (a >= 1e4 || a < 1e-2) { let e = Math.floor(Math.log10(a)), m = (v / 10 ** e).toFixed(n - 1); if (Math.abs(+m) >= 10) { e++; m = (v / 10 ** e).toFixed(n - 1); } return `${m}×10<sup>${e < 0 ? '−' + -e : e}</sup>`; } return v.toFixed(Math.max(0, n - 1 - Math.floor(Math.log10(a)))); };
  return { bind, open, close, board, value, controls, text, rr, ball, arrow, graph, Swarm, sig, put, savePNG, C, get on() { return !!L.cur; }, _L: L };
})();
