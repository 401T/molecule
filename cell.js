'use strict';
/* 「電池」タブ：電極・電解液・仕切りを選んで電池や電気分解を組み立て、電子とイオンの動き、
   電極の変化、流れた電気量と物質の量を示す。反応は、標準電極電位と「反応しやすさの順」で判定する */
const Cell = (() => {
  const { text, rr, ball, arrow, sig, C } = Lab, F = 96500, VOL = 0.5;
  // 金属：[原子量, 価数, 標準電極電位, 色, イオン, 名前]
  const M = { Mg: [24.3, 2, -2.37, '#b9bec7', 'Mg²⁺', 'マグネシウム'], Al: [27, 3, -1.66, '#c3c8cf', 'Al³⁺', 'アルミニウム'], Zn: [65.4, 2, -0.76, '#8f9dae', 'Zn²⁺', '亜鉛'], Fe: [55.8, 2, -0.44, '#77797f', 'Fe²⁺', '鉄'], Ni: [58.7, 2, -0.26, '#b0a98f', 'Ni²⁺', 'ニッケル'], Sn: [118.7, 2, -0.14, '#aeb6bd', 'Sn²⁺', 'スズ'], Pb: [207.2, 2, -0.13, '#6c737d', 'Pb²⁺', '鉛'], Cu: [63.5, 2, 0.34, '#c97645', 'Cu²⁺', '銅'], Ag: [107.9, 1, 0.8, '#dfe4ea', 'Ag⁺', '銀'] };
  const INERT = { Pt: ['白金', '#cdd3da'], C: ['炭素', '#3b3e46'] };
  // 電解液：[名前, 陽イオン, その係数, 陰イオン, その係数, 色, 1 mol あたりの H⁺（＋）・OH⁻（−）]
  const SOL = { ZnSO4: ['硫酸亜鉛', 'Zn²⁺', 1, 'SO₄²⁻', 1, ''], CuSO4: ['硫酸銅(II)', 'Cu²⁺', 1, 'SO₄²⁻', 1, '52,140,245'], NiSO4: ['硫酸ニッケル(II)', 'Ni²⁺', 1, 'SO₄²⁻', 1, '60,190,110'], FeSO4: ['硫酸鉄(II)', 'Fe²⁺', 1, 'SO₄²⁻', 1, '150,200,140'], AgNO3: ['硝酸銀', 'Ag⁺', 1, 'NO₃⁻', 1, ''], H2SO4: ['希硫酸', 'H⁺', 2, 'SO₄²⁻', 1, '', 2], HCl: ['塩酸', 'H⁺', 1, 'Cl⁻', 1, '', 1], NaOH: ['水酸化ナトリウム', 'Na⁺', 1, 'OH⁻', 1, '', -1], NaCl: ['塩化ナトリウム', 'Na⁺', 1, 'Cl⁻', 1, ''], CuCl2: ['塩化銅(II)', 'Cu²⁺', 1, 'Cl⁻', 2, '40,175,185'], KI: ['ヨウ化カリウム', 'K⁺', 1, 'I⁻', 1, ''], Na2SO4: ['硫酸ナトリウム', 'Na⁺', 2, 'SO₄²⁻', 1, ''] };
  const fsol = { ZnSO4: 'ZnSO₄', CuSO4: 'CuSO₄', NiSO4: 'NiSO₄', FeSO4: 'FeSO₄', AgNO3: 'AgNO₃', H2SO4: 'H₂SO₄', HCl: 'HCl', NaOH: 'NaOH', NaCl: 'NaCl', CuCl2: 'CuCl₂', KI: 'KI', Na2SO4: 'Na₂SO₄' };
  const metalOf = (ion) => Object.keys(M).find((k) => M[k][4] === ion), co = (n) => (n > 1 ? n : ''), isM = (m) => !!M[m], nmOf = (m) => (M[m] ? M[m][5] : INERT[m] ? INERT[m][0] : m), colOf = (m) => (M[m] ? M[m][3] : INERT[m][1]);
  const ION = { 'Zn²⁺': '#8f9dae', 'Cu²⁺': '#2f7ff0', 'Ag⁺': '#9aa3ad', 'Ni²⁺': '#36b06a', 'Fe²⁺': '#7fae6b', 'Sn²⁺': '#8c959d', 'Pb²⁺': '#6c737d', 'Mg²⁺': '#8d939c', 'Al³⁺': '#98a0a9', 'H⁺': '#ff5c50', 'Na⁺': '#9a6cf0', 'K⁺': '#c25ad8', 'Li⁺': '#d4508f', 'SO₄²⁻': '#d0a21a', 'NO₃⁻': '#4c74d9', 'Cl⁻': '#3bb54a', 'OH⁻': '#e8833a', 'I⁻': '#8a4bd0', 'O²⁻': '#e04a3f', 'NH₄⁺': '#4a90d9', 'CO₃²⁻': '#a0742c' };

  /* ---------- 半反応 ---------- */
  // eq：式、dm：電極の質量の変化〔g／e⁻ 1 mol〕、gas：[気体, mol／e⁻ 1 mol]、ion：消費・生成するイオン、dH：H⁺ の増減、E：電位、cap：使いきるまでの電子〔mol〕
  const lg = (c) => Math.log10(Math.max(1e-4, c));
  const dissolve = (m, c = 1) => { const [w, n, E, , ion] = M[m]; return { eq: `${m} → ${ion} ＋ ${co(n)}e⁻`, dm: -w / n, add: ion, E: E + 0.0592 / n * lg(c), kind: 'dis' }; };
  const deposit = (m, c, vol = VOL) => { const [w, n, E, col, ion] = M[m]; return { eq: `${ion} ＋ ${co(n)}e⁻ → ${m}`, dm: w / n, use: ion, per: 1 / n, E: E + 0.0592 / n * lg(c), kind: 'dep', col, cap: c * vol * n }; };
  const hAcid = (c) => ({ eq: '2H⁺ ＋ 2e⁻ → H₂', gas: ['H₂', 0.5], use: 'H⁺', dH: -1, E: 0.0592 * lg(c), kind: 'gas' }), hWater = { eq: '2H₂O ＋ 2e⁻ → H₂ ＋ 2OH⁻', gas: ['H₂', 0.5], add: 'OH⁻', dH: -1, E: -0.83, kind: 'gas' };
  const oWater = { eq: '2H₂O → O₂ ＋ 4H⁺ ＋ 4e⁻', gas: ['O₂', 0.25], add: 'H⁺', dH: 1, E: 1.23, kind: 'gas' }, oBase = { eq: '4OH⁻ → O₂ ＋ 2H₂O ＋ 4e⁻', gas: ['O₂', 0.25], use: 'OH⁻', dH: 1, E: 0.4, kind: 'gas' };
  const halo = { 'I⁻': ['2I⁻ → I₂ ＋ 2e⁻', 0.54, null], 'Cl⁻': ['2Cl⁻ → Cl₂ ＋ 2e⁻', 1.36, ['Cl₂', 0.5]] };

  /* ---------- 電気分解 ---------- */
  // 陰極：イオンになりにくい金属のイオンから順に還元される。陽極：溶ける金属 → ハロゲン → OH⁻・水
  function cathode(sol, c) {
    const [, ion, n, , , , h] = SOL[sol], m = metalOf(ion), last = h > 0 ? { ...hAcid(c * h), E: 0 } : hWater;
    return m && M[m][2] > -1 ? [deposit(m, c * n), hWater] : [last];
  }
  function anode(mat, sol, c) {
    if (isM(mat)) return [dissolve(mat, 1)];
    const [, , , an, n, , h] = SOL[sol], x = halo[an], ox = h < 0 ? oBase : oWater;
    return x ? [{ eq: x[0], E: x[1], gas: x[2], use: an, kind: x[2] ? 'gas' : 'iod', cap: c * n * VOL }, ox] : [ox];
  }
  function electrolysis(s) {
    const A = anode(s.eL, s.sol, s.c), K = cathode(s.sol, s.c), Ed = Math.max(0, A[0].E - K[0].E), sol = SOL[s.sol], same = A[0].add && A[0].add === K[0].use;
    const notes = [];
    if (same) { notes.push(`陽極の${nmOf(s.eL)}が溶けた分だけ、陰極に${nmOf(s.eL)}が析出します。溶液の濃度は変わりません。`); K[0].cap = A[0].cap = Infinity; }
    if (isM(s.eL)) notes.push(`陽極が${nmOf(s.eL)}なので、水や陰イオンより先に電極自身が酸化されて溶けます。`);
    if (!isM(metalOf(sol[1]) || '') || M[metalOf(sol[1])]?.[2] <= -1) { if (!['H⁺'].includes(sol[1])) notes.push(`${sol[1]} はとても還元されにくいイオンです。水溶液では、代わりに水が還元されて H₂ が発生します。`); }
    if (['Zn²⁺', 'Ni²⁺', 'Fe²⁺'].includes(sol[1])) notes.push(`${sol[1]} は、濃度や電流の条件によって、H₂ の発生と金属の析出が同時に起こります。ここでは金属の析出だけを示します。`);
    if (['SO₄²⁻', 'NO₃⁻'].includes(sol[3]) && !isM(s.eL)) notes.push(`${sol[3]} は酸化されにくいので、陽極では水${sol[6] < 0 ? '酸化物イオン' : ''}が酸化されて O₂ が発生します。`);
    if (s.sol === 'NaCl' && s.sep === 'cat') notes.push('陽イオン交換膜は Na⁺ だけを通します。陰極側に Na⁺ と OH⁻ がたまり、純度の高い NaOH 水溶液が得られます。');
    if (s.sol === 'NaCl' && s.sep !== 'cat' && !isM(s.eL)) notes.push('仕切りがないと、できた Cl₂ と NaOH が混ざって反応してしまいます。工業的には陽イオン交換膜で仕切ります。');
    if (s.sol === 'KI') notes.push('陽極のまわりは、I₂ が I⁻ と結び付いた I₃⁻ のために褐色になります。陰極側にフェノールフタレインを加えると赤くなります。');
    return { mode: 'elec', flow: true, V: Ed, L: A, Rr: K, notes, L0: s.eL, R0: s.eR, solL: s.sol, solR: s.sol === 'NaCl' && s.sep === 'cat' ? 'NaOH' : s.sol, c: [s.c, s.c], sep: s.sep, ions: [[sol[1], 1], [sol[3], -1]], posLeft: true };
  }

  /* ---------- 電池（自分で組み立てる） ---------- */
  function galvanic(s) {
    const one = s.sep === 'none', sL = s.sL, sR = one ? s.sL : s.sR, cL = s.cL, cR = one ? s.cL : s.cR;
    const own = (m, so, c) => (SOL[so][1] === M[m][4] ? c * SOL[so][2] : 1);                       // 溶液に自分のイオンがあれば、その濃度で電位が決まる
    const reds = (so, c) => { const [, ion, n, , , , h] = SOL[so], m = metalOf(ion), L = []; if (m) L.push(deposit(m, c * n)); if (h > 0) L.push(hAcid(c * h)); return L; };
    const side = [[s.eL, sL, cL], [s.eR, sR, cR]].map(([m, so, c]) => ({ m, so, c, E: isM(m) ? dissolve(m, own(m, so, c)).E : null, red: reds(so, c).sort((a, b) => b.E - a.E)[0] }));
    const base = { mode: 'cell', L0: s.eL, R0: s.eR, solL: sL, solR: sR, c: [cL, cR], sep: s.sep, notes: [], ions: [] };
    const dead = (why) => ({ ...base, flow: false, V: 0, why, L: [], Rr: [], posLeft: false });
    // 負極になれるのは溶ける金属だけ。電位の低いほうが負極
    let best = null;
    [[0, 1], [1, 0]].forEach(([n, p]) => { const N = side[n], P = side[p]; if (N.E == null || !P.red) return; const V = P.red.E - N.E; if (V > 0.005 && (!best || V > best.V)) best = { V, n, p }; });
    if (side[0].E == null && side[1].E == null) return dead('どちらの電極も、溶けて電子を出すことのできない物質です。少なくとも一方を、イオンになりやすい金属に替えてください。');
    if (!best) return dead(s.eL === s.eR ? '両方の電極が同じ金属で、溶液の条件も同じなので、電子を押し出す力に差がありません。' : `溶液中の ${side.map((x) => SOL[x.so][1]).filter((x, i, a) => a.indexOf(x) === i).join('、')} は、これらの電極から電子を受け取れません（イオンのほうが、電極の金属より還元されにくいためです）。よりイオンになりやすい金属を電極にするか、CuSO₄ や AgNO₃ の溶液を試してください。`);
    const N = side[best.n], P = side[best.p], dis = dissolve(N.m, own(N.m, N.so, N.c)), red = { ...P.red }, left = best.n === 1;
    const notes = [];
    if (N.red && N.red.E > N.E + 0.005) notes.push(one || N.red.use !== 'H⁺' ? `${nmOf(N.m)}が ${N.red.use} とその場で直接反応してしまい（電極の表面で ${N.red.kind === 'gas' ? 'H₂ が発生' : `${metalOf(N.red.use)} が析出`}）、導線を通らない電子が増えます。${one ? '素焼き板や塩橋で溶液を分けると防げます。' : ''}` : `${nmOf(N.m)}は酸とも直接反応して、H₂ を発生します。`);
    if (red.kind === 'gas') notes.push('正極の表面に H₂ の泡が付くと電圧が下がります（分極）。はじめの電圧は、溶けている O₂ などの影響で計算値より高めに出ることがあります。');
    if (isM(P.m) && P.red.E > P.E + 0.005 && P.red.use !== M[P.m][4]) notes.push(`正極の${nmOf(P.m)}も ${P.red.use} と直接反応します。`);
    if (s.eL === s.eR) notes.push('同じ金属でも、イオンの濃度が違うと電池になります（濃淡電池）。うすい側が負極です。');
    if (Math.abs(best.V) > 0 && (N.c !== 1 || P.c !== 1) && s.eL !== s.eR) notes.push('正極側のイオンが濃く、負極側のイオンがうすいほど、起電力は少し大きくなります。');
    const [lo, hi] = left ? [red, dis] : [dis, red];
    return { ...base, flow: true, V: best.V, L: [lo], Rr: [hi], posLeft: left, notes };
  }

  /* ---------- 実用電池・溶融塩電解など、組み立てが決まっているもの ---------- */
  const H = (o) => ({ dm: 0, ...o });
  const FIX = {
    lead: { ja: '鉛蓄電池', mode: 'cell', V: 2.1, mat: ['Pb', 'PbO₂'], col: ['#6c737d', '#5a3a2a'], sol: '希硫酸', ions: [['H⁺', 1], ['SO₄²⁻', -1]], rev: true, L: H({ eq: 'Pb ＋ SO₄²⁻ → PbSO₄ ＋ 2e⁻', dm: 48, kind: 'dep', col: '#e9ebee' }), R: H({ eq: 'PbO₂ ＋ 4H⁺ ＋ SO₄²⁻ ＋ 2e⁻ → PbSO₄ ＋ 2H₂O', dm: 32, kind: 'dep', col: '#e9ebee' }), all: 'Pb ＋ PbO₂ ＋ 2H₂SO₄ → 2PbSO₄ ＋ 2H₂O', liq: -80, notes: ['両方の電極に、水に溶けにくい白色の PbSO₄ が付きます。硫酸が使われて水ができるので、電解液の密度が小さくなります。', '電子 1 mol あたり、負極は 48 g、正極は 32 g 重くなり、電解液は 80 g 軽くなります。'] },
    fuelA: { ja: '燃料電池（リン酸形）', mode: 'cell', V: 1.23, mat: ['H₂ 極', 'O₂ 極'], col: ['#4b4f58', '#4b4f58'], sol: 'リン酸水溶液', ions: [['H⁺', 1]], L: H({ eq: 'H₂ → 2H⁺ ＋ 2e⁻', gasIn: ['H₂', 0.5], kind: 'in', add: 'H⁺' }), R: H({ eq: 'O₂ ＋ 4H⁺ ＋ 4e⁻ → 2H₂O', gasIn: ['O₂', 0.25], kind: 'in' }), all: '2H₂ ＋ O₂ → 2H₂O', water: 0.5, notes: ['水素の燃焼と同じ反応のエネルギーを、熱ではなく電気として取り出します。電解液の中は H⁺ が移動し、水は正極でできます。'] },
    fuelB: { ja: '燃料電池（アルカリ形）', mode: 'cell', V: 1.23, mat: ['H₂ 極', 'O₂ 極'], col: ['#4b4f58', '#4b4f58'], sol: 'KOH 水溶液', ions: [['OH⁻', -1]], L: H({ eq: 'H₂ ＋ 2OH⁻ → 2H₂O ＋ 2e⁻', gasIn: ['H₂', 0.5], kind: 'in' }), R: H({ eq: 'O₂ ＋ 2H₂O ＋ 4e⁻ → 4OH⁻', gasIn: ['O₂', 0.25], kind: 'in', add: 'OH⁻' }), all: '2H₂ ＋ O₂ → 2H₂O', water: 0.5, notes: ['電解液の中は OH⁻ が移動し、水は負極でできます。リン酸形とは、水のできる極が逆です。'] },
    dry: { ja: 'マンガン乾電池', mode: 'cell', V: 1.5, mat: ['Zn', 'MnO₂・C'], col: ['#8f9dae', '#26272b'], sol: 'ZnCl₂・NH₄Cl', ions: [['Zn²⁺', 1], ['NH₄⁺', 1], ['Cl⁻', -1]], L: H({ eq: 'Zn → Zn²⁺ ＋ 2e⁻', dm: -32.7, kind: 'dis', add: 'Zn²⁺' }), R: H({ eq: 'MnO₂ ＋ H⁺ ＋ e⁻ → MnO(OH)', dm: 1, kind: 'solid' }), all: 'Zn と MnO₂ の反応（電解液により生成物が変わる）', notes: ['正極で電子を受け取るのは、炭素棒ではなく MnO₂ です。電解液をのり状にして、もれにくくしています。', '充電できない一次電池です。'] },
    li: { ja: 'リチウムイオン電池', mode: 'cell', V: 3.7, mat: ['黒鉛（LiₓC₆）', 'Li₁₋ₓCoO₂'], col: ['#3b3e46', '#2c4a7a'], sol: '有機溶媒＋Li 塩', ions: [['Li⁺', 1]], rev: true, L: H({ eq: 'LiₓC₆ → 6C ＋ xLi⁺ ＋ xe⁻', dm: -6.9, kind: 'ins', add: 'Li⁺' }), R: H({ eq: 'Li₁₋ₓCoO₂ ＋ xLi⁺ ＋ xe⁻ → LiCoO₂', dm: 6.9, kind: 'ins' }), all: 'LiₓC₆ ＋ Li₁₋ₓCoO₂ → 6C ＋ LiCoO₂', notes: ['Li⁺ が、黒鉛の層の間とコバルト酸リチウムの層の間を行き来するだけなので、何度も充電できます。', 'リチウムは水と激しく反応するため、電解液には水ではなく有機溶媒を使います。'] },
    naL: { ja: 'NaCl の溶融塩電解', mode: 'elec', V: 4.1, mat: ['C', 'Fe'], col: ['#3b3e46', '#77797f'], sol: '融解した NaCl（約 600 ℃、CaCl₂ を加える）', hot: true, ions: [['Na⁺', 1], ['Cl⁻', -1]], L: H({ eq: '2Cl⁻ → Cl₂ ＋ 2e⁻', gas: ['Cl₂', 0.5], kind: 'gas' }), R: H({ eq: 'Na⁺ ＋ e⁻ → Na', kind: 'liq', col: '#dfe3e8', prod: ['Na', 23] }), all: '2NaCl → 2Na ＋ Cl₂', notes: ['水がないので、還元されにくい Na⁺ でも単体になります。水溶液では Na は得られません。'] },
    alL: { ja: 'アルミニウムの溶融塩電解', mode: 'elec', V: 1.2, vn: '実際には約 4〜5 V をかける', mat: ['C', 'C'], col: ['#3b3e46', '#3b3e46'], sol: '融解した氷晶石＋Al₂O₃（約 960 ℃）', hot: true, ions: [['Al³⁺', 1], ['O²⁻', -1]], L: H({ eq: 'C ＋ O²⁻ → CO ＋ 2e⁻（または C ＋ 2O²⁻ → CO₂ ＋ 4e⁻）', gas: ['CO', 0.5], dm: -6, kind: 'gas' }), R: H({ eq: 'Al³⁺ ＋ 3e⁻ → Al', kind: 'liq', col: '#dfe3e8', prod: ['Al', 9] }), all: 'Al₂O₃ ＋ 3C → 2Al ＋ 3CO（など）', notes: ['Al₂O₃ の融点は約 2000 ℃ と高いので、融解した氷晶石に溶かして約 960 ℃ で電気分解します（ホール・エルー法）。', '陽極の炭素は、できた酸素と反応して減っていくので、補いながら続けます。量は、すべて CO になったとして計算しています。'] }
  };
  const PRE = {
    cell: [['ダニエル電池', { eL: 'Zn', eR: 'Cu', sL: 'ZnSO4', sR: 'CuSO4', sep: 'porous', cL: 1, cR: 1 }], ['ボルタ電池', { eL: 'Zn', eR: 'Cu', sL: 'H2SO4', sR: 'H2SO4', sep: 'none', cL: 0.5, cR: 0.5 }], ['銅と銀の電池', { eL: 'Cu', eR: 'Ag', sL: 'CuSO4', sR: 'AgNO3', sep: 'bridge', cL: 1, cR: 1 }], ['濃淡電池', { eL: 'Ag', eR: 'Ag', sL: 'AgNO3', sR: 'AgNO3', sep: 'bridge', cL: 0.1, cR: 2 }], ['鉛蓄電池', 'lead'], ['燃料電池・リン酸形', 'fuelA'], ['燃料電池・アルカリ形', 'fuelB'], ['マンガン乾電池', 'dry'], ['リチウムイオン電池', 'li']],
    elec: [['水（NaOH を加える）', { eL: 'Pt', eR: 'Pt', sol: 'NaOH', sep: 'none' }], ['希硫酸', { eL: 'Pt', eR: 'Pt', sol: 'H2SO4', sep: 'none' }], ['塩化銅(II)', { eL: 'C', eR: 'C', sol: 'CuCl2', sep: 'none' }], ['硫酸銅(II)・白金', { eL: 'Pt', eR: 'Pt', sol: 'CuSO4', sep: 'none' }], ['銅の電解精錬', { eL: 'Cu', eR: 'Cu', sol: 'CuSO4', sep: 'none' }], ['硝酸銀', { eL: 'Pt', eR: 'Pt', sol: 'AgNO3', sep: 'none' }], ['食塩水・イオン交換膜法', { eL: 'C', eR: 'Fe', sol: 'NaCl', sep: 'cat' }], ['ヨウ化カリウム', { eL: 'Pt', eR: 'Pt', sol: 'KI', sep: 'none' }], ['ニッケルめっき', { eL: 'Ni', eR: 'Cu', sol: 'NiSO4', sep: 'none' }], ['NaCl の溶融塩電解', 'naL'], ['アルミニウムの製錬', 'alL']]
  };

  /* ---------- 状態 ---------- */
  const st = { mode: 'cell', pre: 0, fix: null, chg: false, eL: 'Zn', eR: 'Cu', sL: 'ZnSO4', sR: 'CuSO4', sep: 'porous', cL: 1, cR: 1, sol: 'NaOH', c: 1, I: 2, min: 0, run: true, sp: 1 };
  let sys = null, tab = false, Pt = [], Bub = [], eT = 0, lastBoard = 0;
  function solve() {
    if (st.fix) {
      const f = FIX[st.fix], r = st.chg && f.rev;
      sys = { mode: r ? 'elec' : f.mode, fix: f, flow: true, V: f.V, L: [f.L], Rr: [f.R], notes: f.notes, ions: f.ions, L0: f.mat[0], R0: f.mat[1], sep: 'none', posLeft: f.mode === 'elec', chg: r, c: [1, 1] };
    } else sys = st.mode === 'cell' ? galvanic(st) : electrolysis(st);
    Pt = []; Bub = [];
  }
  // 流れた電子 Q〔mol〕を、反応の順に割り当てる。使いきったら次の反応へ移る
  function share(L, q) { const out = []; let r = q; for (const x of L) { const e = Math.min(r, x.cap ?? Infinity); out.push([x, e]); r -= e; if (r <= 1e-12) break; } return { out, rest: r, now: out[out.length - 1]?.[0] || L[0] }; }
  function amount() {
    const q = sys.flow ? st.I * st.min * 60 / F : 0;
    if (sys.fix) return { q, L: share(sys.L, q), R: share(sys.Rr, q), dead: false };
    if (sys.mode === 'cell') { const cap = Math.min(...[...sys.L, ...sys.Rr].map((x) => x.cap ?? Infinity)), Q = Math.min(q, cap); return { q: Q, L: share(sys.L, Q), R: share(sys.Rr, Q), dead: sys.flow && q >= cap }; }
    return { q, L: share(sys.L, q), R: share(sys.Rr, q), dead: false };
  }
  const sum = (P, f) => P.out.reduce((s, [x, e]) => s + f(x) * e, 0);

  /* ---------- 文字の情報 ---------- */
  const row = (k, v) => `<div class="g-r"><span>${k}</span><b>${v}</b></div>`;
  const role = (left) => (sys.mode === 'cell' ? (left === sys.posLeft ? '正極' : '負極') : left ? (sys.chg ? '陰極（負極）' : '陽極') : sys.chg ? '陽極（正極）' : '陰極');
  const flip = (eq) => { const [a, b] = eq.split(' → '); return `${b} → ${a}`; };
  const eqOf = (x) => (sys.chg ? flip(x.eq) : x.eq);
  const isOx = (left) => (sys.mode === 'cell' ? left !== sys.posLeft : sys.chg ? !left : left);
  function ph(side) {   // 溶液の H⁺ の量から pH を見積もる
    if (sys.fix || sys.mode !== 'elec') return null;
    const h0 = (SOL[st.sol][6] || 0) * st.c * VOL, a = amount(), d = sum(a.L, (x) => x.dH || 0), k = sum(a.R, (x) => x.dH || 0), V = st.sep === 'cat' ? VOL / 2 : VOL, n = st.sep === 'cat' ? h0 / 2 + (side ? k : d) : h0 + d + k, c = n / V;
    if (Math.abs(c) < 1e-6) return 7; return c > 0 ? Math.max(0, -Math.log10(c)) : Math.min(14, 14 + Math.log10(-c));
  }
  function info() {
    const o = $('#kOut'); if (!o || !sys) return;
    if (!sys.flow) { o.innerHTML = `<b>電流は流れない</b><p>${sys.why}</p>`; Lab.value('起電力 0 V'); return; }
    const a = amount(), g = [], one = (P, left) => {
      const dm = sum(P, (x) => x.dm || 0) * (sys.chg ? -1 : 1), gs = P.out.filter(([x, e]) => x.gas && e > 0), gi = P.out.filter(([x, e]) => x.gasIn && e > 0);
      g.push(`<div class="k-half ${isOx(left) ? 'ox' : 'rd'}"><div><b>${role(left)}</b><em>${isOx(left) ? '酸化' : '還元'}</em></div><p>${eqOf(P.now)}</p>${Math.abs(dm) > 1e-9 ? row(sys.fix || dm ? '電極の質量' : '', `${dm > 0 ? '＋' : '−'} ${sig(Math.abs(dm))} g`) : ''}${gs.map(([x, e]) => row(`${x.gas[0]} の発生`, `${sig(x.gas[1] * e)} mol・${sig(x.gas[1] * e * 22.4)} L`)).join('')}${gi.map(([x, e]) => row(`${x.gasIn[0]} の消費`, `${sig(x.gasIn[1] * e)} mol・${sig(x.gasIn[1] * e * 22.4)} L`)).join('')}${P.out.filter(([x, e]) => x.prod && e > 0).map(([x, e]) => row(`${x.prod[0]} の生成`, `${sig(x.prod[1] * e)} g`)).join('')}</div>`);
    };
    one(a.L, true); one(a.R, false);
    const pH = [ph(0), ph(1)], t = st.min;
    o.innerHTML = `<b>${sys.mode === 'cell' ? `起電力 ${sys.V.toFixed(2)} V` : sys.chg ? '充電' : `分解に必要な電圧 約 ${sys.V.toFixed(1)} V`}</b>${sys.fix?.vn ? `<p>${sys.fix.vn}</p>` : sys.mode === 'elec' && !sys.chg ? '<p>理論上の最小値です。実際には、これより大きい電圧が必要です。</p>' : ''}
      ${sys.fix ? `<p>全体：${sys.chg ? flip(sys.fix.all) : sys.fix.all}</p>` : ''}
      ${row('時間', `${Math.floor(t)} 分 ${String(Math.round(t % 1 * 60) % 60).padStart(2, '0')} 秒`)}${row('流れた電気量', `${sig(a.q * F)} C`)}${row('流れた電子', `${sig(a.q)} mol`)}${g.join('')}
      ${sys.fix?.liq ? row('電解液の質量', `${sys.chg ? '＋' : '−'} ${sig(Math.abs(sys.fix.liq) * a.q)} g`) : ''}${sys.fix?.water ? row('できた水', `${sig(sys.fix.water * a.q * 18)} g`) : ''}${pH[0] != null && !['NaCl', 'KI'].includes(st.sol) || pH[0] != null && st.sep === 'cat' ? row(st.sep === 'cat' ? '陰極側の pH（約）' : 'pH（約）', (st.sep === 'cat' ? pH[1] : pH[0]).toFixed(1)) : ''}
      ${a.dead ? '<p><b class="in">反応するイオンがなくなり、電流が止まりました。</b></p>' : ''}${[a.L, a.R].filter((P) => P.out.length > 1).map((P) => `<p><b class="in">${P.out[0][0].use} がなくなり、次の反応に移りました。</b></p>`).join('')}
      ${(sys.chg ? ['外部の電源で、放電と逆向きに電子を流します。電池の負極は電源の負極に、正極は電源の正極につなぎます。'] : sys.notes).map((n) => `<p>${n}</p>`).join('')}`;
    Lab.value(sys.mode === 'cell' ? `起電力 ${sys.V.toFixed(2)} V　${st.I.toFixed(1)} A` : `${st.I.toFixed(1)} A・${Math.floor(t)} 分　e⁻ ${sig(a.q)} mol`);
  }

  /* ---------- 図 ---------- */
  const rnd = (a, b) => a + Math.random() * (b - a);
  function draw(g, w, h, dt, t) {
    const a = amount(), on = sys.flow && !a.dead && st.run;
    if (on) { st.min = Math.min(180, st.min + dt * st.sp * 1.2); if (t - lastBoard > 0.25) { lastBoard = t; info(); const el = $('#kCtl [aria-label="時間"]'); if (el && document.activeElement !== el) { el.value = st.min; syncRangeFill(el); el.closest('.size-card').querySelector('output').innerHTML = fmtT(st.min); } } }
    const big = w > 520, card = big ? 84 : 62, bw = Math.min(w - 40, 560), bx = (w - bw) / 2, by = big ? h * 0.3 + 6 : h * 0.27, bh = h - card - 22 - by, two = sys.sep === 'bridge', gap = two ? bw * 0.14 : 0;
    const cxL = bx + (two ? (bw - gap) / 4 : bw * 0.23), cxR = bx + bw - (two ? (bw - gap) / 4 : bw * 0.23), ew = big ? 40 : 26, et = by - (big ? 46 : 26), eb = by + bh - (big ? 34 : 18), ly = by + 20, mid = bx + bw / 2;
    // 溶液
    const qL = sum(a.L, (x) => 0), used = (sideR) => { if (sys.fix) return 0; const L = sideR ? a.R : a.L, x = L.out.find(([y]) => y.cap && isFinite(y.cap)); return x ? Math.min(1, x[1] / x[0].cap) : 0; };
    const tint = (sideR) => { if (sys.fix) return sys.fix.hot ? 'rgba(255,120,40,.42)' : null; const k = sideR ? sys.solR : sys.solL, c = sys.c[sideR ? 1 : 0], rgb = SOL[k][5]; if (!rgb) return null; const u = sys.mode === 'elec' ? used(true) : used(sideR); return `rgba(${rgb},${(0.12 + 0.36 * Math.min(1, c) * (1 - u)).toFixed(3)})`; };
    const tank = (x, W, sideR, whole) => {
      g.save(); rr(x, by, W, bh, 20); g.clip(); g.fillStyle = C.water; g.fillRect(x, ly, W, bh); const c1 = tint(whole ? false : sideR), c2 = tint(true);
      if (whole && sys.sep !== 'none') { if (c1) { g.fillStyle = c1; g.fillRect(x, ly, W / 2, bh); } if (c2) { g.fillStyle = c2; g.fillRect(x + W / 2, ly, W / 2, bh); } } else if (c1 || c2) { g.fillStyle = c1 || c2; g.fillRect(x, ly, W, bh); }
      if (!sys.fix && st.sol === 'KI' && sys.mode === 'elec' && a.q > 0) { const q = g.createRadialGradient(cxL, ly + bh / 2, 8, cxL, ly + bh / 2, 60 + Math.min(1, a.q * 20) * bw * 0.22); q.addColorStop(0, 'rgba(140,70,15,.8)'); q.addColorStop(1, 'rgba(140,70,15,0)'); g.fillStyle = q; g.fillRect(x, ly, W, bh); }
      if (sys.fix?.hot) { g.fillStyle = 'rgba(255,190,70,.18)'; g.fillRect(x, by + bh * 0.6, W, bh); }
      g.restore(); g.strokeStyle = C.glass; g.lineWidth = 3; g.beginPath(); g.moveTo(x, by - 6); g.lineTo(x, by + bh - 18); g.arcTo(x, by + bh, x + 18, by + bh, 18); g.lineTo(x + W - 18, by + bh); g.arcTo(x + W, by + bh, x + W, by + bh - 18, 18); g.lineTo(x + W, by - 6); g.stroke();
    };
    if (two) { tank(bx, (bw - gap) / 2, false); tank(bx + (bw + gap) / 2, (bw - gap) / 2, true); } else tank(bx, bw, false, true);
    // 仕切り
    if (sys.sep === 'porous') { g.fillStyle = '#b98a5e'; rr(mid - 6, by + 4, 12, bh - 6, 4); g.fill(); g.fillStyle = 'rgba(255,255,255,.35)'; for (let y = by + 14; y < by + bh - 8; y += 13) { g.beginPath(); g.arc(mid + ((y / 13) % 2 > 1 ? 2 : -2), y, 1.6, 0, 7); g.fill(); } }
    if (sys.sep === 'cat') { g.strokeStyle = C.purple; g.lineWidth = 4; g.setLineDash([9, 6]); g.beginPath(); g.moveTo(mid, by + 4); g.lineTo(mid, by + bh - 4); g.stroke(); g.setLineDash([]); if (big) text('陽イオン交換膜', mid, by - 8, { s: 12, c: C.purple, w: 600 }); }
    if (two) { const x0 = mid - gap / 2 - (big ? 34 : 18), x1 = mid + gap / 2 + (big ? 34 : 18), yb = by + bh * 0.52, yt = by - 14; g.lineWidth = big ? 22 : 14; g.strokeStyle = C.glass; const pth = () => { g.beginPath(); g.moveTo(x0, yb); g.lineTo(x0, yt + 18); g.arcTo(x0, yt, x0 + 18, yt, 18); g.lineTo(x1 - 18, yt); g.arcTo(x1, yt, x1, yt + 18, 18); g.lineTo(x1, yb); g.stroke(); }; g.lineCap = 'butt'; pth(); g.lineWidth -= 5; g.strokeStyle = C.dark ? '#5a5140' : '#efe3c4'; pth(); g.lineCap = 'round'; if (big) text('塩橋', mid, yt, { s: 12, w: 700, c: C.dark ? '#ffe9b8' : '#6d5a2c' }); }
    // 導線と電源・電球
    const wy = big ? 46 : 24, wire = [[cxL, et], [cxL, wy], [mid - 44, wy], [mid + 44, wy], [cxR, wy], [cxR, et]]; g.strokeStyle = C.metal; g.lineWidth = 3; g.beginPath(); wire.forEach((p, i) => (i ? g.lineTo(...p) : g.moveTo(...p))); g.stroke();
    const cur = on ? 1 : 0;
    if (sys.mode === 'cell') { const glow = on ? Math.min(1, sys.V / 2) : 0; if (glow) { const q = g.createRadialGradient(mid, wy, 4, mid, wy, 44); q.addColorStop(0, `rgba(255,214,70,${0.75 * glow + 0.1})`); q.addColorStop(1, 'rgba(255,214,70,0)'); g.fillStyle = q; g.beginPath(); g.arc(mid, wy, 44, 0, 7); g.fill(); } g.fillStyle = glow ? '#ffe37a' : C.dark ? '#33363f' : '#eef0f4'; g.beginPath(); g.arc(mid, wy, big ? 18 : 14, 0, 7); g.fill(); g.strokeStyle = C.metal; g.lineWidth = 2.5; g.stroke(); g.strokeStyle = glow ? '#d9860b' : C.label2; g.lineWidth = 2; g.beginPath(); g.moveTo(mid - 8, wy + 5); g.lineTo(mid - 3, wy - 5); g.lineTo(mid + 3, wy + 5); g.lineTo(mid + 8, wy - 5); g.stroke(); } else {
      g.fillStyle = C.dark ? '#2b2e37' : '#ffffff'; rr(mid - 42, wy - 18, 84, 36, 12); g.fill(); g.strokeStyle = C.metal; g.lineWidth = 2; g.stroke(); const pl = !sys.chg; text(pl ? '＋' : '−', mid - 28, wy, { s: 17, w: 800, c: pl ? C.red : C.blue }); text(pl ? '−' : '＋', mid + 28, wy, { s: 17, w: 800, c: pl ? C.blue : C.red }); text('電源', mid, wy, { s: 12, w: 600 });
    }
    // 電極：析出で太り、溶けると細る
    const ele = (cx, m, P, left) => {
      const fx = sys.fix, dm = sum(P, (x) => x.dm || 0) * (sys.chg ? -1 : 1), col = fx ? fx.col[left ? 0 : 1] : colOf(m), s = Math.max(-0.5, Math.min(0, dm / 14)), W = ew * (1 + (P.now?.kind === 'dis' ? s : 0));
      const gr = g.createLinearGradient(cx - W / 2, 0, cx + W / 2, 0); gr.addColorStop(0, col); gr.addColorStop(0.35, '#ffffff'); gr.addColorStop(0.5, col); gr.addColorStop(1, col);
      const dep = P.out.filter(([x, e]) => (x.kind === 'dep') && e > 0); let th = 0; if (dep.length || sys.chg && P.now.kind === 'dep') { { const z = Math.abs(sum(P, (x) => (x.kind === 'dep' ? x.dm : 0))) * (fx ? 1.2 : 2.4); th = sys.chg ? Math.max(0, 15 - z) : Math.min(16, 2 + z); } g.fillStyle = P.now.kind === 'dep' ? P.now.col : dep[0][0].col; g.beginPath(); for (let y = ly + 6; y <= eb + th * 0.6; y += 7) { const z = th * (0.7 + 0.3 * Math.sin(y * 1.7)); g.roundRect(cx - W / 2 - z, y - 4, W + 2 * z, 9, 4); } g.fill(); }
      g.fillStyle = col; rr(cx - W / 2, et, W, eb - et, 6); g.fill(); g.globalAlpha = 0.28; g.fillStyle = gr; rr(cx - W / 2, et, W, eb - et, 6); g.fill(); g.globalAlpha = 1;
      if (P.now?.kind === 'dis' && s < -0.02) { g.fillStyle = C.water; }
      if (P.now?.kind === 'liq' && a.q > 0) { g.fillStyle = P.now.col; const z = Math.min(26, 5 + a.q * 60); rr(cx - z * 1.4 - 14, st.fix === 'alL' ? by + bh - 6 - z * 0.7 : ly + 3, z * 2.8 + 28, z * 0.7, 8); g.fill(); }
      const lx = left ? cx - W / 2 - 10 - th * 0 : cx + W / 2 + 10; text(fx ? m : m, lx, et + 10, { s: big ? 16 : 13, w: 700, c: C.label, a: left ? 'right' : 'left' }); text(role(left).replace(/（.*/, ''), lx, et + (big ? 30 : 25), { s: big ? 13 : 11, w: 600, c: isOx(left) ? C.red : C.blue, a: left ? 'right' : 'left' });
      return { cx, W: W + 2 * th };
    };
    const EL = ele(cxL, sys.L0, a.L, true), ER = ele(cxR, sys.R0, a.R, false);
    if (!sys.flow) { text('電流は流れない', mid, by + bh * 0.5, { s: 18, w: 700, c: C.red, halo: 1 }); }
    // 導線の電子：酸化が起こる極から、還元が起こる極へ
    const dir = isOx(true) ? 1 : -1, seg = wire.slice(1).map((p, i) => Math.hypot(p[0] - wire[i][0], p[1] - wire[i][1])), Ls = seg.reduce((x, y) => x + y, 0);
    if (cur) { eT = (eT + dt * dir * (36 + 26 * st.I)) % Ls; const n = Math.round(Ls / 38); for (let k = 0; k < n; k++) { let d = ((eT + k * Ls / n) % Ls + Ls) % Ls, i = 0; while (i < seg.length - 1 && d > seg[i]) d -= seg[i++]; if (i === 2) continue; const f = d / seg[i], x = wire[i][0] + (wire[i + 1][0] - wire[i][0]) * f, y = wire[i][1] + (wire[i + 1][1] - wire[i][1]) * f; ball(x, y, 9, C.yellow, 0.25); ball(x, y, big ? 5.4 : 4.4, C.dark ? '#ffd60a' : '#f0a800'); if (big) text('−', x, y, { s: 10, w: 800, c: '#5a3d00' }); }
      const x0 = dir > 0 ? cxL + 16 : cxL + 86; if (big) { arrow(x0 + 8, wy + 20, x0 + 8 + 62 * dir, wy + 20, C.orange, 2.2); text('e⁻', x0 + 8 + 31 * dir, wy + 34, { s: 13, w: 700, c: C.orange }); const r = cxR - 100, i0 = dir > 0 ? r + 72 : r + 10; arrow(i0, wy + 20, i0 - 62 * dir, wy + 20, C.red, 2.2); text('電流', i0 - 31 * dir, wy + 34, { s: 12, w: 700, c: C.red }); } }
    // イオン
    const toR = isOx(true) ? 1 : -1, list = [];                       // 陽イオンは還元される極へ向かう
    const zone = two ? [[bx + 14, mid - gap / 2 - 14], [mid + gap / 2 + 14, bx + bw - 14]] : [[bx + 14, sys.sep === 'none' ? bx + bw - 14 : mid - 14], [sys.sep === 'none' ? bx + 14 : mid + 14, bx + bw - 14]];
    if (!Pt.length) { const add = (ion, q, z, n) => { for (let i = 0; i < n; i++) Pt.push({ ion, q, z, x: rnd(...zone[z]), y: rnd(ly + 16, by + bh - 16), a: rnd(0, 6.28) }); }, N = big ? 7 : 4;
      if (sys.fix) sys.ions.forEach(([i, q]) => add(i, q, 0, N * (sys.ions.length < 2 ? 1.6 : 1))); else [[sys.solL, 0], ...(sys.sep === 'none' ? [] : [[sys.solR, 1]])].forEach(([k, z]) => { const s = SOL[k], c = Math.max(0.35, Math.min(1.4, sys.c[z])); add(s[1], 1, z, Math.round(N * c * (s[2] > 1 ? 1.4 : 1))); add(s[3], -1, z, Math.round(N * c * (s[4] > 1 ? 1.4 : 1))); }); }
    const nowL = a.L.now, nowR = a.R.now, eat = (ion) => [nowL, nowR].find((x) => x && x.use === ion), born = [];
    Pt = Pt.filter((p) => {
      p.a += rnd(-1, 1) * dt * 6; const v = cur * p.q * toR * (15 + 7 * st.I); p.x += (Math.cos(p.a) * 13 + v) * dt; p.y += Math.sin(p.a) * 13 * dt; p.y = Math.max(ly + 12, Math.min(by + bh - 14, p.y)); p.f = Math.min(1, (p.f ?? 1) + dt * 2);
      const cross = sys.sep === 'porous' || (sys.sep === 'cat' && p.q > 0), [x0, x1] = zone[p.z];
      if (p.x > x1) { if (cross && p.z === 0 && p.q * toR > 0 && cur) p.z = 1, p.x = zone[1][0]; else p.x = x1; } if (p.x < x0) { if (cross && p.z === 1 && p.q * toR < 0 && cur) p.z = 0, p.x = zone[0][1]; else p.x = x0; }
      // 電極に着いたイオンが、電子を受け取る・渡す
      if (cur) for (const [E, now] of [[EL, nowL], [ER, nowR]]) if (now?.use === p.ion && Math.abs(p.x - E.cx) < E.W / 2 + 9) { born.push([p.ion, p.q, now]); return false; }
      return true;
    });
    born.forEach(([ion, q]) => { const src = [[EL, nowL, 0], [ER, nowR, 1]].find(([, n]) => n?.add === ion), z = src ? (sys.sep === 'none' ? 0 : src[2]) : eat(ion) === nowL ? 0 : sys.sep === 'none' ? 0 : 1, u = sys.fix ? 0 : Math.max(used(false), used(true)); if (!src && u > 0.02 && Math.random() < u * 1.2) return; Pt.push({ ion, q, z, x: src ? src[0].cx + (src[2] ? -1 : 1) * (src[0].W / 2 + 12) : rnd(...zone[z]), y: rnd(ly + 20, eb), a: rnd(0, 6.28), f: src ? 1 : 0 }); });
    // 溶け出す・生じるイオンは、一定の数まで増やす
    if (cur) [[EL, nowL, 0], [ER, nowR, 1]].forEach(([E, n, z]) => { if (n?.add && Math.random() < dt * 0.9 * st.I && Pt.filter((p) => p.ion === n.add).length < (big ? 15 : 8)) Pt.push({ ion: n.add, q: /⁺/.test(n.add) ? 1 : -1, z: sys.sep === 'none' ? 0 : z, x: E.cx + (z ? -1 : 1) * (E.W / 2 + 12), y: rnd(ly + 18, eb), a: rnd(0, 6.28) }); });
    Pt.forEach((p) => { const r = big ? 14 : 9.5; ball(p.x, p.y, r, ION[p.ion] || C.gray, 0.92 * (p.f ?? 1)); text(p.ion, p.x, p.y + 0.5, { s: big ? (p.ion.length > 4 ? 9 : 11) : 7.5, w: 700, c: '#fff' }); });
    if (two && cur && big) { const k = (t * 14) % 26; [0, 1, 2].forEach((i) => { const f = (k + i * 26) / 78; const xa = mid - gap / 2 + 4, xb = mid + gap / 2 - 4; ball(toR > 0 ? xa + (xb - xa) * f : xb - (xb - xa) * f, by - 20, 3.4, ION['K⁺']); ball(toR > 0 ? xb - (xb - xa) * f : xa + (xb - xa) * f, by - 7, 3.4, ION['NO₃⁻']); }); }
    // 気体の泡（燃料電池では吹きこまれる）
    if (cur) [[EL, nowL], [ER, nowR]].forEach(([E, n], i) => { const G = n?.gas || n?.gasIn; if (G && Math.random() < dt * (5 + 9 * st.I) * G[1] * 2) Bub.push({ x: E.cx + (Math.random() < 0.5 ? -1 : 1) * (E.W / 2 + 4), y: rnd(ly + 40, eb), r: rnd(2.5, 5), n: G[0], top: true }); });
    Bub = Bub.filter((b) => { b.y -= dt * (44 + b.r * 6); b.x += Math.sin(b.y * 0.12) * dt * 12; g.strokeStyle = b.n === 'Cl₂' ? '#7ba51e' : C.dark ? 'rgba(255,255,255,.85)' : 'rgba(40,90,170,.7)'; g.fillStyle = b.n === 'Cl₂' ? 'rgba(190,220,70,.55)' : 'rgba(255,255,255,.4)'; g.lineWidth = 1.3; g.beginPath(); g.arc(b.x, b.y, b.r, 0, 7); g.fill(); g.stroke(); return b.y > ly + 3; });
    [[EL, nowL, -1], [ER, nowR, 1]].forEach(([E, n, d]) => { const G = n?.gas || n?.gasIn; if (G && sys.flow) text(n.gasIn ? `${G[0]} を送る` : `${G[0]}↑`, E.cx + d * -1 * (E.W / 2 + (big ? 34 : 20)), by - (big ? 6 : 4), { s: big ? 14 : 11, w: 700, c: C.green, halo: 1 }); });
    // 溶液の名前
    if (big) { const lab = (k) => (sys.fix ? sys.fix.sol : `${SOL[k][0]}`); if (sys.fix || sys.sep === 'none' || sys.solL === sys.solR) text(lab(sys.solL), mid, by + bh - 12, { s: 12, w: 600, halo: 1 }); else { text(lab(sys.solL), cxL, by + bh - 12, { s: 12, w: 600, halo: 1 }); text(lab(sys.solR), cxR, by + bh - 12, { s: 12, w: 600, halo: 1 }); } }
    // 半反応
    if (sys.flow) [[true, a.L], [false, a.R]].forEach(([left, P]) => { const W = w / 2 - 14, x = left ? 8 : w / 2 + 6, y = h - card; g.fillStyle = C.card; rr(x, y, W, card - 6, 18); g.fill(); text(`${role(left)}　${isOx(left) ? '酸化' : '還元'}`, x + W / 2, y + (big ? 20 : 15), { s: big ? 13 : 11, w: 700, c: isOx(left) ? C.red : C.blue }); const e = eqOf(P.now).replace(/（.*/, ''), size = Math.min(big ? 17 : 12, (W - 12) / (e.length * 0.62)); if (e.length * 0.62 * 10.5 > W - 12) { const [p, q] = e.split(' → '); text(p, x + W / 2, y + card * 0.5, { s: 10.5, w: 600, c: C.label }); text('→ ' + q, x + W / 2, y + card * 0.72, { s: 10.5, w: 600, c: C.label }); } else text(e, x + W / 2, y + card * 0.6, { s: size, w: 600, c: C.label }); });
  }

  /* ---------- パネル ---------- */
  const fmtT = (v) => `${Math.floor(v)} 分`;
  function spec() {
    const mat = (L) => L.map((k) => [k, `${nmOf(k)} ${k}`]), sols = (L) => L.map((k) => [k, fsol[k]]), c = (k, label) => ({ k, label, min: 0.1, max: 2, step: 0.1, fmt: (v) => `${v.toFixed(1)} mol/L` });
    const S0 = [{ seg: 'mode', o: [['cell', '電池'], ['elec', '電気分解']] }, { h: st.mode === 'cell' ? '有名な電池' : '有名な電気分解' }, { chips: 'pre', o: PRE[st.mode].map(([n], i) => [i, n]) }];
    if (st.fix && FIX[st.fix].rev) S0.push({ seg: 'chg', o: [[false, '放電'], [true, '充電']] });
    S0.push({ k: 'I', label: '電流', min: 0.5, max: 5, step: 0.1, fmt: (v) => `${v.toFixed(1)} A` }, { k: 'min', label: '時間', min: 0, max: 180, step: 1, fmt: fmtT }, { seg: 'sp', o: [[1, '標準'], [5, '5 倍'], [20, '20 倍']] }, { btn: () => (st.run ? '一時停止' : '電流を流す'), icon: 'i-bolt', on: () => { st.run = !st.run; info(); } }, { out: 'kOut' });
    const E = ['Mg', 'Al', 'Zn', 'Fe', 'Ni', 'Sn', 'Pb', 'Cu', 'Ag', 'Pt', 'C'], add = !st.fix, K_ = (k) => (add ? k : '_' + k);   // 組み立てが決まっている電池からは、選んだ部品を入れて組み立てに移る
    if (st.mode === 'cell') { S0.push({ h: '自分で組み立てる：左の電極' }, { chips: K_('eL'), o: mat(E) }, { h: '左の溶液' }, { chips: K_('sL'), o: sols(['ZnSO4', 'CuSO4', 'NiSO4', 'FeSO4', 'AgNO3', 'H2SO4', 'NaCl']) }); if (add) S0.push(c('cL', '左の溶液の濃度'));
      S0.push({ h: '仕切り' }, { seg: K_('sep'), o: [['none', 'なし'], ['porous', '素焼き板'], ['bridge', '塩橋']] }, { h: '右の電極' }, { chips: K_('eR'), o: mat(E) }); if (!add || st.sep !== 'none') { S0.push({ h: '右の溶液' }, { chips: K_('sR'), o: sols(['CuSO4', 'ZnSO4', 'NiSO4', 'FeSO4', 'AgNO3', 'H2SO4', 'NaCl']) }); if (add) S0.push(c('cR', '右の溶液の濃度')); }
      S0.push({ foot: '起電力は 25 ℃ の標準電極電位と濃度から求めた値です。水溶液の体積は 0.50 L ずつとしています。溶けている酸素の影響は考えていません。' }); } else {
      S0.push({ h: '自分で組み立てる：陽極' }, { chips: K_('eL'), o: mat(['Pt', 'C', 'Cu', 'Ag', 'Ni', 'Zn', 'Fe']) }, { h: '陰極' }, { chips: K_('eR'), o: mat(['Pt', 'C', 'Cu', 'Ag', 'Ni', 'Fe']) }, { h: '電解液' }, { chips: K_('sol'), o: sols(['NaOH', 'H2SO4', 'Na2SO4', 'NaCl', 'HCl', 'KI', 'CuSO4', 'CuCl2', 'AgNO3', 'NiSO4', 'ZnSO4']) }); if (add) S0.push(c('c', '濃度')); S0.push({ h: '仕切り' }, { seg: K_('sep'), o: [['none', 'なし'], ['cat', '陽イオン交換膜']] }, { foot: '電解液の体積は 0.50 L としています。気体の体積は 0 ℃、1.013×10⁵ Pa での値で、水に溶ける分は考えていません。ファラデー定数は 9.65×10⁴ C/mol です。' }); }
    return S0;
  }
  function preset(i) {
    const p = PRE[st.mode][i][1]; st.pre = i; st.min = 0; st.chg = false; st.run = true;
    if (typeof p === 'string') st.fix = p; else { st.fix = null; st.c = 1; Object.assign(st, p); }
  }
  function build() {
    solve();
    const nm = st.pre != null ? PRE[st.mode][st.pre][0] : st.mode === 'cell' ? '組み立てた電池' : '組み立てた電気分解';
    if (tab) { const o = { sub: st.mode === 'cell' ? '電池' : '電気分解', name: nm, en: sys.fix ? sys.fix.sol : st.mode === 'cell' ? `(${!sys.flow ? '' : sys.posLeft ? '＋' : '−'}) ${st.eL} | ${fsol[st.sL]}aq ${st.sep === 'none' ? '|' : `|${st.sep === 'bridge' ? '|' : ''} ${fsol[st.sR]}aq |`} ${st.eR} (${!sys.flow ? '' : sys.posLeft ? '−' : '＋'})` : `陽極 ${st.eL}　陰極 ${st.eR}　${SOL[st.sol][0]}水溶液`, draw }; o.name = nm; if (Lab.on) { Lab._L.cur = o; Lab.board(); } else Lab.open(o); }
    Lab.controls($('#kCtl'), spec(), st, (k) => {
      if (k === 'mode') { preset(0); build(); return; }
      if (k === 'pre') { preset(st.pre); build(); return; }
      if (['I', 'min', 'sp'].includes(k)) { if (k === 'min') Pt = Pt; info(); return; }
      if (k === 'chg') { st.min = 0; build(); return; }
      if (k[0] === '_') { const v = st[k]; delete st[k]; preset(0); st[k.slice(1)] = v; st.pre = null; const top = $('.panes').scrollTop; build(); $('.panes').scrollTop = top; return; }
      st.pre = null; if (k !== 'cL' && k !== 'cR' && k !== 'c') st.min = 0;
      if (['cL', 'cR', 'c'].includes(k)) { solve(); info(); $$('#kCtl .presets')[0].querySelectorAll('.on').forEach((x) => x.classList.remove('on')); return; }
      const top = $('.panes').scrollTop; build(); $('.panes').scrollTop = top;
    });
    info();
  }
  function onTab(on) { tab = on; if (on) build(); }
  function bind() { preset(0); }
  return { bind, onTab, build, preset, galvanic, electrolysis, share, amount, st, PRE, FIX, get sys() { return sys; } };
})();
