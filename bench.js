'use strict';
/* 実験台：ビーカーに分子と試薬を好きなだけ入れ、温度・光・圧力などを選んで、反応が進むかどうかを判定する。
   入れた分子を 1 つずつ主役にして規則を当てはめ、ほかの分子は反応の相手か、試薬と同じ物質として扱う（量の比は考えない）。
   進むときは react.js の規則で動きを再生し、進まないときは「なぜ進まないか」「何が足りないか」を示す。
   判定は、規則（官能基の条件）と COND（試薬と操作の条件）の両方を満たすかどうかで行う */
const Bench = (() => {
  /* ---------- 試薬 ---------- */
  // 記号: [名前, 示性式, 分類, 動きに使う SMILES]
  const R = {
    h2o: ['水', 'H2O', 'acid', 'O'], h2so4c: ['濃硫酸', 'H2SO4', 'acid', 'OS(=O)(=O)O'], h2so4: ['希硫酸', 'H2SO4aq', 'acid', '[OH3+]'], hcl: ['塩酸・塩化水素', 'HCl', 'acid', 'Cl'], hbr: ['臭化水素', 'HBr', 'acid', 'Br'], hno3: ['濃硝酸', 'HNO3', 'acid', 'O[N+](=O)[O-]'], h3po4: ['リン酸', 'H3PO4', 'acid', '[OH3+]'],
    naoh: ['水酸化ナトリウム', 'NaOH', 'acid', '[OH-]'], koh: ['アルコール性 KOH', 'KOH', 'acid', '[OH-]'], nahco3: ['炭酸水素ナトリウム', 'NaHCO3', 'acid', 'OC(=O)[O-]'], nh3: ['アンモニア', 'NH3', 'acid', 'N'],
    h2: ['水素', 'H2', 'gas', '[H][H]'], o2: ['酸素（空気）', 'O2', 'gas', 'O=O'], o3: ['オゾン', 'O3', 'gas', '[O-][O+]=O'], cl2: ['塩素', 'Cl2', 'gas', 'ClCl'], br2: ['臭素・臭素水', 'Br2', 'gas', 'BrBr'], i2: ['ヨウ素', 'I2', 'gas', 'II'], co2: ['二酸化炭素', 'CO2', 'gas', 'O=C=O'], hcn: ['シアン化水素', 'HCN', 'gas', 'C#N'], bf3: ['三フッ化ホウ素', 'BF3', 'gas', 'FB(F)F'],
    cr2o7: ['二クロム酸カリウム', 'K2Cr2O7', 'redox', 'O[Cr](=O)(=O)O'], kmno4: ['過マンガン酸カリウム', 'KMnO4', 'redox'], agnh3: ['アンモニア性硝酸銀', '[Ag(NH3)2]^+', 'redox', 'AG'], fehling: ['フェーリング液', 'Cu^2+', 'redox', '[Cu2+]'], na: ['ナトリウム', 'Na', 'redox', '[Na]'], sn: ['スズ（または鉄粉）', 'Sn', 'redox'], zn: ['亜鉛', 'Zn', 'redox', '[Zn]'], nano2: ['亜硝酸ナトリウム', 'NaNO2', 'redox', '[O-]N=O'],
    meoh: ['メタノール', 'CH3OH', 'org', 'CO'], etoh: ['エタノール', 'C2H5OH', 'org', 'CCO'], proh: ['1-プロパノール', 'C3H7OH', 'org', 'CCCO'], hcooh: ['ギ酸', 'HCOOH', 'org', 'OC=O'], acoh: ['酢酸', 'CH3COOH', 'org', 'CC(=O)O'], bzoh: ['安息香酸', 'C6H5COOH', 'org', 'OC(=O)c1ccccc1'], sal: ['サリチル酸', 'C6H4(OH)COOH', 'org', 'OC(=O)c1ccccc1O'], hcho: ['ホルムアルデヒド', 'HCHO', 'org', 'C=O'], anil: ['アニリン', 'C6H5NH2', 'org', 'Nc1ccccc1'], ac2o: ['無水酢酸', '(CH3CO)2O', 'org', 'CC(=O)OC(C)=O'], propene: ['プロペン', 'C3H6', 'org', 'C=CC'], phona: ['ナトリウムフェノキシド', 'C6H5ONa', 'org', '[O-]c1ccccc1'], gly: ['グリシン', 'H2NCH2COOH', 'org', 'NCC(=O)O'], ala: ['アラニン', 'C3H7NO2', 'org', 'C[C@H](N)C(=O)O'],
    ni: ['ニッケル・白金', 'Ni', 'cat', '[Ni][Ni]'], fe: ['鉄・塩化鉄(III)', 'Fe', 'cat', 'Cl[Fe](Cl)Cl'], fe3o4: ['四酸化三鉄', 'Fe3O4', 'cat'], zno: ['ZnO・Cu', 'ZnO', 'cat'], mno2: ['MnO₂・KI', 'MnO2', 'cat'], hg: ['水銀(II)塩', 'HgSO4', 'cat', '[Hg2+]'], znac: ['酢酸亜鉛', 'Zn(CH3COO)2', 'cat', '[Zn2+]'], cucl: ['塩化銅(I)', 'CuCl', 'cat', '[Cu+]'], pd: ['PdCl₂・CuCl₂', 'PdCl2', 'cat'], v2o5: ['五酸化二バナジウム', 'V2O5', 'cat'], init: ['重合開始剤', 'R•', 'cat', '[CH3]'], p4o10: ['十酸化四リン', 'P4O10', 'cat'], dcc: ['縮合剤', '縮合剤', 'cat'],
    agp: ['銀イオン', 'Ag^+', 'test', '[Ag+]'], cup: ['銅(II)イオン', 'Cu^2+', 'test', '[Cu2+]'], znp: ['亜鉛イオン', 'Zn^2+', 'test', '[Zn2+]'], fecl3: ['塩化鉄(III)水溶液', 'FeCl3aq', 'test'], cacl: ['さらし粉水溶液', 'CaCl(ClO)', 'test'], nin: ['ニンヒドリン', 'ニンヒドリン', 'test']
  };
  const CAT = [['acid', '酸・塩基', 'i-drop', '#ff375f', '#ff6b4a'], ['gas', 'ハロゲン・気体', 'i-bubbles', '#0a84ff', '#4cc3ff'], ['redox', '酸化・還元', 'i-redox', '#ff8a00', '#ffb83d'], ['org', '有機化合物', 'i-hex', '#1fae5b', '#58d97f'], ['cat', '触媒', 'i-cat', '#6a5cff', '#a58bff'], ['test', '検出', 'i-tube', '#0fa3b1', '#4fd8d8']];
  const T = [[0, '氷冷'], [25, '常温'], [60, '温める'], [80, '湯浴'], [100, '沸騰'], [135, '加熱'], [165, '強く加熱'], [300, '高温'], [500, '赤熱']];
  const FLAG = [['uv', '紫外線', 'i-sun'], ['press', '高圧', 'i-press'], ['spark', '点火', 'i-flame'], ['amp', '通電', 'i-bolt']];

  /* ---------- 反応ごとの条件 ---------- */
  // r：必要な試薬（配列は「どれか 1 つ」）、c：相手の選び方、t：温度の範囲 [℃]、uv・press・spark・amp：操作
  const f1 = (r, o = {}) => [{ c: 0, r, ...o }], W = [60, 110];
  const COND = {
    burn: f1(['o2'], { spark: 1 }), sub: [{ c: 0, r: ['cl2'], uv: 1 }, { c: 1, r: ['br2'], uv: 1 }], bzl: [{ c: 0, r: ['cl2'], uv: 1 }, { c: 1, r: ['br2'], uv: 1 }], bhc: f1(['cl2'], { uv: 1 }),
    h2: f1(['h2', 'ni']), ynh2: f1(['h2', 'ni']), co: f1(['h2', 'ni']), arh2: f1(['h2', 'ni'], { press: 1, t: [130, 350] }), x2: [{ c: 0, r: ['br2'] }, { c: 1, r: ['cl2'] }], ynx2: [{ c: 0, r: ['br2'] }, { c: 1, r: ['cl2'] }], hx: [{ c: 0, r: ['hcl'] }, { c: 1, r: ['hbr'] }],
    aq: f1([['h3po4', 'h2so4']], { t: [60, 350] }), o3: f1(['o3', 'zn']), poly: f1(['init']), wacker: f1(['o2', 'pd'], { t: [60, 140] }), ynaq: f1(['hg', 'h2so4']), ynhy: [{ c: 0, r: ['hcl', 'hg'] }, { c: 1, r: ['hbr', 'hg'] }], ynac: f1(['acoh', 'znac'], { t: [60, 300] }), yncn: f1(['hcn', 'cucl']), tri: f1(['fe'], { t: [400, 700] }), acag: f1(['agnh3']),
    no2: f1(['hno3', 'h2so4c'], { t: [50, 110] }), arx: [{ c: 0, r: ['cl2', 'fe'] }, { c: 1, r: ['br2', 'fe'] }], so3h: f1(['h2so4c'], { t: [60, 180] }), cumene: f1(['propene', ['h3po4', 'h2so4c']], { t: [60, 300] }), cumox: f1(['o2'], { t: [80, 140] }), cumac: f1(['h2so4'], { t: [25, 110] }), kmno4: f1(['kmno4'], { t: [60, 140] }),
    red: f1(['sn', 'hcl'], { t: [60, 140] }), diazo: f1(['nano2', 'hcl'], { t: [-10, 5] }), azo: f1(['phona'], { t: [-10, 5] }), dzw: f1(['h2o'], { t: [20, 110] }), br3: f1(['br2']), kolbe: f1(['co2'], { press: 1, t: [100, 200] }), phco2: f1(['co2', 'h2o'], { t: [-10, 90] }), fuse: f1(['naoh'], { t: [290, 360] }), dow: f1(['naoh'], { t: [290, 360], press: 1 }),
    oxal: f1(['cr2o7', 'h2so4'], { t: W }), oxald: f1([['cr2o7', 'kmno4'], 'h2so4'], { t: W }), dehy: f1(['h2so4c'], { t: (g, m) => (Reaction.nH(g, m.C1) >= 2 ? [155, 200] : Reaction.nH(g, m.C1) === 1 ? [95, 200] : [60, 200]) }), ether: f1(['h2so4c'], { t: [125, 145] }), rohx: [{ c: 0, r: ['hbr'], t: [60, 140] }, { c: 1, r: ['hcl'], t: (g, m) => (Reaction.nC(g, m.C1) === 3 ? [20, 110] : [90, 200]) }],
    na: f1(['na'], { t: [-10, 90] }), phna: f1(['naoh']), acna: f1(['naoh']), hcln: f1(['naoh']), hco3: f1(['nahco3']), co2oh: f1(['naoh']),
    este: ['acoh', 'hcooh', 'bzoh', 'sal'].map((x, c) => ({ c, r: [x, 'h2so4c'], t: W })), esta: ['etoh', 'meoh', 'proh'].map((x, c) => ({ c, r: [x, 'h2so4c'], t: W })), ac: f1(['ac2o'], { t: [20, 150] }), nac: f1(['ac2o']),
    ag: f1(['agnh3'], { t: [50, 90] }), feh: f1(['fehling'], { t: [60, 110] }), chi3: f1(['i2', 'naoh'], { t: [50, 90] }), chi3a: f1(['i2', 'naoh'], { t: [50, 90] }), anh: f1(['p4o10'], { t: [60, 350] }), anhi: f1([], { t: [130, 350] }), amid: [{ c: 0, r: ['anil', 'dcc'] }, { c: 0, r: ['anil'], t: [155, 280] }], acam: f1(['nh3']), acph: f1(['acoh']), will: f1(['phona'], { t: W }), phf: f1(['hcho', ['naoh', 'h2so4', 'hcl']], { t: W }), pep: [{ c: 0, r: ['gly', 'dcc'] }, { c: 1, r: ['ala', 'dcc'] }],
    hyd: f1([['h2so4', 'hcl']], { t: W }), amh: f1([['h2so4', 'hcl']], { t: [80, 140] }), sap: f1(['naoh'], { t: W }), ahw: f1(['h2o']), weak: f1(['hcl']), sn2: f1(['naoh'], { t: W }), sn1: f1([['naoh', 'h2o']], { t: [20, 110] }), e2: f1(['koh'], { t: W }), nhcl: f1(['hcl']), free: f1(['naoh']),
    hx0: [{ c: 0, r: ['cl2'], uv: 1 }, { c: 1, r: ['br2'], t: [160, 600] }, { c: 2, r: ['i2'], t: [290, 600] }], nh3: f1(['h2', 'fe3o4'], { press: 1, t: [290, 600] }), h2o2: f1(['mno2']), elec: f1([['naoh', 'h2so4']], { amp: 1 }), ion: f1(['h2o']), nh4: f1(['h2o']), bf3: f1(['bf3']), ag2: f1(['agp']), cu4: f1(['cup']), zn4: f1(['znp']), meoh: f1(['h2', 'zno'], { press: 1, t: [160, 350] }), so2ox: f1(['o2', 'v2o5'], { t: [290, 600] }), so3w: f1(['h2o'])
  };

  /* ---------- 見た目の変化 ---------- */
  // [はじめの色, あとの色, 気体, 沈殿の色, 説明]
  const CL = 'clear', BR = '#c4561f', CR = '#e8791a';
  const OBS = {
    x2: [BR, CL, '', '', '赤褐色の臭素の色がすぐに消えます（C=C の検出）。'], ynx2: [BR, CL, '', '', '赤褐色の臭素の色が消えます。'], arx: [BR, BR, 'HBr', '', 'ハロゲン化水素が発生します。'], br3: [BR, CL, '', '#f4f4f2', '臭素の色が消え、白色の沈殿ができます。'],
    sub: ['#d8e27a', CL, 'HCl', '', '塩素の黄緑色がうすくなっていきます。'], oxal: [CR, '#2f8f5b', '', '', '赤橙色（Cr₂O₇²⁻）から緑色（Cr³⁺）に変わります。'], oxald: [CR, '#2f8f5b', '', '', '赤橙色（Cr₂O₇²⁻）から緑色（Cr³⁺）に変わります。'], kmno4: ['#7b2a8c', CL, '', '#5a4030', '赤紫色が消え、黒褐色の MnO₂ ができます。'],
    ag: [CL, 'mirror', '', '', '試験管の内側に銀が付き、鏡のようになります。'], feh: ['#2463c9', '#3a6fb5', '', '#b8391f', '青色の液から、赤色の酸化銅(I) Cu₂O が沈殿します。'], chi3: ['#9a5b1e', CL, '', '#f2d43a', '特有のにおいをもつ、黄色の沈殿ができます。'], chi3a: ['#9a5b1e', CL, '', '#f2d43a', '特有のにおいをもつ、黄色の沈殿ができます。'],
    na: [CL, CL, 'H₂', '', 'ナトリウムが溶けながら、水素が発生します。'], hco3: [CL, CL, 'CO₂', '', '泡を出して溶けます（カルボン酸の検出）。'], h2o2: [CL, CL, 'O₂', '', '酸素がさかんに発生します。'], elec: [CL, CL, 'H₂・O₂', '', '両方の電極から気体が発生します。'], azo: [CL, '#ee6a1f', '', '#f07a28', '橙赤色のアゾ染料ができます。'], dzw: [CL, CL, 'N₂', '', '窒素が発生します。'],
    no2: ['#f2e6a8', '#efd36a', '', '', '淡黄色で、水より重い油状の液体ができます。'], red: ['#efd36a', CL, '', '', '油状のニトロベンゼンが消えて、均一な液になります。'], cu4: ['#8fc6f2', '#1c3fae', '', '', '淡い青色から、濃い青色（深青色）に変わります。'], acag: [CL, CL, '', '#eeeeea', '白色の沈殿ができます。'], acph: [CL, '#e8edf0', '', '', '水に溶けにくいフェノールが遊離して、白くにごります。'], weak: [CL, CL, '', '#f1f1ee', '水に溶けにくい弱酸が遊離して、白くにごります。'], phco2: [CL, '#e8edf0', '', '', '水に溶けにくいフェノールが遊離して、白くにごります。'], dehy: [CL, CL, 'アルケン', '', '気体または低沸点のアルケンが出てきます。'], este: [CL, CL, '', '', '果実のようなにおいのエステルが、水の上に分かれます。'], esta: [CL, CL, '', '', 'エステルのにおいがします。水には溶けにくいので層に分かれます。'], sap: [CL, CL, '', '', '油状のエステルがなくなり、均一な液になります。'], ac: [CL, CL, '', '#f4f4f4', '冷やすと白色の結晶が出ます。'], nac: [CL, CL, '', '#f4f4f4', '白色の結晶が出ます。'], sn: [CL, CL], burn: [CL, CL, 'CO₂・H₂O', '', '炎を出して燃えます。炭素の割合が大きいほど、すすが多くなります。']
  };

  /* ---------- 分子の特徴 ---------- */
  function feats(g) {
    const A = Reaction.arom(g), f = { arom: A.size > 0, n: g.atoms.length }, { nH, nC, has, acyl, sp3, bondOf } = Reaction, at = (i) => g.atoms[i];
    f.hc = g.atoms.every((a) => a.e === 'C' || a.e === 'H') && g.atoms.some((a) => a.e === 'C');
    g.bonds.forEach((b) => { const cc = at(b.a).e === 'C' && at(b.b).e === 'C'; if (cc && b.o === 2 && !(A.has(b.a) && A.has(b.b))) f.alkene = 1; if (cc && b.o === 3) f.alkyne = 1; });
    g.atoms.forEach((a, i) => {
      if (a.e === 'O' && !a.q && nH(g, i) === 1) { const c = g.adj[i].find((n) => at(n.j).e === 'C')?.j; if (c == null) return; if (acyl(g, c)) f.acid = 1; else if (A.has(c)) f.phenol = 1; else if (sp3(g, c)) f['roh' + Math.max(1, nC(g, c))] = f.roh = 1; }
      if (a.e === 'O' && a.q === -1) { const c = g.adj[i].find((n) => at(n.j).e === 'C')?.j; if (c != null) f[acyl(g, c) ? 'rcoo' : A.has(c) ? 'pho' : 'ro'] = 1; }
      if (a.e === 'C' && acyl(g, i)) { const o1 = g.adj[i].some((n) => at(n.j).e === 'O' && g.bonds[n.k].o === 1), nn = g.adj[i].some((n) => at(n.j).e === 'N'); if (!o1 && !nn) { if (nH(g, i)) { f.cho = 1; if (g.adj[i].some((n) => A.has(n.j))) f.archo = 1; } else if (nC(g, i) === 2) f.ketone = 1; if (g.adj[i].some((n) => at(n.j).e === 'C' && nH(g, n.j) === 3)) f.mek = 1; } if (nn) f.amide = 1; if (g.adj[i].some((n) => at(n.j).e === 'O' && g.bonds[n.k].o === 1 && nC(g, n.j) === 2)) f.ester = 1; if (nH(g, i) && o1) f.formyl = 1; }
      if (a.e === 'N' && !a.q && !g.adj[i].some((n) => acyl(g, n.j) || g.bonds[n.k].o > 1)) { f.amine = 1; if (g.adj[i].some((n) => A.has(n.j))) f.aniline = 1; }
      if (a.e === 'N' && a.q === 1 && has(g, i, 'O', 2)) f.nitro = 1;
      if (a.e === 'N' && a.q === 1 && g.bonds.some((b) => b.o === 3 && (b.a === i || b.b === i))) f.diazo = 1;
      if (['Cl', 'Br', 'I'].includes(a.e) && g.adj[i].length) { const c = g.adj[i][0].j; if (A.has(c)) f.arx = 1; else if (at(c).e === 'C' && sp3(g, c)) f.rx = 1; }
      if (a.e === 'O' && nC(g, i) === 2 && !g.adj[i].some((n) => acyl(g, n.j))) f.ether = 1;
      if (a.e === 'C' && sp3(g, i) && nH(g, i) === 3 && g.adj[i].some((n) => sp3(g, n.j) && has(g, n.j, 'O', 1) && nH(g, n.j) >= 1 && g.adj[n.j].some((x) => at(x.j).e === 'O' && nH(g, x.j)))) f.iodo = 1;
      if (a.e === 'C' && sp3(g, i) && g.adj[i].some((n) => A.has(n.j)) && nH(g, i)) f.side = 1;
    });
    f.alkane = f.hc && g.atoms.every((a, i) => a.e !== 'C' || sp3(g, i));
    f.dull = A.size > 0 && g.atoms.some((a, i) => A.has(i) && g.adj[i].some(({ j }) => !A.has(j) && ((at(j).e === 'N' && at(j).q === 1) || (at(j).e === 'S' && has(g, j, 'O', 2)) || (at(j).e === 'C' && (acyl(g, j) || has(g, j, 'N', 3))))));
    f.nitrile = g.bonds.some((b) => b.o === 3 && new Set([at(b.a).e, at(b.b).e]).size === 2 && [at(b.a).e, at(b.b).e].includes('N'));
    f.trans = f.alkene && f.acid && g.atoms.filter((a, i) => a.e === 'O' && nH(g, i) === 1).length === 2 && g.atoms.length === 12;
    f.amino = f.amine && f.acid; f.ring = A.size;
    return f;
  }

  /* ---------- 規則には当てはまるが、実際には進まない組み合わせ ---------- */
  const EWG = '電子求引性の基があるとベンゼン環の電子が少なくなり、陽イオンの性質をもつ試薬を受け入れにくくなります。この条件では、置換反応はほとんど進みません。';
  const VETO = {
    so3h: (f) => (f.dull ? EWG : f.roh ? 'アルコールの –OH が先に濃硫酸と反応するので、環のスルホン化は起こりません。' : ''), cumene: (f) => (f.dull ? EWG : ''), arx: (f, t) => (f.dull && t < 130 ? EWG : ''), no2: (f, t) => (f.dull && t < 75 ? EWG : ''),
    ac: (f) => (f.roh3 && !f.roh1 && !f.roh2 && !f.phenol ? '第三級アルコールは、–OH のまわりが混み合っていて、無水酢酸だけではほとんど反応しません。' : ''), hco3: (f) => (f.amino ? 'アミノ酸は、水の中でほとんどが双性イオンになっています。–COOH はすでに –COO⁻ なので、CO₂ はほとんど発生しません。' : '')
  };
  const PRI = { br3: 12 };   // 同じ試薬で 2 つ以上当てはまるときの優先
  const NOTE = { no2: (f) => (f.phenol ? '混酸を使って十分に反応させると、さらにニトロ化が進んで、ピクリン酸（2,4,6-トリニトロフェノール）になります。' : f.dull ? '求引性の基があるので反応は遅く、2 つめのニトロ基は主にメタ位に入ります。' : ''), arx: (f) => (f.phenol ? '' : f.side ? '鉄があると環で、紫外線を当てると側鎖で置換が起こります。' : ''), fuse: () => 'できたナトリウムフェノキシドに酸を加えると、フェノールが遊離します。' };

  /* ---------- 検出反応（構造の変化を追わないもの） ---------- */
  const TESTS = [
    { r: 'fecl3', ok: (f) => f.phenol, ja: '塩化鉄(III) による呈色', obs: ['#e2c35a', '#5b2a8a', '', '', '青紫〜赤紫色になります。フェノール類の –OH が Fe³⁺ に配位するためです。'] },
    { r: 'cacl', ok: (f) => f.aniline, ja: 'さらし粉による呈色', obs: [CL, '#9c2c78', '', '', '酸化されて赤紫色になります。アニリンの検出に使います。'] },
    { r: 'nin', ok: (f) => f.amino, t: [60, 140], ja: 'ニンヒドリン反応', obs: [CL, '#5a35a0', '', '', '温めると赤紫〜青紫色になります。アミノ酸やタンパク質の –NH₂ の検出に使います。'] },
    { r: 'agnh3', ok: (f) => f.formyl, t: [50, 90], ja: 'ギ酸の銀鏡反応', obs: [CL, 'mirror', '', '', 'ギ酸の分子は –COOH とともに –CHO の構造ももつので、カルボン酸でありながら還元性を示します。'] },
    { r: 'kmno4', ok: (f) => f.formyl && f.acid, ja: 'ギ酸による脱色', obs: ['#7b2a8c', CL, 'CO₂', '', 'ギ酸は –CHO の構造をもち、還元性を示します。ギ酸は酸化されて二酸化炭素になります。'] },
    { r: 'br2', ok: (f) => f.aniline && !f.dull, ja: 'アニリンの臭素化', obs: [BR, CL, 'HBr', '#f4f4f2', '触媒がなくても進み、2,4,6-トリブロモアニリンの白色沈殿ができます。–NH₂ が環に電子を与え、オルト位とパラ位が反応しやすくなるためです。'] },
    { r: 'cr2o7', ok: (f) => f.aniline, ja: 'アニリンブラックの生成', obs: [CR, '#17181b', '', '#101114', 'アニリンが酸化されて、水に溶けにくい黒色の染料（アニリンブラック）になります。'] },
    { r: 'kmno4', ok: (f) => f.alkene || f.alkyne, ja: '過マンガン酸カリウムの脱色', obs: ['#7b2a8c', CL, '', '#5a4030', 'C=C や C≡C が酸化され、赤紫色が消えます。生成物は条件によって変わるので、ここでは色の変化だけを示します。'] }
  ];

  /* ---------- 反応しない理由 ---------- */
  const WHY = [
    [(b, f) => b.has('br2') && f.ring && !f.phenol && !f.aniline && !f.alkene && !f.alkyne && !b.has('fe') && !b.uv, 'ベンゼン環は、π 電子が環全体に広がって安定です。C=C のような付加は起こらず、置換にも鉄などの触媒が必要です。'],
    [(b, f) => b.has('cl2') && f.ring && !f.phenol && !f.alkene && !b.has('fe') && !b.uv, 'ベンゼン環は安定なので、塩素を混ぜただけでは反応しません。鉄を触媒にすれば置換、紫外線を当てれば付加（側鎖があれば側鎖の置換）が進みます。'],
    [(b, f) => (b.has('br2') || b.has('cl2')) && f.alkane && !b.uv, 'アルカンには C–C と C–H の σ 結合しかなく、暗い所では反応しません。光でハロゲン分子が切れて、はじめて置換が始まります。'],
    [(b, f) => b.has('i2') && !b.has('naoh') && (f.alkane || f.alkene), 'ヨウ素は反応性が低く、アルカンの置換やアルケンへの付加はほとんど進みません。'],
    [(b, f) => b.has('cr2o7') && !b.has('h2so4'), '二クロム酸イオンが強い酸化剤としてはたらくには、酸性にするための H⁺（希硫酸）が必要です。'],
    [(b, f) => (b.has('cr2o7') || b.has('kmno4')) && f.roh3 && !f.roh1 && !f.roh2, '第三級アルコールは、OH の付いた炭素に H がありません。C=O にするために取り去る H がないので、酸化されません。'],
    [(b, f) => (b.has('cr2o7') || b.has('kmno4')) && f.ketone && !f.cho && !f.roh, 'ケトンは C=O の炭素に H がないので、これ以上酸化されません。'],
    [(b, f) => (b.has('cr2o7') || b.has('kmno4')) && f.acid && !f.formyl && !f.roh && !f.side, 'カルボン酸はすでに十分酸化されています（例外は、ホルミル基をもつギ酸など）。'],
    [(b, f) => b.has('kmno4') && f.ring && !f.side && f.hc, 'ベンゼン環そのものは酸化されにくく、環に付いた炭素の側鎖があるときだけ –COOH に変わります。'],
    [(b, f) => b.has('agnh3') && f.ketone && !f.cho, 'ケトンには還元性がないので、銀鏡反応を示しません。アルデヒドとの見分けに使われます。'],
    [(b, f) => b.has('fehling') && f.archo, 'ベンズアルデヒドのような芳香族のアルデヒドは、フェーリング液をほとんど還元しません（銀鏡反応は示します）。'],
    [(b, f) => (b.has('agnh3') || b.has('fehling')) && !f.cho && !f.alkyne, '還元性を示すホルミル基 –CHO がないので、反応しません。'],
    [(b, f) => b.has('i2') && b.has('naoh') && !f.mek && !f.iodo, 'ヨードホルム反応を示すのは、CH₃CO–R または CH₃CH(OH)–R（R は H か炭化水素基）の構造をもつ物質だけです。'],
    [(b, f) => b.has('nahco3') && f.phenol && !f.acid, 'フェノールは炭酸より弱い酸です。弱い酸が、より強い酸を塩から追い出すことはできません。'],
    [(b, f) => b.has('co2') && f.rcoo, 'カルボン酸は炭酸より強い酸なので、CO₂ を通じても遊離しません。'],
    [(b, f) => b.has('naoh') && f.roh && !f.acid && !f.phenol && !f.ester && !f.rx && !b.has('i2'), 'アルコールの –OH は水よりも弱い酸で、中性とみなせます。NaOH とは中和しません（単体のナトリウムとは反応します）。'],
    [(b, f) => b.has('na') && f.hc && !f.alkyne, 'ナトリウムと反応するのは –OH や –COOH の H です。炭化水素の C–H とは反応しません。'],
    [(b, f) => b.has('na') && f.ether && !f.roh, 'エーテルには –OH がないので、ナトリウムと反応しません。アルコールとの見分けに使われます。'],
    [(b, f) => b.T >= 130 && f.trans && !b.has('h2so4c'), 'フマル酸はトランス形で、2 つの –COOH が C=C をはさんで反対側にあります。離れているので、分子内で水が取れて環になることができません（シス形のマレイン酸は脱水します）。'],
    [(b, f) => b.has('fecl3') && !f.phenol, 'ベンゼン環に直接付いた –OH がないので、塩化鉄(III) では呈色しません。ベンジルアルコールやアルコール類も呈色しません。'],
    [(b, f) => b.has('hno3') && f.ring && !b.has('h2so4c'), 'ニトロ化では、濃硫酸が硝酸から水を外して NO₂⁺ を作ります。濃硝酸だけではほとんど進みません。'],
    [(b, f) => b.has('hno3') && f.aniline, 'アミノ基は硝酸に酸化されやすいので、そのままではうまくニトロ化できません。アセチル化して保護してから行います。'],
    [(b, f) => b.has('ac2o') && f.roh3, '第三級アルコールは、まわりが混み合っていて反応しにくくなります。'],
    [(b, f) => b.has('h2') && !b.has('ni') && (f.alkene || f.alkyne || f.ring), 'H–H 結合を切るには、Ni や Pt などの触媒の表面が必要です。'],
    [(b, f) => b.has('hcl') && f.phenol && !f.amine, 'フェノールは酸なので、塩酸とは中和しません。'],
    [(b, f) => b.has('naoh') && f.amine && !f.acid, 'アミンは塩基なので、塩基の NaOH とは反応しません。'],
    [(b, f) => b.has('naoh') && f.alkane, 'アルカンには、OH⁻ と反応する部分（酸性の H や、外れやすい基）がありません。'],
    [(b, f) => b.has('naoh') && f.arx, 'ベンゼン環に直接付いたハロゲンは外れにくく、ふつうの加熱では置換しません。約 300 ℃・高圧が必要です。'],
    [(b, f) => b.has('o2') && !b.spark, '燃焼が始まるには、結合を切り始めるためのエネルギー（活性化エネルギー）が要ります。点火してください。']
  ];

  /* ---------- 有名な反応 ---------- */
  // [分類, 名前, SMILES, 規則, 相手]
  const FAME = [
    ['脂肪族', 'メタンの燃焼', 'C', 'burn'], ['脂肪族', 'メタンの塩素化', 'C', 'sub'], ['脂肪族', 'エチレンと臭素', 'C=C', 'x2'], ['脂肪族', 'エチレンの水和', 'C=C', 'aq'], ['脂肪族', 'エチレンの付加重合', 'C=C', 'poly'], ['脂肪族', 'ワッカー法', 'C=C', 'wacker'], ['脂肪族', 'プロペンと臭化水素', 'C=CC', 'hx', 1], ['脂肪族', '2-ブテンのオゾン分解', 'CC=CC', 'o3'], ['脂肪族', 'アセチレンの水和', 'C#C', 'ynaq'], ['脂肪族', 'アセチレンの三量化', 'C#C', 'tri'], ['脂肪族', '銀アセチリド', 'C#C', 'acag'],
    ['酸素を含む', 'エタノールとナトリウム', 'CCO', 'na'], ['酸素を含む', 'エタノールの酸化', 'CCO', 'oxal'], ['酸素を含む', 'エチレンの生成（分子内脱水）', 'CCO', 'dehy'], ['酸素を含む', 'エーテルの生成（分子間脱水）', 'CCO', 'ether'], ['酸素を含む', '銀鏡反応', 'CC=O', 'ag'], ['酸素を含む', 'フェーリング反応', 'CC=O', 'feh'], ['酸素を含む', 'アセトンのヨードホルム反応', 'CC(C)=O', 'chi3'], ['酸素を含む', 'エタノールのヨードホルム反応', 'CCO', 'chi3a'], ['酸素を含む', '酢酸のエステル化', 'CC(=O)O', 'esta'], ['酸素を含む', '酢酸エチルのけん化', 'CCOC(C)=O', 'sap'], ['酸素を含む', '酢酸と炭酸水素ナトリウム', 'CC(=O)O', 'hco3'], ['酸素を含む', 'マレイン酸の脱水', 'OC(=O)/C=C\\C(=O)O', 'anhi'], ['酸素を含む', '2-ブロモブタンの置換', 'CC[C@H](C)Br', 'sn2'],
    ['芳香族', 'ベンゼンのニトロ化', 'c1ccccc1', 'no2'], ['芳香族', 'ベンゼンの塩素化', 'c1ccccc1', 'arx'], ['芳香族', 'ベンゼンのスルホン化', 'c1ccccc1', 'so3h'], ['芳香族', 'トルエンの側鎖の塩素化', 'Cc1ccccc1', 'bzl'], ['芳香族', 'トルエンの酸化', 'Cc1ccccc1', 'kmno4'], ['芳香族', 'クメン法 ①', 'c1ccccc1', 'cumene'], ['芳香族', 'クメン法 ②', 'CC(C)c1ccccc1', 'cumox'], ['芳香族', 'クメン法 ③', 'CC(C)(OO)c1ccccc1', 'cumac'], ['芳香族', 'アルカリ融解', 'OS(=O)(=O)c1ccccc1', 'fuse'], ['芳香族', 'フェノールと臭素水', 'Oc1ccccc1', 'br3'], ['芳香族', 'フェノールの遊離（CO₂）', '[O-]c1ccccc1', 'phco2'], ['芳香族', 'サリチル酸の合成', '[O-]c1ccccc1', 'kolbe'], ['芳香族', 'アスピリンの合成', 'OC(=O)c1ccccc1O', 'ac'], ['芳香族', 'サリチル酸メチルの合成', 'OC(=O)c1ccccc1O', 'esta', 1],
    ['窒素を含む', 'ニトロベンゼンの還元', 'O=[N+]([O-])c1ccccc1', 'red'], ['窒素を含む', 'アニリンのジアゾ化', 'Nc1ccccc1', 'diazo'], ['窒素を含む', 'ジアゾカップリング', 'N#[N+]c1ccccc1', 'azo'], ['窒素を含む', 'ジアゾニウム塩の分解', 'N#[N+]c1ccccc1', 'dzw'], ['窒素を含む', 'アセトアニリドの合成', 'Nc1ccccc1', 'nac'], ['窒素を含む', 'アミドの加水分解', 'CC(=O)Nc1ccccc1', 'amh'], ['窒素を含む', 'グリシンの縮合', 'NCC(=O)O', 'pep'],
    ['無機', 'ハーバー・ボッシュ法', 'N#N', 'nh3'], ['無機', '接触法（SO₂ の酸化）', 'O=S=O', 'so2ox'], ['無機', '水素と塩素', '[H][H]', 'hx0'], ['無機', '塩酸の中和', 'Cl', 'hcln'], ['無機', 'アンモニアと銅(II)イオン', 'N', 'cu4'], ['無機', '過酸化水素の分解', 'OO', 'h2o2'], ['無機', '水の電気分解', 'O', 'elec'], ['無機', 'メタノールの合成', '[C-]#[O+]', 'meoh']
  ];
  // 起こらない例：[名前, SMILES, 試薬, 温度, 操作]
  const FAIL = [['ベンゼン＋臭素（触媒なし）', 'c1ccccc1', ['br2'], 25], ['エタン＋塩素（暗い所）', 'CC', ['cl2'], 25], ['アセトン＋銀鏡反応', 'CC(C)=O', ['agnh3'], 60], ['第三級アルコールの酸化', 'CC(C)(C)O', ['cr2o7', 'h2so4'], 80], ['フェノール＋NaHCO₃', 'Oc1ccccc1', ['nahco3'], 25], ['フマル酸の加熱', 'OC(=O)/C=C/C(=O)O', [], 165], ['メタノール＋ヨードホルム', 'CO', ['i2', 'naoh'], 60], ['ベンズアルデヒド＋フェーリング', 'O=Cc1ccccc1', ['fehling'], 80], ['ジエチルエーテル＋ナトリウム', 'CCOCC', ['na'], 25], ['エタノールを濃硫酸で 80 ℃', 'CCO', ['h2so4c'], 80]];
  const MOLS = [['メタン', 'C'], ['エチレン', 'C=C'], ['アセチレン', 'C#C'], ['エタノール', 'CCO'], ['アセトアルデヒド', 'CC=O'], ['アセトン', 'CC(C)=O'], ['酢酸', 'CC(=O)O'], ['酢酸エチル', 'CCOC(C)=O'], ['ベンゼン', 'c1ccccc1'], ['トルエン', 'Cc1ccccc1'], ['フェノール', 'Oc1ccccc1'], ['アニリン', 'Nc1ccccc1'], ['サリチル酸', 'OC(=O)c1ccccc1O'], ['ニトロベンゼン', 'O=[N+]([O-])c1ccccc1'], ['グリシン', 'NCC(=O)O'], ['メタノール', 'CO'], ['安息香酸', 'OC(=O)c1ccccc1'], ['無水酢酸', 'CC(=O)OC(C)=O'], ['ホルムアルデヒド', 'C=O'], ['アジピン酸', 'OC(=O)CCCCC(=O)O'], ['ヘキサメチレンジアミン', 'NCCCCCCN'], ['テレフタル酸', 'OC(=O)c1ccc(cc1)C(=O)O'], ['エチレングリコール', 'OCCO'], ['スチレン', 'C=Cc1ccccc1']];

  /* ---------- 状態 ---------- */
  const B = { view: 'bench', cat: 'acid', mols: [], off: false, uid: 0, set: [], T: 1, uv: 0, press: 0, spark: 0, amp: 0, out: null, filter: '' };
  const temp = () => T[B.T][0];
  const state = (have) => ({ has: (k) => have.has(k), uv: B.uv, press: B.press, spark: B.spark, amp: B.amp, T: temp() });

  /* ---------- ビーカーの中身 ---------- */
  // 分子を試薬の記号に対応させる（検索で入れたエタノールも、試薬のエタノールと同じに扱う）
  let keys = null;
  function keyOf(g) {
    if (!keys) { keys = new Map(); for (const k in R) if (R[k][3] && R[k][2] !== 'cat' && !['h2so4', 'h3po4', 'koh'].includes(k)) keys.set(Reaction.idOf(Reaction.reagent(R[k][3]).g), k); keys.set('Na0', 'na'); }
    return keys.get(Reaction.idOf(g));
  }
  const curName = () => S.cur?.ja || S.cur?.p?.Title || '今の分子';
  // 塩や混合物は、イオンや分子に分ける。金属イオンは試薬としてだけ数える
  function split(g, X, ja, from) {
    const C = Reaction.parts(g), L = [], ks = [];
    for (const c of C) {
      const h = C.length === 1 ? g : Reaction.pick(g, c), k = keyOf(h);
      if (h.atoms.length === 1 || k === 'naoh') { if (k) ks.push(k); if (h.atoms.length === 1 && h.atoms[0].e !== 'H' && !k) continue; if (k) continue; }
      L.push({ g: h, X: C.length === 1 ? X : c.map((i) => X[i]), key: k, from, ja: (C.length === 1 && ja) || Reaction.nameOf(h).ja || Reaction.hillText(h) });
    }
    return { L, ks };
  }
  const MAX = 90;
  function pot() {
    const K = Rx._K, L = [], have = new Set(B.set);
    const put = (o, n, list) => { L.push(...o.L.map((x) => ({ ...x, n, list: list && o.L.length === 1 ? list : null }))); o.ks.forEach((k) => have.add(k)); };
    if (K.g && !B.off) put(split(K.g, K.X, curName(), 'cur'), 1, K.list);
    B.mols.forEach((m) => { m.sp ||= split(m.g, m.X, m.ja, m.id); put(m.sp, m.n); });
    // 試薬どうしの反応（水素と塩素など）も調べる
    for (const k of B.set) if (['h2', 'nh3', 'hcl', 'co2', 'o2'].includes(k)) { const r = Reaction.reagent(R[k][3]); L.push({ g: r.g, X: r.X, key: k, from: 'reagent', ja: R[k][0], n: 1 }); }
    const memo = pot.memo ||= new WeakMap();
    L.forEach((m) => { if (!m.list) { if (!memo.has(m.g)) memo.set(m.g, m.g.atoms.length > MAX ? [] : Reaction.available(m.g, m.X)); m.list = memo.get(m.g); } });
    return { L, have };
  }
  // 分子を加える。同じ分子なら数を増やす
  function addMol(g, X, ja) {
    const id = Reaction.idOf(g), same = B.mols.find((m) => m.key === id);
    if (ja) Reaction.alias(g, ja);
    if (same) same.n++;
    else B.mols.push({ id: ++B.uid, key: id, g, X: face(X), n: 1, ja: ja || Reaction.nameOf(g).ja || Reaction.hillText(g) });
  }
  const addSmi = (smi, ja) => { const r = Reaction.reagent(smi); addMol(r.g, r.X, ja); };
  const inPot = (smi) => { const id = Reaction.idOf(Reaction.reagent(smi).g); return (B.mols.find((m) => m.key === id)?.n || 0) + (!B.off && Rx._K.g && Reaction.idOf(Rx._K.g) === id ? 1 : 0); };
  // 試薬を加える。分子として扱える有機物は、分子として入れる
  function addKey(k) { if (R[k][2] === 'org') { if (!inPot(R[k][3])) addSmi(R[k][3], R[k][0]); } else if (!B.set.includes(k)) B.set.push(k); }

  /* ---------- 判定 ---------- */
  const range = (v, g, s) => { const t = typeof v.t === 'function' ? v.t(g, s) : v.t; return t || [-20, 160]; };
  // その規則の、今の分子での「当てはめ方」。温度が級数で変わる反応に使う
  const siteMap = (rule, g) => { try { const p = (rule.base || rule).p[0], h = Reaction; for (const b of g.bonds) for (const [c, o] of [[b.a, b.b], [b.b, b.a]]) if (/^C1-O2/.test(p) && g.atoms[c].e === 'C' && g.atoms[o].e === 'O' && h.sp3(g, c) && h.nH(g, o)) return { C1: c }; } catch (e) { /* 当てはめられなければ条件なし */ } return { C1: 0 }; };
  function lack(v, g, rule, have) {
    const t = range(v, g, typeof v.t === 'function' ? siteMap(rule, g) : null), L = [];
    v.r.forEach((x) => { const a = [].concat(x); if (!a.some((k) => have.has(k))) L.push({ k: 'r', v: a[0], text: a.map((k) => R[k][0]).join('か') }); });
    if (temp() < t[0]) L.push({ k: 'T', v: t, text: `${t[0] >= 0 && t[0] <= 30 ? '常温以上' : `約 ${near(t)} ℃ に加熱`}` });
    if (temp() > t[1]) L.push({ k: 'T', v: t, text: t[1] <= 10 ? '5 ℃ 以下に冷やす' : `約 ${near(t)} ℃ まで下げる` });
    FLAG.forEach(([k, n]) => { if (v[k] && !B[k]) L.push({ k, v: 1, text: { uv: '紫外線を当てる', press: '高圧にする', spark: '点火する', amp: '電流を流す' }[k] }); });
    return L;
  }
  const near = (t) => { const inside = T.map((x) => x[0]).filter((x) => x >= t[0] && x <= t[1]); return inside.length ? inside[t[0] <= 25 && t[1] >= 25 ? inside.indexOf(25) : 0] : Math.round((t[0] + t[1]) / 2); };
  // 入れた分子を 1 つずつ主役にして、起こる反応・惜しい反応・起こらない理由を集める
  function judge(P) {
    const ok = [], miss = [], veto = [], only = P.L.every((m) => m.from === 'reagent');
    P.L.forEach((m, at) => {
      const others = P.L.filter((x, j) => j !== at), f = m.f ||= feats(m.g), re = m.from === 'reagent';
      m.have = new Set([...P.have, ...others.map((x) => x.key), m.n > 1 || m.key === 'gly' || m.key === 'ala' ? m.key : null].filter(Boolean));
      const acids = others.some((x) => (x.f ||= feats(x.g)).acid);
      for (const { rule } of m.list) {
        if (re && (['ion', 'nh4', 'burn'].includes(rule.id) && !only)) continue;
        if (rule.id === 'este' && acids) continue;   // カルボン酸の側から調べるので、二重に数えない
        const V = [];
        for (const v of COND[rule.id] || []) V.push({ v });
        // 相手になる分子が入っていれば、規則の既定の相手をそれに差し替える
        if (Reaction.PARTNER[rule.id]) {
          const seen = new Set(), C = [];
          for (const x of [...others, ...(m.n > 1 || rule.id === 'pep' ? [m] : [])]) {
            const id = Reaction.idOf(x.g);
            if (x.from === 'reagent' && m.from === 'reagent' || x.g.atoms.length > MAX || seen.has(id)) continue; seen.add(id);
            try { if (Reaction.plan(rule, m.g, m.X, 0, { g: x.g, X: x.X }).length) C.push(x); } catch (e) { console.warn('partner', rule.id, e); }
          }
          if (C.length && rule.id !== 'cumene' || C.some((x) => x.key !== 'propene')) V.length = 0;
          C.forEach((x) => (COND[rule.id] || []).filter((v) => v.c === 0).forEach((v) => V.push({ v: { ...v, r: v.r.slice(1) }, alt: x })));
        }
        for (const { v, alt } of V) {
          const L = lack(v, m.g, rule, m.have), used = v.r.length + (alt ? 1 : 0) + FLAG.filter(([k]) => v[k]).length, hit = v.r.filter((x) => [].concat(x).some((k) => m.have.has(k))).length + (alt ? 1 : 0);
          const no = VETO[rule.id]?.(f, temp()), a = { rule, c: v.c, m, alt, v, L, hit };
          if (no) { if (!L.length && !veto.includes(no)) veto.push(no); continue; }
          if (L.length === 0 && (used || temp() !== 25)) ok.push({ ...a, w: (v.r.length + (alt ? 1 : 0)) * 10 + used + (PRI[rule.id] || 0) - (re ? 15 : 0) });
          else if (L.length && !re) miss.push({ ...a, w: hit * 10 - L.length * 4 });
        }
      }
    });
    const once = (L) => { const seen = new Set(); return L.filter((x) => { const k = `${x.rule.id}|${P.L.indexOf(x.m)}|${x.alt ? P.L.indexOf(x.alt) : ''}`; if (seen.has(k)) return false; seen.add(k); return true; }); };
    ok.sort((x, y) => y.w - x.w);
    const best = ok.length ? Math.floor(ok[0].w / 10) : 0, done = new Set(ok.map((x) => x.rule.id));
    const cand = once(miss.filter((x) => (x.hit > best || (!best && !x.v.r.length && temp() > 25) || (x.alt && !done.has(x.rule.id)))).sort((x, y) => y.w - x.w));
    return { ok: once(ok), miss: cand.slice(0, 4), veto };
  }
  // 条件のそろう試薬と操作を実験台に並べる（ほかに入っていたものは片づける）
  function setup(id, c = 0, g) {
    const v = (COND[id] || []).find((x) => x.c === c) || COND[id]?.[0];
    B.mols = []; B.off = false; B.set = [];
    if (!v) return;
    v.r.forEach((x) => addKey([].concat(x)[0]));
    FLAG.forEach(([k]) => { B[k] = v[k] ? 1 : 0; });
    heatTo(id, v, g);
  }
  function heatTo(id, v, g) {
    const r = Reaction.RULES.find((x) => x.id === id), t = range(v, g, typeof v.t === 'function' && g ? siteMap(r, g) : { C1: 0 });
    const want = v.t ? near(t) : 25, k = T.findIndex((x) => x[0] === want);
    B.T = k >= 0 ? k : 1;
  }
  // 足りないものだけを足す
  function fix(a) { a.L.forEach((x) => { if (x.k === 'r') addKey(x.v); else if (x.k !== 'T') B[x.k] = 1; }); if (a.L.some((x) => x.k === 'T')) heatTo(a.rule.id, a.v, a.m.g); }

  /* ---------- 実行 ---------- */
  // その反応を、主役・相手・見ているだけの分子に分けて再生する
  function fire(a, P) {
    const used = new Set(a.v.r.flatMap((x) => [].concat(x)));
    const rest = P.L.filter((x) => x !== a.m && x !== a.alt && x.from !== 'reagent' && !used.has(x.key));
    Rx.choose(a.rule.id, a.c, 0, { g: a.m.g, X: a.m.X, list: a.m.list, alt: a.alt && { g: a.alt.g, X: a.alt.X }, rest });
  }
  function run(want) {
    const P = pot();
    if (!P.L.length) { toast('ビーカーが空です', '分子か試薬を加えてください。', 'err'); return; }
    if (S.busy) return;
    Rx.close(true, false, true);
    const J = judge(P);
    if (J.ok.length) {
      const a = (want && J.ok.find((x) => x.rule.id === want.rule.id && x.m.key === want.m.key)) || J.ok[0];
      B.out = { ok: true, id: a.rule.id, a, P, others: J.ok.filter((x) => x !== a).slice(0, 6), miss: J.miss, note: NOTE[a.rule.id]?.(a.m.f) };
      render(); fire(a, P);
      return;
    }
    for (const m of P.L) {
      const test = TESTS.find((t) => m.have.has(t.r) && t.ok(m.f) && (!t.t || (temp() >= t.t[0] && temp() <= t.t[1])));
      if (test) { B.out = { test, who: P.L.length > 1 ? m.ja : '' }; render(); top(); stage(); return; }
    }
    const kinds = P.L.filter((x) => x.from !== 'reagent').length, none = !B.set.length && kinds < 2 && !B.uv && !B.spark && !B.amp && temp() <= 25;
    let why = none ? 'ほかに何も入っていません。分子か試薬を加えるか、操作を選んでください。' : J.veto[0];
    if (!why) for (const m of P.L) { const w = WHY.find(([t]) => t(state(m.have), m.f)); if (w && m.from !== 'reagent') { const all = P.L.filter((x) => x.from !== 'reagent').every((x) => w[0](state(x.have), x.f)); why = (kinds < 2 ? '' : all ? 'どの分子も同じ理由で反応しません。' : `${esc(m.ja)}：`) + w[1]; break; } }
    const cold = !why && J.miss.some((m) => m.L.length === 1 && m.L[0].k === 'T');
    B.out = { ok: false, none, why: why || (cold ? '試薬は合っていますが、温度の条件が合っていません。' : J.miss.length ? '組み合わせは合っていますが、条件がそろっていません。' : ''), unknown: !why && !J.miss.length, miss: J.miss };
    render(); top();
    if (none) stage(); else bounce(P);
  }
  const top = () => $('.panes').scrollTo({ top: 0, behavior: 'smooth' });
  // 反応しないとき：近づいても、結合が組み変わらずに離れていく様子を見せる
  function bounce(P) {
    const L = [...P.L.filter((x) => x.from !== 'reagent'), ...B.set.map((k) => R[k][3]).filter(Boolean).slice(0, 4).map((s) => Reaction.reagent(s))], use = [];
    let n = 0;
    for (const x of L) if (n + x.g.atoms.length <= 110 && use.length < 7) { use.push({ g: x.g, X: x.X }); n += x.g.atoms.length; }
    if (use.length < 2) { stage(); return; }
    const base = Reaction.combine(use);
    Rx.miss({ rule: { id: 'none', ja: '反応は起こらない', cond: '', type: '' }, choice: 0, g: base.g, X: base.X, n0: use[0].g.atoms.length, kind: 'net', none: true, note: '', steps: [{ a: base.g, b: base.g, cap: 'ぶつかっても、結合は組み変わらない', far: [], near: [] }] });
  }
  // ビーカーに入れたものを、3D の画面に並べて見せる。今の分子だけのときは、ふつうの表示にする
  function stage() {
    if (!Rx._K.tab) return;
    const L = [], K = Rx._K;
    if (K.g && !B.off) L.push({ id: 'cur', g: K.g, X: face(K.X), ja: curName(), f: S.cur?.p?.MolecularFormula });
    B.mols.forEach((m) => { for (let k = 0; k < Math.min(m.n, 6); k++) L.push({ id: `${m.id}.${k}`, g: m.g, X: m.X, ja: m.ja }); });
    B.set.forEach((k) => { if (R[k][3]) { const r = Reaction.reagent(R[k][3]); L.push({ id: k, g: r.g, X: face(r.X), ja: R[k][0], small: true }); } });
    if (!L.length || (L.length === 1 && L[0].id === 'cur')) { if (Rx.active) Rx.close(true, true, true); return; }
    Rx.stage(L);
  }
  // できた物質をビーカーに入れて、次の反応へ進む
  function next(list, rest) {
    B.mols = []; B.set = []; B.T = 1; FLAG.forEach(([k]) => { B[k] = 0; }); B.off = true; B.out = null;
    list.forEach((x) => addMol(x.g, x.X, x.ja)); (rest || []).forEach((x) => addMol(x.g, x.X, x.ja));
    B.view = 'bench'; Rx.close(true, true, true); render(); stage(); top();
  }
  // 分子がいちばん広く見える面を手前に向け、少しだけ傾ける
  function face(X) {
    const { sub, dot, cross, unit, norm, centroid } = Chem, c = centroid(X), Y = X.map((p) => sub(p, c));
    if (Y.length < 3) return Y;
    const C = [0, 1, 2].map((i) => [0, 1, 2].map((j) => Y.reduce((s, p) => s + p[i] * p[j], 0)));
    const top = (M) => { let v = [0.6, 0.5, 0.63]; for (let k = 0; k < 80; k++) { const w = M.map((r) => dot(r, v)); if (norm(w) < 1e-9) break; v = unit(w); } return v; };
    const x = top(C), l = dot(x, C.map((r) => dot(r, x))), y0 = top(C.map((r, i) => r.map((q, j) => q - l * x[i] * x[j]))), z = cross(x, y0);
    if (norm(z) < 0.2) return Y;
    const n = unit(z), y = cross(n, x), t = 0.5, co = Math.cos(t), si = Math.sin(t);
    return Y.map((p) => { const a = dot(p, x), b = dot(p, y), d = dot(p, n); return [a, b * co - d * si, b * si + d * co]; });
  }
  // 有名な反応・分子を呼び出す
  function load(smi, name) {
    const m = Reaction.reagent(smi), n = Reaction.nameOf(m.g);
    m.X = face(m.X);
    Rx.toMolecule(m.g, m.X, name ? { ...n, ja: name } : n);
    return m.g;
  }
  function play(smi, id, c = 0) {
    if (S.busy) return;
    const g = load(smi);
    setup(id, c, g); B.out = { ok: true, id, others: [] };
    render(); Rx.choose(id, c, 0, null);
  }

  // 今の分子に、その反応の条件をそろえて反応させる
  function go(id, c = 0) { if (!Rx._K.g) return; B.view = 'bench'; setup(id, c, Rx._K.g); run({ rule: { id }, m: { key: keyOf(Rx._K.g) } }); }

  /* ---------- 名前・分子式・SMILES から分子を探して加える ---------- */
  let local = null;
  function book() {
    if (local) return local;
    local = []; const seen = new Set(), put = (x) => { if (!seen.has(x.ja)) { seen.add(x.ja); local.push(x); } };
    MOLS.forEach(([ja, smi]) => put({ ja, smi }));
    for (const k in R) put({ ja: R[k][0], key: k, f: R[k][1] });
    Reaction.dict().forEach((x) => { if (x.s && !/[-+]\]/.test(x.s) && x.ja) put({ ja: x.ja, smi: x.s, f: x.f }); });
    Object.values(window.SAMPLE_DATA || {}).forEach((d) => { if (d.ja && d.props?.SMILES) put({ ja: d.ja, en: d.props.Title, smi: d.props.SMILES, f: d.props.MolecularFormula }); });
    return local;
  }
  const kana = (t) => t.toLowerCase().replace(/[ぁ-ん]/g, (c) => String.fromCharCode(c.charCodeAt(0) + 96));
  function hints(q) {
    const k = kana(normalize(q)); if (!k) return [];
    const rank = (x) => { const n = kana(x.ja); return n === k ? 0 : n.startsWith(k) ? 1 : n.includes(k) ? 2 : (x.f && x.f.toLowerCase() === k) ? 1 : x.en?.toLowerCase().includes(k) ? 3 : 9; };
    return [...savedList().map((e) => ({ ja: e.name, f: e.formula, get smi() { return saved(e); } })), ...book()].map((x) => [rank(x), x]).filter((x) => x[0] < 9).sort((a, b) => a[0] - b[0] || a[1].ja.length - b[1].ja.length).slice(0, 6).map((x) => x[1]);
  }
  const saved = (e) => OCL.Molecule.fromMolfile(e.molfile).toIsomericSmiles();
  function put(x) {
    if (x.key) addKey(x.key); else addSmi(x.smi, x.ja);
    $('#bAdd').value = ''; B.sug = null; sug(); dirty();
  }
  async function seek(q) {
    const t = normalize(q); if (!t || B.wait) return;
    const h = hints(t)[0];
    if (h && (kana(h.ja) === kana(t) || h.f === t)) { put(h); return; }
    const kind = classify(t), my = savedMatches(t).find((e) => e.name === t);
    try {
      if (my) { put({ ja: my.name, smi: saved(my) }); return; }
      if (kind === 'smiles') { addSmi(t); $('#bAdd').value = ''; B.sug = null; sug(); dirty(); return; }
      B.wait = true; sug();
      let P = [];
      if (kind === 'formula') P = await props((await cidsByFormula(hill(parseFormula(t)))).slice(0, 6));
      else if (kind === 'ja') { const L = await wikidataSearch(t, 'ja'); if (!L.length) throw new NotFound('ja'); const m = Object.fromEntries((await props([...new Set(L.map((x) => x.cid))])).map((p) => [p.CID, p])); P = L.filter((x) => m[x.cid]).map((x) => ({ ...m[x.cid], ja: x.ja })); }
      else P = await props(kind === 'cid' ? [+t.replace(/\D/g, '')] : (await cidsByName(t)).slice(0, 1));
      B.wait = false;
      const L = P.filter((p) => p.SMILES).map((p) => ({ ja: p.ja || Reaction.nameOf(Reaction.reagent(p.SMILES).g).ja || p.Title || p.MolecularFormula, smi: p.SMILES, f: p.MolecularFormula }));
      if (!L.length) throw new NotFound(t);
      if (L.length === 1) put(L[0]); else { B.sug = L; sug(); }
    } catch (e) {
      B.wait = false; sug();
      toast('加えられませんでした', e instanceof NotFound || kind === 'smiles' ? `「${t}」に当たる分子が見つかりません。` : '通信エラー：時間をおいて再試行してください。', 'err');
    }
  }
  function sug() {
    const q = $('#bAdd').value.trim(), L = B.sug || (q ? hints(q) : []), box = $('#bSug');
    box.hidden = !L.length && !q; box._L = L;
    box.innerHTML = B.wait ? '<div class="b-wait">検索中…</div>' : L.map((x, i) => `<button type="button" data-i="${i}"><b>${esc(x.ja)}</b><small>${x.f && !/[ぁ-んァ-ヶ一-龥]/.test(x.f) ? Reaction.fmt(x.f) : ''}</small></button>`).join('') + (q && !B.sug ? `<button type="button" class="b-net" data-net="1"><svg><use href="#i-search"/></svg><b>「${esc(q)}」を PubChem で探す</b></button>` : '');
  }

  /* ---------- 見た目：試験管 ---------- */
  function tube(o) {
    if (!o) return '';
    const [a, z, gas, ppt] = o, col = (x) => (x === CL ? 'var(--liq)' : x === 'mirror' ? 'url(#tMir)' : x), one = (c, after) => {
      const bub = after && gas ? [0, 1, 2, 3, 4].map((i) => `<circle class="tb-b" cx="${17 + (i * 7) % 15}" cy="82" r="${1.6 + (i % 3) * 0.6}" style="animation-delay:${-i * 0.45}s"/>`).join('') : '';
      const p = after && ppt ? `<path class="tb-p" d="M11 80 Q25 73 39 80 V78 A14 14 0 0 1 11 84Z" fill="${ppt}"/>` : '';
      return `<svg viewBox="0 0 50 104" class="tube"><defs><linearGradient id="tMir" x1="0" x2="1"><stop offset="0" stop-color="#8d939b"/><stop offset=".3" stop-color="#f6f8fa"/><stop offset=".55" stop-color="#a5abb3"/><stop offset=".8" stop-color="#eef1f4"/><stop offset="1" stop-color="#7f858d"/></linearGradient></defs><path d="M11 44 H39 V82 A14 14 0 0 1 11 82Z" fill="${col(c)}"${after ? ' class="tb-l"' : ''}/>${p}${bub}<path class="tb-g" d="M9 8 V82 A16 16 0 0 0 41 82 V8"/><path class="tb-g" d="M6 8 H44"/><path class="tb-h" d="M14.500 18 V76"/></svg>`;
    };
    return `<div class="tubes">${one(a, false)}<svg class="tb-ar" viewBox="0 0 24 24"><path d="M4 12h15M13.500 6.500 19 12l-5.500 5.500"/></svg>${one(z, true)}<p>${o[4] || ''}${gas ? `<small>発生する気体：${gas}</small>` : ''}</p></div>`;
  }

  /* ---------- 画面 ---------- */
  const name = (id) => Reaction.RULES.find((r) => r.id === id)?.ja || id;
  // どの分子の反応かがわかる見出し
  const who = (a) => { const many = B.mols.length + B.set.filter((k) => R[k][2] === 'gas').length > 0; return a.alt ? `${a.m.ja}＋${a.alt.ja}：${a.rule.ja}` : many ? `${a.m.ja}：${a.rule.ja}` : a.rule.ja; };
  const missHTML = (o) => (!o.miss?.length ? '' : `<p class="b-sm">条件を変えると起こる反応</p>${o.miss.map((m, i) => `<button type="button" class="b-miss" data-fix="${i}"><b>${esc(who(m))}</b><span>${m.L.map((x) => `<em>${x.k === 'r' ? '＋' : ''}${x.text}</em>`).join('')}</span></button>`).join('')}`);
  function outHTML() {
    const o = B.out;
    if (!o) return '';
    if (o.test) return `<div class="b-res ok"><div class="b-h"><i><svg><use href="#i-check"/></svg></i><b>${o.test.ja}</b></div>${o.who ? `<p>${esc(o.who)}</p>` : ''}${tube(o.test.obs)}</div>`;
    if (o.ok) return `<div class="b-res ok"><div class="b-h"><i><svg><use href="#i-check"/></svg></i><b>反応が進みます</b></div><p>${esc(o.a ? who(o.a) : name(o.id))}</p>${o.note ? `<p class="b-nt">${o.note}</p>` : ''}${tube(OBS[o.id])}${o.others.length ? `<p class="b-sm">同じビーカーで、ほかに起こりうる反応</p><div class="presets left b-oth">${o.others.map((x, i) => `<button type="button" class="mini-btn" data-go="${i}">${esc(who(x))}</button>`).join('')}</div>` : ''}${missHTML(o)}</div>`;
    return `<div class="b-res ${o.none ? '' : 'ng'}"><div class="b-h"><i><svg><use href="#${o.none ? 'i-info' : 'i-xmark'}"/></svg></i><b>${o.none ? '条件を選んでください' : '反応は起こりません'}</b></div>
      ${o.why ? `<p>${o.why}</p>` : ''}${o.unknown ? '<p>この組み合わせと条件で進む反応は、登録されている規則の中にありません。</p>' : ''}
      ${missHTML(o)}</div>`;
  }
  function render() {
    if (!$('#bench')) return;
    $$('#bView button').forEach((b) => b.classList.toggle('on', b.dataset.v === B.view));
    ['bench', 'fame', 'list'].forEach((k) => { $(`#b-${k}`).hidden = B.view !== k; });
    $('#bOut').innerHTML = B.view === 'bench' ? outHTML() : '';
    if (B.view === 'fame') { fame(); return; }
    if (B.view !== 'bench') return;
    // ビーカー：分子（青）と試薬（灰）を、入れた順に並べる
    const x = '<svg><use href="#i-xmark"/></svg>', solo = !B.mols.length && !B.set.length, chip = (cls, attr, t, n, no) => `<button type="button" class="b-chip ${cls}" ${attr}${no ? ' disabled' : ` aria-label="${esc(t)}を外す"`}><span>${esc(t)}</span>${n > 1 ? `<i>×${n}</i>` : ''}${no ? '' : x}</button>`;
    $('#bShelf').innerHTML = (S.model && S.cur && !B.off ? chip('mol', 'data-del="cur"', curName(), 1, solo) : '') + B.mols.map((m) => chip('mol', `data-del="m${m.id}"`, m.ja, m.n)).join('') + B.set.map((k) => chip('', `data-del="${k}"`, R[k][0], 1)).join('') + (S.model || B.mols.length || B.set.length ? '' : '<span class="b-ph">分子と試薬を好きなだけ入れられます</span>');
    $$('#bMols button').forEach((b) => b.classList.toggle('on', inPot(b.dataset.m) > 0));
    const on = (k) => (R[k][2] === 'org' ? inPot(R[k][3]) > 0 : B.set.includes(k));
    $$('#bCat button').forEach((b) => { const n = Object.keys(R).filter((k) => R[k][2] === b.dataset.k && on(k)).length, i = b.querySelector('i'); b.classList.toggle('on', b.dataset.k === B.cat); b.setAttribute('aria-pressed', b.dataset.k === B.cat); i.hidden = !n; i.textContent = n; });
    $('#bRg').innerHTML = Object.entries(R).filter(([, x]) => x[2] === B.cat).map(([k, x]) => `<button type="button" class="b-rg${on(k) ? ' on' : ''}" data-r="${k}" aria-pressed="${on(k)}"><b>${x[0]}</b><small>${/[ぁ-ん一-龥ァ-ヶ]/.test(x[1]) ? '' : Reaction.fmt(x[1])}</small></button>`).join('');
    const r = $('#bT'); r.value = B.T; syncRangeFill(r);
    $('#bTv').textContent = `${temp()} ℃`; $('#bTn').textContent = T[B.T][1];
    $('#bTcard').style.setProperty('--heat', B.T === 0 ? 'var(--cyan)' : B.T < 2 ? 'var(--gray)' : B.T < 5 ? 'var(--orange)' : 'var(--red)');
    $$('#bFlag button').forEach((b) => { const on = !!B[b.dataset.f]; b.classList.toggle('on', on); b.setAttribute('aria-pressed', on); });
  }
  let cat = 'すべて';
  function fame() {
    const cats = ['すべて', ...new Set(FAME.map((x) => x[0])), '起こらない例'];
    $('#bFameCat').innerHTML = cats.map((c) => `<button type="button" class="mini-btn${c === cat ? ' on' : ''}" data-k="${c}">${c}</button>`).join('');
    const q = B.filter.trim(), hit = (n) => !q || n.includes(q);
    const card = (n, sub, a) => `<button type="button" class="item click b-fm" ${a}><div class="hd"><b>${esc(n)}</b></div><div class="sub">${sub}</div></button>`;
    const rows = cat === '起こらない例' ? FAIL.map((x, i) => (hit(x[0]) ? card(x[0], `${x[2].map((k) => R[k][0]).join('・') || '加熱だけ'}　${x[3]} ℃`, `data-no="${i}"`) : ''))
      : FAME.map((x, i) => ((cat === 'すべて' || x[0] === cat) && (hit(x[1]) || hit(name(x[3]))) ? card(x[1], esc(Reaction.RULES.find((r) => r.id === x[3]).cond), `data-i="${i}"`) : ''));
    $('#bFame').innerHTML = rows.join('') || '<div class="item"><div class="sub" style="margin:0">見つかりません。</div></div>';
  }
  // 中身が変わったら、前の結果を消して並べ直す
  function dirty() { B.out = null; if (Rx.active && !Rx.staged) Rx.close(true, true, true); render(); stage(); }
  function drop(k) {
    if (k === 'cur') B.off = true;
    else if (/^m\d/.test(k)) { const m = B.mols.find((x) => `m${x.id}` === k); if (m && --m.n < 1) B.mols = B.mols.filter((x) => x !== m); } else B.set = B.set.filter((x) => x !== k);
    if (!B.mols.length && !B.set.length) B.off = false;
    dirty();
  }
  function bind() {
    const on = (sel, attr, fn) => $(sel).addEventListener('click', (e) => { const b = e.target.closest(`[data-${attr}]`); if (b) fn(b.dataset[attr], b); });
    $('#bCat').innerHTML = CAT.map(([k, n, ic, c, d]) => `<button type="button" data-k="${k}" style="--c:${c};--d:${d}"><span class="b-ci"><svg><use href="#${ic}"/></svg></span><i hidden></i><b>${n}</b></button>`).join('');
    $('#bFlag').innerHTML = FLAG.map(([k, n, ic]) => `<button type="button" class="b-flag" data-f="${k}"><svg><use href="#${ic}"/></svg><span>${n}</span></button>`).join('');
    $('#bMols').innerHTML = MOLS.map(([n, s]) => `<button type="button" class="mini-btn" data-m="${esc(s)}">${n}</button>`).join('');
    on('#bView', 'v', (v) => { B.view = v; render(); });
    on('#bCat', 'k', (k) => { B.cat = k; render(); });
    on('#bRg', 'r', (k) => { if (S.busy) return; if (R[k][2] === 'org') addSmi(R[k][3], R[k][0]); else B.set = B.set.includes(k) ? B.set.filter((x) => x !== k) : [...B.set, k]; dirty(); });
    on('#bShelf', 'del', (k) => { if (!S.busy) drop(k); });
    on('#bFlag', 'f', (k) => { B[k] = B[k] ? 0 : 1; dirty(); });
    on('#bMols', 'm', (s, b) => { if (S.busy) return; if (!S.model) { B.out = null; load(s); render(); } else { addSmi(s, b.textContent); dirty(); } });
    on('#bSug', 'i', (i) => put($('#bSug')._L[+i]));
    on('#bSug', 'net', () => seekNet());
    const seekNet = () => { const q = $('#bAdd').value; seek(q); };
    $('#bAdd').addEventListener('input', () => { B.sug = null; sug(); });
    $('#bAdd').addEventListener('keydown', (e) => { if (e.key === 'Enter' && !e.isComposing) { e.preventDefault(); seek(e.target.value); } });
    $('#bT').addEventListener('input', (e) => { B.T = +e.target.value; if (B.out || (Rx.active && !Rx.staged)) dirty(); else render(); });
    $('#bGo').addEventListener('click', () => run());
    $('#bClear').addEventListener('click', () => { B.set = []; B.mols = []; B.off = false; B.T = 1; FLAG.forEach(([k]) => { B[k] = 0; }); dirty(); });
    $('#bOut').addEventListener('click', (e) => {
      const f = e.target.closest('[data-fix]'), g = e.target.closest('[data-go]');
      if (S.busy) return;
      if (f) { const m = B.out.miss[+f.dataset.fix]; fix(m); run(m); }
      if (g) { const o = B.out, a = o.others[+g.dataset.go]; o.others = [o.a, ...o.others.filter((x) => x !== a)]; o.a = a; o.id = a.rule.id; o.note = NOTE[a.rule.id]?.(a.m.f); render(); fire(a, o.P); }
    });
    on('#bFameCat', 'k', (k) => { cat = k; fame(); });
    $('#bFind').addEventListener('input', (e) => { B.filter = e.target.value; fame(); });
    $('#bFame').addEventListener('click', (e) => {
      const i = e.target.closest('[data-i]')?.dataset.i, n = e.target.closest('[data-no]')?.dataset.no;
      if (i != null) { const x = FAME[+i]; B.view = 'bench'; play(x[2], x[3], x[4] || 0); }
      if (n != null && !S.busy) { const x = FAIL[+n]; B.view = 'bench'; load(x[1]); B.mols = []; B.off = false; B.set = []; x[2].forEach(addKey); B.T = T.findIndex((t) => t[0] === x[3]); FLAG.forEach(([k]) => { B[k] = 0; }); run(); }
    });
    render();
  }
  // 別の分子に変わったり、もとの分子に戻したりしたら、前の結果を消す
  function clear() { if (B.out) { B.out = null; render(); } }
  // 今の分子が変わったとき
  function changed() { B.off = false; B.out = null; stage(); }
  return { bind, render, clear, changed, stage, next, addSmi, addKey, pot, seek, hints, dirty, run, go, play, setup, load, feats, judge, tube, OBS, COND, R, FAME, FAIL, _B: B };
})();
