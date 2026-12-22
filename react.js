'use strict';
/* 化学反応：今の分子に当てはまる反応を探し、反応物の原子が生成物へ組み変わる様子を 3D で動かす。
   反応は「どの結合が切れ、どの結合ができるか」の規則で表す。原子は 1 個ずつ追跡するので、原子の数と電荷は必ず保存される。
   動きは、反応の前と後の結合の条件を少しずつ入れ替えながら形を整えて求めた模式的なもの（量子化学計算ではない） */
const Reaction = (() => {
  const { sub, add, mul, dot, cross, norm, unit, dist } = Chem;

  /* ================= 結合のグラフ ================= */
  const link = (g) => { g.adj = g.atoms.map(() => []); g.bonds.forEach((b, k) => { g.adj[b.a].push({ j: b.b, k }); g.adj[b.b].push({ j: b.a, k }); }); return g; };
  const copy = (g) => link({ atoms: g.atoms.map((a) => ({ e: a.e, q: a.q || 0 })), bonds: g.bonds.map((b) => ({ a: b.a, b: b.b, o: b.o })) });
  const bondOf = (g, i, j) => { const n = g.adj[i].find((x) => x.j === j); return n ? g.bonds[n.k] : null; };
  const osum = (g, i) => g.adj[i].reduce((s, n) => s + g.bonds[n.k].o, 0);
  const nH = (g, i) => g.adj[i].filter((n) => g.atoms[n.j].e === 'H').length;
  const nC = (g, i) => g.adj[i].filter((n) => g.atoms[n.j].e === 'C').length;
  const has = (g, i, e, o) => g.adj[i].some((n) => g.atoms[n.j].e === e && (!o || g.bonds[n.k].o === o));
  const HAL = ['F', 'Cl', 'Br', 'I'], METAL = ['Na', 'K', 'Ag', 'Cu', 'Zn', 'Fe', 'Ni', 'Hg', 'Cr'];
  const acyl = (g, i) => g.atoms[i].e === 'C' && has(g, i, 'O', 2);
  const sp3 = (g, i) => g.atoms[i].e === 'C' && g.adj[i].length === 4;
  // 芳香環：単結合と二重結合が交互に並ぶ六員環
  function arom(g) {
    if (g.ar) return g.ar;
    const out = new Set(), rings = [];
    const go = (p) => {
      const i = p[p.length - 1];
      for (const n of g.adj[i]) {
        if (p.length === 6) { if (n.j === p[0]) { const o = p.map((a, k) => bondOf(g, a, p[(k + 1) % 6]).o); if (o.every((x, k) => x + o[(k + 1) % 6] === 3)) { p.forEach((a) => out.add(a)); if (p[1] < p[5]) rings.push(p.slice()); } } continue; }
        if (n.j > p[0] && !p.includes(n.j) && 'CN'.includes(g.atoms[n.j].e)) go([...p, n.j]);
      }
    };
    g.atoms.forEach((a, i) => { if (a.e === 'C' || a.e === 'N') go([i]); });
    g.ar = out; g.rings = rings;
    return out;
  }
  function parts(g) {
    const c = Array(g.atoms.length).fill(-1), L = [];
    g.atoms.forEach((_, s) => { if (c[s] >= 0) return; const q = [s], id = L.length; c[s] = id; for (let k = 0; k < q.length; k++) for (const n of g.adj[q[k]]) if (c[n.j] < 0) { c[n.j] = id; q.push(n.j); } L.push(q.sort((x, y) => x - y)); });
    return L;
  }
  function pick(g, list) {
    const m = new Map(list.map((a, i) => [a, i]));
    return link({ atoms: list.map((i) => ({ ...g.atoms[i] })), bonds: g.bonds.filter((b) => m.has(b.a) && m.has(b.b)).map((b) => ({ a: m.get(b.a), b: m.get(b.b), o: b.o })) });
  }
  function toOCL(g, X) {
    const m = new OCL.Molecule(g.atoms.length, g.bonds.length);
    g.atoms.forEach((a, i) => { m.addAtom(OCL.Molecule.getAtomicNoFromLabel(a.e)); if (a.q) m.setAtomCharge(i, a.q); });
    // OpenChemLib の内部座標は y・z の向きが逆
    if (X) X.forEach((p, i) => { m.setAtomX(i, p[0]); m.setAtomY(i, -p[1]); m.setAtomZ(i, -p[2]); });
    g.bonds.forEach((b) => { const k = m.addBond(b.a, b.b); m.setBondOrder(k, b.o); });
    return m;
  }
  function fromOCL(m) {
    const g = { atoms: [], bonds: [] };
    for (let i = 0; i < m.getAllAtoms(); i++) g.atoms.push({ e: m.getAtomLabel(i), q: m.getAtomCharge(i) });
    for (let b = 0; b < m.getAllBonds(); b++) g.bonds.push({ a: m.getBondAtom(0, b), b: m.getBondAtom(1, b), o: m.getBondOrder(b) || 1 });
    return link(g);
  }
  const lone1 = (s) => /^\[([A-Z][a-z]?)(\d?[+-])?\]$/.exec(s);
  const chg = (t) => (t ? (t.includes('-') ? -1 : 1) * (parseInt(t) || 1) : 0);
  // 同じ分子かどうかを比べるための文字列（立体は区別しない）
  function idOf(g) {
    if (g.atoms.length === 1) return `${g.atoms[0].e}${g.atoms[0].q}`;
    if (g.atoms.some((a) => METAL.includes(a.e)) || g.atoms.every((a) => a.e === 'H')) { const c = Builder.counts(g); return Object.keys(c).sort().map((e) => e + c[e]).join('') + g.atoms.reduce((s, a) => s + a.q, 0); }
    try { const m = toOCL(g), rad = g.atoms.some((a, i) => a.e === 'C' && osum(g, i) + Math.abs(a.q) < 4); m.removeExplicitHydrogens(); return m.getIDCode() + (rad ? '*' : ''); } catch (e) { return JSON.stringify(Builder.counts(g)); }
  }

  /* ================= 名前と示性式 ================= */
  const NAMES = `[CH3]|メチルラジカル（開始剤）|CH3•;[H][H]|水素|H2;O=O|酸素|O2;N#N|窒素|N2;ClCl|塩素|Cl2;BrBr|臭素|Br2;II|ヨウ素|I2;O|水|H2O;OO|過酸化水素|H2O2;N|アンモニア|NH3;Cl|塩化水素|HCl;Br|臭化水素|HBr;I|ヨウ化水素|HI;C#N|シアン化水素|HCN;[O-][O+]=O|オゾン|O3;O=C=O|二酸化炭素|CO2;[C-]#[O+]|一酸化炭素|CO;O=[Zn]|酸化亜鉛|ZnO;O[N+](=O)[O-]|硝酸|HNO3;OS(=O)(=O)O|硫酸|H2SO4;FB(F)F|三フッ化ホウ素|BF3;OC(=O)[O-]|炭酸水素イオン|HCO3^-;[O-]N=O|亜硝酸イオン|NO2^-;[OH-]|水酸化物イオン|OH^-;[OH3+]|オキソニウムイオン|H3O^+;[NH4+]|アンモニウムイオン|NH4^+;[NH3+][B-](F)(F)F|アンモニア・三フッ化ホウ素|H3N·BF3;
C|メタン|CH4;CC|エタン|C2H6;CCC|プロパン|C3H8;CCCC|ブタン|C4H10;CC(C)C|2-メチルプロパン|CH3CH(CH3)CH3;CCCCC|ペンタン|C5H12;CCCCCC|ヘキサン|C6H14;C1CCCCC1|シクロヘキサン|C6H12;C=C|エチレン|CH2=CH2;C=CC|プロペン（プロピレン）|CH2=CHCH3;C=CCC|1-ブテン|CH2=CHCH2CH3;CC=CC|2-ブテン|CH3CH=CHCH3;CC(C)=C|2-メチルプロペン|CH2=C(CH3)2;C1=CCCCC1|シクロヘキセン|C6H10;C=CC=C|1,3-ブタジエン|CH2=CHCH=CH2;C#C|アセチレン|CH≡CH;CC#C|プロピン|CH≡CCH3;
CCl|クロロメタン|CH3Cl;ClCCl|ジクロロメタン|CH2Cl2;ClC(Cl)Cl|トリクロロメタン（クロロホルム）|CHCl3;ClC(Cl)(Cl)Cl|テトラクロロメタン|CCl4;CCCl|クロロエタン|C2H5Cl;CCBr|ブロモエタン|C2H5Br;CBr|ブロモメタン|CH3Br;ClCCCl|1,2-ジクロロエタン|CH2ClCH2Cl;BrCCBr|1,2-ジブロモエタン|CH2BrCH2Br;CC(Br)CBr|1,2-ジブロモプロパン|CH2BrCHBrCH3;CC(Br)C(C)Br|2,3-ジブロモブタン|CH3CHBrCHBrCH3;CC(Br)C|2-ブロモプロパン|CH3CHBrCH3;CCCBr|1-ブロモプロパン|CH3CH2CH2Br;CC(Cl)C|2-クロロプロパン|CH3CHClCH3;CCCCl|1-クロロプロパン|CH3CH2CH2Cl;CC(C)(C)Br|2-ブロモ-2-メチルプロパン|(CH3)3CBr;CC(C)(C)Cl|2-クロロ-2-メチルプロパン|(CH3)3CCl;CCC(C)Br|2-ブロモブタン|CH3CHBrCH2CH3;IC(I)I|ヨードホルム|CHI3;C=CCl|塩化ビニル|CH2=CHCl;C=CBr|臭化ビニル|CH2=CHBr;C=CC#N|アクリロニトリル|CH2=CHCN;BrC=CBr|1,2-ジブロモエチレン|CHBr=CHBr;ClC=CCl|1,2-ジクロロエチレン|CHCl=CHCl;
CO|メタノール|CH3OH;CCO|エタノール|C2H5OH;CCCO|1-プロパノール|CH3CH2CH2OH;CC(O)C|2-プロパノール|CH3CH(OH)CH3;CCCCO|1-ブタノール|CH3(CH2)3OH;CCC(C)O|2-ブタノール|CH3CH2CH(OH)CH3;CC(C)(C)O|2-メチル-2-プロパノール|(CH3)3COH;OC1CCCCC1|シクロヘキサノール|C6H11OH;OCCO|エチレングリコール|HOCH2CH2OH;OCC(O)CO|グリセリン|C3H5(OH)3;C=CO|ビニルアルコール|CH2=CHOH;OCc1ccccc1|ベンジルアルコール|C6H5CH2OH;COC|ジメチルエーテル|CH3OCH3;CCOCC|ジエチルエーテル|C2H5OC2H5;COCC|エチルメチルエーテル|CH3OC2H5;
C=O|ホルムアルデヒド|HCHO;CC=O|アセトアルデヒド|CH3CHO;CCC=O|プロピオンアルデヒド|C2H5CHO;CC(C)=O|アセトン|CH3COCH3;CCC(C)=O|エチルメチルケトン（2-ブタノン）|CH3COC2H5;O=C1CCCCC1|シクロヘキサノン|C6H10O;O=Cc1ccccc1|ベンズアルデヒド|C6H5CHO;CC(=O)c1ccccc1|アセトフェノン|C6H5COCH3;OC=O|ギ酸|HCOOH;CC(=O)O|酢酸|CH3COOH;CCC(=O)O|プロピオン酸|C2H5COOH;OC(=O)C=CC(=O)O|マレイン酸／フマル酸|HOOCCH=CHCOOH;O=C1C=CC(=O)O1|無水マレイン酸|C4H2O3;CC(=O)OC(C)=O|無水酢酸|(CH3CO)2O;OC(=O)O|炭酸|H2CO3;CC(O)C(=O)O|乳酸|CH3CH(OH)COOH;CC(=O)C(=O)O|ピルビン酸|CH3COCOOH;OC(=O)c1ccccc1C(=O)O|フタル酸|C6H4(COOH)2;O=C1OC(=O)c2ccccc12|無水フタル酸|C8H4O3;
COC(C)=O|酢酸メチル|CH3COOCH3;CCOC(C)=O|酢酸エチル|CH3COOC2H5;COC=O|ギ酸メチル|HCOOCH3;CCOC=O|ギ酸エチル|HCOOC2H5;CC(=O)OC=C|酢酸ビニル|CH2=CHOCOCH3;CCCOC(C)=O|酢酸プロピル|CH3COOC3H7;
c1ccccc1|ベンゼン|C6H6;Cc1ccccc1|トルエン|C6H5CH3;CC(C)c1ccccc1|クメン|C6H5CH(CH3)2;C=Cc1ccccc1|スチレン|C6H5CH=CH2;CCc1ccccc1|エチルベンゼン|C6H5C2H5;[O-][N+](=O)c1ccccc1|ニトロベンゼン|C6H5NO2;Cc1ccc(cc1)[N+](=O)[O-]|p-ニトロトルエン|C6H4(CH3)NO2;Cc1ccccc1[N+](=O)[O-]|o-ニトロトルエン|C6H4(CH3)NO2;[O-][N+](=O)c1cccc(c1)[N+](=O)[O-]|m-ジニトロベンゼン|C6H4(NO2)2;Clc1ccccc1|クロロベンゼン|C6H5Cl;Brc1ccccc1|ブロモベンゼン|C6H5Br;Clc1ccc(Cl)cc1|p-ジクロロベンゼン|C6H4Cl2;Clc1ccccc1Cl|o-ジクロロベンゼン|C6H4Cl2;OS(=O)(=O)c1ccccc1|ベンゼンスルホン酸|C6H5SO3H;Oc1ccccc1|フェノール|C6H5OH;Oc1c(Br)cc(Br)cc1Br|2,4,6-トリブロモフェノール|C6H2Br3OH;Cc1ccccc1O|o-クレゾール|C6H4(CH3)OH;OC(=O)c1ccccc1|安息香酸|C6H5COOH;OC(=O)c1ccccc1O|サリチル酸|C6H4(OH)COOH;COC(=O)c1ccccc1O|サリチル酸メチル|C6H4(OH)COOCH3;CC(=O)Oc1ccccc1C(=O)O|アセチルサリチル酸|C6H4(OCOCH3)COOH;COC(=O)c1ccccc1|安息香酸メチル|C6H5COOCH3;CCOC(=O)c1ccccc1|安息香酸エチル|C6H5COOC2H5;CC(=O)Oc1ccccc1|酢酸フェニル|C6H5OCOCH3;
Nc1ccccc1|アニリン|C6H5NH2;Cc1cccc(c1)[N+](=O)[O-]|m-ニトロトルエン|C6H4(CH3)NO2;Cc1ccc(Cl)cc1|p-クロロトルエン|C6H4(CH3)Cl;Cc1ccccc1Cl|o-クロロトルエン|C6H4(CH3)Cl;Cc1ccc(Br)cc1|p-ブロモトルエン|C6H4(CH3)Br;Cc1ccccc1Br|o-ブロモトルエン|C6H4(CH3)Br;Cc1ccc(cc1)S(=O)(=O)O|p-トルエンスルホン酸|C6H4(CH3)SO3H;Cc1ccccc1S(=O)(=O)O|o-トルエンスルホン酸|C6H4(CH3)SO3H;Oc1ccc(cc1)[N+](=O)[O-]|p-ニトロフェノール|C6H4(OH)NO2;Oc1ccccc1[N+](=O)[O-]|o-ニトロフェノール|C6H4(OH)NO2;Oc1ccc(Cl)cc1|p-クロロフェノール|C6H4(OH)Cl;Oc1ccccc1Cl|o-クロロフェノール|C6H4(OH)Cl;Oc1ccc(Br)cc1|p-ブロモフェノール|C6H4(OH)Br;Oc1ccccc1Br|o-ブロモフェノール|C6H4(OH)Br;Clc1cccc(c1)[N+](=O)[O-]|m-クロロニトロベンゼン|C6H4(Cl)NO2;Brc1cccc(c1)[N+](=O)[O-]|m-ブロモニトロベンゼン|C6H4(Br)NO2;CC1CCCCC1|メチルシクロヘキサン|C6H11CH3;CNC(C)=O|N-メチルアセトアミド|CH3CONHCH3;CCOC(=O)c1ccccc1O|サリチル酸エチル|C6H4(OH)COOC2H5;CC(Cl)CCl|1,2-ジクロロプロパン|CH2ClCHClCH3;CC(Cl)C(C)Cl|2,3-ジクロロブタン|CH3CHClCHClCH3;CCC(C)Cl|2-クロロブタン|CH3CHClCH2CH3;OC(=O)CCC(=O)O|コハク酸|HOOC(CH2)2COOH;OC(=O)C(O)CC(=O)O|リンゴ酸|HOOCCH(OH)CH2COOH;O=CC(=O)O|グリオキシル酸|HOCCOOH;CC(Br)Br|1,1-ジブロモエタン|CH3CHBr2;CC(Cl)Cl|1,1-ジクロロエタン|CH3CHCl2;OC(=O)C=CC(=O)[O-]|マレイン酸水素イオン|HOOCCH=CHCOO^-;OC(=O)c1ccccc1C(=O)[O-]|フタル酸水素イオン|C6H4(COOH)COO^-;CC(=O)Nc1ccccc1|アセトアニリド|C6H5NHCOCH3;CC(=O)Nc1ccc(O)cc1|アセトアミノフェン|C6H4(OH)NHCOCH3;[NH3+]c1ccccc1|アニリニウムイオン|C6H5NH3^+;N#[N+]c1ccccc1|ベンゼンジアゾニウムイオン|C6H5N2^+;Oc1ccc(cc1)N=Nc1ccccc1|p-ヒドロキシアゾベンゼン|C6H5N=NC6H4OH;CN|メチルアミン|CH3NH2;C[NH3+]|メチルアンモニウムイオン|CH3NH3^+;CCN|エチルアミン|C2H5NH2;CC[NH3+]|エチルアンモニウムイオン|C2H5NH3^+;NCC(=O)O|グリシン|H2NCH2COOH;CC(N)C(=O)O|アラニン|H2NCH(CH3)COOH;NCC(=O)NCC(=O)O|グリシルグリシン|H2NCH2CONHCH2COOH;NCC(=O)NC(C)C(=O)O|グリシルアラニン|H2NCH2CONHCH(CH3)COOH;CC(N)C(=O)NCC(=O)O|アラニルグリシン|H2NCH(CH3)CONHCH2COOH;CC(N)C(=O)NC(C)C(=O)O|アラニルアラニン|H2NCH(CH3)CONHCH(CH3)COOH;
C[O-]|メトキシドイオン|CH3O^-;CC[O-]|エトキシドイオン|C2H5O^-;[O-]c1ccccc1|フェノキシドイオン|C6H5O^-;CC(=O)[O-]|酢酸イオン|CH3COO^-;[O-]C=O|ギ酸イオン|HCOO^-;CCC(=O)[O-]|プロピオン酸イオン|C2H5COO^-;[O-]C(=O)c1ccccc1|安息香酸イオン|C6H5COO^-;[O-]C(=O)c1ccccc1O|サリチル酸イオン|C6H4(OH)COO^-;[O-]S(=O)(=O)c1ccccc1|ベンゼンスルホン酸イオン|C6H5SO3^-;[O-]S(=O)[O-]|亜硫酸イオン|SO3^2-;O=S=O|二酸化硫黄|SO2;O=S(=O)=O|三酸化硫黄|SO3;CC(C)(OO)c1ccccc1|クメンヒドロペルオキシド|C6H5C(CH3)2OOH;ClCc1ccccc1|塩化ベンジル|C6H5CH2Cl;BrCc1ccccc1|臭化ベンジル|C6H5CH2Br;ClC1C(Cl)C(Cl)C(Cl)C(Cl)C1Cl|ヘキサクロロシクロヘキサン|C6H6Cl6;COc1ccccc1|アニソール|C6H5OCH3;N#Cc1ccccc1|ベンゾニトリル|C6H5CN;NCC(=O)[O-]|グリシンの陰イオン|H2NCH2COO^-;[NH3+]CC(=O)O|グリシンの陽イオン|HOOCCH2NH3^+`;
  const ATOM = { H0: ['水素（還元剤から）', '(H)'], O0: ['酸素（酸化剤から）', '(O)'], H1: ['水素イオン', 'H^+'], Na0: ['ナトリウム', 'Na'], Na1: ['ナトリウムイオン', 'Na^+'], K1: ['カリウムイオン', 'K^+'], Zn0: ['亜鉛', 'Zn'], Zn2: ['亜鉛イオン', 'Zn^2+'], Ag0: ['銀', 'Ag'], Ag1: ['銀イオン', 'Ag^+'], Cu2: ['銅(II)イオン', 'Cu^2+'],
    'Cl-1': ['塩化物イオン', 'Cl^-'], 'Br-1': ['臭化物イオン', 'Br^-'], 'I-1': ['ヨウ化物イオン', 'I^-'],
    Ag1H6N21: ['ジアンミン銀(I)イオン', '[Ag(NH3)2]^+'], Cu1H12N42: ['テトラアンミン銅(II)イオン', '[Cu(NH3)4]^2+'], H12N4Zn12: ['テトラアンミン亜鉛(II)イオン', '[Zn(NH3)4]^2+'], O1Zn0: ['酸化亜鉛', 'ZnO'], H20: ['水素', 'H2'],
    Hg2: ['水銀(II)イオン', 'Hg^2+'], Cu1: ['銅(I)イオン', 'Cu^+'], Ni20: ['ニッケルの表面', 'Ni'], Cu20: ['銅の表面', 'Cu'], Fe40: ['鉄の表面', 'Fe'], Cl3Fe10: ['塩化鉄(III)', 'FeCl3'], Br3Fe10: ['臭化鉄(III)', 'FeBr3'], Cu2O10: ['酸化銅(I)', 'Cu2O'], Ag2C20: ['銀アセチリド', 'Ag2C2'], Cr1H2O40: ['クロム酸', 'H2CrO4'], Cr1H2O30: ['還元されたクロム', 'H2CrO3'] };
  const SALT = { 'Na^+OH^-': '水酸化ナトリウム', 'K^+OH^-': '水酸化カリウム', 'Na^+HCO3^-': '炭酸水素ナトリウム', 'Na^+NO2^-': '亜硝酸ナトリウム', 'Na^+C6H5O^-': 'ナトリウムフェノキシド', 'Na^+CH3O^-': 'ナトリウムメトキシド', 'Na^+C2H5O^-': 'ナトリウムエトキシド', 'C6H5NH3^+Cl^-': 'アニリン塩酸塩' };
  const POLY = { 'C=C': 'ポリエチレン', 'C=CC': 'ポリプロピレン', 'C=CCl': 'ポリ塩化ビニル', 'C=Cc1ccccc1': 'ポリスチレン', 'CC(=O)OC=C': 'ポリ酢酸ビニル', 'C=CC#N': 'ポリアクリロニトリル' };
  let book = null;
  const smiId = (s) => { const m = OCL.Molecule.fromSmiles(s); m.addImplicitHydrogens(); return idOf(fromOCL(m)); };
  function dict() {
    if (book) return book;
    book = new Map(Object.entries(ATOM).map(([k, [ja, f]]) => [k, { ja, f }]));
    NAMES.replace(/\n/g, '').split(';').forEach((l) => { const [s, ja, f] = l.split('|'); try { const id = smiId(s); if (!book.has(id)) book.set(id, { ja, f, s }); } catch (e) { console.warn('name', s, e); } });
    Object.entries(POLY).forEach(([s, ja]) => { book.get(smiId(s)).poly = ja; });
    return book;
  }
  function hillText(g) {
    const c = Builder.counts(g), q = g.atoms.reduce((s, a) => s + a.q, 0), E = Object.keys(c).sort();
    const o = c.C ? ['C', ...(c.H ? ['H'] : []), ...E.filter((e) => e !== 'C' && e !== 'H')] : E;
    return o.map((e) => e + (c[e] > 1 ? c[e] : '')).join('') + (q ? `^${Math.abs(q) > 1 ? Math.abs(q) : ''}${q > 0 ? '+' : '-'}` : '');
  }
  // 検索で加えた分子の名前を覚えておき、反応式や生成物の一覧でも使う
  function alias(g, ja) { const id = idOf(g); if (ja && !dict().has(id)) book.set(id, { ja, f: hillText(g) }); }
  const nameOf = (g) => { const h = dict().get(idOf(g)), f = hillText(g); return h ? { ...h, known: true } : { ja: null, f }; };
  // 「CH3COO^-」のような書き方を、下付き・上付きの HTML にする
  const fmt = (f) => String(f).split(/(\^\d*[+-])/).map((t) => (t[0] === '^' ? `<sup>${t.slice(1).replace('-', '−')}</sup>` : t.replace(/(\d+)/g, '<sub>$1</sub>'))).join('');

  /* ================= 規則 ================= */
  /* 部分の書き方：'C1=O2 C1-O3'（元素＋番号、- = # は結合次数、~ は何でもよい、X はハロゲン、* は任意の原子）
     手順の書き方：'C1|O3 C1-O5'（| は切断、- = # はその次数にする） */
  const NaOH = [{ s: '[Na+]', p: 'Na90' }, { s: '[OH-]', p: 'O91-H92' }], WATER = 'O|水';
  const HAL2 = [['臭素', 'BrBr'], ['塩素', 'ClCl']], HXS = [['塩化水素', 'Cl'], ['臭化水素', 'Br']];
  const isAcid = (g, m, c = 'C1') => acyl(g, m[c]) && !g.atoms.some((a) => METAL.includes(a.e));
  const alkene = (g, m) => !arom(g).has(m.C1) && !arom(g).has(m.C2);
  // 付加のしやすさ：H は、もともと H の多い炭素に付く（マルコフニコフ則）
  const cation = (g, i) => 3 - nH(g, i) + (g.adj[i].some((n) => arom(g).has(n.j)) ? 2 : 0) - (g.adj[i].some((n) => acyl(g, n.j)) ? 3 : 0);
  const markov = (g, m) => cation(g, m.C2) - cation(g, m.C1);
  const alcoholC = (g, i) => sp3(g, i) && !g.adj[i].some((n) => g.atoms[n.j].e === 'O' && !has(g, n.j, 'H'));
  // 置換基の配向性：電子を与える基はオルト・パラ、引きつける基はメタ
  function orient(g, i) {
    const A = arom(g);
    if (!A.has(i) || g.atoms[i].e !== 'C' || parts(g).length > 1 || g.atoms.reduce((s, a) => s + a.q, 0)) return null;
    const ring = g.rings.find((r) => r.includes(i)), at = ring.indexOf(i);
    let s = 0;
    if (ring.some((a) => g.adj[a].some((n) => g.atoms[n.j].e === 'N' && nH(g, n.j) === 2))) return null;   // アミノ基は酸化されてしまう
    ring.forEach((a, k) => {
      const d = Math.min((k - at + 6) % 6, (at - k + 6) % 6);
      for (const n of g.adj[a]) {
        if (ring.includes(n.j)) continue;
        const e = g.atoms[n.j].e;
        if (e === 'H') continue;
        const pull = acyl(g, n.j) || e === 'S' || (e === 'N' && (g.atoms[n.j].q > 0)) || (e === 'C' && has(g, n.j, 'N', 3));
        const w = e === 'O' || (e === 'N' && !pull) ? 3 : 1;
        s += pull ? (d === 2 ? 1 : -1) : (d === 2 ? -w : d === 3 ? w * 1.2 : w);
      }
    });
    return s;
  }
  // 塩基としてはたらく N：孤立電子対があり、アミドやニトロ基、C=N・C≡N の N ではない
  const base = (g, i) => !g.atoms[i].q && g.atoms[i].e === 'N' && g.adj[i].length === 3 && !g.adj[i].some((n) => acyl(g, n.j) || g.bonds[n.k].o > 1 || 'SO'.includes(g.atoms[n.j].e));
  const RULES = [
    /* ---- 炭化水素 ---- */
    { id: 'burn', ja: '完全燃焼', cond: '点火', type: '酸化', burn: true },
    { id: 'sub', ja: 'ハロゲン置換', cond: '光（紫外線）を当てる', type: '置換', p: ['C1-H2', { pick: [['塩素', 'ClCl'], ['臭素', 'BrBr']], p: 'X3-X4' }],
      ok: (g, m) => (g.atoms.every((a) => ['C', 'H', ...HAL].includes(a.e)) && g.atoms.every((a, i) => a.e !== 'C' || sp3(g, i)) ? nC(g, m.C1) : null),
      st: [['C1|H2 X3|X4 C1-X3 H2-X4', 'C–H の H がハロゲンに置き換わり、ハロゲン化水素ができる']], note: 'ハロゲンが多ければ、生成物の H がさらに置き換わっていきます。' },
    { id: 'h2', ja: '水素の付加', cond: 'Ni または Pt（触媒）', type: '付加', p: ['C1=C2', { s: '[H][H]', p: 'H3-H4' }], ok: (g, m) => (alkene(g, m) ? 0 : null), st: [['H3|H4 C1-H3 C2-H4 C1-C2', '2 個の H が、二重結合の同じ側から付加する']] },
    { id: 'x2', ja: 'ハロゲンの付加', cond: '常温（臭素の赤褐色が消える）', type: '付加', p: ['C1=C2', { pick: HAL2, p: 'X3-X4' }], ok: (g, m) => (alkene(g, m) ? 0 : null),
      st: [['X3|X4 C1-C2 C1-X3 C2-X3', '{X}₂ が二重結合に近づき、環状の陽イオンと {X}⁻ に分かれる', { X3: 1, X4: -1 }], ['C2|X3 C2-X4', '{X}⁻ が反対側から結びつく（トランス付加）', { X3: 0, X4: 0 }, { far: [['X4', 'X3']] }]] },
    { id: 'hx', ja: 'ハロゲン化水素の付加', cond: '触媒を使うこともある', type: '付加', p: ['C1=C2', { pick: HXS, p: 'H3-X4' }], ok: (g, m) => (alkene(g, m) ? markov(g, m) : null),
      st: [['H3|X4 C1-H3 C1-C2', 'H⁺ が付加して、陽イオン（カルボカチオン）になる', { C2: 1, X4: -1 }], ['C2-X4', '{X}⁻ が正電荷をもつ炭素に結びつく', { C2: 0, X4: 0 }]], note: 'H は、H の多いほうの炭素に付きやすい（マルコフニコフ則）。' },
    { id: 'aq', ja: '水の付加', cond: 'リン酸または希硫酸（触媒）', type: '付加', p: ['C1=C2', { s: 'O', p: 'O4-H3 O4-H5' }], ok: (g, m) => (alkene(g, m) ? markov(g, m) : null), st: [['H3|O4 C1-H3 C2-O4 C1-C2', '一方の炭素に H、もう一方に OH が付き、アルコールになる']], note: '実際には、触媒の H⁺ が付いてから水が結びつきます。' },
    { id: 'o3', ja: 'オゾン分解', cond: 'O₃ と反応させ、続いて Zn で処理', type: '酸化', p: ['C1=C2', { s: '[O-][O+]=O', p: 'O3-O4 O4=O5' }, { s: '[Zn]', p: 'Zn6' }], ok: (g, m) => (alkene(g, m) ? 0 : null), st: [['C1|C2 O3|O4 O4|O5 C1=O3 C2=O5 O4=Zn6', '二重結合が切れて、それぞれの炭素が C=O になる', { O3: 0, O4: 0 }]] },
    { id: 'poly', ja: '付加重合', cond: '触媒・加圧など', type: '重合', p: ['C1=C2', { self: 1, p: 'C3=C4' }, { self: 1, p: 'C5=C6' }], ok: (g, m) => (alkene(g, m) && nH(g, m.C1) === 2 && g.atoms.length < 24 ? 0 : null), same: [['C1', 'C3', 'C5'], ['C2', 'C4', 'C6']], st: [['C1-C2 C3-C4 C5-C6 C2-C3 C4-C5', '二重結合が開いて、次々につながる']], poly: true, note: '3 分子分だけを示しています。両端はさらに長くつながります。' },
    { id: 'ynh2', ja: '水素の付加', cond: '触媒（1 分子だけ付加させる）', type: '付加', p: ['C1#C2', { s: '[H][H]', p: 'H3-H4' }], st: [['H3|H4 C1-H3 C2-H4 C1=C2', '三重結合が二重結合になる']] },
    { id: 'ynx2', ja: 'ハロゲンの付加', cond: '常温（1 分子だけ付加）', type: '付加', p: ['C1#C2', { pick: HAL2, p: 'X3-X4' }], st: [['X3|X4 C1-X3 C1=C2', '一方の炭素に {X} が付く', { C2: 1, X4: -1 }], ['C2-X4', '反対側から {X}⁻ が付き、トランス形になる', { C2: 0, X4: 0 }, { far: [['X4', 'X3']] }]] },
    { id: 'ynaq', ja: '水の付加', cond: 'HgSO₄（触媒）と希硫酸', type: '付加', p: ['C1#C2', { s: 'O', p: 'O4-H3 O4-H5' }], ok: (g, m) => markov(g, m), st: [['H3|O4 C1-H3 C2-O4 C1=C2', '水が付加して、C=C に OH の付いた形になる'], ['O4|H5 C1-H5 C1-C2 C2=O4', '不安定なので、すぐに H が移って C=O になる']] },
    { id: 'ynhy', ja: '化合物 H–Y の付加', cond: '触媒', type: '付加', p: ['C1#C2', { pick: [['塩化水素', 'Cl', 'Cl'], ['酢酸', 'CC(=O)O', 'O'], ['シアン化水素', 'C#N', 'C']], p: 'H3-*4' }], ok: (g, m) => markov(g, m), st: [['H3|*4 C1-H3 C2-*4 C1=C2', 'H と残りの部分が三重結合の両側に付き、ビニル化合物になる']] },
    { id: 'tri', ja: 'ベンゼンの生成（3 分子の結合）', cond: '赤熱した鉄に触れさせる', type: '重合', p: ['C1#C2', { self: 1, p: 'C3#C4' }, { self: 1, p: 'C5#C6' }], ok: (g) => (g.atoms.length === 4 ? 0 : null), st: [['C1=C2 C2-C3 C3=C4 C4-C5 C5=C6 C6-C1', '3 分子のアセチレンが輪になって、ベンゼン環ができる']] },
    /* ---- 芳香族 ---- */
    { id: 'no2', ja: 'ニトロ化', cond: '濃硝酸と濃硫酸, 約 60 ℃', type: '置換', p: ['C1-H2', { s: 'O[N+](=O)[O-]', p: 'N3-O4 O4-H5' }], ok: (g, m) => orient(g, m.C1), st: [['C1|H2 N3|O4 C1-N3 H2-O4', '環の H がニトロ基 –NO₂ に置き換わり、水が取れる']] },
    { id: 'arx', ja: 'ハロゲン化', cond: 'Fe または FeCl₃（触媒）', type: '置換', p: ['C1-H2', { pick: [['塩素', 'ClCl'], ['臭素', 'BrBr']], p: 'X3-X4' }], ok: (g, m) => orient(g, m.C1), st: [['C1|H2 X3|X4 C1-X3 H2-X4', '環の H が {X} に置き換わる。二重結合への付加は起こらない']] },
    { id: 'so3h', ja: 'スルホン化', cond: '濃硫酸, 加熱', type: '置換', p: ['C1-H2', { s: 'OS(=O)(=O)O', p: 'S3-O4 O4-H5' }], ok: (g, m) => orient(g, m.C1), st: [['C1|H2 S3|O4 C1-S3 H2-O4', '環の H がスルホ基 –SO₃H に置き換わり、水が取れる']] },
    { id: 'arh2', ja: 'ベンゼン環への水素の付加', cond: 'Ni（触媒）, 高温・高圧', type: '付加', p: ['C1=C2 C2-C3 C3=C4 C4-C5 C5=C6 C6-C1', { s: '[H][H]', p: 'H7-H8' }, { s: '[H][H]', p: 'H9-H10' }, { s: '[H][H]', p: 'H11-H12' }], one: true, ok: (g, m) => (arom(g).has(m.C1) && !g.atoms.some((a) => a.q) ? 0 : null), st: [['H7|H8 H9|H10 H11|H12 C1-H7 C2-H8 C3-H9 C4-H10 C5-H11 C6-H12 C1-C2 C3-C4 C5-C6', '3 分子の H₂ が付加して、平らな環が立体的な環になる']] },
    { id: 'cumene', ja: 'アルケンによるアルキル化（クメンの生成など）', cond: '酸（触媒）', type: '付加', p: ['C1-H2', { s: 'C=CC', p: 'C3=C4 C4-C5' }], ok: (g, m) => (g.atoms.every((a) => 'CH'.includes(a.e)) ? orient(g, m.C1) : null), st: [['C1|H2 C1-C4 C3-H2 C3-C4', 'ベンゼンの C–H がプロペンの二重結合に付加する']], note: '相手がプロペンのときが、クメン法でフェノールを作る第 1 段階です。' },
    { id: 'kmno4', ja: '側鎖の酸化', cond: 'KMnO₄, のち酸性にする', type: '酸化', p: ['C1-C2 C2-H3 C2-H4 C2-H5', { s: '[O]', p: 'O6' }, { s: '[O]', p: 'O7' }, { s: '[O]', p: 'O8' }], ok: (g, m) => (arom(g).has(m.C1) ? 0 : null), st: [['C2|H3 C2|H4 C2|H5 C2=O6 C2-O7 O7-H3 O8-H4 O8-H5', '環に付いた –CH₃ が –COOH まで酸化される']] },
    { id: 'red', ja: 'ニトロ基の還元', cond: 'Sn（または Fe）と濃塩酸, のち NaOH', type: '還元', p: ['C1-N2 N2=O3 N2-O4', ...[5, 6, 7, 8, 9, 10].map((k) => ({ s: '[H]', p: `H${k}` }))], ok: (g, m) => (arom(g).has(m.C1) ? 0 : null), st: [['N2|O3 N2|O4 N2-H5 N2-H6 O3-H7 O3-H8 O4-H9 O4-H10', '–NO₂ の O が水になって外れ、–NH₂ になる', { N2: 0, O4: 0 }]] },
    { id: 'diazo', ja: 'ジアゾ化', cond: 'NaNO₂ と塩酸, 5 ℃ 以下', type: '縮合', p: ['N1-H2 N1-H3 N1-C4', { s: '[Na+]', p: 'Na5' }, { s: '[O-]N=O', p: 'N6-O5 N6=O7' }, { s: 'Cl', p: 'H8-Cl9' }, { s: 'Cl', p: 'H10-Cl11' }], ok: (g, m) => (arom(g).has(m.C4) && !g.atoms[m.N1].q ? 0 : null), st: [['N1|H2 N1|H3 N6|O5 N6|O7 N1#N6 O5-H2 O5-H3 O7-H8 O7-H10 H8|Cl9 H10|Cl11', 'N と N が三重結合でつながり、水が 2 分子できる', { N1: 1, O5: 0, Cl9: -1, Cl11: -1 }]], note: '温度が上がると、窒素を出してフェノールに変わります。' },
    { id: 'azo', ja: 'ジアゾカップリング', cond: 'ナトリウムフェノキシドの水溶液', type: '置換', p: ['N1#N2 N1-C9', { s: '[O-]c1ccccc1', p: 'O3-C4 C4~C5 C5~C6 C6~C7 C7-H8' }], ok: (g, m) => (g.atoms[m.N1].q === 1 && arom(g).has(m.C9) ? 0 : null), st: [['C7|H8 N1=N2 N2-C7 O3-H8', 'パラ位に結びつき、–N=N–（アゾ基）ができて橙赤色になる', { N1: 0, O3: 0 }]] },
    { id: 'br3', ja: '臭素との反応', cond: '臭素水（白色沈殿）', type: '置換', p: ['O1-C2 O1-H11 C2~C3 C3~C4 C4~C5 C5~C6 C6~C7 C7~C2 C3-H8 C5-H9 C7-H10', { s: 'BrBr', p: 'Br12-Br13' }, { s: 'BrBr', p: 'Br14-Br15' }, { s: 'BrBr', p: 'Br16-Br17' }], one: true, ok: (g, m) => (arom(g).has(m.C2) ? 0 : null), st: [['C3|H8 C5|H9 C7|H10 Br12|Br13 Br14|Br15 Br16|Br17 C3-Br12 C5-Br14 C7-Br16 H8-Br13 H9-Br15 H10-Br17', 'OH のオルト位とパラ位の H が、すべて Br に置き換わる']], note: 'フェノールの検出に使います。' },
    { id: 'kolbe', ja: '二酸化炭素との反応', cond: '高温・高圧（コルベ・シュミット反応）', type: '置換', p: ['O1-C2 C2~C3 C3-H4', { s: 'O=C=O', p: 'C5=O6 C5=O7' }], ok: (g, m) => (g.atoms[m.O1].q === -1 && arom(g).has(m.C2) && arom(g).has(m.C3) ? 0 : null), st: [['C3|H4 C3-C5 C5-O6 O1-H4', 'オルト位に CO₂ が結びつき、サリチル酸の塩になる', { O6: -1, O1: 0 }]] },
    /* ---- アルコール・フェノール ---- */
    { id: 'oxal', ja: '酸化', cond: 'K₂Cr₂O₇ と希硫酸', type: '酸化', p: ['C1-O2 O2-H3 C1-H4', { s: '[O]', p: 'O5' }], ok: (g, m) => (alcoholC(g, m.C1) ? 1 - g.adj[m.C1].filter((n) => g.atoms[n.j].e !== 'H').length * 0.1 : null), st: [['C1|H4 O2|H3 C1=O2 O5-H3 O5-H4', 'C と O から H が 1 個ずつ取れて、C=O になる']], note: '第一級アルコールはアルデヒドに、第二級アルコールはケトンになります。' },
    { id: 'dehy', ja: '分子内の脱水', cond: '濃硫酸, 約 160〜170 ℃', type: '脱離', p: ['C1-O2 O2-H5 C1-C3 C3-H4'], ok: (g, m) => (alcoholC(g, m.C1) && sp3(g, m.C3) && g.atoms.every((a) => 'CHO'.includes(a.e)) ? 3 - nH(g, m.C3) : null), st: [['C1|O2 C3|H4 C1=C3 O2-H4', '隣り合う炭素から H と OH が水になって取れ、二重結合ができる']], note: 'H の少ないほうの炭素から H が取れやすい（ザイツェフ則）。' },
    { id: 'ether', ja: '分子間の脱水', cond: '濃硫酸, 約 130〜140 ℃', type: '縮合', p: ['C1-O2 O2-H3', { self: 1, p: 'C4-O5 O5-H6' }], ok: (g, m) => (alcoholC(g, m.C1) && nH(g, m.C1) >= 2 && g.atoms.length < 24 ? 0 : null), same: [['C1', 'C4'], ['O2', 'O5'], ['H3', 'H6']], st: [['C1|O2 O5|H6 C1-O5 O2-H6', '2 分子から水が 1 分子取れて、エーテルになる', null, { far: [['O5', 'O2']] }]] },
    { id: 'na', ja: 'ナトリウムとの反応', cond: '常温（水素が発生）', type: '酸化還元', p: ['O1-H2', { self: 1, p: 'O3-H4' }, { s: '[Na]', p: 'Na5' }, { s: '[Na]', p: 'Na6' }], ok: (g, m) => (!g.atoms[m.O1].q && !g.atoms.some((a) => a.q || a.e === 'N') && !has(g, m.O1, 'O') && !g.atoms.some((a, i) => acyl(g, i) && has(g, i, 'O', 1)) && g.atoms.length < 24 ? 0 : null), same: [['O1', 'O3'], ['H2', 'H4']], st: [['O1|H2 O3|H4 H2-H4', 'Na が電子を 1 個ずつ渡し、2 個の H が H₂ になる', { O1: -1, O3: -1, Na5: 1, Na6: 1 }, { near: [['Na5', 'O1'], ['Na6', 'O3']] }]] },
    { id: 'phna', ja: '水酸化ナトリウムとの反応', cond: '水溶液', type: '中和', p: ['O1-H2 O1-C3', ...NaOH], ok: (g, m) => (arom(g).has(m.C3) && !g.atoms.some((a, i) => acyl(g, i) && has(g, i, 'O', 1)) ? 0 : null), st: [['O1|H2 O91-H2', 'フェノールの H⁺ が OH⁻ に移り、水になる', { O1: -1, O91: 0 }]] },
    { id: 'este', ja: 'カルボン酸とのエステル化', cond: '濃硫酸（触媒）, 加熱', type: '縮合', rev: true, p: ['O5-H6 O5-C7', { pick: [['酢酸', 'CC(=O)O'], ['ギ酸', 'OC=O'], ['安息香酸', 'OC(=O)c1ccccc1'], ['サリチル酸', 'OC(=O)c1ccccc1O']], p: 'C1=O2 C1-O3 O3-H4' }], ok: (g, m) => (alcoholC(g, m.C7) ? nH(g, m.C7) : null), st: 'ESTER' },
    { id: 'ac', ja: 'アセチル化', cond: '無水酢酸', type: '縮合', p: ['O1-H2 O1-C8', { s: 'CC(=O)OC(C)=O', p: 'C3=O4 C3-O5 O5-C6' }], ok: (g, m) => (!g.atoms[m.O1].q && !acyl(g, m.C8) ? (arom(g).has(m.C8) ? 1 : 0) : null), st: [['O1|H2 C3|O5 C3-O1 O5-H2', 'OH の H がアセチル基 CH₃CO– に置き換わり、酢酸ができる']] },
    /* ---- アルデヒド・ケトン ---- */
    { id: 'oxald', ja: '酸化', cond: 'K₂Cr₂O₇ など', type: '酸化', p: ['C1=O2 C1-H3', { s: '[O]', p: 'O4' }], ok: (g, m) => (nC(g, m.C1) + nH(g, m.C1) === 2 ? 0 : null), st: [['C1|H3 C1-O4 O4-H3', 'C–H の間に O が入り、–COOH になる']] },
    { id: 'ag', ja: '銀鏡反応', cond: 'アンモニア性硝酸銀水溶液, 温める', type: '酸化還元', p: ['C1=O2 C1-H3', { s: 'AG', p: 'Ag4-N5 Ag4-N6' }, { s: 'AG', p: 'Ag7-N8 Ag7-N9' }, { s: '[OH-]', p: 'O10-H11' }, { s: '[OH-]', p: 'O12-H13' }, { s: '[OH-]', p: 'O14-H15' }], ok: (g, m) => (nC(g, m.C1) + nH(g, m.C1) === 2 ? 0 : null), one: true, st: [['C1|H3 C1-O10 O10|H11 O12-H11 O14-H3 Ag4|N5 Ag4|N6 Ag7|N8 Ag7|N9', 'アルデヒドが酸化され、Ag⁺ が銀になって析出する', { O10: -1, O12: 0, O14: 0, Ag4: 0, Ag7: 0 }]] },
    { id: 'chi3', ja: 'ヨードホルム反応', cond: 'I₂ と NaOH 水溶液（黄色沈殿）', type: '置換', p: ['C1=O2 C1-C3 C3-H4 C3-H5 C3-H6', ...[7, 9, 11].map((k) => ({ s: 'II', p: `I${k}-I${k + 1}` })), ...[13, 15, 17, 19].flatMap((k) => [{ s: '[Na+]', p: `Na${k + 10}` }, { s: '[OH-]', p: `O${k}-H${k + 1}` }])], ok: (g, m) => (nC(g, m.C1) + nH(g, m.C1) === 2 ? 0 : null), one: true,
      st: [['C3|H4 C3|H5 C3|H6 I7|I8 I9|I10 I11|I12 C3-I7 C3-I9 C3-I11 O13-H4 O15-H5 O17-H6', 'CH₃CO– の H が 3 個とも I に置き換わる', { I8: -1, I10: -1, I12: -1, O13: 0, O15: 0, O17: 0 }], ['C1|C3 C1-O19 O19|H20 C3-H20', 'C–C が切れて、ヨードホルム CHI₃ とカルボン酸の塩になる', { O19: -1 }]] },
    { id: 'co', ja: '還元（水素の付加）', cond: 'Ni など（触媒）', type: '還元', p: ['C1=O2', { s: '[H][H]', p: 'H3-H4' }], ok: (g, m) => (nC(g, m.C1) + nH(g, m.C1) === 2 ? 0 : null), st: [['H3|H4 C1-H3 O2-H4 C1-O2', 'C=O に H₂ が付加して、アルコールになる']] },
    /* ---- カルボン酸・エステル ---- */
    { id: 'esta', ja: 'アルコールとのエステル化', cond: '濃硫酸（触媒）, 加熱', type: '縮合', rev: true, p: ['C1=O2 C1-O3 O3-H4', { pick: [['エタノール', 'CCO'], ['メタノール', 'CO'], ['1-プロパノール', 'CCCO']], p: 'O5-H6 O5-C7' }], ok: (g, m) => (isAcid(g, m) ? 0 : null), st: 'ESTER' },
    { id: 'acna', ja: '水酸化ナトリウムとの中和', cond: '水溶液', type: '中和', p: ['O1-H2 O1-*3', ...NaOH], ok: (g, m) => (acyl(g, m['*3']) || g.atoms[m['*3']].e === 'S' ? 0 : null), st: [['O1|H2 O91-H2', '酸の H⁺ が OH⁻ に移り、塩と水になる', { O1: -1, O91: 0 }]] },
    { id: 'hco3', ja: '炭酸水素ナトリウムとの反応', cond: '水溶液（二酸化炭素が発生）', type: '中和', p: ['O1-H2 O1-*3', { s: '[Na+]', p: 'Na4' }, { s: 'OC(=O)[O-]', p: 'C6-O5 O5-H7 C6=O8 C6-O9' }], ok: (g, m) => (acyl(g, m['*3']) || g.atoms[m['*3']].e === 'S' ? 0 : null), st: [['O1|H2 C6|O5 C6=O9 O5-H2', '炭酸より強い酸なので、CO₂ が追い出される', { O1: -1, O9: 0 }]], note: 'カルボン酸の検出に使います。フェノールでは起こりません。' },
    { id: 'anh', ja: '酸無水物の生成（分子間の脱水）', cond: 'P₄O₁₀, 加熱', type: '縮合', p: ['C1=O7 C1-O2 O2-H3', { self: 1, p: 'C4=O8 C4-O5 O5-H6' }], ok: (g, m) => (isAcid(g, m) && nC(g, m.C1) === 1 && g.atoms.length <= 11 && !g.atoms.some((a) => a.e === 'N') ? 0 : null), same: [['C1', 'C4'], ['O7', 'O8'], ['O2', 'O5'], ['H3', 'H6']], st: [['C1|O2 O5|H6 C1-O5 O2-H6', '2 分子から水が 1 分子取れる']] },
    { id: 'anhi', ja: '酸無水物の生成（分子内の脱水）', cond: '加熱', type: '縮合', one: true, p: ['C1=O7 C1-O2 O2-H3 C4=O8 C4-O5 O5-H6 C1-C9 C9~C10 C10-C4'], ok: (g, m, X) => (g.adj[m.C9].length === 3 && g.adj[m.C10].length === 3 && (!X || Math.abs(Chem.dihedral(X[m.C1], X[m.C9], X[m.C10], X[m.C4])) < 60) ? 0 : null), st: [['C1|O2 O5|H6 C1-O5 O2-H6', '近くにある 2 つの –COOH から水が取れて、環になる']], note: 'シス形のマレイン酸では起こりますが、トランス形のフマル酸では起こりません。' },
    { id: 'pep', ja: 'ペプチド結合の生成', cond: '縮合', type: '縮合', p: ['C1=O2 C1-O3 O3-H4 C1-C8 C8-N9', { pick: [['グリシン', 'NCC(=O)O'], ['L-アラニン', 'C[C@H](N)C(=O)O']], p: 'N5-H6 N5-C7' }], ok: (g, m) => (nH(g, m.N9) >= 1 ? 0 : null), st: [['C1|O3 N5|H6 C1-N5 O3-H6', '–COOH と –NH₂ から水が取れて、–CO–NH– でつながる']] },
    { id: 'hyd', ja: '加水分解（酸）', cond: '希硫酸（触媒）, 加熱', type: '加水分解', rev: true, p: ['C1=O2 C1-O3 O3-C4', { s: 'O', p: 'O5-H6 O5-H7' }], ok: (g, m) => (!acyl(g, m.C4) ? 0 : null), st: [['C1-O2 C1-O5 O5|H6 O2-H6', '水の O が C=O の炭素に結びつく（四面体形の中間体）'], ['C1|O3 C1=O2 O2|H6 O3-H6', 'アルコールの部分が外れ、カルボン酸に戻る']] },
    { id: 'sap', ja: 'けん化（塩基による加水分解）', cond: 'NaOH 水溶液, 加熱', type: '加水分解', p: ['C1=O2 C1-O3 O3-C4', ...NaOH], ok: (g, m) => (!acyl(g, m.C4) ? 0 : null), st: [['C1-O2 C1-O91', 'OH⁻ が C=O の炭素に結びつく（四面体形の中間体）', { O2: -1, O91: 0 }], ['C1|O3 C1=O2 O91|H92 O3-H92', 'アルコールが外れ、カルボン酸の塩になる', { O2: 0, O91: -1 }]] },
    { id: 'ahw', ja: '加水分解', cond: '水', type: '加水分解', p: ['C1=O2 C1-O3 O3-C4 C4=O5', { s: 'O', p: 'O6-H7 O6-H8' }], ok: () => 0, st: [['C1|O3 C1-O6 O6|H7 O3-H7', '水が入って、カルボン酸 2 つに分かれる']] },
    { id: 'weak', ja: '弱酸の遊離', cond: '塩酸を加える', type: '中和', p: ['O1-C2', { s: 'Cl', p: 'H3-Cl4' }], ok: (g, m) => (g.atoms[m.O1].q === -1 && has(g, m.C2, 'C') + has(g, m.C2, 'H') > 0 && (acyl(g, m.C2) || arom(g).has(m.C2)) ? 0 : null), st: [['H3|Cl4 O1-H3', '強い酸の H⁺ を受け取り、もとの弱い酸に戻る', { O1: 0, Cl4: -1 }]] },
    /* ---- 分子どうしの反応（相手は PARTNER で差し替えられる） ---- */
    { id: 'amid', ja: 'アミドの生成（アミンとの縮合）', cond: '縮合剤を加えるか、加熱する', type: '縮合', p: ['C1=O2 C1-O3 O3-H4', { s: 'Nc1ccccc1', p: 'N5-H6 N5-C7' }], ok: (g, m) => (isAcid(g, m) && !g.atoms.some((a, i) => a.e === 'N' && base(g, i)) ? 0 : null), st: [['C1-N5 C1-O2', 'アミノ基の孤立電子対が C=O の炭素を攻撃する', { N5: 1, O2: -1 }], ['N5|H6 O3-H6', 'N から OH へ H⁺ が移る', { N5: 0, O3: 1 }], ['C1=O2 C1|O3', '水が外れ、C=O が戻ってアミド結合になる', { O2: 0, O3: 0 }]], note: '混ぜただけでは塩になって止まります。ジカルボン酸とジアミンなら、両端で縮合が続いてポリアミド（ナイロン 66 など）になります。' },
    { id: 'acam', ja: 'アミン・アンモニアとの中和', cond: '混ぜる', type: '中和', p: ['O1-H2 O1-*3', { s: 'N', p: 'N4' }], ok: (g, m) => ((acyl(g, m['*3']) || g.atoms[m['*3']].e === 'S') && !g.atoms.some((a, i) => a.e === 'N' && base(g, i)) ? 0 : null), st: [['O1|H2 N4-H2', '酸の H⁺ が N の孤立電子対に移り、塩になる', { O1: -1, N4: 1 }]] },
    { id: 'acph', ja: 'より強い酸によるフェノールの遊離', cond: '混ぜる', type: '中和', p: ['O1-C2', { s: 'CC(=O)O', p: 'O3-H4 O3-*5' }], ok: (g, m) => (g.atoms[m.O1].q === -1 && arom(g).has(m.C2) ? 0 : null), st: [['O3|H4 O1-H4', 'カルボン酸はフェノールより強い酸なので、H⁺ が O⁻ に移る', { O3: -1, O1: 0 }]] },
    { id: 'will', ja: 'エーテルの生成（置換）', cond: '加熱（ウィリアムソン合成）', type: '置換', p: ['C1-X2', { s: '[O-]c1ccccc1', p: 'O3-C4' }], ok: (g, m) => (sp3(g, m.C1) && nC(g, m.C1) < 3 && g.adj[m.C1].filter((n) => HAL.includes(g.atoms[n.j].e)).length === 1 && g.atoms[m.X2].e !== 'F' ? 3 - nC(g, m.C1) : null), st: [['C1|X2 C1-O3', 'O⁻ が {X} の反対側から近づき、{X}⁻ と入れ替わる', { X2: -1, O3: 0 }, { far: [['O3', 'X2']] }]] },
    { id: 'phf', ja: 'ホルムアルデヒドの付加（付加縮合の 1 段目）', cond: '酸または塩基（触媒）, 加熱', type: '付加', net: true, p: ['O1-C2 C2~C3 C3-H4', { s: 'C=O', p: 'C5=O6' }], ok: (g, m) => (arom(g).has(m.C2) && arom(g).has(m.C3) && nH(g, m.O1) === 1 ? 0 : null), st: [['C3|H4 C3-C5 C5-O6 O6-H4', 'フェノールのオルト位（またはパラ位）に –CH₂OH が付く']], note: 'できた –CH₂OH が、別のフェノールと水を出して縮合します。付加と縮合を繰り返すと、立体網目構造のフェノール樹脂になります。' },
    /* ---- ハロゲン化物・アミン ---- */
    { id: 'sn2', ja: '置換（アルコールの生成）', cond: 'NaOH 水溶液, 加熱', type: '置換', p: ['C1-X2', ...NaOH], ok: (g, m) => (sp3(g, m.C1) && nC(g, m.C1) < 3 && g.adj[m.C1].filter((n) => HAL.includes(g.atoms[n.j].e)).length === 1 && g.atoms[m.X2].e !== 'F' ? 0 : null), st: [['C1|X2 C1-O91', 'OH⁻ が {X} の反対側から近づき、傘が裏返るように立体が反転する', { X2: -1, O91: 0 }, { far: [['O91', 'X2']] }]] },
    { id: 'sn1', ja: '置換（アルコールの生成）', cond: '水溶液', type: '置換', p: ['C1-X2', ...NaOH], ok: (g, m) => (sp3(g, m.C1) && nC(g, m.C1) === 3 ? 0 : null), st: [['C1|X2', '{X}⁻ が外れて、平らな陽イオン（カルボカチオン）になる', { C1: 1, X2: -1 }], ['C1-O91', 'OH⁻ が結びつく', { C1: 0, O91: 0 }]] },
    { id: 'e2', ja: '脱離（アルケンの生成）', cond: 'KOH のエタノール溶液, 加熱', type: '脱離', p: ['C1-X2 C1-C3 C3-H4', { s: '[K+]', p: 'K5' }, { s: '[OH-]', p: 'O6-H7' }], ok: (g, m) => (sp3(g, m.C1) && sp3(g, m.C3) && g.atoms[m.X2].e !== 'F' ? 3 - nH(g, m.C3) : null), st: [['C1|X2 C3|H4 C1=C3 O6-H4', 'H と {X} が取れて、二重結合ができる', { X2: -1, O6: 0 }]] },
    { id: 'nhcl', ja: '酸との反応', cond: '塩酸（または塩化水素の気体）', type: '中和', p: ['N1', { s: 'Cl', p: 'H2-Cl3' }], ok: (g, m) => (!g.atoms[m.N1].q && g.adj[m.N1].length === 3 && !g.adj[m.N1].some((n) => acyl(g, n.j)) ? nC(g, m.N1) : null), st: [['H2|Cl3 N1-H2', 'N の孤立電子対に H⁺ が配位結合して、塩になる', { N1: 1, Cl3: -1 }]] },
    { id: 'nac', ja: 'アセチル化', cond: '無水酢酸', type: '縮合', p: ['N1-H2 N1-C8', { s: 'CC(=O)OC(C)=O', p: 'C3=O4 C3-O5 O5-C6' }], ok: (g, m) => (!g.atoms[m.N1].q && !acyl(g, m.C8) && nH(g, m.N1) >= 1 ? 0 : null), st: [['N1|H2 C3|O5 C3-N1 O5-H2', 'アミノ基の H がアセチル基に置き換わり、アミド結合ができる']] },
    { id: 'free', ja: '弱塩基の遊離', cond: 'NaOH 水溶液を加える', type: '中和', p: ['N1-H2', ...NaOH], ok: (g, m) => (g.atoms[m.N1].q === 1 ? 0 : null), st: [['N1|H2 O91-H2', 'OH⁻ が H⁺ を受け取り、もとの弱い塩基に戻る', { N1: 0, O91: 0 }]] },
    /* ---- 条件や試薬で進み方が変わる反応 ---- */
    { id: 'bzl', ja: '側鎖のハロゲン置換', cond: '光（紫外線）を当てる', type: '置換', p: ['C1-H2 C1-C7', { pick: [['塩素', 'ClCl'], ['臭素', 'BrBr']], p: 'X3-X4' }], ok: (g, m) => (sp3(g, m.C1) && arom(g).has(m.C7) && g.atoms.every((a) => ['C', 'H', ...HAL].includes(a.e)) ? 0 : null), st: [['C1|H2 X3|X4 C1-X3 H2-X4', '環ではなく、環に付いた炭素の H が {X} に置き換わる']] },
    { id: 'bhc', ja: 'ベンゼン環への塩素の付加', cond: '光（紫外線）を当てる', type: '付加', one: true, p: ['C1=C2 C2-C3 C3=C4 C4-C5 C5=C6 C6-C1', { s: 'ClCl', p: 'Cl7-Cl8' }, { s: 'ClCl', p: 'Cl9-Cl10' }, { s: 'ClCl', p: 'Cl11-Cl12' }], ok: (g) => (g.atoms.length === 12 && arom(g).size === 6 ? 0 : null), st: [['Cl7|Cl8 Cl9|Cl10 Cl11|Cl12 C1-Cl7 C2-Cl8 C3-Cl9 C4-Cl10 C5-Cl11 C6-Cl12 C1-C2 C3-C4 C5-C6', '3 分子の Cl₂ が付加して、ヘキサクロロシクロヘキサンになる']] },
    { id: 'wacker', ja: '酸化（カルボニル化合物の生成）', cond: 'PdCl₂ と CuCl₂（触媒）, O₂', type: '酸化', p: ['C1=C2 C2-H3', { s: '[O]', p: 'O4' }], ok: (g, m) => (alkene(g, m) && g.atoms.every((a) => 'CH'.includes(a.e)) && markov(g, m) >= 0 ? markov(g, m) : null), st: [['C1-C2 C2|H3 C1-H3 C2=O4', 'C=C の一方に O が付き、H が隣の炭素へ移って C=O になる']] },
    { id: 'rohx', ja: 'ハロゲン化水素との置換', cond: '濃い酸, 加熱', type: '置換', p: ['C1-O2 O2-H5', { pick: [['臭化水素', 'Br'], ['塩化水素', 'Cl']], p: 'H3-X4' }], ok: (g, m) => (alcoholC(g, m.C1) && g.atoms.every((a) => 'CHO'.includes(a.e)) ? nC(g, m.C1) : null), st: [['H3|X4 O2-H3', 'OH に H⁺ が付き、水として外れやすくなる', { X4: -1, O2: 1 }], ['C1|O2 C1-X4', '水が外れ、{X}⁻ が結びつく', { O2: 0, X4: 0 }, { far: [['X4', 'O2']] }]] },
    { id: 'feh', ja: 'フェーリング液の還元', cond: 'フェーリング液を加えて加熱（赤色沈殿）', type: '酸化還元', one: true, p: ['C1=O2 C1-H3', { s: '[Cu2+]', p: 'Cu4' }, { s: '[Cu2+]', p: 'Cu5' }, ...[10, 12, 14, 16, 18].map((k) => ({ s: '[OH-]', p: `O${k}-H${k + 1}` }))], ok: (g, m) => (nC(g, m.C1) + nH(g, m.C1) === 2 && !g.adj[m.C1].some((n) => arom(g).has(n.j)) ? 0 : null), st: [['C1|H3 C1-O10 O10|H11 O12-H11 O14-H3 O16|H17 O16-Cu4 O16-Cu5 O18-H17', 'アルデヒドが酸化され、Cu²⁺ が酸化銅(I) Cu₂O になって沈殿する', { O10: -1, O12: 0, O14: 0, O16: 0, O18: 0, Cu4: 0, Cu5: 0 }]] },
    { id: 'chi3a', ja: 'ヨードホルム反応（アルコール）', cond: 'I₂ と NaOH 水溶液, 温める（黄色沈殿）', type: '置換', one: true, p: ['C1-O2 O2-H30 C1-H31 C1-C3 C3-H4 C3-H5 C3-H6', ...[7, 9, 11, 25].map((k) => ({ s: 'II', p: `I${k}-I${k + 1}` })), ...[13, 15, 17, 19, 21, 23].flatMap((k) => [{ s: '[Na+]', p: `Na${k + 20}` }, { s: '[OH-]', p: `O${k}-H${k + 1}` }])], ok: (g, m) => (alcoholC(g, m.C1) && nH(g, m.C3) === 3 && g.atoms.length < 24 ? 0 : null),
      st: [['C1|H31 O2|H30 C1=O2 I25|I26 O21-H31 O23-H30', 'まず I₂ に酸化されて、CH₃CO– をもつ化合物になる', { I25: -1, I26: -1, O21: 0, O23: 0 }], ['C3|H4 C3|H5 C3|H6 I7|I8 I9|I10 I11|I12 C3-I7 C3-I9 C3-I11 O13-H4 O15-H5 O17-H6', 'CH₃CO– の H が 3 個とも I に置き換わる', { I8: -1, I10: -1, I12: -1, O13: 0, O15: 0, O17: 0 }], ['C1|C3 C1-O19 O19|H20 C3-H20', 'C–C が切れて、ヨードホルム CHI₃ とカルボン酸の塩になる', { O19: -1 }]] },
    { id: 'amh', ja: 'アミドの加水分解', cond: '塩酸または希硫酸, 加熱', type: '加水分解', p: ['C1=O2 C1-N3', { s: 'O', p: 'O5-H6 O5-H7' }], ok: (g, m) => (!g.atoms[m.N3].q && !g.atoms.some((a) => a.q) ? 0 : null), st: [['C1-O2 C1-O5 O5|H6 O2-H6', '水の O が C=O の炭素に結びつく（四面体形の中間体）'], ['C1|N3 C1=O2 O2|H6 N3-H6', 'アミンの部分が外れ、カルボン酸ができる']], note: '酸性の水溶液では、できたアミンはさらに H⁺ と結びついて塩になります。タンパク質がアミノ酸に分かれるのも、この反応です。' },
    { id: 'fuse', ja: 'アルカリ融解', cond: 'NaOH（固体）, 約 300 ℃', type: '置換', one: true, p: ['C1-S2 S2-O3 O3-H4 S2=O5 S2=O6', ...[11, 13, 15].flatMap((k) => [{ s: '[Na+]', p: `Na${k + 20}` }, { s: '[OH-]', p: `O${k}-H${k + 1}` }])], ok: (g, m) => (arom(g).has(m.C1) ? 0 : null), st: [['C1|S2 C1-O11 O11|H12 O3|H4 O13-H4 O15-H12 S2-O6', '–SO₃H が –O⁻ に置き換わり、フェノールの塩になる', { O11: -1, O3: -1, O6: -1, O13: 0, O15: 0 }]], note: 'このあと酸を加えると、フェノールが遊離します。' },
    { id: 'dow', ja: '水酸化ナトリウムとの置換', cond: 'NaOH 水溶液, 高温・高圧（約 300 ℃）', type: '置換', one: true, p: ['C1-X2', ...[11, 13].flatMap((k) => [{ s: '[Na+]', p: `Na${k + 20}` }, { s: '[OH-]', p: `O${k}-H${k + 1}` }])], ok: (g, m) => (arom(g).has(m.C1) && g.atoms[m.X2].e !== 'F' ? 0 : null), st: [['C1|X2 C1-O11 O11|H12 O13-H12', '{X} が –O⁻ に置き換わり、フェノールの塩になる', { X2: -1, O11: -1, O13: 0 }]], note: 'ベンゼン環に直接付いたハロゲンは外れにくいので、きびしい条件が要ります。' },
    { id: 'dzw', ja: 'ジアゾニウム塩の分解', cond: '水溶液を温める（5 ℃ より高い）', type: '置換', p: ['N1#N2 N1-C9', { s: 'O', p: 'O3-H4 O3-H5' }, { s: 'O', p: 'O80' }], ok: (g, m) => (g.atoms[m.N1].q === 1 && arom(g).has(m.C9) ? 0 : null), st: [['C9|N1', '安定な N₂ が外れて、環に正の電荷が残る', { C9: 1, N1: 0 }], ['C9-O3', '水の孤立電子対が結びつく', { C9: 0, O3: 1 }], ['O3|H4 O80-H4', 'H⁺ が取れて、フェノールになる', { O3: 0, O80: 1 }]], note: 'ジアゾ化を 5 ℃ 以下で行うのは、この分解を防ぐためです。' },
    { id: 'cumox', ja: 'クメンの酸化', cond: '空気（O₂）, 約 100 ℃', type: '酸化', p: ['C1-H2 C1-C3 C1-C4 C1-C5', { s: 'O=O', p: 'O6=O7' }], one: true, ok: (g, m) => (arom(g).has(m.C3) && sp3(g, m.C4) && sp3(g, m.C5) ? 0 : null), st: [['C1|H2 C1-O6 O6-O7 O7-H2', 'C–H の間に O₂ が入り、クメンヒドロペルオキシドになる']], note: 'クメン法の第 2 段階です。' },
    { id: 'cumac', ja: 'クメンヒドロペルオキシドの分解', cond: '希硫酸（触媒）', type: '分解', p: ['C1-C2 C1-O3 O3-O4 O4-H5'], one: true, ok: (g, m) => (arom(g).has(m.C2) ? 0 : null), st: [['C1|C2 C2-O3 O3|O4 C1|O3 C1=O4 O4|H5 O3-H5', 'O–O が切れて、フェノールとアセトンに分かれる']], note: 'クメン法の最後の段階です。' },
    { id: 'phco2', ja: '二酸化炭素によるフェノールの遊離', cond: '水溶液に CO₂ を通じる', type: '中和', p: ['O1-C2', { s: 'O=C=O', p: 'C5=O6 C5=O7' }, { s: 'O', p: 'O8-H9 O8-H10' }], ok: (g, m) => (g.atoms[m.O1].q === -1 && arom(g).has(m.C2) ? 0 : null), st: [['C5-O6 C5-O8', 'CO₂ と水が結びつき、炭酸ができる', { O6: -1, O8: 1 }], ['O8|H9 O1-H9', 'フェノールより強い酸なので、H⁺ が O⁻ に移る', { O8: 0, O1: 0 }]], note: '酸の強さは、カルボン酸 ＞ 炭酸 ＞ フェノール の順です。' },
    { id: 'co2oh', ja: '水酸化ナトリウムとの反応', cond: '水溶液に通じる', type: '中和', p: ['C1=O2 C1=O3', ...NaOH], ok: (g) => (g.atoms.length === 3 ? 0 : null), st: [['C1-O2 C1-O91', 'OH⁻ が C を攻撃し、炭酸水素イオンになる', { O2: -1, O91: 0 }]], note: 'NaOH が十分にあれば、さらに H⁺ を失って炭酸ナトリウム Na₂CO₃ になります。' },
    { id: 'so2ox', ja: '三酸化硫黄の生成', cond: 'V₂O₅（触媒）, 約 450 ℃', type: '酸化', rev: true, one: true, p: ['S1=O2 S1=O3', { self: 1, p: 'S4=O5 S4=O6' }, { s: 'O=O', p: 'O7=O8' }], same: [['S1', 'S4'], ['O2', 'O5'], ['O3', 'O6']], ok: (g) => (g.atoms.length === 3 ? 0 : null), st: [['O7|O8 S1=O7 S4=O8', 'SO₂ 2 分子と O₂ 1 分子から、SO₃ が 2 分子できる']], note: '接触法で硫酸を作るときの中心になる反応です。' },
    { id: 'so3w', ja: '水との反応', cond: '水（濃硫酸に吸収させて薄める）', type: '付加', one: true, p: ['S1=O2 S1=O3 S1=O4', { s: 'O', p: 'O5-H6 O5-H7' }], ok: (g) => (g.atoms.length === 4 ? 0 : null), st: [['S1-O5 S1-O2', '水の孤立電子対が S を攻撃する', { O5: 1, O2: -1 }], ['O5|H6 O2-H6', 'H⁺ が移って、硫酸になる', { O5: 0, O2: 0 }]] },
    { id: 'acag', ja: '銀アセチリドの生成', cond: 'アンモニア性硝酸銀水溶液（白色沈殿）', type: '置換', one: true, p: ['C1#C2 C1-H3 C2-H7', { s: 'AG', p: 'Ag4-N5 Ag4-N6' }, { s: 'AG', p: 'Ag8-N9 Ag8-N10' }], ok: (g) => (g.atoms.length === 4 ? 0 : null), st: [['C1|H3 C1-Ag4 Ag4|N5 Ag4|N6 N5-H3 C2|H7 C2-Ag8 Ag8|N9 Ag8|N10 N9-H7', '三重結合の C に付いた H が Ag に置き換わる', { N5: 1, N9: 1, Ag4: 0, Ag8: 0 }]], note: '三重結合の炭素に付いた H は、わずかに酸の性質をもちます。乾いた銀アセチリドは爆発しやすい物質です。' },
    /* ---- 無機 ---- */
    { id: 'hx0', ja: 'ハロゲンとの反応', cond: '光を当てる（塩素は爆発的に反応）', type: '酸化還元', p: ['H1-H2', { pick: [['塩素', 'ClCl'], ['臭素', 'BrBr'], ['ヨウ素', 'II']], p: 'X3-X4' }], st: [['H1|H2 X3|X4 H1-X3 H2-X4', '結合が組み変わって、ハロゲン化水素が 2 分子できる']], rev: (c) => c === 2 },
    { id: 'nh3', ja: 'アンモニアの合成', cond: '四酸化三鉄（触媒）, 高温・高圧', type: '酸化還元', rev: true, p: ['N1#N2', { s: '[H][H]', p: 'H3-H4' }, { s: '[H][H]', p: 'H5-H6' }, { s: '[H][H]', p: 'H7-H8' }], ok: (g) => (g.atoms.length === 2 ? 0 : null), one: true, st: [['N1|N2 H3|H4 H5|H6 H7|H8 N1-H3 N1-H4 N1-H5 N2-H6 N2-H7 N2-H8', '三重結合が切れて、N に H が 3 個ずつ付く']], note: 'ハーバー・ボッシュ法。' },
    { id: 'h2o2', ja: '分解', cond: 'MnO₂（触媒）', type: '酸化還元', p: ['O1-O2 O1-H3 O2-H4', { self: 1, p: 'O5-O6' }], ok: () => 0, one: true, st: [['O1|H3 O2|H4 O1=O2 O5|O6 O5-H3 O6-H4', '一方から H が移って、酸素と 2 分子の水になる']] },
    { id: 'elec', ja: '電気分解', cond: 'NaOH などを加えて電流を流す', type: '酸化還元', p: ['O1-H2 O1-H3', { self: 1, p: 'O4-H5 O4-H6' }], one: true, ok: (g) => (g.atoms.length === 3 ? 0 : null), st: [['O1|H2 O1|H3 O4|H5 O4|H6 O1=O4 H2-H3 H5-H6', '水 2 分子から、水素 2 分子と酸素 1 分子ができる']], note: '実際には陰極で H₂、陽極で O₂ が発生します。' },
    { id: 'ion', ja: '水中での電離', cond: '水に溶かす', type: '電離', rev: (c, g) => g.atoms.some((a) => a.e === 'C'), p: ['*1-H2', { s: 'O', p: 'O3' }], ok: (g, m) => { const e = g.atoms[m['*1']].e; return (HAL.includes(e) && g.atoms.length === 2) || (e === 'O' && !g.atoms.some((a) => a.e === 'N') && g.adj[m['*1']].some((n) => acyl(g, n.j) || g.atoms[n.j].e === 'S')) ? 0 : null; }, st: [['*1|H2 O3-H2', 'H⁺ が水の孤立電子対に移り、オキソニウムイオンができる', { '*1': -1, O3: 1 }]] },
    { id: 'hcln', ja: '水酸化ナトリウムとの中和', cond: '水溶液', type: '中和', p: ['H1-X2', ...NaOH], ok: (g) => (g.atoms.length === 2 ? 0 : null), st: [['H1|X2 O91-H1', 'H⁺ と OH⁻ から水ができる', { X2: -1, O91: 0 }]] },
    { id: 'nh4', ja: '水中での電離', cond: '水に溶かす', type: '電離', rev: true, p: ['N1', { s: 'O', p: 'O2-H3 O2-H4' }], ok: (g, m) => (!g.atoms[m.N1].q && g.atoms.length <= 10 && g.adj[m.N1].length === 3 && g.atoms.every((a) => 'NCH'.includes(a.e)) ? 0 : null), st: [['O2|H3 N1-H3', '水から H⁺ を受け取り、OH⁻ ができる（弱い塩基性）', { N1: 1, O2: -1 }]] },
    { id: 'bf3', ja: '三フッ化ホウ素との反応', cond: '混ぜる', type: '配位', p: ['N1', { s: 'FB(F)F', p: 'B2' }], ok: (g) => (g.atoms.length === 4 && nH(g, 0) + 1 >= 1 && Builder.counts(g).H === 3 && Builder.counts(g).N === 1 ? 0 : null), st: [['N1-B2', 'N の孤立電子対が、B の空の軌道に配位する', { N1: 1, B2: -1 }]] },
    ...[['ag2', 'Ag', '+', 2, '直線形', '銀'], ['cu4', 'Cu', '2+', 4, '正方形', '銅(II)'], ['zn4', 'Zn', '2+', 4, '正四面体形', '亜鉛']].map(([id, e, q, n, shape, ja]) => ({ id, ja: `${ja}イオンとの錯イオン`, cond: 'アンモニア水を過剰に加える', type: '配位', p: ['N1', ...Array.from({ length: n - 1 }, (_, k) => ({ self: 1, p: `N${k + 2}` })), { s: `[${e}${q}]`, p: `${e}9` }], ok: (g) => (g.atoms.length === 4 && Builder.counts(g).H === 3 && Builder.counts(g).N === 1 ? 0 : null), st: [[Array.from({ length: n }, (_, k) => `${e}9-N${k + 1}`).join(' '), `${n} 個の NH₃ が ${e} に配位結合して、${shape}の錯イオンになる`]] })),
    { id: 'meoh', ja: 'メタノールの合成', cond: 'ZnO など（触媒）, 高温・高圧', type: '還元', p: ['C1#O2', { s: '[H][H]', p: 'H3-H4' }, { s: '[H][H]', p: 'H5-H6' }], ok: (g) => (g.atoms.length === 2 ? 0 : null), st: [['H3|H4 H5|H6 C1-H3 C1-H4 C1-H5 O2-H6 C1-O2', '一酸化炭素に水素が付加する', { C1: 0, O2: 0 }]] }
  ];
  /* 相手の分子を自由に選べる規則：規則の既定の相手（p[1]）を、実験台に置いた別の分子に差し替える。
     ok：その当てはめ方でよいか、rank：いくつもあるときに優先する順 */
  const PARTNER = {
    esta: { ok: (g, m) => alcoholC(g, m.C7), rank: (g, m) => nH(g, m.C7) },
    pep: { ok: (g, m) => base(g, m.N5), rank: (g, m) => (arom(g).has(m.C7) ? 0 : 1) }, amid: { ok: (g, m) => base(g, m.N5), rank: (g, m) => (arom(g).has(m.C7) ? 0 : 1) },
    acam: { ok: (g, m) => base(g, m.N4), rank: (g, m) => nC(g, m.N4) - (g.adj[m.N4].some((n) => arom(g).has(n.j)) ? 5 : 0) },
    acph: { ok: (g, m) => acyl(g, m['*5']) || g.atoms[m['*5']].e === 'S' }, will: { ok: (g, m) => g.atoms[m.O3].q === -1 && !acyl(g, m.C4) },
    phf: { ok: (g, m) => nH(g, m.C5) === 2 }, cumene: { p: 'C3=C4', ok: (g, m) => alkene(g, { C1: m.C3, C2: m.C4 }), rank: (g, m) => cation(g, m.C4) - cation(g, m.C3) },
    azo: { ok: (g, m) => g.atoms[m.O3].q === -1 && arom(g).size === 6 && ring3(g, m) }, ac: { ok: (g, m) => acyl(g, m.C6) }, nac: { ok: (g, m) => acyl(g, m.C6) }
  };
  const ESTER = [['C1-O2 C1-O5 O5|H6 O2-H6', 'アルコールの O が C=O の炭素に結びつく（四面体形の中間体）'], ['C1|O3 C1=O2 O2|H6 O3-H6', '水が取れてエステルになる。水の O は、カルボン酸の OH から来る']];
  RULES.forEach((r) => { if (r.st === 'ESTER') r.st = ESTER; });
  // アセチレンへの付加は、相手によって触媒と機構が違うので規則を分ける
  const YN = RULES.find((r) => r.id === 'ynhy'), at = RULES.indexOf(YN), yn = YN.p[1].pick;
  RULES.splice(at + 1, 0, { ...YN, id: 'ynac', ja: '酢酸の付加', cond: '酢酸亜鉛（触媒）', p: [YN.p[0], { ...YN.p[1], pick: [yn[1]] }] }, { ...YN, id: 'yncn', ja: 'シアン化水素の付加', cond: 'CuCl（触媒）', p: [YN.p[0], { ...YN.p[1], pick: [yn[2]] }] });
  YN.p = [YN.p[0], { ...YN.p[1], pick: [yn[0], ['臭化水素', 'Br', 'Br']] }];
  // mech.js の機構を重ねる。正味の変化（反応式と熱の計算に使う）は base に残す
  RULES.forEach((r) => {
    const m = MECH[r.id];
    r.kind = 'mech';
    if (!m) { if (r.net) r.kind = 'net'; return; }
    const ja = r.ja, cond = r.cond;
    r.base = { ...r };
    Object.assign(r, m);
    r.base.ja = r.ja || ja; r.base.cond = r.cond || cond;
    if (m.add) r.p = [...r.p, ...m.add];
    if (r.pick0) r.pick = r.pick0;
    if (r.id === 'oxal') r.note = `${r.base.note}${m.note}`;
    // 正味の規則と原子の番号が違うもの
    if (r.id === 'anhi') { const ok = r.base.ok; r.ok = (g, x, X) => ok(g, { ...x, C4: x.C7 }, X); }
  });

  /* ---------- 規則の当てはめ ---------- */
  const EL = (t) => /^([A-Z][a-z]?|\*)(\d+)$/.exec(t);
  const fits = (t, e, only) => { const k = EL(t)[1]; return k === 'X' ? HAL.includes(e) : k === '*' ? (!only || e === only) : k === e; };
  const pats = new Map();
  function parsePat(s) {
    if (pats.has(s)) return pats.get(s);
    const L = s.split(' ').map((t) => { const m = /^(\*?[A-Za-z]*\d+)([-=#~])(\*?[A-Za-z]*\d+)$/.exec(t); return m ? [m[1], m[3], { '-': 1, '=': 2, '#': 3, '~': 0 }[m[2]]] : [t]; });
    // つながった順に調べられるよう並べる
    const out = [L.shift()], seen = new Set(out[0].filter((x) => typeof x === 'string'));
    while (L.length) { let k = L.findIndex((x) => seen.has(x[0]) || seen.has(x[1])); if (k < 0) k = 0; const x = L.splice(k, 1)[0]; if (x.length > 1 && !seen.has(x[0]) && seen.has(x[1])) [x[0], x[1]] = [x[1], x[0]]; seen.add(x[0]); if (x.length > 1) seen.add(x[1]); out.push(x); }
    pats.set(s, out);
    return out;
  }
  function match(g, pat, only, limit = 600) {
    const L = parsePat(pat), res = [], m = {}, used = new Set();
    const put = (t, i, next) => { m[t] = i; used.add(i); next(); used.delete(i); delete m[t]; };
    const step = (k) => {
      if (res.length >= limit) return;
      if (k === L.length) { res.push({ ...m }); return; }
      const [a, b, o] = L[k];
      const from = () => {
        if (b === undefined) { step(k + 1); return; }
        if (m[b] !== undefined) { const x = bondOf(g, m[a], m[b]); if (x && (!o || x.o === o)) step(k + 1); return; }
        let h = false;   // 同じ原子に付いた H は区別しない
        for (const n of g.adj[m[a]]) {
          const e = g.atoms[n.j].e;
          if (used.has(n.j) || (o && g.bonds[n.k].o !== o) || !fits(b, e, only)) continue;
          if (e === 'H') { if (h) continue; h = true; }
          put(b, n.j, () => step(k + 1));
        }
      };
      if (m[a] !== undefined) from();
      else g.atoms.forEach((x, i) => { if (!used.has(i) && fits(a, x.e, only)) put(a, i, from); });
    };
    step(0);
    return res;
  }
  function edit(g, txt, map, q) {
    const h = copy(g);
    for (const t of txt.split(' ').filter(Boolean)) {
      const m = /^(\*?[A-Za-z]*\d+)([-=#|])(\*?[A-Za-z]*\d+)$/.exec(t), i = map[m[1]], j = map[m[3]];
      if (i === undefined || j === undefined) throw new Error('規則の原子がありません：' + t);
      const o = { '-': 1, '=': 2, '#': 3, '|': 0 }[m[2]], k = h.bonds.findIndex((b) => (b.a === i && b.b === j) || (b.a === j && b.b === i));
      if (k < 0) { if (o) h.bonds.push({ a: i, b: j, o }); } else if (o) h.bonds[k].o = o; else h.bonds.splice(k, 1);
    }
    for (const t in q || {}) h.atoms[map[t]].q = q[t];
    return link(h);
  }

  // 試薬の立体構造（SMILES から作り、使い回す）
  const made = new Map();
  function reagent(s) {
    if (made.has(s)) return made.get(s);
    let r;
    const one = lone1(s);
    if (one) r = { g: link({ atoms: [{ e: one[1], q: chg(one[2]) }], bonds: [] }), X: [[0, 0, 0]] };
    else if (s === 'AG') {
      const g = { atoms: [{ e: 'Ag', q: 1 }, { e: 'N', q: 0 }, { e: 'N', q: 0 }], bonds: [{ a: 0, b: 1, o: 1 }, { a: 0, b: 2, o: 1 }] };
      for (const n of [1, 2]) for (let k = 0; k < 3; k++) { g.atoms.push({ e: 'H', q: 0 }); g.bonds.push({ a: n, b: g.atoms.length - 1, o: 1 }); }
      link(g); r = { g, X: shape(g) };
    } else if (s === '[H][H]') { const g = link({ atoms: [{ e: 'H', q: 0 }, { e: 'H', q: 0 }], bonds: [{ a: 0, b: 1, o: 1 }] }); r = { g, X: shape(g) }; }
    else {
      const m = OCL.Molecule.fromSmiles(s);
      m.addImplicitHydrogens();
      const g = fromOCL(m);
      let X = null;
      if (g.atoms.length > 6) { try { let c = null; for (const seed of [7, 1, 11, 5]) { c = new OCL.ConformerGenerator(seed).getOneConformerAsMolecule(m); if (c && Chem.sameEZ(m, c)) break; } if (c && c.getAllAtoms() === g.atoms.length) { const h = fromOCL(c); g.atoms = h.atoms; g.bonds = h.bonds; link(g); X = xyz(c); } } catch (e) { X = null; } }
      X = X || shape(g);
      r = { g, X: tidy(g, X) };
    }
    made.set(s, r);
    return r;
  }
  const xyz = (m) => { const X = []; for (let i = 0; i < m.getAllAtoms(); i++) X.push([m.getAtomX(i), -m.getAtomY(i), -m.getAtomZ(i)]); return X; };
  // MMFF94s で仕上げる（扱えない原子があれば、そのまま返す）
  function tidy(g, X) {
    if (g.atoms.length < 2 || g.atoms.length > 90) return X;
    try {
      const m = toOCL(g, X);
      m.ensureHelperArrays?.(OCL.Molecule.cHelperNeighbours ?? 1);
      if (fromOCL(m).atoms.some((a, i) => a.e !== g.atoms[i].e)) return X;
      const ff = new OCL.ForceFieldMMFF94(m, 'MMFF94s', {});
      ff.minimise({ maxIts: 1500, gradTol: 1e-3, funcTol: 1e-5 });
      const Y = xyz(m);
      if (Y.some((p) => p.some((x) => !isFinite(x)))) return X;
      return fitOn(Y, X);
    } catch (e) { return X; }
  }
  // Y を X に重ねる（回転と平行移動だけ）
  function fitOn(Y, X) {
    if (X.length < 3) { const c = Chem.centroid(X), d = Chem.centroid(Y); if (X.length < 2) return X.map((p) => p.slice()); const a = unit(sub(X[1], X[0])), l = dist(Y[0], Y[1]) / 2; return [add(c, mul(a, -l)), add(c, mul(a, l))]; }
    return superpose(Y, X, X.map((_, i) => i));
  }

  /* ================= 簡易力場 ================= */
  const LEN = { HH: 0.74, OO2: 1.21, NN3: 1.10, CO3: 1.13, FB: 1.35, AgN: 2.12, CuN: 2.03, NZn: 2.05, BN: 1.66, CN3: 1.16 };
  const len = (g, b) => { const [x, y] = [g.atoms[b.a].e, g.atoms[b.b].e].sort(); return LEN[x + y + (b.o > 1 ? b.o : '')] ?? ((Builder.COV[x] ?? 1.2) + (Builder.COV[y] ?? 1.2)) * [1, 1, 0.87, 0.78][b.o]; };
  function angle(g, i) {
    const a = g.atoms[i], n = g.adj[i].length;
    if (METAL.includes(a.e)) return n === 2 ? 180 : n === 3 ? 120 : n === 4 ? (a.e === 'Cu' ? 90 : 109.47) : 90;
    const ve = Electron.VE[a.e] ?? 4;
    const lp = Math.max(0, Math.floor((ve - a.q - osum(g, i)) / 2)), dom = n + lp;
    if (n === 3 && lp === 1 && a.e === 'N' && g.adj[i].some((x) => acyl(g, x.j) || arom(g).has(x.j))) return 119;
    return dom <= 2 ? 180 : dom === 3 ? 120 - (lp ? 3 : 0) : dom === 4 ? 109.47 - 2.5 * lp : 90;
  }
  // 結合・角・二重結合の平面性を、すべて「2 原子の距離の目標値」で表す。ref があれば、変わらない所は今の形を保つ
  function terms(g, X, old) {
    const n = g.atoms.length, T = [], close = new Set(), key = (i, j) => (i < j ? i * n + j : j * n + i);
    const same = (i) => old && old.adj[i].length === g.adj[i].length && old.atoms[i].q === g.atoms[i].q && g.adj[i].every((x) => bondOf(old, i, x.j)?.o === g.bonds[x.k].o);
    g.bonds.forEach((b) => { T.push([b.a, b.b, same(b.a) && same(b.b) ? dist(X[b.a], X[b.b]) : len(g, b), 1]); close.add(key(b.a, b.b)); });
    for (let j = 0; j < n; j++) {
      const N = g.adj[j];
      if (N.length < 2) continue;
      const keep = same(j), th = angle(g, j);
      for (let x = 0; x < N.length; x++) for (let y = x + 1; y < N.length; y++) {
        const i = N[x].j, k = N[y].j;
        if (close.has(key(i, k)) && bondOf(g, i, k)) continue;   // 三員環
        let t = th;
        if (g.atoms[j].e === 'Cu' && N.length === 4) t = (x + 2 === y) ? 180 : 90;
        const small = g.adj[i].find((q) => q.j !== j && bondOf(g, q.j, k));   // 四員環・五員環の角
        if (small && (!METAL.includes(g.atoms[j].e) || g.atoms[j].e === 'Fe')) t = Math.min(t, 90);
        else if (th > 105 && g.adj[i].some((q) => q.j !== j && g.adj[k].some((p) => p.j !== j && p.j !== q.j && bondOf(g, p.j, q.j)))) t = Math.min(t, 108);
        const a = len(g, g.bonds[N[x].k]), b = len(g, g.bonds[N[y].k]);
        T.push([i, k, keep ? dist(X[i], X[k]) : Math.sqrt(a * a + b * b - 2 * a * b * Math.cos(t / Chem.DEG)), 0.5]);
        close.add(key(i, k));
      }
    }
    // 二重結合：両端の原子が平面にそろうように、1-4 の距離を近いほうの形（シスかトランス）に合わせる
    g.bonds.forEach((b) => {
      if (b.o !== 2 || g.adj[b.a].length !== 3 || g.adj[b.b].length !== 3) return;
      if (same(b.a) && same(b.b)) { for (const i of g.adj[b.a]) for (const l of g.adj[b.b]) if (i.j !== b.b && l.j !== b.a && !close.has(key(i.j, l.j))) { T.push([i.j, l.j, dist(X[i.j], X[l.j]), 0.25]); close.add(key(i.j, l.j)); } return; }
      const I = g.adj[b.a].map((x) => x.j).filter((x) => x !== b.b), L = g.adj[b.b].map((x) => x.j).filter((x) => x !== b.a);
      const phi = (i, l) => Math.abs(Chem.dihedral(X[i], X[b.a], X[b.b], X[l]));
      const flip = phi(I[0], L[0]) + phi(I[1], L[1]) > phi(I[0], L[1]) + phi(I[1], L[0]);
      I.forEach((i, x) => L.forEach((l, y) => {
        if (close.has(key(i, l))) return;
        const r1 = len(g, bondOf(g, i, b.a)), r2 = len(g, bondOf(g, l, b.b)), r = len(g, b), cis = (x === y) !== flip;
        const w = r + 0.5 * (r1 + r2), h = 0.866 * (cis ? r1 - r2 : r1 + r2);
        T.push([i, l, Math.hypot(w, h), 0.3]); close.add(key(i, l));
      }));
    });
    // 二重結合が三員環の中間体に変わるときは、置換基のシス・トランスの関係を保つ（自由に回れないため）
    if (old) g.bonds.forEach((b) => {
      const was = bondOf(old, b.a, b.b);
      if (!was || was.o !== 2 || b.o !== 1 || !g.adj[b.a].some((x) => x.j !== b.b && bondOf(g, x.j, b.b))) return;
      for (const i of old.adj[b.a]) for (const l of old.adj[b.b]) if (i.j !== b.b && l.j !== b.a && !close.has(key(i.j, l.j))) { T.push([i.j, l.j, dist(X[i.j], X[l.j]), 0.6]); close.add(key(i.j, l.j)); }
    });
    return { T, close };
  }
  const RV = (e) => Chem.vdw(e);
  // E = (1−s)·（反応前の条件）＋ s·（反応後の条件）を、少しずつ小さくする
  function engine(X, A, B, atoms, bonding) {
    const n = atoms.length, P = new Float64Array(3 * n), G = new Float64Array(3 * n);
    X.forEach((p, i) => { P[3 * i] = p[0]; P[3 * i + 1] = p[1]; P[3 * i + 2] = p[2]; });
    const nb = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const k = i * n + j, a = A.close.has(k) ? 0 : 1, b = B.close.has(k) ? 0 : 1; if ((a || b) && !bonding.has(k)) nb.push([i, j, (RV(atoms[i].e) + RV(atoms[j].e)) * 0.74, a, b]); }
    const pull = (i, j, r0, k, rep) => {
      const x = P[3 * j] - P[3 * i], y = P[3 * j + 1] - P[3 * i + 1], z = P[3 * j + 2] - P[3 * i + 2], r = Math.sqrt(x * x + y * y + z * z) || 1e-6;
      if (rep && r >= r0) return;
      const f = 2 * k * (r - r0) / r;
      G[3 * j] += f * x; G[3 * j + 1] += f * y; G[3 * j + 2] += f * z; G[3 * i] -= f * x; G[3 * i + 1] -= f * y; G[3 * i + 2] -= f * z;
    };
    return (s, its) => {
      for (let it = 0; it < its; it++) {
        G.fill(0);
        for (const [i, j, r, k] of A.T) if (s < 1) pull(i, j, r, k * (1 - s));
        for (const [i, j, r, k] of B.T) if (s > 0) pull(i, j, r, k * s);
        for (const [i, j, r, a, b] of nb) { const w = 0.16 * (a * (1 - s) + b * s); if (w > 0) pull(i, j, r, w, true); }
        for (let i = 0; i < n; i++) {
          const l = Math.hypot(G[3 * i], G[3 * i + 1], G[3 * i + 2]), h = Math.min(0.12, 0.09 / (l || 1));
          P[3 * i] -= G[3 * i] * h; P[3 * i + 1] -= G[3 * i + 1] * h; P[3 * i + 2] -= G[3 * i + 2] * h;
        }
      }
      return Array.from({ length: n }, (_, i) => [P[3 * i], P[3 * i + 1], P[3 * i + 2]]);
    };
  }
  let seed = 1;
  const rnd = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
  const rdir = () => { const z = 2 * rnd() - 1, t = 2 * Math.PI * rnd(), r = Math.sqrt(1 - z * z); return [r * Math.cos(t), r * Math.sin(t), z]; };
  // 座標のない小さな分子を、でたらめな配置から整える
  function shape(g) {
    let best = null;
    for (let t = 0; t < 6; t++) {
      const X0 = g.atoms.map(() => mul(rdir(), 0.9 + Math.cbrt(g.atoms.length) * 0.6));
      let X = engine(X0, terms(g, X0), terms(g, X0), g.atoms, new Set())(0, 400);
      const T = terms(g, X);
      X = engine(X, T, T, g.atoms, new Set())(0, 500);
      const E = T.T.reduce((s, [i, j, r, k]) => s + k * (dist(X[i], X[j]) - r) ** 2, 0);
      if (!best || E < best.E) best = { E, X };
      if (E < 1e-3) break;
    }
    return best.X;
  }

  /* ================= 反応の組み立て ================= */
  // 使える規則を探す。生成物が同じになる当てはめ方は 1 つにまとめ、起こりやすい順に並べる
  function combine(list) {
    const g = { atoms: [], bonds: [] }, off = [], X = [];
    list.forEach((r) => { const o = g.atoms.length; off.push(o); r.g.atoms.forEach((a) => g.atoms.push({ ...a })); r.g.bonds.forEach((b) => g.bonds.push({ a: b.a + o, b: b.b + o, o: b.o })); r.X.forEach((p) => X.push(p.slice())); });
    return { g: link(g), off, X };
  }
  function plan(rule, g, X, choice = 0, alt = null) {
    if (rule.burn) {
      const net = burn(g, X), m = net.length && MECH.BURN[hillText(g).replace(/\^.*/, '')];
      if (!m) return net.map((s) => ({ ...s, kind: 'net', note: 'ラジカルの連鎖反応で進みますが、途中の経路が多く複雑なので、前後の変化だけを示しています。' }));
      return plan({ ...rule, burn: false, kind: 'mech', ...m }, g, X).slice(0, 1).map((s) => ({ ...s, rule, net: net[0], kind: 'mech', note: m.note }));
    }
    const first = match(g, rule.p[0]), sites = [];
    const list = [{ g, X }], maps = [null];
    let el = null;
    for (const q of rule.p.slice(1)) {
      if (q.self) { list.push({ g, X }); maps.push({ self: true, p: q.p }); continue; }
      if (alt && PARTNER[rule.id] && q === rule.p[1]) {
        const P = PARTNER[rule.id], L = match(alt.g, P.p || q.p).filter((m) => P.ok(alt.g, m));
        if (!L.length) return [];
        if (P.rank) L.sort((a, b) => P.rank(alt.g, b) - P.rank(alt.g, a));
        list.push(alt); maps.push(L[0]); continue;
      }
      if (q.skip?.includes(choice)) continue;
      const from = q.again ? rule.p.find((x) => x.pick) : q, c = from.pick ? from.pick[Math.min(choice, from.pick.length - 1)] : [null, Array.isArray(q.s) ? q.s[choice] : q.s], r = reagent(c[1]);
      const ms = match(r.g, q.p, c[2]).filter((m) => rule.id !== 'azo' || m.C7 === undefined || ![...r.g.adj[m.O3 ?? 0]].some((n) => n.j === m.C7) && ring3(r.g, m));
      if (!ms.length) return [];
      if (q.p[0] === 'X' || q.p.includes('-X')) el = r.g.atoms[ms[0][/X\d+/.exec(q.p)[0]]].e;
      list.push(r); maps.push(ms[0]);
    }
    const base = combine(list), seen = new Set();
    for (const m of first) {
      const score = rule.ok ? rule.ok(g, m, X) : 0;
      if (score === null || score === undefined || score === false) continue;
      const map = { ...m };
      let bad = false;
      maps.forEach((q, k) => {
        if (!q) return;
        if (!q.self) { for (const t in q) map[t] = q[t] + base.off[k]; return; }
        // 同じ分子どうしの反応：1 分子目と同じ位置を使う
        const names = [...new Set(parsePat(q.p).flat().filter((x) => typeof x === 'string'))];
        if (rule.same) names.forEach((t) => { const s = rule.same.find((r) => r.includes(t)); map[t] = m[s[0]] + base.off[k]; });
        else { const y = match(g, q.p)[0]; if (!y) bad = true; else for (const t in y) map[t] = y[t] + base.off[k]; }
      });
      if (bad) continue;
      const X2 = m.X2 !== undefined ? g.atoms[m.X2].e : el;
      let h = base.g;
      const st = typeof rule.st === 'function' ? rule.st(g, m, { nH }, choice) : rule.st, X1 = rule.anti ? stagger(base.g, base.X, rule.anti.map((t) => map[t]), st, map) : base.X;
      const steps = st.map(([t, cap, q, o]) => { const a = h; h = edit(h, t, map, q); return { a, b: h, cap: cap.replace(/\{X\}/g, X2 || 'X'), far: (o?.far || []).map((p) => p.map((y) => map[y])), near: (o?.near || []).map((p) => p.map((y) => map[y])), na: !!o?.na }; });
      const key = parts(h).map((c) => idOf(pick(h, c))).sort().join('.');
      if (seen.has(key)) continue;
      seen.add(key);
      sites.push({ rule, choice, alt, g: base.g, X: X1, steps, score, n0: g.atoms.length, kind: rule.kind, note: rule.note });
      if (rule.one) break;
      if (sites.length >= 12) break;
    }
    sites.sort((a, b) => b.score - a.score);
    const AR = ['no2', 'arx', 'so3h', 'cumene'].includes(rule.id), top = sites.length ? sites[0].score : 0;
    return sites.filter((x) => !AR || top <= 0 || x.score > 0).slice(0, 5);
  }
  // 同時に起こる脱離では、外れる 2 つの基が反対側（アンチ）を向いてから反応する。
  // その向きになる H が 2 個あれば、大きな基どうしが離れるほうを選ぶ
  function stagger(g, X, K4, st, map) {
    let r = turned(g, X, K4, st, map);
    if (!r || r.an > 150) { if (r?.key) map[r.key] = r.j; return r ? r.Y : X; }
    // 環では回せないので、環を反転させて、外れる 2 つの基が反対側を向く（アキシアルの）形にする
    const Z = flipRing(g, X, K4[2], K4[1]), q = Z && turned(g, Z, K4, st, map);
    if (q && q.an > r.an) r = q;
    if (r.key) map[r.key] = r.j;
    return r.Y;
  }
  // いす形の反転：環の原子を平均の平面で折り返し、各炭素の 2 つの置換基の向きを入れ替える（立体配置は変わらない）
  function flipRing(g, X, c1, c3) {
    const prev = new Map([[c1, -1]]), Q = [c1];
    for (const i of Q) for (const n of g.adj[i]) if (!(i === c1 && n.j === c3) && !prev.has(n.j)) { prev.set(n.j, i); Q.push(n.j); }
    if (!prev.has(c3)) return null;
    const ring = []; for (let i = c3; i >= 0; i = prev.get(i)) ring.push(i);
    const R = new Set(ring), c = Chem.centroid(ring.map((i) => X[i])), n = Chem.fitPlane(ring.map((i) => X[i])).n, Z = X.map((p) => p.slice()), flip = (d) => sub(d, mul(n, 2 * dot(d, n)));
    ring.forEach((i) => { Z[i] = add(c, flip(sub(X[i], c))); });
    for (const i of ring) {
      const L = g.adj[i].map((y) => y.j).filter((j) => !R.has(j));
      if (L.length > 2) return null;
      for (const [k, j] of L.entries()) {
        const T = new Set([j]), q = [j];
        for (const a of q) for (const y of g.adj[a]) if (y.j !== i && !T.has(y.j)) { if (R.has(y.j)) return null; T.add(y.j); q.push(y.j); }   // ほかの環とつながっている
        const from = unit(sub(X[j], X[i])), to = flip(unit(sub(X[L[L.length - 1 - k]], X[i]))), ax = cross(from, to), an = Math.atan2(norm(ax), dot(from, to)), u = norm(ax) > 1e-6 ? unit(ax) : unit(cross(from, [0.3, 0.5, 0.8]));
        T.forEach((a) => { Z[a] = add(Z[i], rot(sub(X[a], X[i]), u, an)); });
      }
    }
    const own = parts(g).find((p) => p.includes(c1)), S1 = pick(g, own), P = tidy(S1, own.map((i) => Z[i]));
    const hand = (Y) => S1.adj.map((L, i) => (L.length === 4 ? Math.sign(dot(sub(Y[L[0].j], Y[i]), cross(sub(Y[L[1].j], Y[i]), sub(Y[L[2].j], Y[i])))) : 0)).join();
    if (hand(P) !== hand(own.map((i) => X[i]))) return null;
    own.forEach((i, k) => { Z[i] = P[k]; });
    return Z;
  }
  function turned(g, X, [h, c3, c1, x], st, map) {
    if (!st.some((s) => /\|/.test(s[0]) && s[0].split(' ').filter((t) => t.includes('|')).length > 1)) return null;
    const side = new Set([c3]), q = [c3];
    for (const i of q) for (const n of g.adj[i]) if (!(i === c3 && n.j === c1) && !side.has(n.j)) { side.add(n.j); q.push(n.j); }
    const hs = g.adj[c3].map((n) => n.j).filter((j) => g.atoms[j].e === 'H'), H4 = Object.keys(map).find((t) => map[t] === h);
    let best = null;
    for (const j of hs) {
      const now = Chem.dihedral(X[j], X[c3], X[c1], X[x]);
      let Y = X;
      if (!side.has(c1)) {   // 環でなければ、C–C のまわりに回せる
        const ax = unit(sub(X[c1], X[c3]));
        const turn = (an) => X.map((p, i) => (side.has(i) && i !== c3 ? add(X[c3], rot(sub(p, X[c3]), ax, an)) : p.slice()));
        const cand = [1, -1].map((s) => turn(s * (180 - now) / Chem.DEG));
        Y = cand.sort((a, b) => Math.abs(Chem.dihedral(b[j], b[c3], b[c1], b[x])) - Math.abs(Chem.dihedral(a[j], a[c3], a[c1], a[x])))[0];
      }
      const A = [...side].filter((i) => i !== c3 && g.atoms[i].e !== 'H'), B = g.adj[c1].map((n) => n.j).filter((i) => i !== c3 && i !== x && g.atoms[i].e !== 'H');
      const E = Math.abs(Chem.dihedral(Y[j], Y[c3], Y[c1], Y[x])) + 5 * Math.min(6, ...A.flatMap((a) => B.map((b) => dist(Y[a], Y[b]))));
      if (!best || E > best.E) best = { E, Y, j, an: Math.abs(Chem.dihedral(Y[j], Y[c3], Y[c1], Y[x])), key: H4 };
    }
    return best;
  }
  // フェノキシドの O から見てパラ位にある炭素か
  const ring3 = (g, m) => { const r = (arom(g), g.rings[0]); return Math.abs(r.indexOf(m.C4) - r.indexOf(m.C7)) === 3; };

  // 完全燃焼：C → CO2、H → H2O。酸素が整数にならないときは 2 分子で考える
  function burn(g, X) {
    const c = Builder.counts(g), C = c.C || 0, H = c.H || 0, O = c.O || 0;
    if (Object.keys(c).some((e) => !'CHO'.includes(e)) || (!C && (!H || O)) || g.atoms.some((a) => a.q) && !(C === 1 && O === 1 && !H)) return [];
    let need = 2 * C + H / 2 - O, k = 1;
    if (need <= 0) return [];
    if (need % 2) { k = 2; need *= 2; }
    if (H % 2 || k * g.atoms.length + need > 84) return [];
    const o2 = reagent('O=O'), base = combine([...Array(k).fill({ g, X }), ...Array(need / 2).fill(o2)]), a = base.g;
    const b = copy(a); b.bonds = []; b.atoms.forEach((x) => { x.q = 0; });
    const n = g.atoms.length, Os = [], put = (x, y, o) => b.bonds.push({ a: x, b: y, o });
    a.atoms.forEach((x, i) => { if (x.e === 'O' && i < k * n) Os.push(i); });
    // もとの分子の O は、もともと結びついていた C か H にできるだけ残す
    const free = new Set(a.atoms.map((x, i) => (x.e === 'O' ? i : -1)).filter((i) => i >= 0)), hs = a.atoms.map((x, i) => (x.e === 'H' ? i : -1)).filter((i) => i >= 0);
    a.atoms.forEach((x, i) => {
      if (x.e !== 'C') return;
      const own = a.adj[i].map((q) => q.j).filter((j) => free.has(j)).slice(0, 2);
      own.forEach((j) => free.delete(j)); own.forEach((j) => put(i, j, 2)); x.left = 2 - own.length;
    });
    const spare = [...free].sort((x, y) => (x < k * n ? 0 : 1) - (y < k * n ? 0 : 1) || x - y);
    a.atoms.forEach((x, i) => { for (; x.e === 'C' && x.left > 0; x.left--) put(i, spare.pop(), 2); });
    const byH = hs.slice();
    spare.forEach((o) => { for (let q = 0; q < 2; q++) put(o, byH.shift(), 1); });
    link(b);
    return [{ rule: RULES[0], choice: 0, g: a, X: base.X, steps: [{ a, b, cap: `C は CO₂ に、H は H₂O になる`.replace(!H ? '、H は H₂O' : '\0', '').replace(!C ? 'C は CO₂ に、' : '\0', ''), far: [], near: [] }], score: 0, n0: n }];
  }

  // 剛体としての分子の集まりを、できる結合の原子どうしが向かい合う位置に置く
  function dock(X, comps, fixed, want, far, near, wild) {
    const n = X.length, own = Array(n); comps.forEach((c, k) => c.forEach((i) => { own[i] = k; }));
    const fc = Chem.centroid(comps[fixed].map((i) => X[i])), R = Math.max(0, ...comps[fixed].map((i) => dist(X[i], fc)));
    const skip = new Set(want.map(([i, j]) => (i < j ? i * n + j : j * n + i)));
    let best = null;
    for (let t = 0; t < (comps.length > 5 || n > 45 ? 4 : wild ? 14 : 5); t++) {
      const P = X.map((p) => p.slice());
      if (wild || t) comps.forEach((c, k) => {
        if (k === fixed) return;
        const o = Chem.centroid(c.map((i) => X[i])), d = rdir(), l = R + 2.6 + (comps.length > 4 ? 1.5 * rnd() : 0), ax = rdir(), an = 2 * Math.PI * rnd();
        c.forEach((i) => { P[i] = add(add(fc, mul(d, l)), rot(sub(X[i], o), ax, an)); });
      });
      let E = 0;
      const its = 320;
      for (let it = 0; it <= its; it++) {
        const F = P.map(() => [0, 0, 0]); E = 0;
        const spring = (i, j, r0, k, side) => { const d = sub(P[j], P[i]), r = norm(d) || 1e-6; if ((side > 0 && r >= r0) || (side < 0 && r <= r0)) return; E += k * (r - r0) ** 2; const f = mul(d, 2 * k * (r - r0) / r); F[i] = add(F[i], f); F[j] = sub(F[j], f); };
        want.forEach(([i, j, r]) => spring(i, j, r, 1));
        near.forEach(([i, j]) => { if (own[i] !== own[j]) spring(i, j, 2.9, 0.5); });
        far.forEach(([i, j, r]) => { if (own[i] !== own[j]) spring(i, j, r, 1.5, 1); });
        comps.forEach((c, k) => { if (k !== fixed && !want.some(([i, j]) => own[i] === k || own[j] === k)) { const o = Chem.centroid(c.map((i) => P[i])), d = sub(fc, o), r = norm(d); if (r > R + 3) { E += 0.02 * (r - R - 3) ** 2; c.forEach((i) => { F[i] = add(F[i], mul(d, 0.05 * (r - R - 3) / r / c.length)); }); } } });
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (own[i] !== own[j] && !skip.has(i * n + j)) { const d0 = P[j][0] - P[i][0], d1 = P[j][1] - P[i][1], d2 = P[j][2] - P[i][2], r0 = (RV(S0[i]) + RV(S0[j])) * 0.8; if (d0 * d0 + d1 * d1 + d2 * d2 < r0 * r0) spring(i, j, r0, 0.35, 1); }
        if (it === its) break;
        comps.forEach((c, k) => {
          if (k === fixed) return;
          const o = Chem.centroid(c.map((i) => P[i])), f = c.reduce((s, i) => add(s, F[i]), [0, 0, 0]), tq = c.reduce((s, i) => add(s, cross(sub(P[i], o), F[i])), [0, 0, 0]);
          const In = c.reduce((s, i) => s + dist(P[i], o) ** 2, 0.3), fl = norm(f), tl = norm(tq), mv = mul(f, Math.min(0.2, 0.25 / (fl || 1))), an = Math.min(0.25, 0.25 * tl / In);
          c.forEach((i) => { let d = sub(P[i], o); if (tl > 1e-6) d = rot(d, mul(tq, 1 / tl), an); P[i] = add(add(o, d), mv); });
        });
      }
      if (!wild) E += comps.reduce((s, c, k) => s + (k === fixed ? 0 : 0.004 * dist(Chem.centroid(c.map((i) => P[i])), Chem.centroid(c.map((i) => X[i]))) ** 2), 0);
      if (!best || E < best.E) best = { E, P };
      if (best.E < 0.05 && t > 3) break;
    }
    return best;
  }
  let S0 = [];   // 今あつかっている原子の元素
  const rot = (p, ax, an) => { const c = Math.cos(an), s = Math.sin(an); return add(add(mul(p, c), mul(cross(ax, p), s)), mul(ax, dot(ax, p) * (1 - c))); };
  const ease = (x) => x * x * (3 - 2 * x);

  // ばらばらの位置：各分子を、重心から外へ離す
  function spread(X, comps, axes, gap = 1.1) {
    const own = Array(X.length); comps.forEach((c, k) => c.forEach((i) => { own[i] = k; }));
    const cs = comps.map((c) => Chem.centroid(c.map((i) => X[i])));
    // 重なっている組だけを少しずつ押し離すので、分子が多くても広がりすぎない。奥行きの向きにはあまり離さない
    const o = cs.map(() => [0, 0, 0]), flat = (d) => sub(d, mul(axes[2], dot(d, axes[2]) * 0.75));
    for (let t = 0; t < 160; t++) {
      let ok = true;
      for (let k = 0; k < comps.length; k++) for (let l = k + 1; l < comps.length; l++) {
        let lack = 0;
        for (const i of comps[k]) for (const j of comps[l]) lack = Math.max(lack, (RV(S0[i]) + RV(S0[j])) * 0.72 + gap - dist(add(X[i], o[k]), add(X[j], o[l])));
        if (lack < 0.02) continue;
        ok = false;
        let d = flat(sub(add(cs[k], o[k]), add(cs[l], o[l])));
        d = norm(d) < 0.05 ? axes[(k + l) % 2] : unit(d);
        const wk = comps[l].length / (comps[k].length + comps[l].length), m = Math.min(0.6, lack);
        o[k] = add(o[k], mul(d, m * wk)); o[l] = sub(o[l], mul(d, m * (1 - wk)));
      }
      if (ok) break;
    }
    const P = X.map((p, i) => add(p, o[own[i]]));
    return P;
  }
  function pca(P) {
    const c = Chem.centroid(P);
    let M = [[1e-9, 0, 0], [0, 1e-9, 0], [0, 0, 1e-9]];
    P.forEach((p) => { const d = sub(p, c); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[i][j] += d[i] * d[j]; });
    const top = (Q) => { let x = [0.62, 0.55, 0.56]; for (let k = 0; k < 120; k++) x = unit(Q.map((r) => dot(r, x))); return x; };
    const a = top(M), la = dot(a, M.map((r) => dot(r, a)));
    M = M.map((r, i) => r.map((x, j) => x - la * a[i] * a[j]));
    let b = top(M); b = sub(b, mul(a, dot(a, b)));
    if (norm(b) < 1e-3) b = Math.abs(a[1]) < 0.9 ? cross(a, [0, 1, 0]) : cross(a, [1, 0, 0]);
    b = unit(b);
    return [a, b, unit(cross(a, b))];
  }

  /* 電子の動き（巻き矢印）。結合の次数と電荷の変化から、どの電子対がどこへ移るかを決める。
     出どころ＝次数の減る結合か、孤立電子対（不対電子）の減る原子。行き先＝次数の増える結合か、電子の増える原子。
     矢印は必ず、同じ原子を含む出どころと行き先を結ぶ。one は電子 1 個の動き（ラジカル） */
  function moves(st) {
    const { a, b } = st, ks = new Map(), key = (x) => (x.a < x.b ? `${x.a}-${x.b}` : `${x.b}-${x.a}`);
    a.bonds.forEach((x) => ks.set(key(x), -x.o)); b.bonds.forEach((x) => ks.set(key(x), (ks.get(key(x)) || 0) + x.o));
    const nb = a.atoms.map((x, i) => -(b.atoms[i].q - x.q) - (osum(b, i) - osum(a, i))), S1 = [], T = [];
    // 錯イオン：金属の形式電荷は変えずに書いているので、配位する原子の孤立電子対が動いたとみなす
    b.bonds.forEach((x) => { if (bondOf(a, x.a, x.b)) return; for (const [m, l] of [[x.a, x.b], [x.b, x.a]]) if (METAL.includes(a.atoms[m].e) && nb[m] === -1 && nb[l] === -1) { nb[m] = 0; nb[l] = -2; } });
    const one = nb.some((x) => x % 2);
    for (const [k, d] of ks) { const at = k.split('-').map(Number); for (let t = 0; t < Math.abs(d) * (one ? 2 : 1); t++) (d < 0 ? S1 : T).push({ at }); }
    nb.forEach((d, i) => { for (let t = 0; t < Math.abs(d) / (one ? 1 : 2); t++) (d < 0 ? S1 : T).push({ at: [i] }); });
    if (S1.length !== T.length || S1.length > 14) return [];
    // 孤立電子対は新しい結合へ、切れる結合の電子は原子か、できる結合へ
    const cost = (s, t) => (!s.at.some((i) => t.at.includes(i)) ? 99 : s.at.length === 1 && t.at.length === 1 ? 99 : s.at.length === 2 && t.at.length === 2 && a.atoms[s.at.find((i) => t.at.includes(i))].e === 'H' ? 1.5 : 0);
    let best = null, n = 0;
    const L = S1.map((s, i) => ({ s, c: T.map((t) => cost(s, t)) })).sort((x, y) => x.c.filter((v) => v < 99).length - y.c.filter((v) => v < 99).length), used = new Set(), cur = [];
    const go = (k, c) => {
      if (n++ > 4000 || (best && c >= best.c)) return;
      if (k === L.length) { best = { c, m: cur.slice() }; return; }
      T.forEach((t, j) => { if (used.has(j) || L[k].c[j] >= 99) return; used.add(j); cur.push({ from: L[k].s.at, to: t.at, one }); go(k + 1, c + L[k].c[j]); cur.pop(); used.delete(j); });
    };
    go(0, 0);
    if (!best) return [];
    const seen = new Set();   // 切れる結合の 2 個の電子が同じ所へ行くときなどは、重ねて描かない
    return best.m.filter((m) => { const k = JSON.stringify([m.from, m.to]); if (seen.has(k)) return false; seen.add(k); return true; });
  }

  // 動きの台本。phase: { X: 座標の列, a, b: 反応前後の結合, react: 結合が変わる段か, cap, sec }
  function film(site, tall) {
    seed = 20261221;
    const { steps } = site, g = site.g, n = g.atoms.length, ph = [];
    S0 = g.atoms.map((a) => a.e);
    let X = site.X.map((p) => p.slice()), first = null;
    steps.forEach((st, k) => {
      const comps = parts(st.a), id = Array(n); comps.forEach((c, q) => c.forEach((i) => { id[i] = q; }));
      const made = st.b.bonds.filter((b) => !bondOf(st.a, b.a, b.b)), key = (i, j) => (i < j ? i * n + j : j * n + i);
      const want = made.filter((b) => id[b.a] !== id[b.b]).map((b) => [b.a, b.b, len(st.b, b) + 0.85]);
      const far = st.far.map(([i, j]) => [i, j, 4.6]);
      const fixed = k === 0 ? id[0] : comps.reduce((q, c, x) => (c.length > comps[q].length ? x : q), 0);
      let Y = X;
      if (comps.length > 1 && (want.length || k === 0)) Y = dock(X, comps, fixed, want, far, st.near, k === 0).P;
      if (k === 0) first = { X: Y, comps };
      else if (Y !== X) {
        // 分子ごとに、混み合った中心を避けて回り込む
        const c0 = Chem.centroid(comps[fixed].map((i) => X[i])), F = [];
        for (let t = 0; t <= 30; t++) {
          const u = ease(t / 30);
          F.push(X.map((p, i) => {
            if (id[i] === fixed) return Y[i];
            const c = comps[id[i]], A = Chem.centroid(c.map((j) => X[j])), B = Chem.centroid(c.map((j) => Y[j])), da = sub(A, c0), db = sub(B, c0), la = norm(da), lb = norm(db);
            const an = Math.acos(Math.max(-1, Math.min(1, dot(da, db) / (la * lb || 1))));
            let ax = cross(da, db); ax = norm(ax) < 1e-3 ? unit(cross(da, [0.3, 0.8, 0.5])) : unit(ax);
            const r = la + (lb - la) * u + Math.sin(Math.PI * u) * an * 0.7, C = add(c0, mul(rot(unit(da), ax, an * u), r));
            return add(C, add(mul(sub(X[i], A), 1 - u), mul(sub(Y[i], B), u)));
          }));
        }
        ph.push({ X: F, a: st.a, b: st.a, cap: st.cap, sec: 1.1, step: k });
      }
      const mv = site.kind === 'mech' && !st.na ? moves(st) : [];
      if (mv.length) ph.push({ X: [Y, Y], a: st.a, b: st.a, cap: st.cap, sec: 1.1, step: k, mv, hold: true });
      // 結合の組み変え
      const bonding = new Set(made.map((b) => key(b.a, b.b))), A = terms(st.a, Y, st.a), B = terms(st.b, Y, st.a);
      const run = engine(Y, A, B, g.atoms, bonding), F = [Y.map((p) => p.slice())], w = [0];
      for (let t = 1; t <= 44; t++) { w.push(ease(t / 44)); F.push(run(w[t], 14)); }
      // 二重結合の平面性は、動いたあとの形を見て決め直す
      const C = terms(st.b, F[F.length - 1], null), fin = engine(F[F.length - 1], C, C, g.atoms, new Set());
      for (let t = 0; t < 12; t++) { w.push(1); F.push(fin(1, 24)); }
      // 急な動きをならす（始めと終わりは動かさない）
      for (let r = 0; r < 6; r++) { const O = F.map((p) => p); for (let t = 1; t < F.length - 1; t++) F[t] = O[t].map((q, i) => [0, 1, 2].map((d) => (O[t - 1][i][d] + 2 * q[d] + O[t + 1][i][d]) / 4)); }
      ph.push({ X: F, w, a: st.a, b: st.b, react: true, cap: st.cap, sec: steps.length > 5 ? 1.7 : 2.1, step: k, mv });
      X = F[F.length - 1];
    });
    const G1 = steps[steps.length - 1].b, comps = parts(G1);
    // できた分子を整えてから離す
    const Z = X.map((p) => p.slice()), geo = comps.map((c) => { const Y = tidy(pick(G1, c), c.map((i) => X[i])); c.forEach((i, k) => { Z[i] = Y[k]; }); return Y; });
    const axes0 = pca(first.X), A0 = spread(first.X, first.comps, axes0), axes1 = pca(Z), Z1 = spread(Z, comps, axes1);
    ph.unshift({ X: Array.from({ length: 25 }, (_, t) => { const u = ease(t / 24); return A0.map((p, i) => add(mul(p, 1 - u), mul(first.X[i], u))); }), a: g, b: g, cap: site.none ? '試薬が近づく' : '反応物が近づく', sec: 1.5, step: -1 });
    ph.push({ X: Array.from({ length: 25 }, (_, t) => { const u = ease(Math.min(1, t / 10)), w = ease(Math.max(0, (t - 6) / 18)); return X.map((p, i) => add(add(mul(p, 1 - u), mul(Z[i], u)), mul(sub(Z1[i], Z[i]), w))); }), a: G1, b: G1, cap: site.none ? 'もとの分子のまま離れる' : '生成物ができる', sec: 1.5, step: steps.length });
    // 画面の広い向きに合わせて全体を回す
    const ax = pca([...A0, ...Z1]), c = Chem.centroid([...A0, ...Z1]), R = tall ? [mul(ax[1], -1), ax[0], ax[2]] : ax;
    const turn = (p) => { const d = sub(p, c); return [dot(d, R[0]), dot(d, R[1]), dot(d, R[2])]; };
    if (dot(cross(R[0], R[1]), R[2]) < 0) R[2] = mul(R[2], -1);
    ph.forEach((p) => { p.X = p.X.map((Y) => Y.map(turn)); });
    // 反応物が左（縦長の画面では上）から始まるようにする
    const from = Chem.centroid(first.comps[0].map((i) => ph[0].X[0][i])), k = tall ? 1 : 0;
    if ((tall ? -1 : 1) * from[k] > 0) ph.forEach((p) => { p.X = p.X.map((Y) => Y.map((q) => [-q[0], -q[1], q[2]])); });
    const fresh = new Set(G1.bonds.filter((b) => { const x = bondOf(g, b.a, b.b); return !x || x.o < b.o; }).map((b) => `${Math.min(b.a, b.b)}-${Math.max(b.a, b.b)}`));
    return { ph, fresh, g0: g, g1: G1, r: first.comps, p: comps, sec: ph.reduce((s, p) => s + p.sec, 0) };
  }

  /* ================= 反応式と反応熱 ================= */
  // 同じ分子をまとめ、陽イオンと陰イオンは塩としてまとめて書く
  function species(g) {
    const m = new Map();
    parts(g).forEach((c) => { const h = pick(g, c), id = idOf(h); if (!m.has(id)) m.set(id, { n: 0, g: h, c, ...nameOf(h), q: h.atoms.reduce((s, a) => s + a.q, 0) }); m.get(id).n++; });
    return [...m.values()];
  }
  function saltName(c, a, metal, org) {
    if (SALT[c.f + a.f]) return SALT[c.f + a.f];
    if (!a.ja || !c.ja) return null;
    if (/の陰イオン$/.test(a.ja)) return a.ja.replace(/の陰イオン$/, '') + `の${metal || ''}塩`;
    if (/の陽イオン$/.test(c.ja)) return c.ja.replace(/の陽イオン$/, '') + (a.f === 'Cl^-' ? '塩酸塩' : 'の塩');
    if (metal) return org ? a.ja.replace(/イオン$/, '') + metal : a.ja.replace('物イオン', '') + metal;
    return /物イオン$/.test(a.ja) ? a.ja.replace('物イオン', '') + c.ja.replace(/イオン$/, '') : null;
  }
  function salts(L) {
    const out = L.map((x) => ({ ...x }));
    const cat = out.filter((x) => x.q === 1 && !/\]/.test(x.f) && x.f !== 'H3O^+'), an = out.filter((x) => x.q === -1);
    for (const c of cat) for (const a of an) {
      const n = Math.min(c.n, a.n);
      if (!n || (c.f === 'NH4^+' && a.f === 'OH^-') || /NH3\^\+$/.test(c.f) && a.f === 'OH^-' || (/^C(?!l)/.test(c.f) && /^C(?!l)/.test(a.f))) continue;
      c.n -= n; a.n -= n;
      const [cf, af] = [c.f, a.f].map((f) => f.replace(/\^[+-]$/, '')), metal = ['Na', 'K'].includes(cf), mja = cf === 'K' ? 'カリウム' : 'ナトリウム';
      const org = /^C(?!l)|^H.*COO|^H2N/.test(af);
      out.push({ n, q: 0, f: metal && org ? af + cf : cf + af, ja: saltName(c, a, metal && mja, org), salt: [c, a] });
    }
    // 2 価の陰イオンは、ナトリウムイオン 2 個と組にする
    for (const a of out.filter((x) => x.q === -2)) { const c = cat.find((x) => x.f === 'Na^+' && x.n >= 2 * a.n); if (!c) continue; c.n -= 2 * a.n; out.push({ n: a.n, q: 0, f: 'Na2' + a.f.replace(/\^.*$/, ''), ja: a.ja.replace(/イオン$/, 'ナトリウム'), salt: [c, a] }); a.n = 0; }
    return out.filter((x) => x.n > 0);
  }
  const rank = (x) => { const G = x.salt ? x.salt.map((y) => y.g) : [x.g], c = G.some((g) => g.atoms.some((a) => a.e === 'C') && g.atoms.some((a) => a.e === 'H')); return c ? 2 : x.f === 'H2O' ? 0 : 1; };
  const order = (L) => L.sort((a, b) => rank(b) - rank(a));
  // 反応物は「今の分子」を先頭に、試薬は規則の順に並べる
  // 触媒や中間体を除いた正味の変化。同じ主生成物ができる当てはめ方を選ぶ
  function net(site) {
    if (site.net) return site.net;
    if (!site.rule.base) return site;
    const n = site.n0, big = (s) => idOf(pick(s.steps.at(-1).b, parts(s.steps.at(-1).b).sort((a, b) => b.length - a.length)[0]));
    const all = (s) => species(s.steps.at(-1).b).map((x) => idOf(x.g));
    const L = plan(site.rule.base, pick(site.g, [...Array(n).keys()]), site.X.slice(0, n), site.choice, site.alt), has1 = all(site);
    return (site.net = L.find((s) => has1.includes(big(s))) || L[0] || site);
  }
  function equation(site) {
    site = net(site);
    const G1 = site.steps[site.steps.length - 1].b, L = salts(species(site.g)), R = order(salts(species(G1)));
    if (site.rule.poly) {
      const u = species(site.g)[0], f = u.f.replace(/=/, '');
      return { L: [{ n: 'n', ja: u.ja, f: u.f }], R: [{ n: '', ja: u.poly || '付加重合体', f, poly: true }], html: `n ${fmt(u.f)} → [${fmt(polyUnit(u.f))}]<sub>n</sub>` };
    }
    const side = (S1) => S1.map((x) => `${x.n > 1 ? x.n : ''}${x.n > 1 && /^\(/.test(x.f) ? '' : ''}${fmt(x.f)}`).join(' ＋ ');
    const rev = typeof site.rule.rev === 'function' ? site.rule.rev(site.choice, site.g) : site.rule.rev;
    return { L, R, html: `${side(L)} ${rev ? '⇄' : '→'} ${side(R)}` };
  }
  const polyUnit = (f) => (/^CH2=/.test(f) ? '–CH2–' + f.slice(4) + '–' : f.replace(/^(.*)CH=CH2$/, '–CH2–CH($1)–').replace(/=/, '–'));

  // 平均の結合エネルギー [kJ/mol]
  const BE = { 'H-H': 436, 'C-H': 413, 'C-C': 348, 'C=C': 607, 'C#C': 839, 'C-O': 352, 'C=O': 745, 'H-O': 463, 'O=O': 498, 'O-O': 144, 'N#N': 945, 'H-N': 391, 'C-N': 292, 'C#N': 890, 'Cl-Cl': 243, 'Br-Br': 193, 'I-I': 151, 'Cl-H': 432, 'Br-H': 366, 'H-I': 299, 'C-Cl': 328, 'Br-C': 276 };
  function heat(site) {
    site = net(site);
    const a = site.g, b = site.steps[site.steps.length - 1].b;
    const co = (g, x) => { const [p, q] = [g.atoms[x.a].e, g.atoms[x.b].e].sort(); return p + '-=#'[x.o - 1] + q; };
    const val = (g, x) => { const k = co(g, x); if (k === 'C#O') return 1072; if (k === 'C=O') { const c = g.atoms[x.a].e === 'C' ? x.a : x.b; if (g.adj[c].length === 2) return 799; } return BE[k]; };
    // イオン・単独の原子・芳香環のでき方が関わる反応は、結合エネルギーだけでは求められない
    const lone = (g) => parts(g).some((c) => c.length === 1), ion = [...a.atoms, ...b.atoms].some((x) => x.q) && !(site.rule.id === 'meoh' || (site.rule.burn && Builder.counts(a).C));
    let E = site.rule.poly || ion || lone(a) || lone(b) || arom(a).size !== arom(b).size ? null : 0;
    const cut = {}, made = {};
    if (E !== null) { for (const x of a.bonds) E += val(a, x) || NaN; for (const x of b.bonds) E -= val(b, x) || NaN; }
    const tally = (g, h, o) => g.bonds.forEach((x) => { const y = bondOf(h, x.a, x.b); if (!y || y.o !== x.o) { const k = co(g, x); o[k] = o[k] || { n: 0, v: val(g, x) }; o[k].n++; } });
    tally(a, b, cut); tally(b, a, made);
    const sum = (g) => g.bonds.reduce((s, x) => s + (val(g, x) || 0), 0);
    return { tot: E === null || !isFinite(E) ? null : [sum(a), sum(b)], atoms: Builder.counts(a), dH: E === null || !isFinite(E) ? null : Math.round(E), cut, made };
  }
  function available(g, X) {
    const out = [];
    for (const r of RULES) { try { const L = plan(r, g, X, 0); if (L.length) out.push({ rule: r, sites: L }); } catch (e) { console.warn('reaction', r.id, e); } }
    return out;
  }
  return { RULES, PARTNER, alias, base, plan, film, combine, sp3, acyl, has, tidy, moves, net, salts, order, smiId, osum, nH, nC, equation, species, heat, available, idOf, nameOf, fmt, parts, pick, toOCL, fromOCL, reagent, arom, dict, hillText, bondOf, link, copy, dist };
})();
