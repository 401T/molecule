'use strict';
/* PubChem に 3D 配座が無いイオン・錯イオンなどの例。
   xyz：標準的な結合長と理想的な角度から座標を作る。smi：OpenChemLib で 3D 座標を生成する */
const Extras = (() => {
  const { add, mul, sub, cross, unit } = Chem;
  const T = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]].map(unit);
  const O6 = [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];

  // 中心 p から外向き d の先に三角錐形の 3 原子を付ける（NH3 の H、BF3 の F など）
  function cone(m, i, d, e, len, ang = 109.5, n = 3, twist = 0) {
    const p = m.atoms[i].p, u = unit(Math.abs(d[2]) < 0.9 ? cross(d, [0, 0, 1]) : cross(d, [1, 0, 0])), w = cross(d, u);
    const t = (180 - ang) / Chem.DEG;
    for (let k = 0; k < n; k++) {
      const a = 2 * Math.PI * k / n + twist, r = add(mul(u, Math.cos(a)), mul(w, Math.sin(a)));
      link(m, i, atom(m, e, add(p, mul(add(mul(d, Math.cos(t)), mul(r, Math.sin(t))), len))), 1);
    }
  }
  const atom = (m, e, p, q = 0) => m.atoms.push({ e, p, q }) - 1;
  const link = (m, a, b, o) => m.bonds.push({ a, b, o });
  const start = (e, q) => { const m = { atoms: [], bonds: [] }; atom(m, e, [0, 0, 0], q); return m; };

  function complex(metal, q, dirs, len, ligand) {
    const m = start(metal, q);
    dirs.forEach((d, k) => {
      if (ligand === 'NH3') { const n = atom(m, 'N', mul(d, len)); link(m, 0, n, 1); cone(m, n, d, 'H', 1.02, 109.5, 3, k); }
      else if (ligand === 'H2O') { const o = atom(m, 'O', mul(d, len)); link(m, 0, o, 1); cone(m, o, d, 'H', 0.96, 127, 2, k); }
      else if (ligand === 'CN') { const c = atom(m, 'C', mul(d, len), -1), n = atom(m, 'N', mul(d, len + 1.16)); link(m, 0, c, 1); link(m, c, n, 3); }
      else { const x = atom(m, ligand, mul(d, len), -1); link(m, 0, x, 1); }
    });
    return m;
  }
  const make = {
    nh4() { const m = start('N', 1); T.forEach((d) => link(m, 0, atom(m, 'H', mul(d, 1.02)), 1)); return m; },
    h3o() { const m = start('O', 1); cone(m, 0, [0, 0, 1], 'H', 0.98, 104); return m; },
    nh3bf3() { const m = start('N', 1), b = atom(m, 'B', [0, 0, 1.6], -1); link(m, 0, b, 1); cone(m, 0, [0, 0, -1], 'H', 1.02, 109.5, 3, Math.PI / 3); cone(m, b, [0, 0, 1], 'F', 1.37, 106); return m; },
    bf4() { const m = start('B', -1); T.forEach((d) => link(m, 0, atom(m, 'F', mul(d, 1.41)), 1)); return m; },
    co() { const m = start('C', -1); link(m, 0, atom(m, 'O', [1.13, 0, 0], 1), 3); return m; },
    ag() { return complex('Ag', 1, [O6[0], O6[2]], 2.12, 'NH3'); },
    cu() { return complex('Cu', 2, O6.slice(0, 4), 2.03, 'NH3'); },
    zn() { return complex('Zn', 2, T, 2.05, 'NH3'); },
    fe2() { return complex('Fe', 2, O6, 1.92, 'CN'); },
    fe3() { return complex('Fe', 3, O6, 1.94, 'CN'); },
    co3() { return complex('Co', 3, O6, 1.96, 'NH3'); }
  };
  const turn = (m, ay, ax) => {   // y 軸、x 軸の順に回す（度）
    const c = Math.cos(ay / Chem.DEG), s = Math.sin(ay / Chem.DEG), d = Math.cos(ax / Chem.DEG), t = Math.sin(ax / Chem.DEG);
    for (const a of m.atoms) { const [x, y, z] = a.p, Z = z * c - x * s; a.p = [x * c + z * s, y * d - Z * t, y * t + Z * d]; }
  };
  // key: [和名, 英名, 分子式（PubChem と同じ書き方）, 説明, 作り方]
  const DB = {
    nh4: ['アンモニウムイオン', 'Ammonium ion', 'H4N+', 'N の孤立電子対が H⁺ に配位', { make: 'nh4' }],
    h3o: ['オキソニウムイオン', 'Hydronium ion', 'H3O+', 'O の孤立電子対が H⁺ に配位', { make: 'h3o' }],
    nh3bf3: ['アンモニア・三フッ化ホウ素', 'Ammonia–boron trifluoride', 'BF3H3N', 'N の孤立電子対が B の空の軌道に配位', { make: 'nh3bf3' }],
    bf4: ['テトラフルオロホウ酸イオン', 'Tetrafluoroborate', 'BF4-', 'F⁻ の電子対が B に配位', { make: 'bf4' }],
    co: ['一酸化炭素', 'Carbon monoxide', 'CO', '三重結合のうち 1 本は O から C への配位結合', { make: 'co' }],
    ag: ['ジアンミン銀(I)イオン', 'Diamminesilver(I)', 'AgH6N2+', '配位数 2・直線形', { make: 'ag' }],
    cu: ['テトラアンミン銅(II)イオン', 'Tetraamminecopper(II)', 'CuH12N4+2', '配位数 4・正方形', { make: 'cu' }],
    zn: ['テトラアンミン亜鉛(II)イオン', 'Tetraamminezinc(II)', 'H12N4Zn+2', '配位数 4・正四面体形', { make: 'zn' }],
    fe2: ['ヘキサシアニド鉄(II)酸イオン', 'Hexacyanidoferrate(II)', 'C6FeN6-4', '配位数 6・正八面体形', { make: 'fe2' }],
    fe3: ['ヘキサシアニド鉄(III)酸イオン', 'Hexacyanidoferrate(III)', 'C6FeN6-3', '配位数 6・正八面体形', { make: 'fe3' }],
    co3: ['ヘキサアンミンコバルト(III)イオン', 'Hexaamminecobalt(III)', 'CoH18N6+3', '配位数 6・正八面体形', { make: 'co3' }],
    o3: ['オゾン', 'Ozone', 'O3', '2 つの共鳴構造', { smi: '[O-][O+]=O' }],
    co3i: ['炭酸イオン', 'Carbonate', 'CO3-2', '3 つの等価な共鳴構造', { smi: '[O-]C(=O)[O-]' }],
    no3: ['硝酸イオン', 'Nitrate', 'NO3-', '3 つの等価な共鳴構造', { smi: '[O-][N+](=O)[O-]' }],
    aco: ['酢酸イオン', 'Acetate', 'C2H3O2-', '負電荷が 2 つの O に広がる', { smi: 'CC(=O)[O-]' }],
    allyl: ['アリルカチオン', 'Allyl cation', 'C3H5+', '正電荷が両端の C に広がる', { smi: 'C=C[CH2+]' }],
    phenoxide: ['フェノキシドイオン', 'Phenoxide', 'C6H5O-', '負電荷がオルト位とパラ位に広がる', { smi: '[O-]c1ccccc1' }],
    naphthalene: ['ナフタレン', 'Naphthalene', 'C10H8', '3 つの共鳴構造', { smi: 'c1ccc2ccccc2c1' }],
    acetamide: ['アセトアミド', 'Acetamide', 'C2H5NO', 'N の孤立電子対が C=O と共役', { smi: 'CC(=O)N' }],
    nitrobenzene: ['ニトロベンゼン', 'Nitrobenzene', 'C6H5NO2', 'ニトロ基と環の共鳴', { smi: 'O=[N+]([O-])c1ccccc1' }],
    glcopen: ['D-グルコース（鎖状）', 'aldehydo-D-Glucose', 'C6H12O6', 'フィッシャー投影式の代表例', { smi: 'O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO' }],
    glca: ['α-D-グルコース', 'α-D-Glucopyranose', 'C6H12O6', 'C1 の OH がアキシアル', { smi: 'OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O' }],
    butane: ['ブタン', 'Butane', 'C4H10', 'アンチ形とゴーシュ形', { smi: 'CCCC' }],
    dce: ['1,2-ジクロロエタン', '1,2-Dichloroethane', 'C2H4Cl2', 'C–C の回転', { smi: 'ClCCCl' }],
    propyne: ['プロピン', 'Propyne', 'C3H4', '三重結合（σ 1 本・π 2 本）', { smi: 'CC#C' }],
    allene: ['アレン', 'Allene', 'C3H4', '直交する 2 つの π 結合', { smi: 'C=C=C' }]
  };
  const GROUPS = {
    dative: ['配位結合・錯イオン', ['nh4', 'h3o', 'nh3bf3', 'bf4', 'co', 'ag', 'cu', 'zn', 'fe2', 'fe3', 'co3']],
    reso: ['共鳴', ['o3', 'co3i', 'no3', 'aco', 'allyl', 'phenoxide', 'naphthalene', 'acetamide', 'nitrobenzene']],
    proj: ['投影式', ['glcopen', 'glca', 'butane', 'dce']],
    pi: ['多重結合', ['propyne', 'allene']]
  };

  function molfile(m) {
    const L = Builder.toMolfile(m).split('\n');
    const ch = m.atoms.map((a, i) => [i + 1, a.q]).filter(([, q]) => q);
    for (let k = 0; k < ch.length; k += 8) {
      const part = ch.slice(k, k + 8);
      L.splice(L.length - 1, 0, `M  CHG${String(part.length).padStart(3)}${part.map(([i, q]) => `${String(i).padStart(4)}${String(q).padStart(4)}`).join('')}`);
    }
    return L.join('\n');
  }

  async function load(key) {
    const d = DB[key];
    if (!d) return;
    const [ja, en, formula, desc, how] = d;
    const tok = ++S.token;
    setBusy(true, '構造を作成中');
    try {
      const counts = parseFormula(formula.replace(/[+-]\d*$/, ''));
      const ch = /([+-])(\d*)$/.exec(formula);
      const p = { Title: en, MolecularFormula: formula, MolecularWeight: Builder.weight({ atoms: Object.entries(counts).flatMap(([e, n]) => Array(n).fill({ e })) }), Charge: ch ? (ch[1] === '-' ? -1 : 1) * (+ch[2] || 1) : 0 };
      let mol = null, sdf = null;
      if (how.make) {
        const m = make[how.make]();
        // 軸の真正面から見ると結合が重なって隠れるので、斜めから見た向きで置く
        turn(m, how.make === 'nh3bf3' ? 68 : how.make === 'co' ? 0 : 28, how.make === 'co' ? 0 : 20);
        Builder.normalize(m);
        sdf = molfile(m);
        if (hasOCL()) mol = OCL.Molecule.fromMolfile(sdf);
      } else {
        if (!hasOCL()) throw new Error('OpenChemLib が必要です');
        p.SMILES = how.smi;
        mol = await generate3D(OCL.Molecule.fromSmiles(how.smi));
      }
      if (tok !== S.token) return;
      setMolecule(mol, sdf, { cid: null, key, p, ja, desc, source: how.make ? 'ideal' : 'generated' });
      history.replaceState(null, '', `#x=${key}`);
    } catch (e) {
      if (tok === S.token) { console.error(e); toast('構造を作れませんでした', String(e.message || e), 'err'); }
    } finally {
      if (tok === S.token) setBusy(false);
    }
  }
  // パネルの中に並べる例のボタン
  function chips(sel, items) {
    const box = document.querySelector(sel);
    box.innerHTML = items.map((k) => (Array.isArray(k) ? `<button type="button" class="mini-btn" data-c="${k[1]}">${k[0]}</button>` : `<button type="button" class="mini-btn" data-x="${k}">${DB[k][0]}</button>`)).join('');
    box.addEventListener('click', (e) => {
      const b = e.target.closest('button');
      if (!b) return;
      if (b.dataset.x) load(b.dataset.x); else loadCid(+b.dataset.c, { ja: b.textContent });
    });
  }
  return { DB, GROUPS, load, chips };
})();
