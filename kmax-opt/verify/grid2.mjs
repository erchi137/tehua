// 第二轮：在 200 eV 纯磁约束下扫描“26 kA 预算内”的电流/几何组合（原生 Boris）
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

// 对称设计：x = { Im, Iout, Imid, Iin, Rm, Rc, zm }
// 线圈 z = [-zm, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, zm]
export function designCoils({ Im, Iout, Imid, Iin, Rm, Rc, zm }) {
  const z = [-zm, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, zm];
  const R = [Rm, Rc, Rc, Rc, Rc, Rc, Rc, Rm];
  const I = [Im, Iout, Imid, Iin, Iin, Imid, Iout, Im];
  return z.map((zi, i) => new Coil({ name: 'C' + i, z: zi, R: R[i], I: I[i], isMirror: i === 0 || i === 7 }));
}

export function simulate(coils, { T0 = 200, seconds = 6, N = 500, seed = 20261213, Vb = 0, heat = 0 } = {}) {
  const p = new Particles(N, { T0 });
  p.rng = mulberry32(seed); p.initRandom();
  const dt = 1 / 120;
  const barrier = { Vb, w: 0.07, zb: 0.5 };
  for (let s = 0, n = Math.round(seconds / dt); s < n; s++) p.step(dt, coils, barrier, heat, heat);
  return { loss: p.lossTotal, wall: p.lossWall, end: p.lossL + p.lossR };
}

export function fieldMetrics(coils) {
  const b = [0, 0, 0];
  const at = (z) => { computeB(coils, 0, 0, z, b); return Math.hypot(b[0], b[1], b[2]); };
  let throat = 0;
  for (let z = -0.68; z <= 0.6801; z += 0.01) throat = Math.max(throat, at(z));
  const Bc = at(0);
  return { Bc_mT: Bc * 1e3, Rm: throat / Bc };
}

if (process.argv[1] && process.argv[1].endsWith('grid2.mjs')) {
  const base = { Im: 9100, Iout: 1300, Imid: 1300, Iin: 1300, Rm: 0.18, Rc: 0.24, zm: 0.52 };
  const cases = [];
  for (const Rc of [0.22, 0.24, 0.26, 0.28]) cases.push({ name: `uniform1.3 Rc=${Rc}`, x: { ...base, Rc } });
  for (const Im of [8500, 10000]) cases.push({ name: `Im=${Im} Rc=.24 Ic=${(26000 - 2 * Im) / 6}`, x: { ...base, Im, Iout: (26000 - 2 * Im) / 6, Imid: (26000 - 2 * Im) / 6, Iin: (26000 - 2 * Im) / 6 } });
  for (const zm of [0.46, 0.55, 0.60]) cases.push({ name: `zm=${zm} Rc=.26`, x: { ...base, Rc: 0.26, zm } });
  for (const Rm of [0.17, 0.19, 0.20]) cases.push({ name: `Rm=${Rm} Rc=.26`, x: { ...base, Rc: 0.26, Rm } });
  // 中心电流分布：两端重 / 中心重（总安匝不变 26000）
  cases.push({ name: 'end-heavy 1600/1300/1000', x: { ...base, Rc: 0.26, Iout: 1600, Imid: 1300, Iin: 1000 } });
  cases.push({ name: 'center-heavy 1000/1300/1600', x: { ...base, Rc: 0.26, Iout: 1000, Imid: 1300, Iin: 1600 } });

  const rows = [];
  for (const c of cases) {
    const coils = designCoils(c.x);
    const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
    const mean = runs.reduce((a, r) => a + r.loss, 0) / runs.length;
    const fm = fieldMetrics(coils);
    rows.push({ name: c.name, ...c.x, amps: 2 * (c.x.Im + c.x.Iout + c.x.Imid + c.x.Iin), Bc_mT: fm.Bc_mT, Rm: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) });
    console.log(`${c.name.padEnd(34)} ΣI=${rows.at(-1).amps.toFixed(0)} Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
  }
  fs.writeFileSync(path.join(ROOT, 'data', 'grid2.json'), JSON.stringify(rows, null, 2));
  console.log('已写出 data/grid2.json');
}
