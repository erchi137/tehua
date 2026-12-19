// 标定：对 opt/emit_candidates.jl 给出的候选跑原生 KMAX 物理，记录实测损失
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const rows = fs.readFileSync(path.join(ROOT, 'data', 'candidates.csv'), 'utf8').trim().split(/\r?\n/).slice(1);

const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

function run(spec, { T0 = 200, seconds = 8, N = 600, seed = 20261213 } = {}) {
  const coils = spec.map((c, i) => new Coil({ name: 'C' + i, z: c.z, R: c.R, I: c.I, isMirror: i === 0 || i === spec.length - 1 }));
  const p = new Particles(N, { T0 });
  p.rng = mulberry32(seed); p.initRandom();
  const dt = 1 / 120;
  const barrier = { Vb: 0, w: 0.07, zb: 0.5 };
  for (let s = 0, n = Math.round(seconds / dt); s < n; s++) p.step(dt, coils, barrier, 0, 0);
  const b = [0, 0, 0];
  computeB(coils, 0, 0, 0, b);
  return { loss: p.lossTotal, wall: p.lossWall, end: p.lossL + p.lossR, Bc: Math.hypot(b[0], b[1], b[2]) * 1e3 };
}

const out = ['name,drift_ratio,f_lc,loss,loss_rate'];
for (const row of rows) {
  const [name, drift, flc, specStr] = row.split(',');
  const spec = specStr.split('|').map((s) => {
    const [z, R, I] = s.split(':').map(Number);
    return { z, R, I };
  });
  const r = run(spec);
  console.log(`${name.padEnd(20)} B_c=${r.Bc.toFixed(2)} mT  损失=${r.loss}  端部=${r.end} 径向=${r.wall}`);
  out.push([name, drift, flc, r.loss, (r.loss / (8 * 600)).toExponential(4)].join(','));
}
fs.writeFileSync(path.join(ROOT, 'data', 'calibration.csv'), out.join('\n') + '\n');
console.log('已写出 data/calibration.csv');
