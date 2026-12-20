// 诊断：KMAX 原生仿真的损失时间分布与初始损失锥份额
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};
const Z = [-0.56, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.56];
const R = [0.167, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.167];
const I = [9633.6568, 1092.4765, 1092.4765, 1181.3902, 1181.3902, 1092.4765, 1092.4765, 9633.6568];
const coils = Z.map((z, i) => new Coil({ name: 'C' + i, z, R: R[i], I: I[i], isMirror: i === 0 || i === 7 }));

const b = [0, 0, 0];
const at = (z) => { computeB(coils, 0, 0, z, b); return Math.hypot(...b); };
console.log('B on axis (mT): z=0:', (at(0) * 1e3).toFixed(2), ' 0.42:', (at(0.42) * 1e3).toFixed(2), ' 0.56:', (at(0.56) * 1e3).toFixed(2), ' 0.62:', (at(0.62) * 1e3).toFixed(2), ' 0.68:', (at(0.68) * 1e3).toFixed(2));
let bmax = 0, zmax = 0;
for (let z = 0; z <= 0.68; z += 0.005) { const v = at(z); if (v > bmax) { bmax = v; zmax = z; } }
console.log('Bmax on axis:', (bmax * 1e3).toFixed(2), 'mT at z=', zmax.toFixed(3), ' Rm(max):', (bmax / at(0)).toFixed(2));

const N = 600;
const p = new Particles(N, { T0: 200 });
p.rng = mulberry32(20261213);
p.initRandom();
// 初始损失锥统计
const Bc = at(0);
let inCone = 0;
for (let i = 0; i < N; i++) {
  const vx = p.vel[i * 3], vy = p.vel[i * 3 + 1], vz = p.vel[i * 3 + 2];
  const v2 = vx * vx + vy * vy + vz * vz;
  const sin2 = (vx * vx + vy * vy) / v2;
  if (sin2 < Bc / bmax) inCone++;
}
console.log('initial particles in loss cone (sin2 < Bc/Bmax):', inCone, '/', N);
const dt = 1 / 120;
let last = 0;
for (let s = 0; s < 6 * 120; s++) {
  p.step(dt, coils, { Vb: 0, w: 0.07, zb: 0.5 }, 0, 0);
  if ((s + 1) % 60 === 0) {
    const t = ((s + 1) * dt).toFixed(1);
    console.log(`t=${t}s cumulative loss=${p.lossTotal} (new ${p.lossTotal - last}) end=${p.lossL + p.lossR} wall=${p.lossWall}`);
    last = p.lossTotal;
  }
}
