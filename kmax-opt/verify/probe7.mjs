// 探针：势垒电压 / 加热幅度 / 更高安匝 / 镜像线圈倾斜 对原生损失的影响
import { Coil } from '../tools/kmax-physics/field.js';
import { simulate, fieldMetrics } from './grid2.mjs';

const Z0 = [-0.52, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.52];
const opt2 = {
  z: [-0.56, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.56],
  R: [0.167, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.167],
  I: [9700, 1100, 1100, 1100, 1100, 1100, 1100, 9700],
};
const base = {
  z: Z0,
  R: [0.18, 0.22, 0.22, 0.22, 0.22, 0.22, 0.22, 0.18],
  I: [7000, 1000, 1000, 1000, 1000, 1000, 1000, 7000],
};

function coils(spec, tilts) {
  return spec.z.map((z, i) => new Coil({
    name: 'C' + i, z, R: spec.R[i], I: spec.I[i],
    tiltX: tilts ? tilts[i][0] : 0, tiltY: tilts ? tilts[i][1] : 0,
    isMirror: i === 0 || i === 7,
  }));
}

function run(label, spec, opts = {}, tilts = null) {
  const c = coils(spec, tilts);
  const runs = [0, 1].map((k) => simulate(c, { seed: 20261213 + 1013 * k, ...opts }));
  const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
  const fm = fieldMetrics(c);
  console.log(`${label.padEnd(34)} Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
  return mean;
}

console.log('== 势垒/加热（opt2 设计，200 eV，6 s，500 粒子，2 种子）==');
for (const [Vb, heat] of [[0, 0], [0, 0.55], [12, 0.55], [30, 0.55], [60, 0.55], [60, 0.2], [60, 0.0], [30, 0.2]]) run(`Vb=${Vb} heat=${heat}`, opt2, { Vb, heat });
console.log('\n== 基线对照 ==');
for (const [Vb, heat] of [[12, 0.55], [60, 0.55]]) run(`baseline Vb=${Vb} heat=${heat}`, base, { Vb, heat });

console.log('\n== 更高安匝（opt2 几何，200 eV，纯磁约束）==');
for (const k of [1.0, 1.15, 1.3]) {
  const spec = { ...opt2, I: opt2.I.map((v) => v * k) };
  run(`opt2 x${k} (${(26000 * k / 1000).toFixed(0)} kA)`, spec, {});
}

console.log('\n== 镜像线圈倾斜（纯磁约束，200 eV，2 种子）==');
run('tilt mirror 0', opt2);
for (const deg of [10, 20, 30]) {
  const rad = deg * Math.PI / 180;
  run(`mirror tiltX ±${deg}`, opt2, {}, [[rad, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [-rad, 0]]);
  run(`mirror tiltY ±${deg}`, opt2, {}, [[0, rad], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, -rad]]);
}
for (const deg of [10, 20]) {
  const rad = deg * Math.PI / 180;
  run(`mirror tiltX both +${deg}`, opt2, {}, [[rad, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0], [rad, 0]]);
}
