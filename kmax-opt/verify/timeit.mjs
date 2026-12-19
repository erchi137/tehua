import { Coil } from '../tools/kmax-physics/field.js';
import { simulate } from './grid2.mjs';

const spec = {
  z: [-0.56, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.56],
  R: [0.167, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.167],
  I: [9700, 1100, 1100, 1100, 1100, 1100, 1100, 9700],
};
const coils = spec.z.map((z, i) => new Coil({ name: 'C' + i, z, R: spec.R[i], I: spec.I[i], isMirror: i === 0 || i === 7 }));
for (const [N, sec] of [[500, 6], [400, 5], [300, 4]]) {
  const t = Date.now();
  const r = simulate(coils, { seed: 20261213, N, seconds: sec, Vb: 0, heat: 0 });
  console.log(`N=${N} sec=${sec} loss=${r.loss} wall=${((Date.now() - t) / 1000).toFixed(1)} s`);
}
