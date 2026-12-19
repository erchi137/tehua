// 界面滑块上限（|I| ≤ 9000 A、R ≤ 0.30 m）内的等效设计
import { designCoils, simulate, fieldMetrics } from './grid2.mjs';
const base = { Rm: 0.167, Rc: 0.30, zm: 0.56 };
const cases = [
  { name: 'Im=9000 Ic=1333', x: { ...base, Im: 9000, Iout: 1333, Imid: 1333, Iin: 1333 } },
  { name: 'Im=9000 Ic=1300', x: { ...base, Im: 9000, Iout: 1300, Imid: 1300, Iin: 1300 } },
  { name: 'Im=9700 Ic=1100 (ref)', x: { ...base, Im: 9700, Iout: 1100, Imid: 1100, Iin: 1100 } },
];
for (const c of cases) {
  const coils = designCoils(c.x);
  const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
  const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
  const fm = fieldMetrics(coils);
  console.log(`${c.name.padEnd(24)} ΣI=${(2 * (c.x.Im + c.x.Iout + c.x.Imid + c.x.Iin)).toFixed(0)} Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
}
