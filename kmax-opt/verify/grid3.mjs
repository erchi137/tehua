// 第三轮：围绕“大中心线圈 + 小镜像线圈 + 外移镜像线圈”做全因子扫描
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { designCoils, simulate, fieldMetrics } from './grid2.mjs';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const base = { Im: 9100, Iout: 1300, Imid: 1300, Iin: 1300, Rm: 0.17, Rc: 0.28, zm: 0.52 };
const rows = [];

for (const Rc of [0.28, 0.29, 0.30]) {
  for (const Rm of [0.167, 0.17]) {
    for (const zm of [0.52, 0.55, 0.58, 0.60]) {
      const x = { ...base, Rc, Rm, zm };
      const coils = designCoils(x);
      const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
      const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
      const fm = fieldMetrics(coils);
      rows.push({ name: `Rc=${Rc} Rm=${Rm} zm=${zm}`, ...x, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) });
      console.log(`Rc=${Rc} Rm=${Rm} zm=${zm}  Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
    }
  }
}
rows.sort((a, b) => a.loss_mean - b.loss_mean);
fs.writeFileSync(path.join(ROOT, 'data', 'grid3.json'), JSON.stringify(rows, null, 2));
console.log('\n前 5:', rows.slice(0, 5).map((r) => `${r.name} → ${r.loss_mean.toFixed(1)}`).join(' | '));
console.log('已写出 data/grid3.json');
