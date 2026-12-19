// ============================================================================
// field.js — KMAX 磁镜装置：线圈磁场（Biot-Savart 解析解）、磁感线追踪、
//           电势垒（偏压电极）的轴向电势 / 电场。
//
// 物理模型：
//   * 每个线圈为载流圆环，用椭圆积分解析式计算空间任意点的磁场（局部
//     轴对称公式 + 四元数旋转变换），支持绕 x / y 轴倾斜。
//   * 电势垒由磁瓶两端的一对偏压电极产生，轴向电势为双高斯峰：
//       φ(z) = Vb * [ exp(-((z+zb)/w)^2) + exp(-((z-zb)/w)^2) ]
//     采用"等效势垒能"单位（eV = ½v²，见 particles.js），静电力为
//     加速度 a_z = -dφ/dz。
// ============================================================================

export const MU0 = 4e-7 * Math.PI;

// 磁场幅值封顶（T）：线圈导线附近的 1/d 场发散会导致数值不稳定。
// 等离子体实际区域（壁内 r≤0.14）磁场远低于此值，封顶只作用于导线近场。
export const B_CAP = 0.05;

// ---------------------------------------------------------------------------
// 完全椭圆积分 K(m)、E(m)（Abramowitz & Stegun 17.3.33/34，m∈[0,1)）
// ---------------------------------------------------------------------------
const AK = [1.38629436112, 0.09666344259, 0.03590092383, 0.03742563713, 0.01451196212];
const BK = [0.5, 0.12498593597, 0.06880248576, 0.03328355346, 0.00441787012];
const AE = [1.0, 0.44325141463, 0.06260601220, 0.04757383546, 0.01736506451];
const BE = [0.24998368310, 0.09200180037, 0.04069697526, 0.00526449639];

export function ellK(m) {
  if (m <= 0) return Math.PI / 2;
  const mc = 1 - m;
  if (mc <= 1e-12) return Infinity;
  const l = Math.log(1 / mc);
  return (AK[0] + mc * (AK[1] + mc * (AK[2] + mc * (AK[3] + mc * AK[4])))) +
         (BK[0] + mc * (BK[1] + mc * (BK[2] + mc * (BK[3] + mc * BK[4])))) * l;
}

export function ellE(m) {
  if (m <= 0) return Math.PI / 2;
  const mc = 1 - m;
  if (mc <= 1e-12) return 1;
  const l = Math.log(1 / mc);
  return (AE[0] + mc * (AE[1] + mc * (AE[2] + mc * (AE[3] + mc * AE[4])))) +
         (BE[0] * mc + BE[1] * mc * mc + BE[2] * mc * mc * mc + BE[3] * mc * mc * mc * mc) * l;
}

// ---------------------------------------------------------------------------
// 载流圆环在其自身平面内的磁场（局部坐标系，环心在原点、环在 xy 平面）
// 在点 (x, y, z)（局部坐标）处写出 B 到 out[0..2]
// ---------------------------------------------------------------------------
function loopFieldLocal(R, I, x, y, z, out) {
  const rho = Math.sqrt(x * x + y * y);
  const Ap = R + rho;
  const A = Ap * Ap + z * z;
  const sA = Math.sqrt(A);
  if (sA < 1e-12) { out[0] = 0; out[1] = 0; out[2] = 0; return; }
  let m = (4 * R * rho) / A;
  if (m > 1 - 1e-10) m = 1 - 1e-10;
  const K = ellK(m);
  const E = ellE(m);
  const fac = (MU0 * I) / (2 * Math.PI * sA);
  const Rm2z2 = (R - rho) * (R - rho) + z * z;
  const Bz = fac * (K + ((R * R - rho * rho - z * z) / Rm2z2) * E);
  if (rho > 1e-9) {
    const Br = fac * (z / rho) * (-K + ((R * R + rho * rho + z * z) / Rm2z2) * E);
    out[0] = (Br * x) / rho;
    out[1] = (Br * y) / rho;
    out[2] = Bz;
  } else {
    out[0] = 0; out[1] = 0; out[2] = Bz;
  }
}

// ---------------------------------------------------------------------------
// 四元数辅助（标准 Hamilton 约定，与 three.js Quaternion 一致）
// q = (w, x, y, z)，表示"先绕 x 轴转 tiltX、再绕 y 轴转 tiltY"（内在旋转）
// ---------------------------------------------------------------------------
export function tiltQuat(tiltX, tiltY) {
  const cx = Math.cos(tiltX / 2), sx = Math.sin(tiltX / 2);
  const cy = Math.cos(tiltY / 2), sy = Math.sin(tiltY / 2);
  return [cx * cy, sx * cy, cx * sy, -sx * sy]; // (w,x,y,z)
}

// 用四元数 q 旋转向量 v（写入 out）
function qrot(vx, vy, vz, q, out) {
  const [w, qx, qy, qz] = q;
  const t0 = 2 * (qy * vz - qz * vy);
  const t1 = 2 * (qz * vx - qx * vz);
  const t2 = 2 * (qx * vy - qy * vx);
  out[0] = vx + w * t0 + (qy * t2 - qz * t1);
  out[1] = vy + w * t1 + (qz * t0 - qx * t2);
  out[2] = vz + w * t2 + (qx * t1 - qy * t0);
}

// ---------------------------------------------------------------------------
// 线圈模型
// ---------------------------------------------------------------------------
export class Coil {
  constructor({ name, z = 0, R = 0.2, I = 0, tiltX = 0, tiltY = 0, color = '#4f8cff',
                isMirror = false, isElectrode = false, defR, defI, defTiltX, defTiltY, defZ }) {
    this.name = name;
    this.z = z; this.R = R; this.I = I; this.tiltX = tiltX; this.tiltY = tiltY;
    this.color = color;
    this.isMirror = isMirror;
    this.isElectrode = isElectrode; // 偏压电极（不载流）
    // 默认值（用于"恢复默认"）
    this.defR = defR ?? R; this.defI = defI ?? I;
    this.defTiltX = defTiltX ?? tiltX; this.defTiltY = defTiltY ?? tiltY;
    this.defZ = defZ ?? z;
    this.update();
  }
  update() {
    this._q = tiltQuat(this.tiltX, this.tiltY);
  }
  reset() {
    this.R = this.defR; this.I = this.defI; this.tiltX = this.defTiltX;
    this.tiltY = this.defTiltY; this.z = this.defZ; this.update();
  }
}

// ---------------------------------------------------------------------------
// 空间某点总磁场（所有线圈叠加），写入 out[0..2]（特斯拉）
// ---------------------------------------------------------------------------
const _l = [0, 0, 0];
export function computeB(coils, px, py, pz, out) {
  let bx = 0, by = 0, bz = 0;
  for (let ci = 0; ci < coils.length; ci++) {
    const c = coils[ci];
    if (!c.isElectrode) {
      const q = c._q;
      const w = q[0], qx = q[1], qy = q[2], qz = q[3];
      // 旋转到线圈局部系：q 的共轭
      const ax = -qx, ay = -qy, az = -qz;
      const dz = pz - c.z;
      let t0 = 2 * (ay * dz - az * py);
      let t1 = 2 * (az * px - ax * dz);
      let t2 = 2 * (ax * py - ay * px);
      const xl = px + w * t0 + (ay * t2 - az * t1);
      const yl = py + w * t1 + (az * t0 - ax * t2);
      const zl = dz + w * t2 + (ax * t1 - ay * t0);
      // 局部系中的环场
      loopFieldLocal(c.R, c.I, xl, yl, zl, _l);
      // 旋转回世界系：q
      t0 = 2 * (qy * _l[2] - qz * _l[1]);
      t1 = 2 * (qz * _l[0] - qx * _l[2]);
      t2 = 2 * (qx * _l[1] - qy * _l[0]);
      bx += _l[0] + w * t0 + (qy * t2 - qz * t1);
      by += _l[1] + w * t1 + (qz * t0 - qx * t2);
      bz += _l[2] + w * t2 + (qx * t1 - qy * t0);
    }
  }
  // 磁场幅值封顶（防导线近场发散）
  const m2 = bx * bx + by * by + bz * bz;
  if (m2 > B_CAP * B_CAP) {
    const s = B_CAP / Math.sqrt(m2);
    bx *= s; by *= s; bz *= s;
  }
  out[0] = bx; out[1] = by; out[2] = bz;
}

// ---------------------------------------------------------------------------
// 电势垒：轴向电势 φ(z)（等效 eV，即 ½v² 单位）与静电场 Ez = -dφ/dz
// 返回 { phi, Ez }
// ---------------------------------------------------------------------------
export function barrierField(z, Vb, w, zb) {
  const dzl = z + zb, dzr = z - zb;
  const gl = Math.exp(-(dzl * dzl) / (w * w));
  const gr = Math.exp(-(dzr * dzr) / (w * w));
  const phi = Vb * (gl + gr);
  const Ez = Vb * ((2 * dzl * gl) / (w * w) + (2 * dzr * gr) / (w * w)); // -dφ/dz
  return { phi, Ez };
}

// ---------------------------------------------------------------------------
// 轴向剖面：B(z)（|B|，特斯拉）与 φ(z)（eV）
// ---------------------------------------------------------------------------
const _b0 = [0, 0, 0];
export function axisProfile(coils, Vb, w, zb, zmin = -0.7, zmax = 0.7, n = 160) {
  const pts = [];
  let Bmin = Infinity, Bmax = 0;
  for (let i = 0; i <= n; i++) {
    const z = zmin + ((zmax - zmin) * i) / n;
    computeB(coils, 0, 0, z, _b0);
    const B = Math.sqrt(_b0[0] * _b0[0] + _b0[1] * _b0[1] + _b0[2] * _b0[2]);
    const { phi } = barrierField(z, Vb, w, zb);
    if (B > Bmax) Bmax = B;
    if (B < Bmin) Bmin = B;
    pts.push({ z, B, phi });
  }
  return { pts, Bmin, Bmax };
}

// ---------------------------------------------------------------------------
// 磁感线追踪：从 seed 出发沿 ±B 方向积分（RK4），返回 Float32Array(xyz 序列)
// ---------------------------------------------------------------------------
const _b1 = [0, 0, 0];
function bhatAt(coils, p, out) {
  computeB(coils, p[0], p[1], p[2], _b1);
  const m = Math.sqrt(_b1[0] * _b1[0] + _b1[1] * _b1[1] + _b1[2] * _b1[2]);
  if (m < 1e-9) { out[0] = 0; out[1] = 0; out[2] = 1; return 0; }
  out[0] = _b1[0] / m; out[1] = _b1[1] / m; out[2] = _b1[2] / m;
  return m;
}

export function traceFieldLine(coils, seed, dir, h = 0.0022, maxSteps = 900, limit = { z: 0.72, r: 0.5 }) {
  const pts = [];
  const p = [seed[0], seed[1], seed[2]];
  const k1 = [0, 0, 0], k2 = [0, 0, 0], k3 = [0, 0, 0], k4 = [0, 0, 0], tmp = [0, 0, 0];
  for (let i = 0; i < maxSteps; i++) {
    pts.push(p[0], p[1], p[2]);
    if (Math.abs(p[2]) > limit.z || Math.hypot(p[0], p[1]) > limit.r) break;
    bhatAt(coils, p, k1);
    tmp[0] = p[0] + 0.5 * h * k1[0]; tmp[1] = p[1] + 0.5 * h * k1[1]; tmp[2] = p[2] + 0.5 * h * k1[2];
    bhatAt(coils, tmp, k2);
    tmp[0] = p[0] + 0.5 * h * k2[0]; tmp[1] = p[1] + 0.5 * h * k2[1]; tmp[2] = p[2] + 0.5 * h * k2[2];
    bhatAt(coils, tmp, k3);
    tmp[0] = p[0] + h * k3[0]; tmp[1] = p[1] + h * k3[1]; tmp[2] = p[2] + h * k3[2];
    bhatAt(coils, tmp, k4);
    p[0] += (h / 6) * dir * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
    p[1] += (h / 6) * dir * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
    p[2] += (h / 6) * dir * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]);
    if (!isFinite(p[0])) break;
  }
  return new Float32Array(pts);
}

// ---------------------------------------------------------------------------
// 磁感线族：多组种子点，返回 { positions: Float32Array[], mags: Float32Array[] }
// 每条线附带 |B| 采样用于着色
// ---------------------------------------------------------------------------
export function traceFieldLines(coils, seeds) {
  const lines = [];
  for (const s of seeds) {
    // 正向（+B）与反向（-B）拼接，得到从一端到另一端的整条线
    const back = traceFieldLine(coils, s, -1);
    const fwd = traceFieldLine(coils, s, +1);
    const total = back.length + fwd.length - 3;
    const pos = new Float32Array(total);
    let n = 0;
    for (let i = back.length - 3; i >= 0; i -= 3) { pos[n++] = back[i]; pos[n++] = back[i + 1]; pos[n++] = back[i + 2]; }
    for (let i = 3; i < fwd.length; i += 3) { pos[n++] = fwd[i]; pos[n++] = fwd[i + 1]; pos[n++] = fwd[i + 2]; }
    // 采样 |B|
    const mags = new Float32Array(total / 3);
    const b = [0, 0, 0];
    for (let i = 0, k = 0; i < total; i += 3, k++) {
      computeB(coils, pos[i], pos[i + 1], pos[i + 2], b);
      mags[k] = Math.sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
    }
    lines.push({ pos, mags });
  }
  return lines;
}

// 默认磁感线种子：沿轴向取若干平面，每平面一圈 6 个点
export function defaultSeeds(zs = [-0.5, -0.2, 0.0, 0.2, 0.5], radii = [0.03, 0.085], angles = 6) {
  const seeds = [];
  for (const z of zs) {
    for (const r of radii) {
      for (let a = 0; a < angles; a++) {
        const th = (2 * Math.PI * a) / angles + 0.37;
        seeds.push([r * Math.cos(th), r * Math.sin(th), z]);
      }
    }
  }
  return seeds;
}
