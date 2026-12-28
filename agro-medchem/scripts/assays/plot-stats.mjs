// Two-sided Student tail I_x(df/2, 1/2), x = df/(df+t²).
// Use the smaller tail's continued fraction to avoid subtracting tiny p from 1.
function twoSided(t, df) {
  const h = Math.hypot(Math.sqrt(df), t);
  const x = (Math.sqrt(df) / h) ** 2, y = (t / h) ** 2;
  if (y === 0) return 1;
  if (x === 0) return 0;
  // B(1/2,1/2) = pi, B(1,1/2) = 2, then advance by whole steps.
  let beta = df % 2 ? Math.PI : 2;
  for (let k = 2 - df % 2; k < df; k += 2) beta *= k / (k + 1);
  const flip = x > (df + 2) / (df + 5);
  const [a, b, z] = flip ? [0.5, df / 2, y] : [df / 2, 0.5, x];
  const safe = v => Math.abs(v) < 1e-300 ? 1e-300 : v;
  let c = 1, d = 1 / safe(1 - (a + b) * z / (a + 1)), f = d;
  for (let j = 1; j <= 200; j++) {
    const k = a + 2 * j;
    const even = j * (b - j) * z / ((k - 1) * k);
    const odd = -(a + j) * (a + b + j) * z / (k * (k + 1));
    for (const term of [even, odd]) {
      c = safe(1 + term / c);
      d = 1 / safe(1 + term * d);
      f *= c * d;
    }
    if (Math.abs(c * d - 1) <= 8 * Number.EPSILON) break;
  }
  const tail = (x ** (df / 2)) * Math.sqrt(y) * f / (a * beta);
  return Math.min(1, Math.max(0, flip ? 1 - tail : tail));
}

export function student(a, b) {
  const missing = (reason, df = null) => ({p: null, t: null, df, reason});
  if (![a, b].every(g => Array.isArray(g) && g.every(v => v === null || Number.isFinite(v)))) {
    return missing("观测值须为有限数值或留空");
  }
  const groups = [a, b].map(g => g.filter(v => v !== null));
  const [n, m] = groups.map(g => g.length);
  if (n < 2 || m < 2) return missing("每组至少需要两个有效观测值");
  const df = n + m - 2;
  // An exact power-of-two rescaling protects differences near the limits of Number.
  const max = Math.max(...groups.map(g => g.reduce((s, v) => Math.max(s, Math.abs(v)), 0)));
  const scale = max > 1e300 ? 2 ** 512 : max < 1e-300 ? 2 ** -512 : 1;
  let norm = 0;
  const [u, v] = groups.map(g => {
    const origin = g[0] / scale;
    const offsets = g.map(x => x / scale - origin);
    const delta = offsets.reduce((s, x) => s + x, 0) / g.length;
    for (const x of offsets) norm = Math.hypot(norm, x - delta);
    return {origin, delta};
  });
  if (norm === 0) return missing("合并方差为零", df);
  const difference = (u.origin - v.origin) + (u.delta - v.delta);
  const t = (difference / norm) * Math.sqrt(df / (1 / n + 1 / m));
  if (!Number.isFinite(t)) return missing("统计量超出数值范围", df);
  return {p: twoSided(t, df), t, df, reason: ""};
}

export function adjust(ps, method) {
  if (!["none", "holm"].includes(method)) throw new RangeError("仅支持 none 或 holm 校正");
  const output = ps.slice();
  const indices = [];
  ps.forEach((p, i) => {
    if (p === null) return;
    if (!Number.isFinite(p) || p < 0 || p > 1) throw new RangeError("p 值必须介于 0 和 1 之间");
    indices.push(i);
  });
  if (method === "none") return output;
  indices.sort((i, j) => ps[i] - ps[j]);
  let previous = 0;
  indices.forEach((i, rank) => {
    previous = Math.min(1, Math.max(previous, (indices.length - rank) * ps[i]));
    output[i] = previous;
  });
  return output;
}

export function stars(p) {
  if (!Number.isFinite(p) || p < 0 || p > 1) return "";
  return p < 0.0001 ? "****" : p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns";
}
