import {fitSigmoid, sigmoidPercent} from './ec50-sigmoid.mjs';
export const equation=f=>'Y = '+Number(f.slope.toPrecision(7))+'*X '+(f.intercept<0?'-':'+')+' '+Number(Math.abs(f.intercept).toPrecision(7));

// P(|T_df| <= t) after t = sqrt(df) tan(theta) is the ratio of
// integrals of cos^(df-1) over [0,theta] and [0,pi/2].
export function critical95(df) {
  if (!Number.isSafeInteger(df) || df < 1) throw new Error("自由度须为正整数");
  const m = df - 1;
  let lo = 0, hi = Math.PI / 2;
  for (let j = 0; j < 60; j++) {
    const angle = (lo + hi) / 2;
    const s = Math.sin(angle), c = Math.cos(angle);
    let numerator = m % 2 ? s : angle;
    let denominator = m % 2 ? 1 : Math.PI / 2;
    let term = m % 2 ? s * c * c : s * c;
    for (let k = 2 + m % 2; k <= m; k += 2) {
      numerator = (term + (k - 1) * numerator) / k;
      denominator *= (k - 1) / k;
      term *= c * c;
    }
    if (numerator < 0.95 * denominator) lo = angle;
    else hi = angle;
  }
  return Math.sqrt(df) * Math.tan((lo + hi) / 2);
}

const empty = x => x == null || x === "";
const sum = xs => xs.reduce((a, x) => a + x, 0);
const mean = xs => xs[0] + sum(xs.map(x => x - xs[0])) / xs.length;
// Retain the exact unrounded audit cells without changing public fit JSON.
const audit=new WeakMap();
export function linearAudit(fit){return audit.get(fit);}

/** Classify before formatting or rounding R². */
export function r2Warning(r2) {
  if (!Number.isFinite(r2)) return "R² 无法计算，请复核原始数据";
  if (r2 < .8) return "R² 低于 0.80，强烈建议补充实验数据或重新实验确认";
  if (r2 < .9) return "R² 低于 0.90，建议慎重使用";
  return "";
}

/** x is log10(concentration). Output is a percentage, not a fraction. */
export function predictPercent(f, x) {
  if (!f || !Number.isFinite(x)) return null;
  if (f.method === 'sigmoid') return f.params ? sigmoidPercent(f.params, x) : null;
  if (!Number.isFinite(f.intercept) || !Number.isFinite(f.slope)) return null;
  return 10*(f.intercept+f.slope*x);
}

/** Both fits use each replicate. The common target is absolute 50% inhibition. */
export function fit(rows, method='linear', maxReps=3) {
  if (![3,6].includes(maxReps)) throw new Error('未识别的重复数上限');
  if (method !== 'linear' && method !== 'sigmoid') throw new Error("拟合方法请选择 linear 或 sigmoid");
  if (!Array.isArray(rows)) throw new Error("请提供浓度和重复抑制率的二维数组");
  const concentrations = new Set(), x = [], y = [], means = [], warnings = [];
  rows.forEach((row, i) => {
    const fail = message => { throw new Error("数据第 " + (i + 1) + " 行，" + message); };
    if (!Array.isArray(row)) fail("需要浓度及 2 至 "+maxReps+" 个重复");
    if (row.every(empty)) return;
    if (row.length > maxReps+1) fail("每行最多填写 "+maxReps+" 个重复");
    const [c, ...raw] = row;
    if (!Number.isFinite(c) || c <= 0) fail("浓度必须为正数");
    if (concentrations.has(c)) fail("浓度重复，请按浓度合并重复值");
    concentrations.add(c);
    const rates = raw.filter(v => !empty(v));
    if (rates.length < 2) fail("每个浓度需有 2 至 "+maxReps+" 个重复");
    if (rates.some(v => !Number.isFinite(v))) fail("抑制率须为数值");
    if (rates.some(v => v > 1)) fail("抑制率不能大于 1，请将 80% 按 0.8 输入");
    if (rates.some(v => v < 0)) warnings.push("数据第 " + (i + 1) + " 行有负抑制率，已保留原值");
    means.push(mean(rates));
    for (const rate of rates) {
      x.push(Math.log10(c));
      y.push(10 * rate);
    }
  });
  const levels = concentrations.size, n = x.length, df = n - 2;
  if (method === 'sigmoid') {
    const result = fitSigmoid(x,y.map(v=>v/10),means,warnings,critical95);
    const warning = r2Warning(result.r2);
    if (warning) warnings.push(warning);
    return result;
  }
  // Unweighted OLS. Invert the pointwise 95% confidence band for the fitted mean.
  if (levels < 3) throw new Error("至少需要 3 种不同的正浓度");
  const xm = mean(x), ym = mean(y);
  const dx = x.map(v => v - xm), dy = y.map(v => v - ym);
  const sxx = sum(dx.map(v => v * v)), syy = sum(dy.map(v => v * v));
  const sxy = sum(dx.map((v, i) => v * dy[i]));
  if (!(sxx > 0)) throw new Error("浓度取对数后无法区分，请核对数值精度");
  if (![ym, syy, sxy].every(Number.isFinite)) throw new Error("抑制率超出计算范围，请核对原始数值");
  const eps = 32 * Number.EPSILON;
  const slope = Math.abs(sxy) <= eps * Math.sqrt(sxx) * Math.sqrt(syy) ? 0 : sxy / sxx;
  const intercept = ym - slope * xm;
  const residual = sum(dx.map((v, i) => (dy[i] - slope * v) ** 2));
  const sse = residual <= eps ** 2 * syy ? 0 : residual;
  const critical = critical95(df);
  const r2 = syy === 0 ? null : Math.max(0, 1 - sse / syy);
  const warning = r2Warning(r2);
  if (warning) warnings.push(warning);
  const result = {method,n, levels, df, critical, slope, intercept, r2,
    logEC50: null, logLower: null, logUpper: null, ec50: null, lower: null, upper: null, warnings};
  audit.set(result,{xm,ym,sxx,syy,sxy,sse});
  if (means.every(v => v < 0.5 - eps) || means.every(v => v > 0.5 + eps)) {
    warnings.push("各浓度的重复均值未覆盖 50% 抑制率");
  }
  if (slope <= 0) {
    warnings.push((slope === 0 ? "回归线为水平线" : "回归斜率为负") + "，不报告 EC50 和置信区间");
    return result;
  }

  function concentration(log, name) {
    const value = 10 ** log;
    if (value > 0 && Number.isFinite(value)) return value;
    warnings.push(name + " 超出浓度数值范围，仅保留对数值");
    return null;
  }
  const delta = 5 - ym;
  const point = xm + delta / slope;
  if (!Number.isFinite(point)) {
    warnings.push("反算结果超出数值范围，无法报告 EC50 和置信区间");
    return result;
  }
  result.logEC50 = point;
  result.ec50 = concentration(point, "EC50");
  const margin = eps * Math.max(1, Math.abs(point));
  if (x.every(v => v > point + margin) || x.every(v => v < point - margin)) {
    warnings.push("EC50 超出实测浓度范围，属于外推");
  }

  // z = X - xm. Solve (delta - slope*z)^2 <= h * (1/n + z^2/sxx).
  const h = critical ** 2 * (sse / df);
  const a = slope ** 2 - h / sxx;
  if (!(a > 0)) {
    warnings.push("95% 均值置信带无法给出有界区间，仅保留 EC50 点估计");
    return result;
  }
  let left = point, right = point;
  if (h > 0) {
    const radius = Math.sqrt(h) * Math.sqrt(a / n + delta ** 2 / sxx);
    // Compute the root farther from zero first to avoid subtractive cancellation.
    const q = slope * delta + (delta < 0 ? -radius : radius);
    const z1 = q / a, z2 = (delta ** 2 - h / n) / q;
    left = xm + Math.min(z1, z2);
    right = xm + Math.max(z1, z2);
  }
  if (!Number.isFinite(left) || !Number.isFinite(right)) {
    warnings.push("95% 置信限超出数值范围，仅保留 EC50 点估计");
    return result;
  }
  result.logLower = left;
  result.logUpper = right;
  result.lower = concentration(left, "置信下限");
  result.upper = concentration(right, "置信上限");
  return result;
}
