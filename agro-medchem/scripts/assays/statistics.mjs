// Independent check of measured values. Never evaluate formulas or use cached outputs.
const types = new Set(["体外抑制", "活体抑制", "孢子萌发", "孢子生长", "摇菌", "其他"]);
const blank = x => x == null || x === "";
const indices = [0, 1, 2];

function check(ok, message) {
  if (!ok) throw new RangeError(message);
}

export function label(x, name, numericId = false) {
  if (numericId && Number.isSafeInteger(x) && x >= 0) return String(x);
  check(typeof x === "string" && !blank(x), name + "须填写文本");
  check(x.trim() === x && !/[\u0000-\u001f\u007f-\u009f\u200b-\u200f\u2028-\u202e\ufeff]/u.test(x),
    name + "含首尾空格或不可见字符");
  check(!/^[=+\-@＝＋－＠]/u.test(x), name + "疑似公式，请改用普通文本");
  return x;
}

function group(id) {
  check(typeof id === "string" && /^[a-zA-Z][a-zA-Z0-9_-]{0,23}$/.test(id),
    "组号须以英文字母开头，限 1 至 24 位英文字母、数字、下划线或短横线");
  return id.toUpperCase();
}

function number(x, name) {
  check(Number.isFinite(x) && x >= 0, name + "须为非负数值，不能用文本代替");
  return x;
}

export function summarize(values) {
  const a = values.filter(x => x !== null);
  const n = a.length;
  check(n === 2 || n === 3, "请填写 2 或 3 个有效重复");
  // Center before averaging so identical replicates have exactly zero SD.
  const mean = a[0] + a.reduce((sum, x) => sum + (x - a[0]) / n, 0);
  const sd = Math.hypot(...a.map(x => x - mean)) / Math.sqrt(n - 1);
  check(Number.isFinite(mean) && Number.isFinite(sd), "统计值超出数值范围，请核对量纲");
  return {values, n, mean, sd};
}

function measurements(cells, start, unit, base) {
  const values = indices.map(i => {
    const x = cells[start + i];
    const total = cells[start + 3 + i];
    const name = "重复 " + (i + 1);
    if (blank(x) && blank(total)) return null;
    number(x, name + " 的读数");
    if (unit === "计数比") {
      check(Number.isSafeInteger(total) && total > 0, name + " 的总数须为正整数");
      check(Number.isSafeInteger(x) && x <= total, name + " 的计数须为不超过总数的整数");
      return x / total;
    }
    check(blank(total), name + " 的总数仅用于计数比");
    check(unit !== "%" || x <= 1, name + " 的百分比请按 0 至 100% 输入，如 80% 或 0.8");
    check(x >= base, name + " 的读数小于共同扣除值");
    return x - base;
  });
  return summarize(values);
}

function control(cells, row) {
  const [id, type, target, metric, unit, deduction] = cells;
  check(types.has(type), "请从列表选择有效类型");
  label(unit, "读数单位");
  const base = blank(deduction) ? 0 : number(deduction, "共同扣除值");
  check(base === 0 || (unit !== "计数比" && unit !== "%"), "百分比和计数比不能设置非零扣除值");
  const stats = measurements(cells, 6, unit, base);
  check(stats.mean > 0, "扣除后的 CK 均值须大于 0，无法计算抑制率");
  return {row, id, type, target: label(target, "对象", true), metric: label(metric, "指标"),
    unit, base, ...stats};
}

function treatment(cells, row, ck) {
  check(ck, "未找到唯一且有效的同组 CK，请核对组号及对照记录");
  const compound = label(cells[1], "化合物", true);
  check(blank(cells[2]) === blank(cells[3]), "浓度与浓度单位应成对填写");
  const dose = blank(cells[2]) ? null : number(cells[2], "浓度");
  const doseUnit = dose === null ? null : label(cells[3], "浓度单位");
  const stats = measurements(cells, 4, ck.unit, ck.base);
  const rates = stats.values.map(x => x === null ? null : (ck.mean - x) / ck.mean);
  const {mean: rate, sd: rateSD} = summarize(rates);
  const negative = rates.some(x => x !== null && x < 0);
  return {row, id: ck.id, compound, dose, doseUnit, ...stats, ck, rates, rate, rateSD, negative};
}

/** Rows start at Excel row 8. Keep blank rows and explicit zeroes distinct.
 *  Only publish when errors is empty. Rates and their sample SD are fractions. */
export function analyze(controls, treatments) {
  const errors = [], warnings = [];

  function read(rows, name, width, parse) {
    const found = new Map();
    if (!Array.isArray(rows)) {
      errors.push(name + "第 8 行起缺少数据区");
      return found;
    }
    rows.forEach((cells, index) => {
      const row = index + 8;
      try {
        check(Array.isArray(cells), "无法识别该行");
        if (cells.every(blank)) return;
        check(cells.slice(width).every(blank), "数据超出指定录入列");
        const [key, record] = parse(cells, row, group(cells[0]));
        const previous = found.get(key);
        if (previous) {
          previous.duplicate = true;
          throw new RangeError("与第 " + previous.row + " 行重复，请检查组号或处理条件");
        }
        found.set(key, {row, record});
      } catch (error) {
        if (!(error instanceof RangeError)) throw error;
        errors.push(name + "第 " + row + " 行，" + error.message);
      }
    });
    if (!found.size) errors.push(name + "第 8 行起没有有效记录");
    for (const [key, entry] of found) {
      if (entry.duplicate) found.delete(key);
      else found.set(key, entry.record);
    }
    return found;
  }

  const byGroup = read(controls, "对照记录", 12, (cells, row, key) => [key, control(cells, row)]);
  const byTreatment = read(treatments, "处理记录", 10, (cells, row, key) => {
    const result = treatment(cells, row, byGroup.get(key));
    const {compound, dose, doseUnit} = result;
    return [JSON.stringify([key, compound, dose, doseUnit]), result];
  });
  const results = Array.from(byTreatment.values());
  for (const {row, dose, negative} of results) {
    const where = "处理记录第 " + row + " 行，";
    if (dose === null) warnings.push(where + "未提供浓度及单位");
    if (negative) warnings.push(where + "存在负抑制率，保留原值供复核");
  }
  return {controls: Array.from(byGroup.values()), results, errors, warnings};
}
