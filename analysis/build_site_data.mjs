// 由 output/ 生成 docs/assets/data.js（供 GitHub Pages 报告使用）
import fs from "node:fs";
import path from "node:path";

const root = path.resolve(path.dirname(new URL(import.meta.url).pathname.replace(/^\/([A-Za-z]:)/, "$1")), "..");
const out = path.join(root, "output");
const results = JSON.parse(fs.readFileSync(path.join(out, "results.json"), "utf8"));

function parseCsv(text) {
  const lines = text.replace(/\r/g, "").trim().split("\n");
  const head = lines.shift().split(",");
  return lines.map((l) => {
    const cells = l.split(",");
    const row = {};
    head.forEach((h, i) => {
      const v = String(cells[i] ?? "").replace(/^"|"$/g, "");
      const n = Number(v);
      row[h.replace(/^"|"$/g, "")] = v !== "" && !Number.isNaN(n) && h !== "term" && h !== "scenario" && h !== "eq" && h !== "claim" && h !== "type" && h !== "experiment" && h !== "Response" && h !== "Predictor" && h !== "Independ.Claim" ? n : v;
    });
    return row;
  });
}

const scatter = parseCsv(fs.readFileSync(path.join(out, "plots_scatter.csv"), "utf8")).map((r) => ({
  e: r.experiment, o: r.organic, t: r.tillage, m: r.MAOM, s: r.SOC, w: r.MWD,
}));

const draws = fs.readFileSync(path.join(out, "bootstrap_draws.csv"), "utf8")
  .replace(/\r/g, "").trim().split("\n").slice(1).map((l) => Number(l.split(",")[0])).filter((x) => Number.isFinite(x));

const payload = {
  meta: results.meta,
  models: results.models,
  primary: results.primary,
  bootstrap: results.bootstrap,
  sensitivity: results.sensitivity,
  sens_boot: results.sens_boot ?? null,
  sens_s3: results.sens_s3 ?? null,
  shapiro: results.shapiro,
  shapiro_raw: results.shapiro_raw ?? null,
  exp_means: results.exp_means,
  scatter,
  draws,
};

fs.mkdirSync(path.join(root, "docs", "assets"), { recursive: true });
fs.writeFileSync(path.join(root, "docs", "assets", "data.js"),
  "window.REPORT = " + JSON.stringify(payload) + ";\n", "utf8");
console.log("docs/assets/data.js:", (fs.statSync(path.join(root, "docs", "assets", "data.js")).size / 1024).toFixed(1), "KB",
  "| scatter:", scatter.length, "| draws:", draws.length);
