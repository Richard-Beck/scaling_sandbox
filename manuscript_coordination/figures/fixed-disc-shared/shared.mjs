// Fixed-disc baselines (Figure 2) and weak-impulse gains (Figure 3) at the parameters shared with the common
// deformable crawler: K = 400, 1/Pe = 0.32. Same solver, onset time (9), cue and readouts as the Figure 3
// disc convergence study (../figure-3/disc_convergence.mjs), extended to all three scaling rules.
//
// Usage: node shared.mjs baseline|weak grid [areas] [rules] [orientations]
import { appendFileSync, existsSync, readFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { pathToFileURL } from "node:url";
import { makeDisk } from "../../../cell_motility/frozen_disk_analysis/solver.mjs";

export const SHARED = {rate: 400, diffusion: 0.32};
const data = new URL("./data/", import.meta.url);
const onset = 9;
const referenceDensity = 2.45;
const cueWidth = 0.23;
const cuePeaks = [0.01];
const readTimes = [1, 3, 6];
const orientationsDefault = [0.09, 0.23, 0.42, 0.57, 0.72];
const wrap = a => Math.atan2(Math.sin(a), Math.cos(a));
const polarized = s => s.contrast >= 0.35 && s.coherence >= 0.35 && s.majorPatches === 1;

function prepare({area, rule, grid, rotation}) {
  const disk = makeDisk(grid, 1, {cacheStencil: true, params: SHARED});
  const settle = density => { disk.initialize(area, density, rotation); disk.until(onset); return disk.read(); };
  // Fixed-pole-width target: the area-2 reference disc on the same grid and orientation.
  disk.initialize(2, referenceDensity, rotation); disk.until(onset);
  const target = disk.read().width;
  let density = {concentration: referenceDensity, total: 2 * referenceDensity / area,
    width: referenceDensity - 0.244 * (1 - Math.sqrt(2 / area)) / 0.5}[rule];
  let before = settle(density);
  if (rule === "width" && area !== 2) {
    let previous;
    for (let i = 0; i < 10 && Math.abs(before.width - target) > 0.0005; i++) {
      let slope = previous ? (before.width - previous.width) / (density - previous.density) : 2.2 * area;
      if (!(slope > 1)) slope = 2.2 * area;
      previous = {density, width: before.width};
      density -= Math.max(-0.1, Math.min(0.1, (before.width - target) / slope));
      before = settle(density);
    }
    if (Math.abs(before.width - target) > 0.002) throw Error(`Width calibration failed at area ${area}: ${before.width} vs ${target}`);
  }
  return {disk, before, density, target};
}

function baseline(job) {
  const {disk, before, density, target} = prepare(job);
  const {radius, area} = disk.settings();
  const cutoff = (Math.min(...before.profile) + Math.max(...before.profile)) / 2;
  const metrics = polarized(before) ? disk.patchMetrics(cutoff, before.heading) : {patchArea: 0, interiorArea: 0, depth: 0};
  disk.until(2 * onset);
  const later = disk.read();
  const {profile, ...row} = before;
  return {...job, density, target, radius, realizedArea: area, ...row, polar: polarized(before), ...metrics,
    widthChange: later.width - before.width, laterPolar: polarized(later), profile};
}

function weak(job) {
  const {disk, before, density, target} = prepare(job);
  if (!polarized(before)) return [{...job, density, target, polar: false}];
  const {radius} = disk.settings();
  const state = disk.checkpoint();
  const controls = readTimes.map(t => { disk.until(onset + t); return disk.read(); });
  return cuePeaks.flatMap(peak => {
    disk.restore(state);
    const dose = disk.pulse(before.edge, 0, cueWidth, peak);
    return readTimes.map((t, i) => {
      disk.until(onset + t);
      const stimulated = disk.read();
      const arc = radius * wrap(stimulated.heading - controls[i].heading);
      return {...job, density, target, width: before.width, radius, peak, t, dose, arc, gain: arc / dose,
        shamDrift: wrap(controls[i].heading - before.heading), polar: polarized(controls[i]) && polarized(stimulated)};
    });
  });
}

if (!isMainThread && workerData?.shared) {
  const {mode, job} = workerData;
  parentPort.postMessage({baseline, weak}[mode](job));
} else if (isMainThread && process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  const [mode, gridText = "256", areasText, rulesText = "concentration,width,total", rotationsText] = process.argv.slice(2);
  const grid = Number(gridText);
  const areas = areasText ? areasText.split(",").map(Number) : Array.from({length: 13}, (_, i) => 2 + i / 2);
  const rotations = rotationsText ? rotationsText.split(",").map(Number) : mode === "weak" ? orientationsDefault : [0.23];
  // OUTPUT names a separate file (one per Slurm array task on the HPC; merged afterwards).
  const output = new URL(process.env.OUTPUT ?? `${mode}-${grid}.jsonl`, data);
  const done = new Set(existsSync(output) ? readFileSync(output, "utf8").trim().split("\n").filter(Boolean)
    .map(line => { const r = JSON.parse(line); return [r.rule, r.area, r.rotation].join("/"); }) : []);
  const jobs = [];
  for (const rule of rulesText.split(",")) for (const area of areas) for (const rotation of rotations) {
    if (mode === "weak" && rule === "total" && area > 2.5) continue;  // no baseline pole above area 2.15 under fixed total protein
    if (!done.has([rule, area, rotation].join("/"))) jobs.push({rule, area, grid, rotation});
  }
  jobs.sort((a, b) => b.area - a.area);
  let next = 0, failed = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 4))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      try {
        const result = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: {mode, job, shared: true}});
          w.once("message", resolve); w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("exit " + code)); });
        });
        const rows = Array.isArray(result) ? result : [result];
        appendFileSync(output, rows.map(r => JSON.stringify(r)).join("\n") + "\n");
        console.log(job.rule, job.area, job.rotation, rows.map(r => (r.gain ?? r.width ?? NaN).toFixed?.(4)).join(" "));
      } catch (error) {
        console.error(JSON.stringify(job), error.message);
        failed++;
      }
    }
  }));
  if (failed) process.exitCode = 1;
}
