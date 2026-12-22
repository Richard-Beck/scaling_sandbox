// Common deformable-crawler baseline for Figures 2-4: tension 0.36, K = 400, 1/Pe = 0.32, rho* = 0.38, 256^2 grid.
// Each cell starts from a 192^2 crawler of the same C at the same tension (from ../deformable-grid), resampled
// onto the production grid and rotated so the pole points at a chosen angle to the lattice. It settles for
// SETTLE units (the onset checkpoint used by every figure), then runs OBSERVE units without noise.
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { pathToFileURL } from "node:url";
import { gzipSync, gunzipSync } from "node:zlib";
import { makeCell, compact } from "../deformable-grid/grid_study.mjs";

export const CHI = 0.36;
export const GRID = 256;
export const SIDE = 5;
export const SETTLE = 60;
const OBSERVE = Number(process.env.OBSERVE ?? 300);
const SAMPLE = 0.5;
const data = new URL("./data/", import.meta.url);
const sources = new URL("../deformable-grid/data/", import.meta.url);
// 192^2 crawlers at tension 0.36. Below C = 10 the standard seed does not polarize, so these come from
// the continuation chain that lowers C in steps of 0.5 from the C = 10 crawler.
const sourceLabel = {
  7: "C7-N192-L5-th22.5-standard-chi0.36-from7.5", 8: "C8-N192-L5-th22.5-standard-chi0.36-from8.5",
  9: "C9-N192-L5-th22.5-standard-chi0.36-from9.5", 10: "C10-N192-L5-th22.5-standard-chi0.36",
  11: "C11-N192-L5-th22.5-standard-chi0.36", 12: "C12-N192-L5-th22.5-standard-chi0.36",
  13: "C13-N192-L5-th22.5-standard-chi0.36",
};
const wrap = a => Math.atan2(Math.sin(a), Math.cos(a));
export const pole = r => r.contrast >= 0.35 && r.patches === 1 && r.components === 1;
export const tag = job => `C${job.C}-th${job.thetaDeg}`;
export const onsetFile = job => new URL(`onset-${tag(job)}.json.gz`, data);
const longFile = job => new URL(`long-${tag(job)}.json.gz`, data);
export const loadGz = url => JSON.parse(gunzipSync(readFileSync(url)));
function saveGz(url, value) {
  const temporary = new URL(url.href + ".tmp");
  writeFileSync(temporary, gzipSync(JSON.stringify(value, (_, v) => v instanceof Float32Array ? Array.from(v) : v)));
  renameSync(temporary, url);
}

// Periodic bilinear resampling from an n0 grid onto an n1 grid, rotating by alpha about the phase centroid.
export function resample(phi0, rho0, n0, n1, side, alpha) {
  const dx0 = side / n0, dx1 = side / n1;
  let cx = 0, sx = 0, cy = 0, sy = 0;
  for (let y = 0; y < n0; y++) for (let x = 0; x < n0; x++) {
    const p = phi0[y * n0 + x], ax = 2 * Math.PI * x / n0, ay = 2 * Math.PI * y / n0;
    cx += p * Math.cos(ax); sx += p * Math.sin(ax); cy += p * Math.cos(ay); sy += p * Math.sin(ay);
  }
  const centre = [Math.atan2(sx, cx) * side / (2 * Math.PI), Math.atan2(sy, cy) * side / (2 * Math.PI)];
  const delta = d => d - side * Math.round(d / side);
  const ca = Math.cos(alpha), sa = Math.sin(alpha);
  const sample = (field, u, v) => {
    const i0 = Math.floor(u), j0 = Math.floor(v), fu = u - i0, fv = v - j0;
    const i = ((i0 % n0) + n0) % n0, j = ((j0 % n0) + n0) % n0, i1 = (i + 1) % n0, j1 = (j + 1) % n0;
    return (1 - fv) * ((1 - fu) * field[j * n0 + i] + fu * field[j * n0 + i1])
      + fv * ((1 - fu) * field[j1 * n0 + i] + fu * field[j1 * n0 + i1]);
  };
  const phi = new Float32Array(n1 * n1), rho = new Float32Array(n1 * n1);
  for (let y = 0; y < n1; y++) for (let x = 0; x < n1; x++) {
    const dx = delta(x * dx1 - centre[0]), dy = delta(y * dx1 - centre[1]);
    const u = (centre[0] + ca * dx + sa * dy) / dx0, v = (centre[1] - sa * dx + ca * dy) / dx0;
    phi[y * n1 + x] = sample(phi0, u, v);
    rho[y * n1 + x] = sample(rho0, u, v);
  }
  return {phi, rho};
}

export function baselineCell(C) {
  return makeCell({C, chi: CHI, grid: GRID, side: SIDE, theta: 0, thetaDeg: 0, stencil: "standard"});
}

// The onset checkpoint as a ready-to-use cell, for the Figure 3 and Figure 4 runners.
export function startOnset(job) {
  const onset = loadGz(onsetFile(job));
  const cell = baselineCell(job.C);
  const s = onset.state;
  cell.restore({...s, phi: Float32Array.from(s.phi), rho: Float32Array.from(s.rho)});
  return {cell, state: cell.checkpoint(), before: onset.before, onset};
}

function prepare(job) {
  const started = Date.now();
  const source = loadGz(new URL(sourceLabel[job.C] + ".json.gz", sources));
  const n0 = source.job.grid;
  const alpha = wrap(job.thetaDeg * Math.PI / 180 - source.before.heading);
  const cell = baselineCell(job.C);
  cell.adopt(resample(source.state.phi, source.state.rho, n0, GRID, SIDE, alpha));
  const rows = [];
  for (let k = 0; k <= SETTLE / SAMPLE; k++) { cell.until(k * SAMPLE); rows.push(compact(cell.read())); }
  const before = cell.read();
  const state = cell.checkpoint();
  saveGz(onsetFile(job), {job, source: sourceLabel[job.C], alpha, before, state, settleRows: rows,
    seconds: (Date.now() - started) / 1000});
  const checkpoints = {};
  for (let k = 1; k <= OBSERVE / SAMPLE; k++) {
    const t = SETTLE + k * SAMPLE;
    cell.until(t);
    rows.push(compact(cell.read()));
    if (Math.abs(t - SETTLE - 120) < 1e-9 || k === OBSERVE / SAMPLE) {
      const c = cell.checkpoint();
      checkpoints[String(t - SETTLE)] = {phi: c.phi, rho: c.rho, time: c.time, area: c.area, active: c.active, pool: c.pool};
    }
  }
  const result = {job, source: sourceLabel[job.C], alpha, settle: SETTLE, observe: OBSERVE, rows, checkpoints,
    seconds: (Date.now() - started) / 1000};
  saveGz(longFile(job), result);
  const obs = rows.filter(r => r.t >= SETTLE - 1e-9);
  let h = obs[0].heading, maxTurn = 0;
  for (let i = 1; i < obs.length; i++) { h += wrap(obs[i].heading - obs[i - 1].heading); maxTurn = Math.max(maxTurn, Math.abs(h - obs[0].heading)); }
  return {tag: tag(job), seconds: result.seconds, area: before.area, onsetHeading: before.heading * 180 / Math.PI,
    totalTurn: (h - obs[0].heading) * 180 / Math.PI, maxTurn: maxTurn * 180 / Math.PI,
    poleFraction: obs.filter(pole).length / obs.length};
}

if (!isMainThread && workerData?.baseline) {
  parentPort.postMessage(prepare(workerData.job));
} else if (isMainThread && process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  mkdirSync(data, {recursive: true});
  // Usage: node baseline.mjs C,C,... thetaDeg,thetaDeg,...
  const [totals = "7,8,9,10,11,12,13", thetas = "22.5,0,45"] = process.argv.slice(2);
  const jobs = [];
  for (const thetaDeg of thetas.split(",").map(Number)) for (const C of totals.split(",").map(Number))
    jobs.push({C, thetaDeg});
  let next = 0, failed = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 7))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      if (existsSync(longFile(job))) continue;
      try {
        const summary = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: {job, baseline: true}});
          w.once("message", resolve); w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("exit " + code)); });
        });
        console.log(JSON.stringify(summary));
      } catch (error) {
        console.error(tag(job), error.message);
        failed++;
      }
    }
  }));
  if (failed) process.exitCode = 1;
}
