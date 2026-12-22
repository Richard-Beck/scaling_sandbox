// Figure 3 stimuli for the common deformable crawler (tension 0.36, 256^2), started from the onset checkpoints
// written by baseline.mjs. Protocols follow ../strong-reversal/discs.mjs and ../deformable-pulses/run.mjs, with
// one change: a pole needs contrast >= 0.35, one major rim patch and one connected cell, but no coherence test.
// Small crawlers at this tension have fronts spanning most of the rim and coherence near 0.24 at contrast 0.92.
import { existsSync, mkdirSync, renameSync, writeFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { pathToFileURL } from "node:url";
import { gzipSync } from "node:zlib";
import { startOnset, pole, tag, loadGz, onsetFile, resample, baselineCell, GRID, SIDE } from "./baseline.mjs";

const data = new URL("./data/", import.meta.url);
const interval = 0.025;
const weakWidth = 0.23;
const weakPeaks = [0.01, 0.02];
const physicalSigma = 0.36 * Math.sqrt(2 / Math.PI - (Math.PI * 0.16 / 6) ** 2 / 3); // 0.28671, fixed-disc area 2
const protocols = {
  relative: {ratio: 0.36, radial: 0.64, peak: 1.25, rate: 5},
  physical: {sigma: physicalSigma, radial: 0.64, peak: 1.25, rate: 5},
  "push-pull-relative": {ratio: 0.36, radial: 0.64, peak: 1.25, rate: 5,
    inhibitor: {ratio: 0.42, radial: 0.66, peak: 1.0, rate: 4}},
  "push-pull-physical": {sigma: physicalSigma, radial: 0.64, peak: 1.25, rate: 5,
    inhibitor: {ratio: 0.42, radial: 0.66, peak: 1.0, rate: 4}},
  // Gentler variants for crawlers that lose their pole: no initial deposit, or a lower sustained rate.
  "relative-gentle": {ratio: 0.36, radial: 0.64, peak: 0, rate: 5},
  "relative-rate2": {ratio: 0.36, radial: 0.64, peak: 0.5, rate: 2},
  "physical-gentle": {sigma: physicalSigma, radial: 0.64, peak: 0, rate: 5},
};
const limit = Number(process.env.LIMIT ?? 12);
// Ascending durations: every 0.25 to 6, then coarser to the limit.
const durations = [...Array.from({length: 25}, (_, i) => i * 0.25), 7, 8, 10, 12, 16, 20].filter(d => d <= limit);
const wrap = a => Math.atan2(Math.sin(a), Math.cos(a));
const deg = a => a * 180 / Math.PI;
const mean = v => v.reduce((a, b) => a + b, 0) / v.length;
const delta = (a, b) => a - b - 5 * Math.round((a - b) / 5);
const velocity = (a, b) => [delta(b.x, a.x) / (b.t - a.t), delta(b.y, a.y) / (b.t - a.t)];
const angle = ([x, y]) => Math.atan2(y, x);
const compact = ({profile, radii, ...row}) => row;

// Rotated start for lattice-angle sampling: the onset field is rotated so the pole points at job.latticeDeg,
// then relaxes for HEAL units before the cue. Heading drift during the readout is removed by the paired sham.
const HEAL = 2;
function rotatedStart(job) {
  const onset = loadGz(onsetFile(job));
  const s = onset.state;
  const alpha = wrap(job.latticeDeg * Math.PI / 180 - onset.before.heading);
  const cell = baselineCell(job.C);
  cell.adopt(resample(s.phi, s.rho, GRID, GRID, SIDE, alpha));
  cell.until(HEAL);
  return {cell, state: cell.checkpoint(), before: cell.read(), onset};
}

function model(job) {
  const {cell, state, before, onset} = job.latticeDeg === undefined ? startOnset(job) : rotatedStart(job);
  const t0 = state.time;
  const settle = onset.settleRows.filter(r => r.t >= onset.state.time - 12 - 1e-9);
  const area = mean(settle.map(r => r.area));
  const radius = Math.sqrt(area / Math.PI);
  const advanceTo = t => cell.until(t0 + t);
  const sample = (t, full = false) => { advanceTo(t); const r = cell.read(); return full ? r : compact(r); };
  return {cell, state, before, t0, area, radius, advanceTo, sample};
}

// Coarse 128^2 snapshot of phase and active GTPase for figure panels (uint8, rho scaled to 0-2).
function snapshot(cell, t) {
  const {phi, rho} = cell.checkpoint();
  const n = Math.round(Math.sqrt(phi.length)), m = n / 2;
  const p = Buffer.alloc(m * m), r = Buffer.alloc(m * m);
  for (let y = 0; y < m; y++) for (let x = 0; x < m; x++) {
    let sp = 0, sr = 0;
    for (const [dy, dx] of [[0, 0], [0, 1], [1, 0], [1, 1]]) { const i = (2 * y + dy) * n + 2 * x + dx; sp += phi[i]; sr += rho[i] * phi[i]; }
    p[y * m + x] = Math.round(255 * Math.min(1, sp / 4));
    r[y * m + x] = Math.round(255 * Math.min(1, sr / 8));
  }
  const row = cell.read();
  return {t, n: m, phi: p.toString("base64"), rho: r.toString("base64"), x: row.x, y: row.y, heading: row.heading,
    profile: row.profile, contrast: row.contrast, pole: pole(row)};
}

function weak(job) {
  const m = model(job);
  const {cell, state, before, radius, sample} = m;
  const times = Array.from({length: 25}, (_, i) => i * 0.25);
  cell.restore(state);
  const sham = times.map(t => sample(t));
  const trials = [];
  for (const side of [-1, 1]) for (const peak of weakPeaks) {
    cell.restore(state);
    const cue = side === 1 ? before.right : before.left;
    const dose = cell.pulse(cue, weakWidth, peak, 1);
    const rows = times.map(t => sample(t));
    for (const t of [1, 3, 6]) {
      const i = t * 4, row = rows[i], control = sham[i];
      const turn = side * wrap(row.heading - control.heading);
      trials.push({t, side, peak, cue, dose, angle: deg(turn), arc: radius * turn, gain: radius * turn / dose,
        migrationAngle: side * deg(wrap(angle(velocity(rows[i - 4], row)) - angle(velocity(sham[i - 4], control)))),
        single: rows.slice(0, i + 1).every(pole) && sham.slice(0, i + 1).every(pole)});
    }
  }
  return {job, area: m.area, radius, before: compact(before), sham, trials};
}

function applyCue(cell, cue, width, protocol, radius, first = false) {
  const inhibitor = protocol.inhibitor;
  let released = 0;
  if (inhibitor) {
    const amplitude = first ? inhibitor.peak : inhibitor.rate * interval;
    released = cell.deactivate(cue + Math.PI, inhibitor.ratio * radius, amplitude, inhibitor.radial);
  }
  return [cell.pulse(cue, width, first ? protocol.peak : protocol.rate * interval, protocol.radial), released];
}

function strong(job) {
  const m = model(job);
  const {cell, state, before, radius, sample, advanceTo} = m;
  const protocol = protocols[job.protocol];
  const cue = wrap(before.heading + Math.PI);
  const width = protocol.sigma ?? protocol.ratio * radius;
  cell.restore(state);
  let [dose, released] = applyCue(cell, cue, width, protocol, radius, true);
  let steps = 0, success = null, stopReason = "limit";
  const trials = [];
  for (const duration of durations) {
    try {
      for (const target = Math.round(duration / interval); steps < target;) {
        advanceTo(++steps * interval);
        const [a, r] = applyCue(cell, cue, width, protocol, radius);
        dose += a; released += r;
      }
    } catch (error) { stopReason = error.message; break; }
    const endCue = cell.checkpoint();
    let late;
    try { late = [4.5, 5, 5.5, 6].map(t => sample(duration + t)); }
    catch (error) { trials.push({duration, dose, released, reversed: false, fault: error.message}); cell.restore(endCue); continue; }
    const poleReversed = late.slice(-2).every(r => pole(r) &&
      Math.abs(deg(wrap(r.heading - before.heading))) >= 120 && Math.abs(deg(wrap(r.heading - cue))) <= 60);
    const motion = [velocity(late[0], late[2]), velocity(late[1], late[3])];
    const reversed = poleReversed && motion.every(v => Math.hypot(...v) > 0.04 && Math.abs(deg(wrap(angle(v) - cue))) <= 60);
    const end = late.at(-1);
    trials.push({duration, dose, released, reversed, poleReversed,
      turn: Number.isFinite(end.heading) ? deg(wrap(end.heading - before.heading)) : null,
      crawlTurn: deg(wrap(angle(motion.at(-1)) - before.heading)), speed: Math.hypot(...motion.at(-1)),
      contrast: end.contrast, coherence: end.coherence, pole: pole(end), area: end.area});
    cell.restore(endCue);
    if (reversed) { success = trials.at(-1); stopReason = "success"; break; }
  }
  // Follow the shortest successful duration, or the longest tested one, to 24 units after withdrawal.
  const shown = success ?? trials.at(-1);
  cell.restore(state);
  const frames = [snapshot(cell, 0)];
  const rows = [];
  applyCue(cell, cue, width, protocol, radius, true);
  for (let j = 1; j <= Math.round(shown.duration / interval); j++) {
    advanceTo(j * interval);
    applyCue(cell, cue, width, protocol, radius);
    if (j % 10 === 0) rows.push(compact(cell.read()));
    if (j % 20 === 0) frames.push(snapshot(cell, j * interval));
  }
  for (let j = 1; j <= 96; j++) {
    const t = shown.duration + j / 4;
    rows.push(sample(t));
    if (j % 4 === 0 && (j <= 24 || j % 8 === 0)) frames.push(snapshot(cell, t));
  }
  const after = rows.filter(r => r.t - m.t0 >= shown.duration + 6 - 1e-9);
  const sustained = after.every((r, i, list) => {
    if (!pole(r) || Math.abs(deg(wrap(r.heading - cue))) > 60) return false;
    if (i < 4) return true;
    const v = velocity(list[i - 4], r);
    return Math.hypot(...v) > 0.04 && Math.abs(deg(wrap(angle(v) - cue))) <= 60;
  });
  return {job, area: m.area, radius, width, cue, protocol, durations, stopReason, trials,
    threshold: success?.duration ?? null, sustained: success ? sustained : null,
    before: compact(before), followed: shown.duration, rows, frames};
}

const outFile = job => new URL(`${job.mode}${job.protocol ? "-" + job.protocol : ""}-${tag(job)}` +
  `${job.latticeDeg === undefined ? "" : "-lat" + job.latticeDeg}.json.gz`, data);

if (!isMainThread && workerData?.pulses) {
  const job = workerData.job;
  const result = {weak, strong}[job.mode](job);
  const temporary = new URL(outFile(job).href + ".tmp");
  writeFileSync(temporary, gzipSync(JSON.stringify(result)));
  renameSync(temporary, outFile(job));
  parentPort.postMessage(job.mode === "weak"
    ? {id: outFile(job).pathname.split("/").at(-1), area: result.area,
       gain3: mean(result.trials.filter(t => t.t === 3 && t.peak === 0.02).map(t => t.gain))}
    : {id: outFile(job).pathname.split("/").at(-1), area: result.area, width: result.width,
       threshold: result.threshold, sustained: result.sustained, stop: result.stopReason});
} else if (isMainThread && process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  mkdirSync(data, {recursive: true});
  // Usage: node pulses.mjs weak|strong C,C,... thetaDeg,... [protocol,protocol,...]
  // LATTICE=a,b,... rotates the onset (from the given thetaDeg) to each lattice angle before the cue.
  const [mode, totals, thetas = "22.5", names = "relative,physical"] = process.argv.slice(2);
  const lattice = process.env.LATTICE ? process.env.LATTICE.split(",").map(Number) : [undefined];
  const jobs = [];
  for (const thetaDeg of thetas.split(",").map(Number)) for (const C of totals.split(",").map(Number))
    for (const protocol of mode === "strong" ? names.split(",") : [null]) for (const latticeDeg of lattice)
      jobs.push({mode, C, thetaDeg, ...(protocol ? {protocol} : {}), ...(latticeDeg === undefined ? {} : {latticeDeg})});
  let next = 0, failed = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 3))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      if (existsSync(outFile(job)) && !process.env.FORCE) continue;
      // Wait for the baseline runner to write the onset checkpoint.
      while (!existsSync(onsetFile(job))) await new Promise(r => setTimeout(r, 20000));
      try {
        const summary = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: {job, pulses: true}});
          w.once("message", resolve); w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("exit " + code)); });
        });
        console.log(JSON.stringify(summary));
      } catch (error) {
        console.error(JSON.stringify(job), error.message);
        failed++;
      }
    }
  }));
  if (failed) process.exitCode = 1;
}
