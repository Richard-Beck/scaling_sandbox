// Copy of ../strong-reversal/discs.mjs for the fixed disc at the parameters it shares with the common deformable
// crawler: reaction rate K = 400 and diffusion 1/Pe = 0.32 (viewer defaults 500 and 0.30). Only the fixed-disc
// geometry is used. The fixed-pole-width rule targets the area-2 width at these parameters on the same grid.
import { existsSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { gzipSync, gunzipSync } from "node:zlib";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { makeDisk } from "../../../cell_motility/frozen_disk_analysis/solver.mjs";
import {start, polar, velocity, angle, deg, wrap, makeJob}
  from "../deformable-pulses/run.mjs";

const data = new URL("./data/", import.meta.url);
export const SHARED = {rate: 400, diffusion: 0.32};
const archived = JSON.parse(readFileSync(new URL("../../../cell_motility/frozen_disk_analysis/outputs/baselines.json", import.meta.url)));
const rules = ["concentration", "width", "total"];
const areaGrid = Array.from({length: 13}, (_, i) => 2 + i / 2);
function at(label, job) {
  const folder = job.mode === "replay" && label.startsWith("replay-") && process.env.REPLAY_DIR
    ? pathToFileURL(resolve(process.env.REPLAY_DIR) + "/")
    : data;
  return new URL(label + "-" + job.id + ".json.gz", folder);
}
const load = (label, job) => JSON.parse(gunzipSync(readFileSync(at(label, job))));
const fixedSingle = s => s.contrast >= 0.35 && s.coherence >= 0.35 && s.majorPatches === 1;
const recovery = 6;
const interval = 0.025;
const quarter = 0.25;
const fractions = [0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12];
const weakPeaks = [0.0025, 0.005, 0.01, 0.02, 0.04];
// Match the frozen-disc solver's diffuse-interface radius at the reference area.
const referenceDiscRadius = Math.sqrt(2 / Math.PI - (Math.PI * 0.16 / 6) ** 2 / 3);
const protocols = [
  {name: "broad-rim", ratio: 0.43, radial: 1, peak: 1.25, rate: 5},
  {name: "interior", ratio: 0.36, radial: 0.64, peak: 1.25, rate: 5},
  {name: "interior-physical", sigma: 0.36 * referenceDiscRadius, radial: 0.64, peak: 1.25, rate: 5},
  {name: "interior-physical-rate16", sigma: 0.36 * referenceDiscRadius, radial: 0.64, peak: 1.25, rate: 16},
  {name: "interior-physical-rate30", sigma: 0.36 * referenceDiscRadius, radial: 0.64, peak: 1.25, rate: 30},
  {name: "interior-physical-rate60", sigma: 0.36 * referenceDiscRadius, radial: 0.64, peak: 1.25, rate: 60},
  {name: "interior-relative-rate30", ratio: 0.36, radial: 0.64, peak: 1.25, rate: 30},
  {name: "interior-relative-rate60", ratio: 0.36, radial: 0.64, peak: 1.25, rate: 60},
  {name: "wide-interior", ratio: 0.53, radial: 0.62, peak: 1.25, rate: 5},
  {name: "strong-interior", ratio: 0.36, radial: 0.64, peak: 3, rate: 16},
  {name: "strong-rim", ratio: 0.46, radial: 0.86, peak: 3, rate: 16},
  {name: "narrow-interior", ratio: 0.28, radial: 0.72, peak: 2, rate: 10},
  {name: "wide-rim", ratio: 0.59, radial: 1, peak: 1.25, rate: 5},
  {name: "half", ratio: 0.69, radial: 0.50, peak: 4, rate: 25},
  {name: "absolute-mid", sigma: 0.49, radial: 1, peak: 1.25, rate: 5},
  {name: "absolute-wide", sigma: 0.65, radial: 1, peak: 1.25, rate: 5},
  {name: "push-pull", ratio: 0.36, radial: 0.64, peak: 1.25, rate: 5,
    inhibitor: {ratio: 0.42, radial: 0.66, peak: 1.0, rate: 4}},
  {name: "push-pull-physical", sigma: 0.36 * referenceDiscRadius, radial: 0.64, peak: 1.25, rate: 5,
    inhibitor: {ratio: 0.42, radial: 0.66, peak: 1.0, rate: 4}},
];

function filename(job) {
  return job.geometry === "fixed" ? job.rule + "-" + job.area + "-" + job.grid
    : job.series + "-" + job.C + "-" + job.grid;
}

function buildFixed(job) {
  const cell = makeDisk(job.grid, 1, {cacheStencil: true, params: SHARED});
  const rotation = 0.23;
  const onset = 9;
  // Reference width: area 2 at density 2.45 with the shared parameters on this grid.
  cell.initialize(2, 2.45, rotation);
  cell.until(onset);
  const target = cell.read().width;
  const preset = archived.find(r => r.A === job.area && r.scaling === "fixed rim width");
  let density = {concentration: 2.45, total: 4.9 / job.area,
    width: preset?.density ?? 2.45 - 0.244 * (1 - Math.sqrt(2 / job.area)) / 0.5}[job.rule];
  function settle() {
    cell.initialize(job.area, density, rotation);
    cell.until(onset);
    return cell.read();
  }
  let before = settle();
  if (job.rule === "width" && job.area !== 2) {
    let previous;
    for (let i = 0; i < 8 && Math.abs(before.width - target) > 0.001; i++) {
      let slope = previous ? (before.width - previous.width) / (density - previous.density) : 2.2 * job.area;
      if (!(slope > 1)) slope = 2.2 * job.area;
      previous = {density, width: before.width};
      density -= Math.max(-0.1, Math.min(0.1, (before.width - target) / slope));
      before = settle();
    }
    if (Math.abs(before.width - target) > 0.004) throw Error("Width calibration failed");
  }
  const {radius, area} = cell.settings();
  const state = cell.checkpoint();
  const read = () => cell.read();
  const advanceTo = t => cell.until(onset + t);
  const sample = t => { advanceTo(t); return read(); };
  const pulse = (cue, width, peak, radial) => cell.pulse(cue, (1 - radial) * radius, width, peak);
  const {profile, ...initial} = before;
  const sham = sample(6);
  cell.restore(state);
  const eligibility = fixedSingle(before) && fixedSingle(sham);
  initial.shamTurn = deg(wrap(sham.heading - before.heading));
  return {cell, state, before, sample, advanceTo, pulse, area, radius, initial,
    density, eligible: eligibility, single: fixedSingle};
}

function buildMoving(job) {
  const {cell, state, before, baseline} = start(makeJob(job.series, job.C, job.grid));
  const advanceTo = t => cell.until(36 + t);
  const sample = t => { advanceTo(t); return cell.read(); };
  const radius = Math.sqrt(baseline.area / Math.PI);
  const {profile, radii, ...initial} = before;
  return {cell, state, before, sample, advanceTo, pulse: cell.pulse, deactivate: cell.deactivate, area: baseline.area, radius,
    initial, baseline, density: job.C / baseline.area, eligible: true, single: polar};
}

function weak(model, job) {
  const {cell, state, before, sample, pulse, radius, single} = model;
  const times = [1, 3, 6];
  cell.restore(state);
  const sham = times.map(sample);
  const sides = job.geometry === "moving" ? [[-1, before.left], [1, before.right]] : [[1, before.edge]];
  return sides.flatMap(([side, cue]) => weakPeaks.flatMap(peak => {
    cell.restore(state);
    const dose = pulse(cue, 0.23, peak, 1);
    return times.map((t, i) => {
      const r = sample(t), turn = side * wrap(r.heading - sham[i].heading);
      return {side, peak, dose, t, turn: deg(turn), arc: turn * radius, gain: turn * radius / dose,
        single: single(r) && single(sham[i])};
    });
  }));
}

function applyCue(model, cue, width, protocol, first = false) {
  const strength = first ? protocol.peak : protocol.rate * interval;
  const inhibitor = protocol.inhibitor;
  let released = 0;
  if (inhibitor) {
    const amplitude = first ? inhibitor.peak : inhibitor.rate * interval;
    released = model.deactivate(cue + Math.PI, inhibitor.ratio * model.radius, amplitude, inhibitor.radial);
  }
  return [model.pulse(cue, width, strength, protocol.radial), released];
}

function sweep(model, job, protocol, durations, {stopOnSuccess = true, saveExample = false} = {}) {
  const {cell, state, before, sample, advanceTo, radius, single} = model;
  const cue = wrap(before.heading + Math.PI);
  const width = protocol.sigma ?? protocol.ratio * radius;
  cell.restore(state);
  let [dose, released] = applyCue(model, cue, width, protocol, true);
  let steps = 0;
  const trials = [], frames = [{t: 0, profile: before.profile}];
  let stopReason = "limit";
  for (const duration of durations) {
    const target = Math.round(duration / interval);
    try {
      for (; steps < target;) {
        const t = ++steps * interval;
        advanceTo(t);
        const [added, removed] = applyCue(model, cue, width, protocol);
        dose += added;
        released += removed;
        if (saveExample && steps % 10 === 0) frames.push({t, profile: sample(t).profile});
      }
    } catch (error) {
      stopReason = error.message;
      break;
    }
    const endCue = cell.checkpoint();
    const lateTimes = job.geometry === "moving" ? [4.5, 5, 5.5, 6] : [5.5, 6];
    let late;
    try {
      late = lateTimes.map(t => sample(duration + t));
    } catch (error) {
      trials.push({duration, width, dose, released, reversed: false, fault: error.message});
      cell.restore(endCue);
      continue;
    }
    const poleReversed = late.slice(-2).every(row => single(row) &&
      Math.abs(deg(wrap(row.heading - before.heading))) >= 120 && Math.abs(deg(wrap(row.heading - cue))) <= 60);
    const end = late.at(-1);
    const motion = job.geometry === "moving" ? [velocity(late[0], late[2]), velocity(late[1], late[3])] : [];
    const reversed = poleReversed && motion.every(v => Math.hypot(...v) > 0.04 &&
      Math.abs(deg(wrap(angle(v) - cue))) <= 60);
    const turn = Number.isFinite(end.heading) ? deg(wrap(end.heading - before.heading)) : null;
    trials.push({duration, width, dose, released, reversed, poleReversed, turn,
      crawlTurn: motion.length ? deg(wrap(angle(motion.at(-1)) - before.heading)) : null,
      contrast: end.contrast, coherence: end.coherence, single: single(end)});
    cell.restore(endCue);
    if (reversed && stopOnSuccess) {
      stopReason = "success";
      if (saveExample) {
        for (let j = 1; j <= recovery / quarter; j++) {
          const t = duration + j * quarter, r = sample(t);
          frames.push({t, profile: r.profile});
        }
      }
      break;
    }
  }
  return {protocol, width, stopReason, trials, ...(saveExample ? {frames} : {})};
}

function verify(model, job) {
  const protocol = protocols.find(p => p.name === job.protocols[0]);
  const prior = load("strong-" + protocol.name, job);
  const result = prior.sweeps?.[0].trials.find(t => t.reversed);
  if (!result) return null;
  const {cell, state, before, sample, advanceTo, radius, single} = model;
  const cue = wrap(before.heading + Math.PI);
  const width = protocol.sigma ?? protocol.ratio * radius;
  cell.restore(state);
  applyCue(model, cue, width, protocol, true);
  for (let j = 1; j <= Math.round(result.duration / interval); j++) {
    advanceTo(j * interval);
    applyCue(model, cue, width, protocol);
  }
  const frames = [];
  const rows = [];
  for (let j = 1; j <= 48; j++) {
    const t = j / 2;
    const sampleRow = sample(result.duration + t);
    const heading = sampleRow.heading;
    const record = {t, turn: Number.isFinite(heading) ? deg(wrap(heading - before.heading)) : null,
      cueError: Number.isFinite(heading) ? deg(wrap(heading - cue)) : null,
      contrast: sampleRow.contrast, single: single(sampleRow)};
    if (job.geometry === "moving" && j > 2) {
      const direction = velocity(rows[j - 3], sampleRow);
      record.speed = Math.hypot(...direction);
      record.crawlCueError = deg(wrap(angle(direction) - cue));
    }
    rows.push(sampleRow);
    frames.push(record);
  }
  const sustained = frames.filter(r => r.t >= 6).every(r => r.single && Math.abs(r.cueError) <= 60 &&
    (job.geometry === "fixed" || (r.speed > 0.04 && Math.abs(r.crawlCueError) <= 60)));
  return {duration: result.duration, sustained, frames};
}

function replay(model, job) {
  const protocol = protocols.find(p => p.name === job.protocols[0]);
  const prior = load("strong-" + protocol.name, job);
  const success = prior.sweeps[0].trials.find(t => t.reversed);
  if (!success) throw Error("The condition has no previously verified reversal");
  const {cell, state, before, advanceTo, radius, single} = model;
  const cue = wrap(before.heading + Math.PI);
  const width = protocol.sigma ?? protocol.ratio * radius;
  const duration = success.duration;
  const frameStep = 0.125;
  const recovery = job.limit;
  const concentrationMax = 1.5;
  const frames = [];
  function capture(t) {
    const rho = cell.checkpoint().rho;
    const pixels = Buffer.alloc(rho.length);
    for (let i = 0; i < rho.length; i++) pixels[i] = Math.round(255 * Math.min(1, rho[i] / concentrationMax));
    const row = cell.read();
    return {t, pixels: pixels.toString("base64"), single: single(row), turn: wrap(row.heading - before.heading)};
  }
  cell.restore(state);
  const initialFrame = capture(0);
  applyCue(model, cue, width, protocol, true);
  frames.push(capture(0));
  const lastInjection = Math.round(duration / interval);
  const stepsPerFrame = Math.round(frameStep / interval);
  for (let step = 1; step <= lastInjection; step++) {
    const t = step * interval;
    advanceTo(t);
    applyCue(model, cue, width, protocol);
    if (step % stepsPerFrame === 0) frames.push(capture(t));
  }
  for (let frame = 1; frame <= Math.round(recovery / frameStep); frame++) {
    const t = duration + frame * frameStep;
    advanceTo(t);
    frames.push(capture(t));
  }
  if (!frames.filter(f => f.t >= duration + 6).every(
    f => f.single && Math.abs(deg(f.turn)) >= 120
  )) throw Error("Replay did not sustain the archived reversal through the requested readout");
  return {initialFrame, frames, concentrationMax, duration, width, frameStep, recovery,
    side: cell.settings().side, heading: before.heading, cueRadius: protocol.radial * radius};
}

function run(job) {
  const model = job.geometry === "fixed" ? buildFixed(job) : buildMoving(job);
  const {area, radius, eligible, baseline, initial, density} = model;
  const result = {job, area, radius, eligible, baseline, initial, density};
  if (!eligible) return result;
  if (job.mode === "replay") return {...result, replay: replay(model, job)};
  if (job.mode === "verify") return {...result, verification: verify(model, job)};
  if (job.mode === "weak") return {...result, weak: weak(model, job)};
  if (job.mode === "pilot" || job.mode === "late-probe") {
    const durations = job.mode === "late-probe" ? [20, 24, 32, 40, 60] : fractions;
    return {...result, sweeps: job.protocols.map(name =>
      sweep(model, job, protocols.find(p => p.name === name), durations))};
  }
  if (job.mode === "strong") {
    const protocol = protocols.find(p => p.name === job.protocols[0]);
    const durations = Array.from({length: 1 + Math.round(job.limit / quarter)}, (_, i) => i * quarter);
    return {...result, sweeps: [sweep(model, job, protocol, durations, {saveExample: true})]};
  }
  throw Error("Invalid mode");
}

function parseJobs() {
  const [mode, geometry, selector, list, names, gridText, limitText] = process.argv.slice(2);
  const grid = Number(gridText ?? (geometry === "moving" ? 192 : 128));
  if (!["pilot", "strong", "weak", "verify", "replay", "late-probe"].includes(mode) || !["fixed", "moving"].includes(geometry)) {
    throw Error("Usage: node discs.mjs pilot|strong|weak|verify|replay|late-probe fixed|moving rule|series sizes protocol grid limit");
  }
  if (mode === "replay" && geometry !== "fixed") throw Error("Replay fields are implemented for fixed discs");
  const sizes = list === "all" && geometry === "fixed" ? areaGrid : list.split(",").map(Number);
  const tags = selector === "all" && geometry === "fixed" ? rules : selector.split(",");
  if (!sizes.every(size => Number.isFinite(size) && size > 0) || !Number.isInteger(grid) || grid < 32)
    throw Error("Specify a valid size list and grid");
  const picks = names === "all" ? protocols.map(p => p.name) : names.split(",");
  if (mode !== "weak" && !picks.every(name => protocols.some(p => p.name === name))) throw Error("Unknown protocol");
  return tags.flatMap(tag => sizes.map(size => {
    const job = {mode, geometry, grid, protocols: picks, limit: Number(limitText ?? 12),
      ...(geometry === "fixed" ? {area: size, rule: tag} : {C: size, series: tag})};
    job.id = filename(job);
    return job;
  }));
}

if (!isMainThread) {
  const job = workerData;
  const result = run(job);
  const label = job.mode + (job.mode === "weak" ? "" : "-" + job.protocols.join("_"));
  const destination = at(label, job);
  const temp = new URL(destination.href + ".tmp");
  writeFileSync(temp, gzipSync(JSON.stringify(result)));
  renameSync(temp, destination);
  parentPort.postMessage({id: job.id, area: result.area, eligible: result.eligible, sustained: result.verification?.sustained,
    replayFrames: result.replay?.frames.length,
    first: result.sweeps?.map(s => [s.protocol.name, s.trials.find(t => t.reversed)?.duration ?? null, s.stopReason])});
} else {
  const jobs = parseJobs();
  let next = 0, errors = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 6))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      const label = job.mode + (job.mode === "weak" ? "" : "-" + job.protocols.join("_"));
      if (existsSync(at(label, job)) && !process.env.FORCE) continue;
      try {
        const result = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: job});
          w.once("message", resolve);
          w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("Worker exited " + code)); });
        });
        console.log(JSON.stringify(result));
      } catch (error) {
        console.error(job.id, error.message);
        errors++;
      }
    }
  }));
  if (errors) process.exitCode = 1;
}
