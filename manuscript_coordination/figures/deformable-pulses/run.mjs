// Standalone deformable-disc pulse experiments. The integration and deposit use the viewer solver.
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { pathToFileURL } from "node:url";
import { gzipSync, gunzipSync } from "node:zlib";

const data = new URL("./data/", import.meta.url);
const viewer = readFileSync(new URL("../../../cell_motility/viewer.html", import.meta.url), "utf8");
const worker = viewer.match(/<script id="solver" type="text\/plain">([\s\S]*?)<\/script>/)[1].split("onmessage =")[0];
const settle = 36;
const recovery = 6;
const interval = 0.025;
const durationStep = 0.25;
const durationMax = 20;
const weakWidth = 0.23;
const strongWidth = 0.38;
const strongPeak = 1.25;
const weakPeaks = [0.00125, 0.0025, 0.005, 0.01, 0.02, 0.04];
const wrap = a => Math.atan2(Math.sin(a), Math.cos(a));
const deg = a => a * 180 / Math.PI;
const polar = r => r.contrast >= 0.35 && r.coherence >= 0.35 && r.patches === 1 && r.components === 1;
const mean = values => values.reduce((a, b) => a + b, 0) / values.length;
const span = values => Math.max(...values) - Math.min(...values);

function makeCell(job) {
  function swap(source, old, replacement) {
    if (source.split(old).length !== 2) throw Error("Viewer worker changed: " + old);
    return source.replace(old, replacement);
  }
  let source = swap(worker, "const N = 128;", "const N = job.grid;");
  source = swap(source, "const BOUNDARY_BINS = 96;", "const BOUNDARY_BINS = 360;");
  source = swap(source, "const initialNoise = 0.2 * normal();", "const initialNoise = 0;");
  source = swap(source, " / Math.PI - interfaceVariance) : 1;",
    " / Math.PI - interfaceVariance) : job.matched ? Math.sqrt(job.C / (2.4 * Math.PI)) : 1;");
  source = swap(source, "(x >= N / 2 ? 0.8 : 0) + initialNoise",
    "(x >= N / 2 + (job.matched ? 0.15 * circleRadius / DX : 0) ? " +
    "(job.matched ? 1 : 0.8) + 0.015 * (y - N / 2) * DX : 0) + initialNoise");
  const model = new Function("job", source + `
    Object.assign(params, {total: job.C, chi: 0.30, rate: 400,
      diffusion: job.diffusion, contractility: 0.38});
    reset();

    function center() {
      let cx = 0, sx = 0, cy = 0, sy = 0;
      for (let y = 0; y < N; y++) {
        let row = 0;
        for (let x = 0; x < N; x++) {
          const p = phi[y * N + x];
          row += p; cx += p * cos[x]; sx += p * sin[x];
        }
        cy += row * cos[y]; sy += row * sin[y];
      }
      centerX = wrapPosition(Math.atan2(sx, cx) * SIDE / (2 * Math.PI));
      centerY = wrapPosition(Math.atan2(sy, cy) * SIDE / (2 * Math.PI));
      return [centerX, centerY];
    }

    function rim(angle) {
      const ux = Math.cos(angle), uy = Math.sin(angle), step = DX / 2;
      let inside = interpolate(phi, centerX, centerY);
      if (inside < 0.5) return NaN;
      for (let r = step; r <= SIDE / 2; r += step) {
        const outside = interpolate(phi, centerX + r * ux, centerY + r * uy);
        if (outside < 0.5) return r - step * (0.5 - outside) / (inside - outside);
        inside = outside;
      }
      return NaN;
    }

    const visited = new Uint8Array(COUNT), queue = new Int32Array(COUNT);
    function components() {
      visited.fill(0);
      const sizes = [];
      for (let i = 0; i < COUNT; i++) {
        if (visited[i] || phi[i] < 0.5) continue;
        let head = 0, end = 1;
        queue[0] = i;
        visited[i] = 1;
        while (head < end) {
          const j = queue[head++], y = Math.floor(j / N), x = j % N;
          for (const k of [y * N + previous[x], y * N + next[x], previous[y] * N + x, next[y] * N + x]) {
            if (visited[k] || phi[k] < 0.5) continue;
            visited[k] = 1;
            queue[end++] = k;
          }
        }
        sizes.push(end * DX2);
      }
      const minimum = Math.max(0.06, 0.04 * Math.max(0, ...sizes));
      return sizes.filter(size => size >= minimum).length;
    }

    return {
      until(target) {
        while (time + 1e-10 < target && !fault) advance(Math.min(target - time, timeStepLimit()));
        if (fault) throw Error(fault + " at " + time);
      },
      checkpoint: () => ({phi: phi.slice(), rho: rho.slice(), time, area, active, pool}),
      restore(state) {
        phi.set(state.phi); rho.set(state.rho);
        ({time, area, active, pool} = state);
        fault = "";
        previousBoundary = null;
      },
      read() {
        const [x, y] = center();
        const boundary = sampleBoundary();
        return {t: time, area, x, y, pool, components: components(),
          profile: Array.from(boundary.concentration),
          radii: Array.from(previousBoundary.sectorArea, a => Math.sqrt(2 * a))};
      },
      pulse(angle, width, peak, radialFraction = 1) {
        center();
        const radius = rim(angle);
        if (!Number.isFinite(radius)) throw Error("Cue ray did not reach the cell boundary at " + time);
        const before = active;
        const applied = depositRho(centerX + radialFraction * radius * Math.cos(angle), centerY + radialFraction * radius * Math.sin(angle), width, peak);
        return applied ? active - before : 0;
      },
      deactivate(angle, width, peak, radialFraction) {
        center();
        const radius = rim(angle);
        if (!Number.isFinite(radius)) throw Error("Deactivation ray left the cell at " + time);
        const x0 = centerX + radialFraction * radius * Math.cos(angle);
        const y0 = centerY + radialFraction * radius * Math.sin(angle);
        const cutoff = 9 * width * width, invVariance = 0.5 / (width * width);
        let released = 0;
        for (let y = 0; y < N; y++) {
          const dy = periodicDelta(y * DX - y0);
          for (let x = 0; x < N; x++) {
            const j = y * N + x;
            if (phi[j] < 0.5) continue;
            const dx = periodicDelta(x * DX - x0);
            const distance = dx * dx + dy * dy;
            if (distance > cutoff) continue;
            const before = rho[j];
            rho[j] = Math.max(0, before - peak * Math.exp(-distance * invVariance));
            released += (before - rho[j]) * phi[j] * DX2;
          }
        }
        active -= released;
        pool = (totalRho() - active) / area;
        return released;
      },
    };
  `)(job);
  return {...model, read: () => summarize(model.read())};
}

function summarize(row) {
  const {profile, radii} = row;
  if (!profile.every(Number.isFinite)) return {...row, contrast: null, heading: null, coherence: null, patches: 0};
  const n = profile.length, da = 2 * Math.PI / n;
  const low = Math.min(...profile), high = Math.max(...profile);
  const contrast = high - low, midpoint = (low + high) / 2;
  const weights = profile.map(v => Math.max(0, v - midpoint));
  const mass = weights.reduce((a, b) => a + b, 0);
  let vx = 0, vy = 0, patchMass = 0, patchArc = 0, patches = 0, perimeter = 0;
  const start = weights.indexOf(0);
  const flanks = [];
  for (let j = 1; j <= n; j++) {
    const i = (start + j) % n, k = (i + n - 1) % n;
    const a = (i + 0.5) * da;
    vx += weights[i] * Math.cos(a);
    vy += weights[i] * Math.sin(a);
    const edge = Math.hypot(radii[i] - radii[k], 2 * Math.sqrt(radii[i] * radii[k]) * Math.sin(da / 2));
    perimeter += edge;
    if (weights[i] > 0) {
      patchMass += weights[i];
      patchArc += edge;
    } else {
      if (patchMass >= 0.08 * mass && patchArc >= 0.12) patches++;
      patchMass = patchArc = 0;
    }
    if ((weights[i] > 0) !== (weights[k] > 0)) {
      flanks.push(wrap(a - da + da * (midpoint - profile[k]) / (profile[i] - profile[k])));
    }
  }
  const heading = mass ? Math.atan2(vy, vx) : null;
  const offsets = flanks.map(a => wrap(a - heading));
  return {...row, heading, contrast, perimeter, coherence: mass ? Math.hypot(vx, vy) / mass : 0,
    patches, left: heading + Math.max(...offsets.filter(a => a < 0)),
    right: heading + Math.min(...offsets.filter(a => a > 0))};
}

const compact = ({profile, radii, ...row}) => row;
const delta = (a, b) => a - b - 5 * Math.round((a - b) / 5);
const velocity = (a, b) => [delta(b.x, a.x) / (b.t - a.t), delta(b.y, a.y) / (b.t - a.t)];
const angle = ([x, y]) => Math.atan2(y, x);

function check(samples) {
  const motions = samples.slice(2).map((r, i) => velocity(samples[i], r));
  const speeds = motions.map(v => Math.hypot(...v));
  const meanSpeed = mean(speeds);
  const relativeRange = values => span(values) / mean(values);
  const poleRange = deg(span(samples.map(r => wrap(r.heading - samples.at(-1).heading))));
  const directionRange = deg(span(motions.map(v => wrap(angle(v) - angle(motions.at(-1))))));
  const alignment = Math.max(...motions.map((v, i) => Math.abs(deg(wrap(angle(v) - samples[i + 2].heading)))));
  const measures = {area: mean(samples.map(r => r.area)), meanSpeed, poleRange, directionRange, alignment,
    areaRange: relativeRange(samples.map(r => r.area)), speedRange: relativeRange(speeds),
    perimeterRange: relativeRange(samples.map(r => r.perimeter)),
    contrastRange: relativeRange(samples.map(r => r.contrast)), singleFrames: samples.filter(polar).length,
    frames: samples.length};
  const pass = measures.singleFrames === measures.frames && meanSpeed > 0.1 && poleRange < 2 &&
    directionRange < 2 && alignment < 5 && measures.areaRange < 0.02 && measures.speedRange < 0.05 &&
    measures.perimeterRange < 0.02 && measures.contrastRange < 0.05;
  return {...measures, pass};
}

function path(cell, times, includeProfile = false) {
  return times.map(t => {
    cell.until(settle + t);
    const row = cell.read();
    return includeProfile ? row : compact(row);
  });
}

function screen(job) {
  const cell = makeCell(job);
  const times = Array.from({length: 25}, (_, i) => -12 + i * 0.5);
  const samples = path(cell, times);
  const baseline = check(samples);
  return {job, baseline, samples, before: cell.read(),
    state: baseline.pass ? cell.checkpoint() : null};
}

function start(job) {
  const screened = read("screen", job);
  if (!screened.baseline.pass) throw Error("Cannot stimulate a cell that failed screening");
  const cell = makeCell(job);
  const state = screened.state;
  cell.restore({...state, phi: Float32Array.from(state.phi), rho: Float32Array.from(state.rho)});
  return {cell, state: cell.checkpoint(), before: screened.before, baseline: screened.baseline};
}

function weak(job) {
  const {cell, state, before, baseline} = start(job);
  const times = Array.from({length: 25}, (_, i) => i * 0.25);
  const sham = path(cell, times, true);
  const radius = Math.sqrt(baseline.area / Math.PI);
  const trials = [];
  const examples = [];
  for (const side of [-1, 1]) for (const peak of weakPeaks) {
    cell.restore(state);
    const cue = side === 1 ? before.right : before.left;
    if (!Number.isFinite(cue)) throw Error("Missing half-height flank");
    const dose = cell.pulse(cue, weakWidth, peak);
    const rows = path(cell, times, peak === weakPeaks.at(-1));
    if (peak === weakPeaks.at(-1)) examples.push({side, cue, rows});
    for (const t of [1, 3, 6]) {
      const i = t * 4, row = rows[i], control = sham[i];
      const turn = side * wrap(row.heading - control.heading);
      trials.push({t, side, peak, cue, dose, angle: deg(turn), arc: radius * turn,
        perimeterArc: before.perimeter / (2 * Math.PI) * turn, gain: radius * turn / dose,
        migrationAngle: side * deg(wrap(angle(velocity(rows[i - 4], row)) - angle(velocity(sham[i - 4], control)))),
        single: rows.slice(0, i + 1).every(polar) && sham.slice(0, i + 1).every(polar)});
    }
  }
  return {job, baseline, before, trials, sham, examples};
}

function sensitivity(job) {
  const {cell, state, before, baseline} = start(job);
  const times = Array.from({length: 13}, (_, i) => i * 0.25);
  const sham = path(cell, times).at(-1);
  const radius = Math.sqrt(baseline.area / Math.PI);
  const trials = Array.from({length: 24}, (_, i) => {
    cell.restore(state);
    const offsetDeg = 15 * i - 180;
    const cue = before.heading + offsetDeg * Math.PI / 180;
    const dose = cell.pulse(cue, weakWidth, 0.02);
    const rows = path(cell, times), end = rows.at(-1);
    const turn = wrap(end.heading - sham.heading);
    return {offsetDeg, dose, angle: deg(turn), arc: radius * turn,
      gain: radius * turn / dose, single: polar(sham) && rows.every(polar)};
  });
  return {job, baseline, before, trials};
}

function sustained(job) {
  const {cell, state, before, baseline} = start(job);
  const interval = 0.025, width = 0.32, duration = 4;
  const branches = [];
  for (const rate of [0, 0.07, 0.14]) {
    cell.restore(state);
    const rows = [before];
    let dose = 0;
    for (let step = 1; step <= 7 / interval; step++) {
      const t = step * interval;
      cell.until(settle + t);
      if (t <= duration) dose += cell.pulse(before.right, width, rate * interval);
      if (step % 10 === 0) rows.push(cell.read());
    }
    branches.push({rate, dose, rows});
  }
  return {job, baseline, before, duration, branches, trials: branches.slice(1).map(({rate, dose, rows}) => ({
    rate, dose, finalAngle: deg(wrap(rows.at(-1).heading - branches[0].rows.at(-1).heading)),
    single: rows.every(polar),
  }))};
}

function example(job) {
  const {cell, before, baseline} = start(job);
  const cue = wrap(before.heading + Math.PI);
  const {duration} = job;
  const followup = job.followup ?? recovery;
  const frames = [before];
  let dose = cell.pulse(cue, strongWidth, strongPeak);
  for (let step = 1; step <= Math.round((duration + followup) / interval); step++) {
    const t = step * interval;
    cell.until(settle + t);
    if (t <= duration + 1e-9) dose += cell.pulse(cue, strongWidth, 4 * strongPeak * interval);
    if (step % 10 === 0) frames.push(cell.read());
  }
  return {job, baseline, before, cue, duration, frames, trials: [{duration, dose}]};
}

function control(job) {
  const {cell, before, baseline} = start(job);
  const times = Array.from({length: (durationMax + recovery) * 4 + 1}, (_, i) => i / 4);
  const rows = path(cell, times);
  return {job, baseline, before, rows, trials: [{
    maximumTurn: Math.max(...rows.map(row => Math.abs(deg(wrap(row.heading - before.heading))))),
    steadyLate: check(rows.slice(-25)).pass,
    single: rows.every(polar),
  }]};
}

function strong(job, width = strongWidth, steps = null, requireStraightSham = true) {
  const {cell, state, before, baseline} = start(job);
  const cue = wrap(before.heading + Math.PI);
  const shamTimes = Array.from({length: (durationMax + recovery) * 4 + 1}, (_, i) => i / 4);
  const sham = path(cell, shamTimes);
  const shamGate = check(sham.slice(-25));
  const maximumShamTurn = Math.max(...sham.map(r => Math.abs(deg(wrap(r.heading - before.heading)))));
  if (!sham.every(polar) || (requireStraightSham && (!shamGate.pass || maximumShamTurn >= 2)))
    throw Error("Sham did not sustain straight crawling");
  cell.restore(state);
  let dose = cell.pulse(cue, width, strongPeak);
  let onStep = 0;
  const trials = [], pulseFrames = [before];
  const durations = steps ?? Array.from({length: durationMax / durationStep + 1}, (_, i) => i * durationStep);
  for (const duration of durations) {
    const stop = Math.round(duration / interval);
    while (onStep < stop) {
      cell.until(settle + ++onStep * interval);
      dose += cell.pulse(cue, width, 4 * strongPeak * interval);
      if (onStep % 10 === 0) pulseFrames.push(cell.read());
    }
    // Post-injection measurements are available at every quarter unit.
    if (duration === 0) pulseFrames.push(cell.read());
    const withdrawal = cell.checkpoint();
    const late = path(cell, [duration + 4.5, duration + 5, duration + 5.5, duration + 6]);
    const migration = [velocity(late[0], late[2]), velocity(late[1], late[3])];
    const eligible = late.slice(2).every(row =>
      polar(row) && Math.abs(deg(wrap(row.heading - before.heading))) >= 120 &&
      Math.abs(deg(wrap(row.heading - cue))) <= 60);
    const reversed = eligible && migration.every(v =>
      Math.hypot(...v) > 0.04 && Math.abs(deg(wrap(angle(v) - cue))) <= 60);
    trials.push({duration, dose, reversed, poleReversed: eligible,
      angle: deg(wrap(late.at(-1).heading - before.heading)),
      shamAdjustedAngle: deg(wrap(late.at(-1).heading - sham[Math.round((duration + recovery) * 4)].heading)),
      migrationAngle: deg(wrap(angle(migration.at(-1)) - before.heading)),
      final: late.at(-1)});
    cell.restore(withdrawal);
    // Ascending tests establish the shortest tested duration without assuming monotonicity.
    if ((reversed && !steps) || duration === durations.at(-1)) {
      const frames = path(cell, Array.from({length: recovery * 4}, (_, i) => duration + (i + 1) / 4), true);
      return {job, baseline, cue, before, sham, trials, width, maximumShamTurn,
        example: {duration, frames: [before, ...pulseFrames.slice(1), ...frames]}};
    }
  }
}

function spot(job) {
  return strong(job, strongWidth, [0, 17.25, 17.5, 20], false);
}

function broad(job) {
  return strong(job, 0.65, [0, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 20]);
}

const file = (mode, job) => new URL(mode + "-" + job.id + (mode === "example" ? "-" + job.duration : "") + ".json.gz", data);
const read = (mode, job) => JSON.parse(gunzipSync(readFileSync(file(mode, job))));
function save(mode, job, value) {
  const temporary = new URL(mode + "-" + job.id + ".tmp", data);
  writeFileSync(temporary, gzipSync(JSON.stringify(value, (_, v) => v instanceof Float32Array ? Array.from(v) : v)));
  renameSync(temporary, file(mode, job));
}
const makeJob = (series, C, grid = 128) => ({id: series + "-" + C + "-" + grid, series, C, grid,
  diffusion: series === "p11" ? 0.32 : 0.28, matched: series === "p11"});

export {start, polar, velocity, angle, deg, wrap, makeJob};

if (!isMainThread && workerData?.deformablePulses) {
  const {mode, job} = workerData;
  const result = {screen, weak, strong, sensitivity, example, sustained, broad, spot, control, followup: example}[mode](job);
  save(mode, job, result);
  parentPort.postMessage(mode === "screen" ? result.baseline : result.trials.at(-1));
} else if (isMainThread && process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  mkdirSync(data, {recursive: true});
  const [mode, series, totals, resolution, duration] = process.argv.slice(2);
  if (!["screen", "weak", "strong", "sensitivity", "example", "sustained", "broad", "spot", "followup", "control"].includes(mode) || !["p09", "p11"].includes(series) || !totals)
    throw Error("Usage: node run.mjs screen|weak|strong|sensitivity|example|sustained|broad|spot|followup|control p09|p11 total,total,... [grid] [example duration]");
  const jobs = totals.split(",").map(C => ({...makeJob(series, Number(C), Number(resolution ?? 128)),
    ...(["example", "followup"].includes(mode) ? {duration: Number(duration)} : {}),
    ...(mode === "followup" ? {followup: 24} : {})}));
  let next = 0;
  let failed = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 5))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      if (existsSync(file(mode, job))) continue;
      try {
        const result = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: {mode, job, deformablePulses: true}});
          w.once("message", resolve);
          w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("Worker exited " + code)); });
        });
        const {final, ...summary} = result;
        console.log(mode, job.id, JSON.stringify(summary));
      } catch (error) {
        console.error(mode, job.id, error.message);
        failed++;
      }
    }
  }));
  if (failed) process.exitCode = 1;
}
