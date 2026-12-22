// Figure 4, version 3: the common deformable crawler of Figures 2-4 under seeded noise.
//
// Copy of crawler_noise.mjs (version 2) with the common baseline: tension 0.36, K 400, 1/Pe 0.32,
// rho* 0.38, 256^2 grid. Each run restores the onset checkpoint written by ../deformable-baseline/baseline.mjs
// (pole at 22.5 degrees to the lattice), switches on the viewer's 12 x 12 noise lattice with a seeded
// generator and follows the cell. Strength 0 runs one deterministic continuation per size.
//
// Usage: node crawler_noise_v3.mjs <totals> <strengths> <seeds> <horizon> [thetaDeg]
//   e.g. node crawler_noise_v3.mjs 7,9,11,13 0,0.09,0.3,0.6 10 120
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { availableParallelism } from "node:os";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { gunzipSync, gzipSync } from "node:zlib";

const viewer = new URL("../../../cell_motility/viewer.html", import.meta.url);
const onsets = new URL("../deformable-baseline/data/", import.meta.url);
// OUT selects another output folder, e.g. OUT=sims_v2_long/ for the long noiseless continuations.
const out = new URL(process.env.OUT ?? "./sims_v3/", import.meta.url);
const BINS = 180;
const SAMPLE = 0.1;

function replaceOnce(source, before, after) {
  if (source.split(before).length !== 2) throw new Error("Viewer worker changed: " + before);
  return source.replace(before, after);
}

function makeCell(job) {
  const html = readFileSync(viewer, "utf8");
  let source = html.match(/<script id="solver" type="text\/plain">([\s\S]*?)<\/script>/)[1].split("onmessage =")[0];
  // Same substitutions as deformable-pulses/run.mjs, plus a seeded noise-lattice offset.
  source = replaceOnce(source, "const N = 128;", "const N = job.grid;");
  source = replaceOnce(source, "const initialNoise = 0.2 * normal();", "const initialNoise = 0;");
  source = replaceOnce(source, " / Math.PI - interfaceVariance) : 1;",
    " / Math.PI - interfaceVariance) : Math.sqrt(job.C / (2.4 * Math.PI));");
  source = replaceOnce(source, "(x >= N / 2 ? 0.8 : 0) + initialNoise",
    "(x >= N / 2 + 0.15 * circleRadius / DX ? 1 + 0.015 * (y - N / 2) * DX : 0) + initialNoise");
  source = replaceOnce(source, "N * Math.random(), offsetY = N * Math.random()",
    "N * uniform(), offsetY = N * uniform()");
  return new Function("job", source + `
    function uniform() {
      rng = (Math.imul(1664525, rng) + 1013904223) >>> 0;
      return (rng + 0.5) / 4294967296;
    }
    Object.assign(params, {total: job.C, chi: 0.36, rate: 400, diffusion: 0.32, contractility: 0.38});
    reset();

    function centroid() {
      let cx = 0, sx = 0, cy = 0, sy = 0;
      for (let y = 0; y < N; y++) {
        let row = 0;
        for (let x = 0; x < N; x++) {
          const p = phi[y * N + x];
          row += p; cx += p * cos[x]; sx += p * sin[x];
        }
        cy += row * cos[y]; sy += row * sin[y];
      }
      return [wrapPosition(Math.atan2(sx, cx) * SIDE / (2 * Math.PI)),
              wrapPosition(Math.atan2(sy, cy) * SIDE / (2 * Math.PI))];
    }

    function boundary(cx, cy) {
      const profile = new Array(${BINS}).fill(NaN), radii = new Array(${BINS}).fill(NaN);
      const step = DX / 2;
      if (interpolate(phi, cx, cy) < 0.5) return {profile, radii};
      for (let b = 0; b < ${BINS}; b++) {
        const a = 2 * Math.PI * b / ${BINS}, ux = Math.cos(a), uy = Math.sin(a);
        let inside = interpolate(phi, cx, cy);
        for (let r = step; r <= SIDE / 2; r += step) {
          const outside = interpolate(phi, cx + r * ux, cy + r * uy);
          if (outside < 0.5) {
            const edge = r - step * (0.5 - outside) / (inside - outside);
            profile[b] = interpolate(rho, cx + edge * ux, cy + edge * uy);
            radii[b] = edge;
            break;
          }
          inside = outside;
        }
      }
      return {profile, radii};
    }

    // Major structural components, as in deformable-pulses/run.mjs and the migration study.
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

    function until(target) {
      while (time + 1e-10 < target && !fault) {
        const event = noise.enabled ? nextNoiseTime : Infinity;
        advance(Math.min(target - time, event - time, timeStepLimit()));
      }
      if (fault) throw new Error(fault + " at t=" + time);
    }

    return {
      until, centroid, boundary, components,
      state: () => ({time, area, pool}),
      restore(state) {
        phi.set(state.phi); rho.set(state.rho);
        ({time, area, active, pool} = state);
        fault = "";
      },
      setNoise(strength, seed) {
        rng = seed >>> 0;
        Object.assign(noise, {enabled: strength > 0, strength, scale: 12});
        nextNoiseTime = time + NOISE_INTERVAL;
      },
    };
  `)(job);
}

// Boundary readout identical to figure-4/deform.mjs (version 1).
function readout(profile, radii) {
  const n = profile.length;
  if (!profile.every(Number.isFinite))
    return {heading: null, contrast: null, coherence: 0, width: null, perimeter: null, nPeaks: 0, majorPatches: 0};
  const low = Math.min(...profile), high = Math.max(...profile);
  const contrast = high - low, cutoff = (low + high) / 2;
  let vx = 0, vy = 0, count = 0, width = 0, perimeter = 0, nPeaks = 0;
  for (let i = 0; i < n; i++) {
    const a = 2 * Math.PI * i / n, w = Math.max(0, profile[i] - cutoff);
    const ds = radii[i] * 2 * Math.PI / n;
    vx += w * Math.cos(a); vy += w * Math.sin(a); count += w;
    width += contrast > 1e-5 ? (profile[i] - low) / contrast * ds : 0;
    perimeter += ds;
    if (profile[i] > cutoff && profile[(i + n - 1) % n] <= cutoff) nPeaks++;
  }
  let majorPatches = 0;
  if (nPeaks) {
    const start = profile.findIndex(v => v <= cutoff);
    let mass = 0, arc = 0;
    for (let j = 1; j <= n; j++) {
      const k = (start + j) % n, w = profile[k] - cutoff;
      if (w > 0) { mass += w; arc += radii[k] * 2 * Math.PI / n; }
      else {
        if (arc >= 0.12 && mass >= 0.08 * count) majorPatches++;
        mass = arc = 0;
      }
    }
  }
  return {heading: Math.atan2(vy, vx), contrast, coherence: count ? Math.hypot(vx, vy) / count : 0,
          width, perimeter, nPeaks, majorPatches};
}

function run(task) {
  const onset = JSON.parse(gunzipSync(readFileSync(new URL(`onset-C${task.C}-th${task.thetaDeg}.json.gz`, onsets))));
  const cell = makeCell(task);
  const s = onset.state;
  if (Math.round(Math.sqrt(s.phi.length)) !== task.grid) throw new Error("Onset grid mismatch: " + task.id);
  cell.restore({...s, phi: Float32Array.from(s.phi), rho: Float32Array.from(s.rho)});
  const ONSET = s.time;
  let [px, py] = cell.centroid();
  let ux = px, uy = py;
  const d = v => v - 5 * Math.round(v / 5);
  const samples = [];
  const record = (t, keepProfile) => {
    const [x, y] = cell.centroid();
    ux += d(x - px); uy += d(y - py); px = x; py = y;
    const {profile, radii} = cell.boundary(x, y);
    const r = readout(profile, radii);
    const st = cell.state();
    samples.push({t, x: ux, y: uy, area: st.area, pool: st.pool, components: cell.components(), ...r,
                  profile: keepProfile ? profile.map(v => Math.round(v * 1000) / 1000) : undefined});
  };
  record(0, task.keepProfiles);
  cell.setNoise(task.strength, task.seed);
  for (let i = 0; i < Math.round(task.horizon / SAMPLE); i++) {
    const t = (i + 0.5) * SAMPLE;          // halfway between noise kicks, as in version 1
    cell.until(ONSET + t);
    record(t, task.keepProfiles);
  }
  return {...task, onsetArea: onset.before.area, onsetHeading: onset.before.heading, onsetTime: ONSET, samples};
}

if (!isMainThread) {
  try { parentPort.postMessage(run(workerData)); }
  catch (error) { parentPort.postMessage({error: String(error.stack), ...workerData}); }
} else {
  mkdirSync(out, {recursive: true});
  const totals = process.argv[2].split(",").map(Number);
  const strengths = process.argv[3].split(",").map(Number);
  const seeds = Number(process.argv[4]);
  const horizon = Number(process.argv[5]);
  const thetaDeg = Number(process.argv[6] ?? 22.5);
  const grid = 256;
  const tasks = [];
  for (const C of totals) for (const strength of strengths) {
    for (let r = 0; r < (strength > 0 ? seeds : 1); r++) {
      // Same seeds as version 1 and the migration-scaling study (replicates 0-7 match its manifest).
      const seed = (0x906aa3f ^ Math.imul(r + 1, 2654435761)) >>> 0;
      tasks.push({C, grid, thetaDeg, strength, replicate: r, seed, horizon, keepProfiles: r === 0,
                  id: `crawler-v3-${C}-th${thetaDeg}-${strength}-${r}`});
    }
  }
  const file = id => new URL(id + ".json.gz", out);
  // ONLY=<id>[,<id>...] runs just those tasks (one Slurm array task per run on the HPC).
  const only = process.env.ONLY ? new Set(process.env.ONLY.split(",")) : null;
  const todo = tasks.filter(t => !existsSync(file(t.id)) && (!only || only.has(t.id)));
  const workers = Number(process.env.WORKERS ?? Math.max(1, availableParallelism() - 1));
  let next = 0, failed = 0;
  await Promise.all(Array.from({length: Math.min(workers, todo.length)}, async () => {
    while (next < todo.length) {
      const task = todo[next++];
      const begin = Date.now();
      const result = await new Promise((resolve, reject) => {
        const w = new Worker(new URL(import.meta.url), {workerData: task});
        w.once("message", resolve); w.once("error", reject);
      });
      if (result.error) { console.log("FAILED", task.id, result.error.split("\n")[0]); failed++; continue; }
      const tmp = new URL(task.id + ".tmp", out);
      writeFileSync(tmp, gzipSync(JSON.stringify(result)));
      renameSync(tmp, file(task.id));
      console.log(task.id, ((Date.now() - begin) / 1000).toFixed(0) + "s");
    }
  }));
  if (failed) process.exitCode = 1;
}
