// Grid, box, lattice-orientation and stencil checks for the straight-crawling deformable cell.
// The integrator is the viewer's moving-cell worker. Parameters match the deformable-pulse series p11.
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { pathToFileURL } from "node:url";
import { gzipSync, gunzipSync } from "node:zlib";

const data = new URL("./data/", import.meta.url);
const viewer = readFileSync(new URL("../../../cell_motility/viewer.html", import.meta.url), "utf8");
const worker = viewer.match(/<script id="solver" type="text\/plain">([\s\S]*?)<\/script>/)[1].split("onmessage =")[0];
const settle = 36;
const longWindow = 60;
const weakWidth = 0.23;
const weakPeak = 0.02;
const wrap = a => Math.atan2(Math.sin(a), Math.cos(a));
const deg = a => a * 180 / Math.PI;
const mean = v => v.reduce((a, b) => a + b, 0) / v.length;
const span = v => Math.max(...v) - Math.min(...v);
const polar = r => r.contrast >= 0.35 && r.coherence >= 0.35 && r.patches === 1 && r.components === 1;

function swap(source, old, replacement) {
  if (source.split(old).length !== 2) throw Error("Viewer worker changed: " + old);
  return source.replace(old, replacement);
}

function makeCell(job) {
  let s = swap(worker, "const N = 128;", "const N = job.grid;");
  s = swap(s, "const SIDE = 5;", "const SIDE = job.side;");
  s = swap(s, "const BOUNDARY_BINS = 96;", "const BOUNDARY_BINS = 360;");
  s = swap(s, "const initialNoise = 0.2 * normal();", "const initialNoise = 0;");
  s = swap(s, " / Math.PI - interfaceVariance) : 1;",
    " / Math.PI - interfaceVariance) : Math.sqrt(job.C / (2.4 * Math.PI));");
  // Codex's matched seed, rotated by job.theta: a front beyond 0.15 R with a slight transverse slope.
  // At theta = 0 this reproduces the deformable-pulses initialization exactly.
  s = swap(s, "(x >= N / 2 ? 0.8 : 0) + initialNoise",
    "(((x - N / 2) * Math.cos(job.theta) + (y - N / 2) * Math.sin(job.theta)) * DX >= 0.15 * circleRadius ? " +
    "1 + 0.015 * ((y - N / 2) * Math.cos(job.theta) - (x - N / 2) * Math.sin(job.theta)) * DX : 0) + initialNoise");
  if (job.stencil === "isotropic") {
    // Isotropic 3x3 gradient for the protrusion term and 9-point conservative diffusion for active Rho.
    s = swap(s, "const corners = phi[top + left] + phi[top + right] + phi[bottom + left] + phi[bottom + right];\n" +
      "        const gx = pe - pl, gy = pd - pu;",
      "const tl = phi[top + left], tr = phi[top + right], bl = phi[bottom + left], br = phi[bottom + right];\n" +
      "        const corners = tl + tr + bl + br;\n" +
      "        const gx = (2 / 3) * (pe - pl) + (1 / 6) * (tr - tl + br - bl);\n" +
      "        const gy = (2 / 3) * (pd - pu) + (1 / 6) * (bl - tl + br - tr);");
    s = swap(s, "const flux = pe / (p + pe) * (rho[e] - r) + pl / (p + pl) * (rho[l] - r)\n" +
      "        + pu / (p + pu) * (rho[u] - r) + pd / (p + pd) * (rho[d] - r);",
      "const ctl = top + left, ctr = top + right, cbl = bottom + left, cbr = bottom + right;\n" +
      "      const qtl = phi[ctl], qtr = phi[ctr], qbl = phi[cbl], qbr = phi[cbr];\n" +
      "      const flux = (2 / 3) * (pe / (p + pe) * (rho[e] - r) + pl / (p + pl) * (rho[l] - r)\n" +
      "        + pu / (p + pu) * (rho[u] - r) + pd / (p + pd) * (rho[d] - r))\n" +
      "        + (1 / 6) * ((qtl > 0 ? qtl / (p + qtl) * (rho[ctl] - r) : 0) + (qtr > 0 ? qtr / (p + qtr) * (rho[ctr] - r) : 0)\n" +
      "        + (qbl > 0 ? qbl / (p + qbl) * (rho[cbl] - r) : 0) + (qbr > 0 ? qbr / (p + qbr) * (rho[cbr] - r) : 0));");
  } else if (job.stencil !== "standard") throw Error("Unknown stencil " + job.stencil);

  const model = new Function("job", s + `
    Object.assign(params, {total: job.C, chi: job.chi ?? 0.30, rate: 400, diffusion: 0.32, contractility: 0.38});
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
        queue[0] = i; visited[i] = 1;
        while (head < end) {
          const j = queue[head++], y = Math.floor(j / N), x = j % N;
          for (const k of [y * N + previous[x], y * N + next[x], previous[y] * N + x, next[y] * N + x]) {
            if (visited[k] || phi[k] < 0.5) continue;
            visited[k] = 1; queue[end++] = k;
          }
        }
        sizes.push(end * DX2);
      }
      const minimum = Math.max(0.06, 0.04 * Math.max(0, ...sizes));
      return sizes.filter(size => size >= minimum).length;
    }
    // Lateral extent of the phase field (phi >= 0.5) perpendicular to a heading, for the box check.
    function extent(heading) {
      const ux = Math.cos(heading), uy = Math.sin(heading);
      let lo = Infinity, hi = -Infinity, back = Infinity, front = -Infinity;
      for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
        if (phi[y * N + x] < 0.5) continue;
        const dx = periodicDelta(x * DX - centerX), dy = periodicDelta(y * DX - centerY);
        const along = dx * ux + dy * uy, across = -dx * uy + dy * ux;
        lo = Math.min(lo, across); hi = Math.max(hi, across);
        back = Math.min(back, along); front = Math.max(front, along);
      }
      return {width: hi - lo, length: front - back};
    }
    return {
      until(target) {
        while (time + 1e-10 < target && !fault) advance(Math.min(target - time, timeStepLimit()));
        if (fault) throw Error(fault + " at " + time);
      },
      dt: () => timeStepLimit(),
      adopt(state) {
        phi.set(state.phi); rho.set(state.rho);
        time = 0; area = 0; active = 0; fault = ""; previousBoundary = null;
        for (let i = 0; i < COUNT; i++) { area += phi[i] * DX2; active += phi[i] * rho[i] * DX2; }
        pool = (totalRho() - active) / area;
        if (pool < 0) throw Error("Adopted state needs more GTPase than C provides");
      },
      checkpoint: () => ({phi: phi.slice(), rho: rho.slice(), time, area, active, pool}),
      restore(state) {
        phi.set(state.phi); rho.set(state.rho);
        ({time, area, active, pool} = state);
        fault = ""; previousBoundary = null;
      },
      read() {
        const [x, y] = center();
        const boundary = sampleBoundary();
        return {t: time, area, x, y, pool, components: components(),
          profile: Array.from(boundary.concentration),
          radii: Array.from(previousBoundary.sectorArea, a => Math.sqrt(2 * a))};
      },
      extent,
      pulse(angle, width, peak, radialFraction = 1) {
        center();
        const radius = rim(angle);
        if (!Number.isFinite(radius)) throw Error("Cue ray did not reach the boundary at " + time);
        const before = active;
        const applied = depositRho(centerX + radialFraction * radius * Math.cos(angle),
          centerY + radialFraction * radius * Math.sin(angle), width, peak);
        return applied ? active - before : 0;
      },
      // Front inhibition for the push-pull protocol, as in the deformable-pulses runner.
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
    vx += weights[i] * Math.cos(a); vy += weights[i] * Math.sin(a);
    const edge = Math.hypot(radii[i] - radii[k], 2 * Math.sqrt(radii[i] * radii[k]) * Math.sin(da / 2));
    perimeter += edge;
    if (weights[i] > 0) { patchMass += weights[i]; patchArc += edge; }
    else {
      if (patchMass >= 0.08 * mass && patchArc >= 0.12) patches++;
      patchMass = patchArc = 0;
    }
    if ((weights[i] > 0) !== (weights[k] > 0))
      flanks.push(wrap(a - da + da * (midpoint - profile[k]) / (profile[i] - profile[k])));
  }
  const heading = mass ? Math.atan2(vy, vx) : null;
  const offsets = flanks.map(a => wrap(a - heading));
  return {...row, heading, contrast, perimeter, coherence: mass ? Math.hypot(vx, vy) / mass : 0, patches,
    left: heading + Math.max(...offsets.filter(a => a < 0)), right: heading + Math.min(...offsets.filter(a => a > 0))};
}

const compact = ({profile, radii, ...row}) => row;

function analyse(job, rows) {
  const side = job.side;
  const delta = (a, b) => a - b - side * Math.round((a - b) / side);
  const velocity = (a, b) => [delta(b.x, a.x) / (b.t - a.t), delta(b.y, a.y) / (b.t - a.t)];
  const step = rows[1].t - rows[0].t, lag = Math.round(1 / step);
  // Unwrap headings so slow turning accumulates rather than aliasing.
  const unwrapped = [rows[0].heading];
  for (let i = 1; i < rows.length; i++) unwrapped.push(unwrapped[i - 1] + wrap(rows[i].heading - rows[i - 1].heading));
  const motion = rows.slice(lag).map((r, i) => velocity(rows[i], r));
  const direction = [Math.atan2(motion[0][1], motion[0][0])];
  for (let i = 1; i < motion.length; i++) direction.push(direction[i - 1] + wrap(Math.atan2(motion[i][1], motion[i][0]) - direction[i - 1]));
  const speeds = motion.map(v => Math.hypot(...v));
  const t = rows.map(r => r.t), tm = mean(t), hm = mean(unwrapped);
  const slope = rows.reduce((a, r, i) => a + (t[i] - tm) * (unwrapped[i] - hm), 0) / rows.reduce((a, r, i) => a + (t[i] - tm) ** 2, 0);
  return {
    singleFraction: rows.filter(polar).length / rows.length,
    meanArea: mean(rows.map(r => r.area)), areaRange: span(rows.map(r => r.area)) / mean(rows.map(r => r.area)),
    meanSpeed: mean(speeds), speedRange: span(speeds) / mean(speeds),
    poleTurn: deg(unwrapped.at(-1) - unwrapped[0]), poleRange: deg(span(unwrapped)),
    turnRate: deg(slope), directionTurn: deg(direction.at(-1) - direction[0]), directionRange: deg(span(direction)),
    finalLatticeAngle: deg(wrap(rows.at(-1).heading)), contrast: mean(rows.map(r => r.contrast)),
    perimeter: mean(rows.map(r => r.perimeter)),
  };
}

function study(job) {
  const started = Date.now();
  const cell = makeCell(job);
  if (job.fromLabel) {
    // Continuation: start from the time-36 state of a neighboring run on the same grid.
    const source = JSON.parse(gunzipSync(readFileSync(new URL(job.fromLabel + ".json.gz", data))));
    if (source.job.grid !== job.grid || source.job.side !== job.side) throw Error("Grid mismatch");
    cell.adopt({phi: Float32Array.from(source.state.phi), rho: Float32Array.from(source.state.rho)});
  }
  const pre = [];
  for (let k = 0; k <= 24; k++) { cell.until(settle - 12 + k * 0.5); pre.push(compact(cell.read())); }
  const before = cell.read();
  const state = cell.checkpoint();
  const box = cell.extent(before.heading);
  const settleSeconds = (Date.now() - started) / 1000;
  // Long zero-noise run, sampled every 0.25; its first six units are the sham for the weak pulses.
  const long = [compact(before)];
  for (let k = 1; k <= longWindow * 4; k++) { cell.until(settle + k / 4); long.push(compact(cell.read())); }
  const weak = [];
  for (const side of [-1, 1]) {
    cell.restore(state);
    const cue = side === 1 ? before.right : before.left;
    const dose = cell.pulse(cue, weakWidth, weakPeak);
    for (const t of [1, 3, 6]) {
      cell.until(settle + t);
      const row = compact(cell.read()), sham = long[t * 4];
      const turn = side * wrap(row.heading - sham.heading);
      weak.push({side, t, dose, angle: deg(turn), gain: Math.sqrt(before.area / Math.PI) * turn / dose,
        single: polar(row)});
    }
  }
  return {job, dt: cell.dt(), seconds: (Date.now() - started) / 1000, settleSeconds, box,
    before: compact(before), pre: analyse(job, pre), long: analyse(job, long),
    late: analyse(job, long.slice(-49)), weak, rows: long,
    state: {...state, phi: Array.from(state.phi), rho: Array.from(state.rho)}};
}

const label = job => `C${job.C}-N${job.grid}-L${job.side}-th${job.thetaDeg}-${job.stencil}` +
  ((job.chi ?? 0.30) === 0.30 ? "" : `-chi${job.chi}`) + (job.fromLabel ? `-from${job.fromC}` : "");
const file = job => new URL(label(job) + ".json.gz", data);
function save(job, value) {
  const temporary = new URL(label(job) + ".tmp", data);
  writeFileSync(temporary, gzipSync(JSON.stringify(value)));
  renameSync(temporary, file(job));
}
export const load = job => JSON.parse(gunzipSync(readFileSync(file(job))));
export {label, makeCell, study, save, file, summarize, compact, analyse};

if (!isMainThread && workerData?.gridStudy) {
  const result = study(workerData.job);
  save(workerData.job, result);
  const {rows, state, ...summary} = result;
  parentPort.postMessage(summary);
} else if (isMainThread && process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  mkdirSync(data, {recursive: true});
  // Usage: node grid_study.mjs totals grids sides thetasDeg stencils   (comma-separated lists)
  const [totals, grids, sides = "5", thetas = "0", stencils = "standard", chis = "0.30"] = process.argv.slice(2);
  const list = v => v.split(",").map(x => x.trim());
  const jobs = [];
  for (const C of list(totals)) for (const grid of list(grids)) for (const side of list(sides))
    for (const thetaDeg of list(thetas)) for (const stencil of list(stencils)) for (const chi of list(chis))
      jobs.push({C: Number(C), grid: Number(grid), side: Number(side), thetaDeg: Number(thetaDeg),
        theta: Number(thetaDeg) * Math.PI / 180, stencil, chi: Number(chi)});
  // Largest grids first so the slowest jobs start early.
  jobs.sort((a, b) => b.grid - a.grid);
  let next = 0, failed = 0;
  await Promise.all(Array.from({length: Math.min(jobs.length, Number(process.env.WORKERS ?? 3))}, async () => {
    while (next < jobs.length) {
      const job = jobs[next++];
      if (existsSync(file(job))) continue;
      try {
        const summary = await new Promise((resolve, reject) => {
          const w = new Worker(new URL(import.meta.url), {workerData: {job, gridStudy: true}});
          w.once("message", resolve); w.once("error", reject);
          w.once("exit", code => { if (code) reject(Error("exit " + code)); });
        });
        console.log(label(job), JSON.stringify({seconds: summary.seconds, area: summary.long.meanArea,
          speed: summary.long.meanSpeed, turnRate: summary.long.turnRate, poleTurn: summary.long.poleTurn,
          gain3: summary.weak.filter(w => w.t === 3).map(w => w.gain)}));
      } catch (error) {
        console.error(label(job), error.message);
        failed++;
      }
    }
  }));
  if (failed) process.exitCode = 1;
}
