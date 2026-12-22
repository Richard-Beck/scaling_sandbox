// Run the fixed-circle worker from viewer.html without its browser event loop.
import { readFileSync } from "node:fs";

const html = readFileSync(new URL("../viewer.html", import.meta.url), "utf8");
const script = html.match(/<script id="solver" type="text\/plain">([\s\S]*?)<\/script>/)[1];
const worker = script.slice(0, script.indexOf("onmessage ="));

function replaceOnce(source, before, after) {
  if (source.split(before).length !== 2) throw new Error("Viewer worker changed: " + before);
  return source.replace(before, after);
}

export function makeDisk(grid = 128, dtFraction = 1, {cacheStencil = false, params = null} = {}) {
  let source = replaceOnce(worker, "const N = 128;", "const N = " + grid + ";");
  // Optional parameter overrides (e.g. {rate: 400, diffusion: 0.32}); the viewer defaults apply otherwise.
  if (params) source = replaceOnce(source, "const params = { ...initial };",
    "const params = { ...initial, ..." + JSON.stringify(params) + " };");
  // Seed the noise lattice offsets as well as its Gaussian ordinates.
  source = replaceOnce(source, "N * Math.random(), offsetY = N * Math.random()",
    "N * uniform(), offsetY = N * uniform()");
  if (cacheStencil) source = cacheFixedStencil(source);
  return build(source, dtFraction, cacheStencil);
}

// Cache the frozen phase coefficients without changing the stencil, cell order, or
// Float32 updates. This path applies only to the offline fixed-circle solver.
function cacheFixedStencil(source) {
  const first = source.indexOf("  for (let y = 0; y < N; y++) {", source.indexOf("function advance(dt)"));
  const last = source.indexOf("  // Keep separate buffers", first);
  if (first < 0 || last < first) throw new Error("Could not find the viewer advance loop");
  const original = source.slice(first, last);
  const updateStart = original.indexOf("      const q = ");
  const updateEnd = original.indexOf("\n    }", updateStart);
  if (updateStart < 0 || updateEnd < updateStart) throw new Error("Could not find the active field update");
  const update = original.slice(updateStart, updateEnd);
  return replaceOnce(source, original, `  for (let k = 0; k < frozenCount; k++) {
    const i = frozenIndex[k];
    const p = phi[i], r = rho[i], pNew = p;
    const flux = frozenEast[k] * (rho[frozenRight[k]] - r)
      + frozenWest[k] * (rho[frozenLeft[k]] - r)
      + frozenNorth[k] * (rho[frozenUp[k]] - r)
      + frozenSouth[k] * (rho[frozenDown[k]] - r);
${update}
  }

`);
}

function build(source, dtFraction, cacheStencil) {
  source = replaceOnce(source, "return true;\n}\n\nfunction interpolate",
    "return fraction * demand;\n}\n\nfunction interpolate");
  return new Function("dtFraction", "cacheStencil", source + `
    function uniform() {
      rng = (Math.imul(1664525, rng) + 1013904223) >>> 0;
      return (rng + 0.5) / 4294967296;
    }

    const nAngles = 360;
    const angles = Array.from({length: nAngles}, (_, i) => i * 2 * Math.PI / nAngles);
    const tau = 2 * Math.PI;
    let radius, rimX, rimY;
    let frozenCount, frozenIndex, frozenRight, frozenLeft, frozenUp, frozenDown;
    let frozenEast, frozenWest, frozenNorth, frozenSouth;

    function makeFixedStencil() {
      frozenCount = 0;
      frozenIndex ??= new Int32Array(COUNT);
      frozenRight ??= new Int32Array(COUNT);
      frozenLeft ??= new Int32Array(COUNT);
      frozenUp ??= new Int32Array(COUNT);
      frozenDown ??= new Int32Array(COUNT);
      frozenEast ??= new Float64Array(COUNT);
      frozenWest ??= new Float64Array(COUNT);
      frozenNorth ??= new Float64Array(COUNT);
      frozenSouth ??= new Float64Array(COUNT);
      for (let y = 0; y < N; y++) {
        const row = y * N, top = previous[y] * N, bottom = next[y] * N;
        for (let x = 0; x < N; x++) {
          const i = row + x, p = phi[i];
          // These sites remain zero in both buffers under a fixed mask.
          if (p <= 1e-10) continue;
          const k = frozenCount++;
          const right = row + next[x], left = row + previous[x], up = top + x, down = bottom + x;
          frozenIndex[k] = i;
          frozenRight[k] = right;
          frozenLeft[k] = left;
          frozenUp[k] = up;
          frozenDown[k] = down;
          frozenEast[k] = phi[right] / (p + phi[right]);
          frozenWest[k] = phi[left] / (p + phi[left]);
          frozenNorth[k] = phi[up] / (p + phi[up]);
          frozenSouth[k] = phi[down] / (p + phi[down]);
        }
      }
      // Reinitializing with a smaller disc can leave stale values in the scratch buffer.
      rhoNext.fill(0);
    }

    function initialize(requestedArea, density, angle = 0) {
      fixedCircle = true;
      fixedArea = requestedArea;
      fixedDensity = density;
      noise.enabled = false;
      reset();
      if (cacheStencil) makeFixedStencil();
      centerX = centerY = SIDE / 2;
      radius = Math.sqrt(fixedArea / Math.PI - (Math.PI * EPSILON / 6) ** 2 / 3);
      rimX = angles.map(a => centerX + radius * Math.cos(a));
      rimY = angles.map(a => centerY + radius * Math.sin(a));
      // Rotate the same initial cap to diagnose Cartesian grid pinning.
      // Start within the total inventory and let the cap settle before any tests.
      const cutoff = 0.28 * radius;
      active = 0;
      for (let y = 0; y < N; y++) {
        for (let x = 0; x < N; x++) {
          const i = y * N + x;
          const along = (x * DX - centerX) * Math.cos(angle) + (y * DX - centerY) * Math.sin(angle);
          rho[i] = phi[i] >= 1e-4 && along > cutoff ? Math.min(0.9, 1.8 * density) : 0;
          active += phi[i] * rho[i] * DX2;
        }
      }
      pool = (totalRho() - active) / area;
    }

    function until(target) {
      while (time + 1e-11 < target && !fault) {
        const event = noise.enabled ? nextNoiseTime : Infinity;
        advance(Math.min(target - time, event - time, dtFraction * timeStepLimit()));
      }
      if (fault) throw new Error(fault);
    }

    function read() {
      const profile = rimX.map((x, i) => interpolate(rho, x, rimY[i]));
      const low = Math.min(...profile), high = Math.max(...profile);
      const contrast = high - low;
      const cutoff = (low + high) / 2;
      let vx = 0, vy = 0, count = 0, nPeaks = 0, width = 0;
      for (let i = 0; i < nAngles; i++) {
        const value = profile[i];
        const weight = Math.max(0, value - cutoff);
        vx += weight * Math.cos(angles[i]);
        vy += weight * Math.sin(angles[i]);
        width += contrast > 1e-5 ? (value - low) / contrast : 0;
        count += weight;
        if (value > cutoff && profile[(i + nAngles - 1) % nAngles] <= cutoff) nPeaks++;
      }
      const heading = Math.atan2(vy, vx);
      let edge = heading;
      const toBin = a => ((Math.round(a * nAngles / tau) % nAngles) + nAngles) % nAngles;
      if (contrast > 1e-5 && nPeaks === 1) {
        // Interpolate the positive-angle crossing for sub-bin stimulus placement.
        let i = toBin(heading);
        while (profile[i] <= cutoff) i = (i + 1) % nAngles;
        let j = (i + 1) % nAngles;
        while (profile[j] > cutoff) {
          i = j;
          j = (j + 1) % nAngles;
        }
        edge = (i + (profile[i] - cutoff) / (profile[i] - profile[j])) * tau / nAngles;
      }
      // Ignore short or weak islands when identifying competing macroscopic caps.
      let majorPatches = 0;
      if (nPeaks) {
        const start = profile.findIndex(value => value <= cutoff);
        let bins = 0, mass = 0;
        for (let j = 1; j <= nAngles; j++) {
          const weight = profile[(start + j) % nAngles] - cutoff;
          if (weight > 0) {
            bins++;
            mass += weight;
          } else {
            if (bins * tau * radius / nAngles >= 0.12 && mass >= 0.08 * count) majorPatches++;
            bins = mass = 0;
          }
        }
      }
      return {
        profile, heading, edge, contrast, nPeaks, majorPatches, pool, active,
        coherence: count > 0 ? Math.hypot(vx, vy) / count : 0,
        width: width * tau * radius / nAngles,
        // Normalized activated outward boundary vectors on the frozen disk.
        vx: vx * tau / nAngles, vy: vy * tau / nAngles,
      };
    }

    function patchMetrics(cutoff, heading) {
      let patchArea = 0, interiorArea = 0, depth = 0;
      for (let y = 0; y < N; y++) {
        for (let x = 0; x < N; x++) {
          const i = y * N + x;
          if (phi[i] < 0.5 || rho[i] < cutoff) continue;
          const r = Math.hypot(x * DX - centerX, y * DX - centerY);
          patchArea += DX2;
          if (r < radius * 0.7) interiorArea += DX2;
        }
      }
      for (let r = radius; r >= 0; r -= DX / 4) {
        if (interpolate(rho, centerX + r * Math.cos(heading), centerY + r * Math.sin(heading)) < cutoff) break;
        depth = radius - r;
      }
      return {patchArea, interiorArea, depth};
    }

    function coarseField() {
      const side = 64;
      return Array.from({length: side * side}, (_, i) => {
        const x = ((i % side) + 0.5) * SIDE / side;
        const y = (Math.floor(i / side) + 0.5) * SIDE / side;
        return Math.hypot(x - centerX, y - centerY) <= radius
          ? Math.round(interpolate(rho, x, y) * 1000) / 1000 : null;
      });
    }

    return {
      initialize, until, read, coarseField, patchMetrics,
      settings: () => ({time, radius, area, total: totalRho(), grid: N, side: SIDE, epsilon: EPSILON, ...params}),
      checkpoint: () => ({rho: rho.slice(), time, pool, active}),
      restore(state) {
        rho.set(state.rho);
        ({time, pool, active} = state);
        noise.enabled = false;
      },
      pulse(angle, depth, width, strength) {
        const r = radius - depth;
        return depositRho(centerX + r * Math.cos(angle), centerY + r * Math.sin(angle), width, strength) || 0;
      },
      setNoise(strength, seed) {
        rng = seed >>> 0;
        Object.assign(noise, {enabled: strength > 0, strength});
        nextNoiseTime = time + NOISE_INTERVAL;
      },
    };
  `)(dtFraction, cacheStencil);
}
