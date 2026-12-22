// Short CPU example. No input data beyond the bundled C=9 checkpoint.
import assert from "node:assert/strict";
import { makeDisk } from "../cell_motility/frozen_disk_analysis/solver.mjs";
import { startOnset } from "../manuscript_coordination/figures/deformable-baseline/baseline.mjs";

const disk = makeDisk(128, 1, {cacheStencil: true, params: {rate: 400, diffusion: 0.32}});
disk.initialize(2, 2.45);
disk.until(0.1);
assert.ok(Math.abs(disk.settings().area - 2) < 1e-4);
assert.ok(disk.read().contrast > 0.35);
console.log("Fixed disk contrast", disk.read().contrast);

const {cell, state, before} = startOnset({C: 9, thetaDeg: 22.5});
cell.until(state.time + 0.1);
const after = cell.read();
const distance = Math.hypot(after.x - before.x, after.y - before.y);
assert.ok(distance > 0 && distance < 0.1 && after.contrast > 0.35);
console.log("Crawler displacement over 0.1 model time units", distance);
