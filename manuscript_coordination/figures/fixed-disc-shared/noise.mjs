// Figure 4 fixed-disc noise ensemble at the shared parameters (K = 400, 1/Pe = 0.32).
// Same protocol and seeds as the archived ensemble that Figure 4 versions 1-2 use
// (cell_motility/frozen_disk_analysis/run.mjs noise: 128^2, rotation 0.23, burn-in 6, horizon 40,
// fixed concentration 2.45, frames from replicate 0 every 0.4).
// Usage: node noise.mjs <areas> <strengths> <replicates> <horizon>
import { existsSync, mkdirSync, renameSync, writeFileSync } from "node:fs";
import { isMainThread, parentPort, Worker, workerData } from "node:worker_threads";
import { gzipSync } from "node:zlib";
import { makeDisk } from "../../../cell_motility/frozen_disk_analysis/solver.mjs";

const SHARED = {rate: 400, diffusion: 0.32};
const out = new URL("./noise/", import.meta.url);
const burnIn = 6, noiseDt = 0.1, density = 2.45, angle = 0.23;
const state = s => s.contrast < 0.35 ? "lost" : (s.coherence < 0.35 || s.majorPatches > 1) ? "competing" : "single";
const plain = ({profile, ...record}) => record;

function run(task) {
  const disk = makeDisk(128, 1, {params: SHARED});
  disk.initialize(task.A, density, angle);
  disk.until(burnIn);
  disk.setNoise(task.strength, task.seed);
  const samples = [], frames = [];
  for (let i = 0; i < Math.round(task.horizon / noiseDt); i++) {
    const t = (i + 0.5) * noiseDt;
    disk.until(burnIn + t);
    const s = disk.read();
    samples.push({...plain(s), t, state: state(s)});
    if (task.replicate === 0 && i % 4 === 0) frames.push({t, profile: s.profile, field: disk.coarseField()});
  }
  return {...task, settings: disk.settings(), samples, frames};
}

if (!isMainThread) {
  parentPort.postMessage(run(workerData));
} else {
  mkdirSync(out, {recursive: true});
  const areas = (process.argv[2] ?? "2,4").split(",").map(Number);
  const strengths = (process.argv[3] ?? "0.09,0.3,0.6").split(",").map(Number);
  const replicates = Number(process.argv[4] ?? 16), horizon = Number(process.argv[5] ?? 40);
  const tasks = [];
  for (const A of areas) for (const strength of strengths) for (let replicate = 0; replicate < replicates; replicate++) {
    const seed = (0x906aa3f ^ Math.imul(replicate + 1, 2654435761)) >>> 0;
    tasks.push({A, scaling: "fixed concentration", density, strength, replicate, seed, horizon, experiment: "noise",
      id: `noise-concentration-${A}-${strength}-${replicate}`});
  }
  const file = id => new URL(id + ".json.gz", out);
  const todo = tasks.filter(t => !existsSync(file(t.id)));
  let next = 0;
  await Promise.all(Array.from({length: Math.min(todo.length, Number(process.env.WORKERS ?? 2))}, async () => {
    while (next < todo.length) {
      const task = todo[next++];
      const result = await new Promise((resolve, reject) => {
        const w = new Worker(new URL(import.meta.url), {workerData: task});
        w.once("message", resolve); w.once("error", reject);
      });
      const tmp = new URL(task.id + ".tmp", out);
      writeFileSync(tmp, gzipSync(JSON.stringify(result)));
      renameSync(tmp, file(task.id));
      if (task.replicate === 0) console.log(task.id);
    }
  }));
}
