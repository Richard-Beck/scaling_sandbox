// Panel A field for Figure 2 version 3: the area-2 fixed disk at the parameters shared with the
// common deformable crawler (K = 400, 1/Pe = 0.32). Otherwise identical to disk_profile.mjs.
import { writeFileSync } from "node:fs";
import { makeDisk } from "../../../cell_motility/frozen_disk_analysis/solver.mjs";

const solutions = [];
for (const grid of [192, 256]) {
  const disk = makeDisk(grid, 1, {params: {rate: 400, diffusion: 0.32}});
  disk.initialize(2, 2.45, 0.23);
  for (const time of [9, 18]) {
    disk.until(time);
    const { rho } = disk.checkpoint();
    const { heading, contrast, width, nPeaks } = disk.read();
    solutions.push({ ...disk.settings(), heading, contrast, width, nPeaks,
      concentration: Array.from(rho) });
    console.log(grid, time, width.toFixed(6), contrast.toFixed(6), nPeaks);
  }
}
writeFileSync(new URL("disk-profile-shared.json", import.meta.url), JSON.stringify(solutions));
