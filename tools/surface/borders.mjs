// Dump US state lines and the national outline (lon/lat) near the Plains for the surface drill map.
// Usage (in a folder with us-atlas and topojson-client installed): node borders.mjs OUT.json
import fs from "fs";
import { createRequire } from "module";
const require = createRequire(process.cwd() + "/");
const { mesh } = require("topojson-client");
const us = JSON.parse(fs.readFileSync(require.resolve("us-atlas/states-10m.json")));
const inBox = ([x, y]) => x > -114 && x < -82 && y > 23 && y < 52;
const lines = g => g.coordinates
  .map(l => l.filter(inBox).map(([x, y]) => [+x.toFixed(3), +y.toFixed(3)]))
  .filter(l => l.length > 1);
const out = {
  states: lines(mesh(us, us.objects.states, (a, b) => a !== b)),
  nation: lines(mesh(us, us.objects.states, (a, b) => a === b)),
};
fs.writeFileSync(process.argv[2], JSON.stringify(out));
console.log(out.states.length, out.nation.length);
