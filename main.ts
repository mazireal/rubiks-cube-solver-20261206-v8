import * as fs from "node:fs";
import * as path from "node:path";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const inputRoot = process.env.MAKEFUN_INPUT_DIR ?? "/input";
const outputRoot = process.env.MAKEFUN_OUTPUT_DIR ?? "/output";

// Total node budget across the 10 cubes. Budgeting is by node count
// only, never by the clock, so both executions write the same bytes.
// Tuned so the slowest local execution stays near 15 seconds of the
// 60-second wall.
const TOTAL_NODE_BUDGET = 120000000;

const wasmBytes = fs.readFileSync(path.join(here, "solver.wasm"));
const { instance } = await WebAssembly.instantiate(wasmBytes, {});
const ex = instance.exports;
const mem = new Uint8Array(ex.memory.buffer);

ex.init();

const inputPtr = ex.inputPtr();
const ids = [];
for (let i = 1; i <= 10; i++) {
  const id = "i" + String(i).padStart(3, "0");
  ids.push(id);
  const text = fs.readFileSync(path.join(inputRoot, id, "cube.txt"), "utf8");
  const letters = text.replace(/[^URFDLB]/g, "");
  for (let k = 0; k < 54; k++) mem[inputPtr + (i - 1) * 54 + k] = letters.charCodeAt(k);
}

ex.solveAll(TOTAL_NODE_BUDGET);

const outputPtr = ex.outputPtr();
const faces = ["U", "R", "F", "D", "L", "B"];
for (let i = 0; i < 10; i++) {
  const len = mem[outputPtr + i * 64];
  const tokens = [];
  for (let k = 0; k < len; k++) {
    const m = mem[outputPtr + i * 64 + 1 + k];
    const face = faces[Math.floor(m / 3)];
    const power = m % 3;
    tokens.push(face + (power === 1 ? "2" : power === 2 ? "'" : ""));
  }
  const dir = path.join(outputRoot, ids[i]);
  fs.mkdirSync(dir, { recursive: true });
  fs.writeFileSync(path.join(dir, "solution.txt"), tokens.join(" ") + "\n", "utf8");
}
