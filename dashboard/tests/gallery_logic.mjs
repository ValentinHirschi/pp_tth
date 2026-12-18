// Audit the same graph objects the browser uses, against the raw manifest and item tables.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {createRequire} from "node:module";
import {dirname, resolve} from "node:path";
import {fileURLToPath} from "node:url";

const root = resolve(process.argv[2] || dirname(fileURLToPath(import.meta.url)) + "/..");
const read = name => readFileSync(resolve(root, name));
const json = name => JSON.parse(read(name));
const api = createRequire(import.meta.url)(resolve(root, "dashboard.js"));
const data = json("data.json");
const model = api.prepare(data);
const asset = read("drawings.json");
const pictures = await api.unpackDrawings(asset, model);
const keys = Object.keys(json("drawings.json").drawings).sort();
const used = new Map();
const records = new Map();
for (const cell of model.cells.values()) {
  const name = cell.channel + "-two_loop_born-" + cell.power;
  const rows = read("remaining/" + name + "-items.jsonl").toString().trim().split("\n").map(line => JSON.parse(line));
  assert.equal(rows.length, cell.byNumber.size);
  records.set(cell, new Map(rows.map(r => [r.name, r])));
}
const maximal = json("remaining/families.json").maximal_families;
const families = [...model.families, ...model.integrals];
let positions = 0;
for (const f of families) {
  assert.ok(f.examples.length);
  for (const g of f.graphs) {
    const r = records.get(g.cell).get(api.graphId(g));
    assert.equal(r.status, g.status);
    assert.equal(r.integral_family, g.integral ? maximal[g.integral.index].id : null);
    if (f.kind === "integral") assert.equal(g.integral, f);
    else assert.equal(g.group, f);
  }
  for (const {graph, slot} of f.examples) {
    const id = records.get(graph.cell).get(api.graphId(graph)).graph_id;
    assert.equal(keys[slot], id);
    assert.ok(pictures[slot].startsWith("<svg ") && f.graphs.includes(graph));
    if (f.kind === "integral") assert.equal(maximal[f.index].representative_graph.id, id);
    used.set(slot, (used.get(slot) || 0) + 1);
    positions++;
  }
}
const shared = [...used.entries()].filter(([, n]) => n > 1);
assert.deepEqual([families.length, positions, used.size, shared.length], [148, 215, 214, 1]);
assert.equal(model.integrals.reduce((n, f) => n + f.graphs.length, 0), 2805);
assert.equal(model.integrals.filter(f => !f.planar).length, 35);
assert.equal(model.integrals.filter(f => f.counts.open).length, 96);
assert.deepEqual(model.missing.map(v => api.graphId(v.pic.graph)), ["D111", "D108"]);
for (const [slot, svg] of Object.entries(data.priority)) assert.equal(svg, pictures[slot]);
const filter = {cell: "qqbar-1", coverage: "all", kind: "all", query: "D111"};
const found = families.filter(f => api.matches(f, filter));
assert.equal(found.length, 2);
assert.ok(found.some(f => f.t1));
assert.equal(families.filter(f => api.matches(f, {...filter, query: "D108"})).length, 1);
assert.equal(families.filter(f => api.matches(f, {...filter, query: "", coverage: "open"})).length, 0);
assert.equal(families.filter(f => api.matches(f, {...filter, query: "", cell: "all", coverage: "open", kind: "integral"})).length, 96);
const damaged = Buffer.from(asset);
damaged[damaged.indexOf("<svg ") + 3] = 32;
await assert.rejects(api.unpackDrawings(damaged, model));
for (const mutate of [d => d.families[0].examples[0][0] = 9999, d => d.integrals[0].example[1] = 9999,
  d => d.families[1].examples[0][1] = d.families[0].examples[0][1], d => d.families[0].graphs[0][3] = 9999,
  d => d.families[0].graphs.push(d.families[0].graphs[0]), d => d.census[0].counts.complete++]) {
  const bad = structuredClone(data);
  mutate(bad);
  assert.throws(() => api.prepare(bad));
}
console.log(JSON.stringify({slots: families.length, positions, distinct: used.size, failures: [], shared}));
