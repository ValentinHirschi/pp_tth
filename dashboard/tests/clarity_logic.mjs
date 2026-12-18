// Test the six quark and six gluon setup rows against the actual channel inventories.
import {strict as assert} from "node:assert";
import {readFileSync} from "node:fs";
import {dirname, resolve} from "node:path";
import {fileURLToPath} from "node:url";
import {createRequire} from "node:module";

const root = resolve(process.argv[2] || dirname(fileURLToPath(import.meta.url)) + "/..");
const read = name => JSON.parse(readFileSync(resolve(root, name)));
const api = createRequire(import.meta.url)(resolve(root, "dashboard.js"));
const data = read("data.json");
const model = api.prepare(data);
const quark = api.articleGroups(model, "qqbar");
const gluon = api.articleGroups(model, "gg");
assert.deepEqual(quark.map(row => row.count), [6, 4, 44, 14, 11, 8]);
assert.deepEqual(gluon.map(row => row.count), [38, 80, 16, 12, 142, 155]);
for (const [rows, channel, total] of [[quark, "qqbar", 87], [gluon, "gg", 443]]) {
  const graphs = rows.flatMap(row => row.graphs);
  assert.equal(new Set(graphs.map(api.graphId)).size, total);
  assert.equal(graphs.length, total);
  for (const row of rows) {
    assert.equal(row.graphs.length, row.count);
    assert.ok(row.examples.length > 0);
    assert.ok(row.examples.every(e => e.graph.cell.channel === channel && e.graph.cell.power === 1 && row.graphs.includes(e.graph)));
  }
}
const contract = read("../benchmarks/qqbar-nl1-livered/core/data/contract.json").roster;
const roles = [["triangle6"], ["penta4"], ["q36", "mixed8"], ["topline8", "topside6"], ["q11"], ["crossline8"]];
for (const [i, row] of quark.entries()) {
  const expected = roles[i].flatMap(k => Object.keys(contract[k])).sort();
  assert.deepEqual(row.graphs.map(api.graphId).sort(), expected);
  if (i > 1) assert.deepEqual(row.steps.map(s => s[0]), ["direct", "direct", "direct", "diagnostic"]);
}
assert.ok(quark[0].graphs.every(g => g.integral.t1));
assert.ok(quark[1].graphs.every(g => !g.integral));
assert.deepEqual(quark[0].steps.map(s => s[0]), ["partial", "checked", "input", "missing"]);
assert.deepEqual(quark[1].steps.map(s => s[0]), ["partial", "local", "open", "missing"]);
assert.match(quark[0].steps[1][1], /RustFlow.*47 T1/);
assert.match(quark[0].steps[2][1], /published AMFlow/i);
assert.match(quark[1].steps[0][1], /19-component/);
assert.match(quark[1].steps[1][1], /four lower equations only.*No verified full propagation/);
assert.ok(gluon.some(row => row.steps.some(([s]) => s === "unknown")));
assert.ok(gluon[0].examples.some(e => api.graphId(e.graph) === "D0934"));
assert.ok(!gluon[0].examples.some(e => ["D0935", "D0936"].includes(api.graphId(e.graph))));
assert.equal(quark.flatMap(r => r.graphs).filter(g => g.zero).length, 2);
assert.equal(gluon.flatMap(r => r.graphs).filter(g => g.zero).length, 10);
assert.equal(api.articleGroups(model, "square").length, 3);
assert.equal(api.articleGroups(model, "other").length, 3);
assert.equal(data.programme.length, 12);
assert.equal(model.total.open, 1547);
assert.equal(model.total.not_started, 1546);
assert.equal(model.total.partial, 1);
const byCell = [...model.cells.values()].map(c => [c.channel, c.power, c.summary.complete, c.summary.total, c.summary.open]);
assert.deepEqual(byCell, [["qqbar", 1, 87, 87, 0], ["qqbar", 0, 451, 639, 188],
  ["gg", 1, 443, 443, 0], ["gg", 0, 1954, 3313, 1359]]);
assert.equal(model.integrals.reduce((n, f) => n + f.counts.open, 0), 1547);
assert.equal(model.integrals.filter(f => f.t1).length, 1);
const t1 = model.integrals.find(f => f.t1);
assert.equal(new Set(t1.graphs.map(g => g.method.id)).size, 3);
assert.deepEqual(api.familySteps(api.selectedGraphs(t1, "qqbar-1")), ["partial", "checked", "input", "missing"]);
assert.ok(api.familySteps(t1.graphs).includes("varied"));
for (const family of model.integrals) {
  const steps = api.familySteps(family.graphs);
  assert.equal(steps.length, 4);
  for (let i = 0; i < 4; i++) {
    const states = new Set(family.graphs.map(g => g.zero ? "zero" : g.method.steps[i][0]));
    assert.equal(steps[i], states.size === 1 ? [...states][0] : "varied");
  }
}
const boxes = model.families.find(g => g.cell.power === 0 && g.cell.channel === "gg" && g.title === "Planar two-loop boxes");
assert.deepEqual([boxes.counts.complete, boxes.counts.total, boxes.counts.open], [232, 558, 326]);
console.log(JSON.stringify({quark: 87, gluon: 443, open: model.total.open, programmes: data.programme.length}));
