// DOM-free check of the v75 family gallery and timing history in dashboard.js (owner request, 17 Dec 2026).
//
//   node dashboard/tests/gallery_logic.mjs <dashboard dir>
//
// Loads dashboard.js in a VM context with an inert document (as clarity_logic.mjs does), sets the committed data.json as the
// snapshot and checks the gallery helpers: every family slot has drawn representatives, the caption key (name, cell, start of
// the stable id) is unique per graph, graphs shared by two slots are found, and the cell labels are short. Prints one JSON
// report; exit status 1 on any failure.

import {readFileSync} from "node:fs";
import {join} from "node:path";
import vm from "node:vm";

const dir = process.argv[2] || ".";
const failures = [];
const check = (condition, message) => { if (!condition) failures.push(message); };

const inert = () => new Proxy(function () {}, {
  get: (target, key) => key === Symbol.toPrimitive ? () => "" : key === "then" ? undefined : inert(),
  set: () => true,
  apply: () => inert(),
  construct: () => inert()
});
const context = {
  console, Intl, URL, Map, Set, Math, Number, String, Object, Array, JSON, Promise, RegExp, Date, Error, Symbol,
  AbortController,
  document: inert(),
  location: {hash: ""},
  window: {setTimeout: () => 0, clearTimeout: () => {}, setInterval: () => 0, innerHeight: 800},
  fetch: () => Promise.reject(new Error("no network in the logic check"))
};
vm.createContext(context);
vm.runInContext(readFileSync(join(dir, "dashboard.js"), "utf8"), context, {filename: "dashboard.js"});
await new Promise(resolve => setTimeout(resolve, 20));

const data = JSON.parse(readFileSync(join(dir, "data.json"), "utf8"));
const drawings = JSON.parse(readFileSync(join(dir, "drawings.json"), "utf8"));
for (const name of ["slotOwners", "cellShort", "galleryCard", "familyGallery", "timingHistory", "hasDrawing", "missingDrawingIds"]) {
  check(typeof context[name] === "function", `${name} is not a top-level function`);
}
vm.runInContext("snapshot = " + JSON.stringify(data) + "; slotOwnersCache = null;", context);
const remaining = data.remaining;
const slots = [];
for (const cell of remaining.cells) {
  for (const family of cell.families) slots.push({title: family.title, graphs: family.representative_graphs.map(g => ({...g, cell: cell.cell}))});
}
for (const family of remaining.families.maximal_families) slots.push({title: family.title, graphs: [family.representative_graph]});
const positions = slots.flatMap(slot => slot.graphs);
check(slots.length === 148, `expected 148 family slots, got ${slots.length}`);
check(positions.length === 215, `expected 215 representative positions, got ${positions.length}`);
check(drawings.revision === data.snapshot.revision, "drawings.json revision differs from the snapshot");
const missing = positions.filter(graph => !context.hasDrawing(graph.id) || !drawings.drawings[graph.id]);
check(missing.length === 0, `${missing.length} representative positions without a drawing`);
const captions = new Map();
for (const graph of positions) {
  const key = [graph.name, context.cellShort(graph.cell), graph.id.slice(0, 8)].join(" | ");
  const known = captions.get(key);
  check(!known || known === graph.id, `caption ${key} names two graphs`);
  captions.set(key, graph.id);
}
const ids = new Set(positions.map(graph => graph.id));
check(captions.size === ids.size, `caption keys ${captions.size} differ from distinct graphs ${ids.size}`);
const owners = context.slotOwners();
const shared = [...owners].filter(([, titles]) => titles.length > 1);
check(shared.length === positions.length - ids.size, `shared graphs ${shared.length} differ from repeated positions ${positions.length - ids.size}`);
check(context.cellShort("qqbar-two_loop_born-0") === "qq̄ nₗ⁰" && context.cellShort("gg-two_loop_born-1") === "gg nₗ",
  "short cell labels changed");
const history = data.livered.nl1_events.timing_history;
check(context.timingHistory({rows: []}) === null && context.timingHistory(null) === null, "empty timing history must render nothing");
check(Array.isArray(history.rows) && history.rows.every(row => /^(wall|CPU|wall \/ CPU)$/.test(row.clock)), "timing row without a clock");
// v77: the drawing loader checks every expected id before it reports success. None is missing in the committed file, a removed
// or non-SVG entry is reported, and the gallery card helper still renders with its larger-view toggle.
check(typeof context.missingDrawingIds === "function", "missingDrawingIds is not a top-level function");
const expectedIds = data.remaining.drawing_ids || [];
const missingIds = context.missingDrawingIds(expectedIds, drawings.drawings);
check(expectedIds.length === 214 && missingIds.length === 0, `expected 214 drawing ids and none missing, got ${expectedIds.length} and ${missingIds.length}`);
const gapped = {...drawings.drawings};
delete gapped[expectedIds[0]];
gapped[expectedIds[1]] = "not a drawing";
const gaps = context.missingDrawingIds(expectedIds, gapped);
check(gaps.length === 2 && gaps[0] === expectedIds[0] && gaps[1] === expectedIds[1], "a removed or non-SVG drawing is not reported");
check(context.missingDrawingIds(expectedIds, null).length === expectedIds.length, "a missing drawings object must report every id");
// v78: each gallery drawing sits in a pan box. The larger view makes the box scrollable and keyboard reachable, and the normal view
// removes that again, so a pan box never adds a tab stop or a page scroll outside the larger view.
const js = readFileSync(join(dir, "dashboard.js"), "utf8");
check(/const pan = element\("div", "fg-pan"\);[\s\S]*figure\.append\(pan, caption\);/.test(js), "gallery drawing is not inside a pan box");
check(/if \(on\) \{\s*pan\.tabIndex = 0;[\s\S]*\} else \{\s*pan\.removeAttribute\("tabindex"\);/.test(js), "pan box focus is not tied to the larger view");
const report = {slots: slots.length, positions: positions.length, distinct: ids.size, shared: shared.map(([id, titles]) => ({id, titles})),
  timing_rows: history.rows.length, drawing_ids: expectedIds.length, missing_ids: missingIds.length, failures};
console.log(JSON.stringify(report));
process.exit(failures.length ? 1 : 0);
