// Verify scope, status and units using the same input validation as the page.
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
const timing = read("../light_squared_double_virtual/fixtures/timings.json");
const ledger = read("catalogue.json").milestones;
const flags = new Map(ledger.map(row => [row.id, row.status]));
assert.equal(flags.size, 18);
assert.equal(data.snapshot.revision, "70e5c43cb5b2d108ef881b18839710bfb5376c7e");
assert.equal(data.point_costs.revision, "90353ff34376667fb352df4ebaadd2c52432a732");
assert.equal(data.point_costs.reviewed_utc, "2026-12-18");
assert.equal(data.snapshot.latest_science, "e2930e396b1d469234ac588443145b99c392e3b4");
assert.deepEqual(data.coefficients.map(r => [r.channel, r.power]), [["qqbar", 1], ["gg", 1],
  ["qqbar", 2], ["gg", 2], ["qqbar", 0], ["gg", 0]]);
for (const row of data.coefficients) {
  const id = term => row.channel + "-" + term + "-" + row.power;
  assert.equal(flags.get(id("one_loop_square")), "complete");
  assert.equal(flags.get(id("two_loop_born")), row.power === 2 ? "complete" : "partial");
  assert.equal(flags.get(id("double_virtual")), row.power === 2 ? "complete" : "open");
  assert.ok(!Object.hasOwn(row, "one_core_point"));
  assert.equal(row.reference[1], "complete");
  assert.equal(row.published[1], "complete");
  if (row.power === 1) {
    assert.deepEqual(row.reference, ["qualified", "complete", "qualified"]);
    assert.deepEqual(row.published, ["partial", "complete", "open"]);
    assert.equal(row.fresh[2], row.channel === "qqbar" ? "refused" : "open");
  } else if (row.power === 2) {
    assert.deepEqual(row.fresh, ["ready", "joint", "ready"]);
  } else {
    assert.deepEqual(row.reference, ["partial", "complete", "open"]);
    assert.deepEqual(row.fresh, ["open", "fixed", "open"]);
  }
}
assert.deepEqual([model.linear.complete, model.linear.total], [530, 530]);
assert.deepEqual([data.refusal.terms, data.refusal.total, data.refusal.refusals], [77, 87, 7]);
assert.deepEqual(model.missing.map(m => m.group.graphs.map(api.graphId)), [
  ["D111", "D112", "D117", "D118", "D123", "D124"], ["D107", "D108", "D109", "D110"]
]);
const costs = data.point_costs;
assert.deepEqual(costs, read("evidence/current.json").point_costs);
assert.equal(costs.launches_per_cell, 11);
assert.equal(costs.statistic, "separate_medians");
assert.equal(costs.peak_rss_bytes, null);
assert.deepEqual(costs.events.map(e => e.energy_GeV), [500, 1000]);
assert.deepEqual(costs.events.map(e => [e.both, e.qqbar, e.gg].map(api.pointTimes)), [
  [["7.475", "7.056"], ["5.558", "5.145"], ["6.104", "5.680"]],
  [["7.803", "7.351"], ["5.662", "5.174"], ["6.064", "5.641"]]
]);
for (const [label, url] of Object.entries(data.sources)) {
  const rev = ["Public calculation", "500 GeV event", "1 TeV event"].includes(label) ?
    costs.revision : data.snapshot.revision;
  assert.ok(new URL(url).pathname.includes("/blob/" + rev + "/"));
}
assert.ok(data.sources["Gluon error erratum"].endsWith("/light_squared_double_virtual/HARD_ERROR_ERRATUM.md"));
assert.deepEqual(data.joint.events.map(row => row.wall_s),
  timing.events.map(e => e.median_warm_seconds.end_to_end_both_channels_from_momenta));
assert.deepEqual(data.joint.events.map(row => api.time(row.wall_s)), ["381.751 µs", "376.831 µs"]);
assert.equal(data.joint.thread_count, 1);
assert.equal(data.joint.pinned_cores, null);
assert.deepEqual(data.joint.setup, {prepare_weights: timing.weights_prepare_seconds, parse_bubble: timing.bubble_source_parse_seconds});
assert.ok(!JSON.stringify(data).includes("repetitions"));
assert.equal(api.time(null), "Unmeasured");
assert.equal(api.time(.766), "766 ms");
assert.equal(api.memory(null), "Unmeasured");
assert.deepEqual(data.components.flatMap(x => x.samples).filter(m => m.peak_rss_bytes !== null),
  [{label: "Cold A", wall_s: 18.105, cpu_s: 17.084, peak_rss_bytes: 6787072},
    {label: "Cold F", wall_s: 17.057, cpu_s: 16.842, peak_rss_bytes: 6557696}]);
assert.equal(api.memory(6787072), "6.47 MiB");
assert.equal(api.memory(6557696), "6.25 MiB");
for (const change of [
  d => d.refusal.terms = 81, d => d.refusal.missing.reverse(), d => d.joint.thread_count = 4,
  d => d.joint.events[0].peak_rss_bytes = 0, d => d.joint.events[1].cpu_s = .1, d => d.joint.pinned_cores = 1,
  d => d.joint.scope = "per_channel", d => d.joint.events[0].wall_s = .00019307,
  d => d.coefficients[2].one_core_point = {wall_s: d.joint.events[0].wall_s}, d => d.coefficients[0].fresh[2] = "ready",
  d => d.point_costs.power = 1, d => d.point_costs.launches_per_cell = 10, d => d.point_costs.events.reverse(),
  d => d.point_costs.events.length = 1, d => delete d.point_costs.events[1].qqbar, d => d.point_costs.harness = "public",
  d => d.point_costs.events[0].gg.worker_cpu_us *= 1000, d => d.point_costs.events[0].gg.wall_ns++,
  d => d.point_costs.events[0].both.wall_ns = d.point_costs.events[0].gg.wall_ns + d.point_costs.events[0].qqbar.wall_ns,
  d => d.point_costs.events[1].both.peak_rss_bytes = 1, d => d.point_costs.peak_rss_bytes = 0,
  d => d.point_costs.independent_ir_check = "included", d => d.point_costs.cache = "cold",
  d => d.point_costs.revision = d.snapshot.revision, d => d.snapshot.date = "2026-12-17",
  d => d.sources["Public calculation"] = d.sources["Quadratic evaluator"],
  d => d.sources["500 GeV event"] = d.sources["1 TeV event"],
  d => d.sources["Gluon error erratum"] = d.sources["Public calculation"],
  d => delete d.sources["Gluon error erratum"], d => d.sources["One-loop squares"] += "/../elsewhere",
  d => d.sources["Graph assignments"] += "?query", d => d.sources["Graph assignments"] = "javascript:void(0)",
  d => d.coefficients[1].published[2] = "complete", d => d.coefficients.pop(), d => d.programme.pop(),
  d => d.components[0].samples[0].peak_rss_bytes = -1, d => d.snapshot.revision = d.snapshot.latest_science
]) {
  const bad = structuredClone(data);
  change(bad);
  assert.throws(() => api.prepare(bad));
}
console.log(JSON.stringify({coefficients: 18, point: data.refusal.terms, joint: data.joint.events.map(m => m.wall_s)}));
