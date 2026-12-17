// DOM-free check of the top coverage cards' derivations in dashboard.js (owner request, 16 Dec 2026).
//
//   node dashboard/tests/top_cards_logic.mjs <dashboard dir>
//
// Loads dashboard.js in a VM context whose document is an inert stub (the page's own start() fails quietly on the
// missing fetch), then calls eventStatus() and timingRows() on the committed data.json and on synthetic variants.
// Prints one JSON report; exit status 1 on any failed check.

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
const {eventStatus, timingRows} = context;
check(typeof eventStatus === "function" && typeof timingRows === "function", "eventStatus or timingRows is not a top-level function");

const milestone = id => data.milestones.find(item => item.id === id);
const census = id => {
  const cell = (data.remaining?.cells || []).find(item => item.cell === id);
  return cell ? {cell: cell.cell, total: cell.total, tally: cell.tally} : null;
};
const report = {cells: {}, timing: {}};
for (const record of data.milestones) {
  const event = eventStatus(record, record.observable === "two_loop_born" ? census(record.id) : null, data.livered);
  report.cells[record.id] = {catalogue: record.status, event: event.status, ledger: event.ledger, basis: event.basis, qualified: event.qualified};
  check(event.ledger === record.status, `${record.id}: ledger status ${event.ledger} differs from the catalogue ${record.status}`);
  if (record.status === "complete") check(event.status === "complete" && event.basis === "catalogue", `${record.id}: complete cell changed`);
}
// The committed snapshot: every nₗ¹ Born cell is public graph by graph at 500 GeV, the nₗ¹ double virtual is recorded
// there (8603879a, qualified), and nothing in nₗ⁰ moves.
for (const id of ["gg-two_loop_born-1", "qqbar-two_loop_born-1"]) {
  const c = census(id);
  check(c && c.tally.complete === c.total.count, `${id}: census not complete in the committed snapshot`);
  check(report.cells[id].event === "complete" && report.cells[id].basis === "census" && report.cells[id].ledger === "partial",
    `${id}: expected complete at 500 GeV from the census over a partial ledger, got ${JSON.stringify(report.cells[id])}`);
}
for (const id of ["gg-double_virtual-1", "qqbar-double_virtual-1"]) {
  check(report.cells[id].event === "complete" && report.cells[id].qualified && report.cells[id].basis === "combination" && report.cells[id].ledger === "open",
    `${id}: expected a qualified 500 GeV completion over an open ledger, got ${JSON.stringify(report.cells[id])}`);
}
for (const id of ["gg-two_loop_born-0", "qqbar-two_loop_born-0", "gg-double_virtual-0", "qqbar-double_virtual-0"]) {
  check(report.cells[id].event === report.cells[id].catalogue, `${id}: nₗ⁰ status moved in the 500 GeV view`);
}
const gg0 = census("gg-two_loop_born-0"), qq0 = census("qqbar-two_loop_born-0");
report.nl0 = {gg: gg0 && [gg0.tally.complete, gg0.total.count, gg0.tally.partial], qqbar: qq0 && [qq0.tally.complete, qq0.total.count]};

// Synthetic negatives: no completion without tracked support.
const born = milestone("gg-two_loop_born-1"), dv = milestone("gg-double_virtual-1");
const short = c => ({...c, tally: {...c.tally, complete: c.tally.complete - 1, not_started: c.tally.not_started + 1}});
check(eventStatus(born, short(census(born.id)), data.livered).status === "partial", "a Born cell one graph short is shown complete");
check(eventStatus(born, null, data.livered).status === "partial", "a Born cell without a census is shown complete");
const component = data.livered.critical_path.components.find(item => item.id === "double-virtual-nl1");
const withComponent = change => ({...data.livered, critical_path: {...data.livered.critical_path,
  components: data.livered.critical_path.components.map(item => item.id === "double-virtual-nl1" ? {...item, ...change} : item)}});
check(eventStatus(dv, null, withComponent({state: "open"})).status === "open", "double virtual complete although the component is open");
check(eventStatus(dv, null, withComponent({title: "nₗ¹ double virtual at 683.28 GeV"})).status === "open", "double virtual complete at another event");
check(eventStatus(dv, null, withComponent({cells: component.cells.map(cell => ({...cell, complete: cell.complete - 1}))})).status === "open",
  "double virtual complete although a Born cell is short");
check(eventStatus({...dv, source_ids: dv.source_ids.filter(id => !/^nl1-archived500-dv/.test(id))}, null, data.livered).status === "open",
  "double virtual complete without the 8603879a source");
check(eventStatus(dv, null, null).status === "open", "double virtual complete without the LiveRed block");
check(eventStatus(milestone("gg-double_virtual-0"), null, data.livered).status === "open", "nₗ⁰ double virtual moved");

// Timings: tracked values only, units stated, the end-to-end row explicit, LiveRed rows only for gg and conditional.
for (const channel of ["gg", "qqbar"]) {
  const rows = timingRows(channel, data);
  report.timing[channel] = rows.map(row => ({id: row.id, kind: row.kind, value: row.value}));
  const byId = Object.fromEntries(rows.map(row => [row.id, row]));
  check(rows.at(-1)?.id === "e2e-" + channel && rows.at(-1).kind === "unmeasured" && rows.at(-1).value === "not measured",
    `${channel}: last row is not the unmeasured end-to-end row`);
  check(rows.every(row => /\b(wall|CPU|CPU-s\/pt|s\/pt)\b|^not measured$/.test(row.value)), `${channel}: a timing value without a unit`);
  check(rows.every(row => !/core-h|CHF|15k|150k/.test(row.value + " " + row.detail)), `${channel}: a timing row carries an extrapolated cost`);
  check(rows.every(row => typeof row.short === "string" && row.short.length > 0 && row.short.length <= 60), `${channel}: a timing row without a short visible scope`);
  check(byId["one-loop-" + channel]?.value === "21.2–22.4 s wall per event" && /three nearby/.test(byId["one-loop-" + channel].detail),
    `${channel}: one-loop both-channel row wrong (${byId["one-loop-" + channel]?.value})`);
}
const gg = Object.fromEntries(timingRows("gg", data).map(row => [row.id, row]));
const qq = Object.fromEntries(timingRows("qqbar", data).map(row => [row.id, row]));
check(gg["nl2-gg"]?.value === "193.07 µs wall" && qq["nl2-qqbar"]?.value === "120.59 µs wall", "nₗ² per-channel timings wrong");
check(gg["transport-gg"]?.value === "1.684 s wall / 1.566 s CPU warm" && /15.222 s wall \/ 12.837 s CPU/.test(gg["transport-gg"].detail),
  "gg transport timing wrong");
check(qq["transport-qqbar"]?.value === "0.809 s wall / 0.617 s CPU warm", "q q̄ transport timing wrong");
// Scope wording of the clarity pass (16 Dec 2026): T1 is one sector over n = 7 sampled points, sector 127 one archived input.
check(gg["livered-t1"]?.kind === "conditional" && gg["livered-t1"].value === "47.025 CPU-s/pt median" && /60\.406 CPU-s\/pt mean/.test(gg["livered-t1"].detail) &&
  /n = 7 warm sampled points at 473–2,400 GeV/.test(gg["livered-t1"].detail) && /sector 255 of the planar T1 family, graphs D0935 \+ D0936/.test(gg["livered-t1"].detail) &&
  /not a gg channel rate and not a full two-loop amplitude/.test(gg["livered-t1"].detail) && /one sector/.test(gg["livered-t1"].label), "LiveRed T1 row wrong");
// v69 (review V67-O2): the sector-127 figure states its CPU basis inline, from the CPU-s runtime chart.
check(gg["livered-s127"]?.kind === "conditional" && gg["livered-s127"].value === "41.64 CPU-s/pt at one input" &&
  /CPU seconds, as recorded in the LiveRed runtime chart/.test(gg["livered-s127"].detail) &&
  /single-input surrogate test, not a rate across events/.test(gg["livered-s127"].detail) && /26 surrogate seed words/.test(gg["livered-s127"].detail),
  "LiveRed sector-127 row wrong");
check(/actual end-to-end run · gg and q q̄ together/.test(gg["one-loop-gg"]?.label) && /not split per channel; one loop only/.test(gg["one-loop-gg"].detail),
  "one-loop row does not say it is the actual both-channel run");
check(/^Full two-loop/.test(gg["e2e-gg"]?.label) && /^Full two-loop/.test(qq["e2e-qqbar"]?.label), "end-to-end row does not name the full two-loop coefficient");
check(gg["rustflow-transport"]?.kind === "conditional" && /4\.53 s/.test(gg["rustflow-transport"].value), "RustFlow transport row wrong");
check(!qq["livered-t1"] && qq["livered-none-qqbar"]?.kind === "unmeasured", "q q̄ card borrows a gg LiveRed timing");
const bare = timingRows("gg", {...data, livered: undefined});
check(!bare.some(row => /^livered|^rustflow/.test(row.id)), "LiveRed rows shown without the LiveRed block");

// v69: the published two-event bundle of the nₗ¹ one-loop × one-loop hard cross (503a5c3b), in both cards, never per point.
for (const [channel, rows] of [["gg", gg], ["qqbar", qq]]) {
  const row = rows["hard-cross-" + channel];
  check(row?.kind === "measured" && row.value === "6.1 s CPU / 3.4 s wall per two-event run" && row.short === "two-event bundle, never a per-point time" &&
    /cold build 1,026 s CPU \/ 331 s wall separate/.test(row.detail) && /no two-loop part/.test(row.detail) && /analytic transport/.test(row.detail) &&
    row.sources?.[0] === "hard-cross-readme", `${channel}: hard-cross two-event row wrong (${JSON.stringify(row)})`);
}
const noCross = {...data, stages: data.stages.filter(stage => stage.id !== "hard-cross-cost")};
check(!timingRows("gg", noCross).some(row => /^hard-cross/.test(row.id)), "hard-cross row shown without its timing record");
const {s127CpuBasis, otherViewText, countRevisionNote, oneTeVGuard} = context;
check([s127CpuBasis, otherViewText, countRevisionNote, oneTeVGuard].every(item => typeof item === "function"), "a v69 helper is not a top-level function");
const s127 = data.livered.kpis.find(item => item.id === "livered-s127");
check(s127CpuBasis(s127, data.livered) === true, "sector-127 CPU basis not found in the runtime chart");
check(s127CpuBasis({...s127, value: "41.7 s/pt"}, data.livered) === false, "sector-127 CPU basis claimed without a matching bar");
check(s127CpuBasis(s127, {...data.livered, runtime_chart: {...data.livered.runtime_chart, title: "Per-point runtime (s / point)"}}) === false,
  "sector-127 CPU basis claimed without a CPU-s chart");
const qualifiedEvent = {status: "complete", ledger: "open", qualified: true}, censusEvent = {status: "complete", ledger: "partial", qualified: false};
check(otherViewText(qualifiedEvent, "ledger") === "At 500 GeV: Complete, qualified", "qualified not repeated inline in the ledger view");
check(otherViewText(censusEvent, "ledger") === "At 500 GeV: Complete", "unqualified cell marked qualified");
check(otherViewText(qualifiedEvent, "archived") === "Two-event ledger: Open", "archived-view other line changed");
check(otherViewText({status: "open", ledger: "open"}, "ledger") === "", "other line shown without a difference");
const science = data.snapshot.latest_science || data.snapshot.revision, counted = data.remaining.families.as_of.origin_main;
const footer = countRevisionNote(science, counted);
report.footer = footer;
check(counted.startsWith("78b22701") && /as of 78b22701 \(last count change\); later science up to e2930e39 moves no graph/.test(footer) &&
  /Graph counts are never contributions\.$/.test(footer), "footer does not separate the count revision from the latest science");
check(countRevisionNote(science, science) === "Counted graph by graph from public releases on origin/main at e2930e39; the nₗ² cells are complete and not counted in graphs. Graph counts are never contributions.",
  "footer for a counting science revision wrong");
check(/the 1 TeV event and fresh phase-space points stay open/.test(oneTeVGuard(milestone("gg-double_virtual-1"))), "1 TeV guard without sources must stay generic");
check(/the 1 TeV event and fresh phase-space points stay open/.test(oneTeVGuard(milestone("gg-two_loop_born-1"))), "subset line shown without its source");
vm.runInContext("sourceById = new Map(" + JSON.stringify(data.sources.map(source => [source.id, source])) + ");", context);
for (const id of ["gg-double_virtual-1", "qqbar-double_virtual-1"]) {
  const guard = oneTeVGuard(milestone(id));
  check(/At 1 TeV only the one-loop × one-loop hard cross is public \(503a5c3b, μ = mₜ evaluated, μ² = 1 GeV² by analytic transport\); the two-loop part and fresh phase-space points stay open\.$/.test(guard),
    `${id}: 1 TeV guard wrong (${guard})`);
}
check(/^Not complete at any other point\. At 1 TeV only bare single-graph values of a 72-graph light-loop subset are public \(083de07e, reference dependent, no channel total\)/.test(oneTeVGuard(milestone("gg-two_loop_born-1"))),
  "gg nₗ¹ Born × two-loop: 1 TeV subset line wrong");
for (const id of ["gg-double_virtual-0", "qqbar-two_loop_born-1", "qqbar-double_virtual-2"]) {
  check(/^Not complete at any other point: the 1 TeV event/.test(oneTeVGuard(milestone(id))), `${id}: borrows the 1 TeV hard-cross line`);
}

report.failures = failures;
console.log(JSON.stringify(report, null, 1));
process.exit(failures.length ? 1 : 0);
