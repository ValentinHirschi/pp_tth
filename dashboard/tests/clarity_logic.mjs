// DOM-free check of the owner clarity pass in dashboard.js (review B2, B4, B5, B6 and timing scope; 16 Dec 2026).
//
//   node dashboard/tests/clarity_logic.mjs <dashboard dir>
//
// Loads dashboard.js in a VM context with an inert document (as top_cards_logic.mjs does) and calls the derivation
// helpers on the committed data.json and on synthetic variants. Prints one JSON report; exit status 1 on any failure.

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
const names = ["censusTotals", "nl1KpiNote", "classSummary", "stageView", "flightSplit", "staleFamilyCounts", "staleFamilyNote",
  "staleGraphSum", "runningTally", "liveredScope", "pillarTimingScope", "ledgerReason", "quotedFractions"];
for (const name of names) check(typeof context[name] === "function", `${name} is not a top-level function`);
const fn = Object.fromEntries(names.map(name => [name, context[name]]));
const clone = value => JSON.parse(JSON.stringify(value));
const report = {};

const remaining = data.remaining;
const cell = id => remaining.cells.find(item => item.cell === id);
const family = (cellId, id) => cell(cellId).families.find(item => item.id === id);
const maximal = new Map(remaining.families.maximal_families.map(item => [item.id, item]));

// B2 (a): the coverage KPI footer comes from the census, not from the old "Only D0937 = D0939 open" line.
const totals = fn.censusTotals(remaining);
report.census = {complete: totals.complete, total: totals.total, open: totals.open, nl1: [totals.nl1.complete, totals.nl1.total]};
check(totals.complete === 2935 && totals.total === 4482 && totals.open === 1547, `census totals ${JSON.stringify(report.census)}`);
const note = fn.nl1KpiNote(remaining, data.milestones);
report.kpiNote = note;
check(!/D0937|D0939/.test(note) && /nₗ¹: all 530 graphs public at the archived 500 GeV event, none open/.test(note), "KPI note still names open nₗ¹ graphs");
check(/nₗ² double virtual complete in both channels/.test(note), "KPI note nₗ² status wrong");
check(/nₗ⁰: 1,547 graphs open \(gg 1,359 incl\. 1 partial, q q̄ 188\)/.test(note), "KPI note nₗ⁰ split wrong");
const shortNl1 = clone(remaining);
const ggNl1 = shortNl1.cells.find(item => item.cell === "gg-two_loop_born-1");
const graph = ggNl1.families.flatMap(item => item.graphs || []).find(item => item.name === "D0937");
graph.status = "not_started";
ggNl1.tally.complete -= 1;
ggNl1.tally.not_started += 1;
check(/nₗ¹: 1 graph open \(D0937\)/.test(fn.nl1KpiNote(shortNl1, data.milestones)), "KPI note does not follow an open nₗ¹ graph");

// B2 (b): the UV + IR card's "441-graph gg nₗ¹ sum" is marked as dated against the 443 / 443 census.
const uv = data.livered.critical_path.components.find(item => item.id === "uv-ir");
const sum = fn.staleGraphSum(uv.scope, remaining);
report.uvIr = sum;
check(sum && sum.quoted === 441 && sum.complete === 443 && sum.total === 443, "441-graph sum not detected as dated");
check(fn.staleGraphSum("Verified on the 443-graph gg nₗ¹ sum", remaining) === null, "current 443-graph sum flagged");

// B2 (c): the family-scoping running tally ("so 2,294 are open now") against the census.
const tallies = remaining.families.caveats.map(caveat => fn.runningTally(caveat, totals)).filter(Boolean);
report.runningTally = tallies;
check(tallies.length === 1 && tallies[0].quoted === 2294 && tallies[0].open === 1547 && tallies[0].stale &&
  tallies[0].first === "10 Dec 2026" && tallies[0].last === "12 Dec 2026", "running tally not detected or not dated");
check(!fn.runningTally("so 1,547 are open now", totals).stale, "a running tally equal to the census is flagged");

// B2 (d): M8fe7e9b8b1 quoted at 86 public / 54 open; current census 88 / 140 (gg 66, q q̄ 22).
const calibration = data.livered.critical_path.calibration.items;
const flagged = calibration.map(item => fn.staleFamilyCounts(item.text, maximal)).flat();
report.calibrationFlags = flagged.map(item => ({id: item.id, quoted: item.quoted, complete: item.complete}));
check(flagged.some(item => item.id === "M8fe7e9b8b1" && item.quoted === 86 && item.complete === 88 && item.open === 52), "M8fe7e9b8b1 86 public not flagged");
const noteText = fn.staleFamilyNote(flagged.filter(item => item.id === "M8fe7e9b8b1"), remaining.families.as_of);
report.m8feNote = noteText;
check(/M8fe7e9b8b1 88 \/ 140 public \(gg 66 \/ 98, q q̄ 22 \/ 42\), 52 open; the text above quotes 86 public as written then/.test(noteText) &&
  /at 78b22701 \(2026-12-14\)/.test(noteText), "M8fe7e9b8b1 note wrong");
const strategyFlags = remaining.families.pipeline.strategy.items.map(item => ({id: item.id, flags: fn.staleFamilyCounts(item.text, maximal)})).filter(item => item.flags.length);
report.strategyFlags = strategyFlags.map(item => ({id: item.id, flags: item.flags.map(flag => flag.id + ":" + flag.quoted + "≠" + flag.complete)}));
check(strategyFlags.some(item => item.flags.some(flag => flag.id === "M8fe7e9b8b1" && flag.quoted === 86)), "strategy M8fe7e9b8b1 86 public not flagged");
// No false positive: per-channel counts that match the census are left alone.
const componentFlags = data.livered.critical_path.components.map(item => fn.staleFamilyCounts(item.note, maximal)).flat();
report.componentFlags = componentFlags.map(item => item.id + ":" + item.quoted);
check(!componentFlags.some(item => item.id === "M8fe7e9b8b1"), "M8fe7e9b8b1 per-channel counts (22 q q̄, 66 gg) wrongly flagged");
for (const item of [...flagged, ...componentFlags, ...strategyFlags.flatMap(entry => entry.flags)]) {
  check(item.quoted !== item.complete && !item.byCell.some(entry => entry.complete === item.quoted), `${item.id}: flagged a count that matches the census`);
}

// B4: diagram-class lead clause from the tally; quoted stale fractions detected; phantom tags gated on in-progress graphs.
const b4 = [
  ["gg-two_loop_born-0", "planar-two-loop-boxes", "11 of the 558", "232 of 558 complete · 326 open (326 not started)"],
  ["gg-two_loop_born-0", "two-loop-vertex-top-line", "172 of the 430", "367 of 430 complete · 63 open (63 not started)"],
  ["qqbar-two_loop_born-0", "gauge-top-line", "64 of the 145", "106 of 145 complete · 39 open (39 not started)"],
  ["qqbar-two_loop_born-0", "single-heavy-s-channel-and-incoming", "2 of the 24", "24 of 24 complete · 0 open"]
];
report.classes = {};
for (const [cellId, id, quoted, lead] of b4) {
  const view = fn.classSummary(family(cellId, id));
  report.classes[id] = {lead: view.lead, stale: view.stale.map(item => item.text)};
  check(view.lead === lead, `${id}: lead ${view.lead}`);
  check(view.stale.some(item => item.text === quoted), `${id}: stale quote ${quoted} not detected`);
}
const nonplanar = fn.classSummary(family("gg-two_loop_born-0", "nonplanar-two-loop"));
report.classes["nonplanar-two-loop"] = {lead: nonplanar.lead, active: nonplanar.activeTags, recorded: nonplanar.recordedTags};
check(nonplanar.activeTags.length === 0 && nonplanar.recordedTags.join() === "in_review,in_production", "non-planar tags shown as current with 0 in progress");
check(nonplanar.lead === "24 of 265 complete · 241 open (1 partial, 240 not started)", `non-planar lead ${nonplanar.lead}`);
const busy = clone(family("gg-two_loop_born-0", "nonplanar-two-loop"));
busy.progress.in_progress = 1;
busy.progress.not_started -= 1;
check(fn.classSummary(busy).activeTags.length === 2, "tags hidden although a graph is in progress");
let classesWithStaleLead = 0;
for (const item of remaining.cells) for (const entry of item.families) {
  const view = fn.classSummary(entry);
  if (!view.lead.startsWith(entry.progress.complete.toLocaleString("en-GB") + " of " + entry.count.toLocaleString("en-GB") + " complete")) classesWithStaleLead += 1;
}
check(classesWithStaleLead === 0, `${classesWithStaleLead} class leads disagree with their tally`);

// B5: no maximal family with public graphs shows a stage as "not started"; no stage is upgraded; in-flight on complete
// families becomes history.
let contradicting = 0, upgraded = 0, unreported = 0;
for (const entry of maximal.values()) {
  for (const [stageId, stage] of Object.entries(entry.pipeline.stages)) {
    const shown = fn.stageView(entry, stage.state);
    if (shown.state === "not started" && entry.progress.complete > 0) contradicting += 1;
    if (shown.kind === "unreported") unreported += 1;
    if (stage.state !== "not started" && shown.state !== stage.state) upgraded += 1;
    if (["public", "partial"].includes(shown.state) && shown.state !== stage.state) upgraded += 1;
    void stageId;
  }
}
report.stages = {contradicting, upgraded, unreported};
check(contradicting === 0 && upgraded === 0 && unreported > 0, `stage view: ${JSON.stringify(report.stages)}`);
const zero = [...maximal.values()].find(entry => entry.progress.complete === 0);
check(fn.stageView(zero, "not started").state === "not started", "a family without public graphs lost its not-started stage");
for (const id of ["Mcd5435b3bd", "M50201ed2d8"]) {
  const split = fn.flightSplit(maximal.get(id));
  check(split.current.length === 0 && split.archived.length === maximal.get(id).in_flight.length && split.archived.length > 0, `${id}: in-flight on a complete family not archived`);
}
const partialFamily = clone(maximal.get("M8fe7e9b8b1"));
partialFamily.in_flight = [{what: "synthetic", since: "2026-12-15"}];
check(fn.flightSplit(partialFamily).current.length === 1, "in-flight on an open family hidden");
report.inFlightCurrent = [...maximal.values()].filter(entry => fn.flightSplit(entry).current.length).map(entry => entry.id);

// Timing scope: T1 is one sector over sampled points; sector 127 one archived surrogate input.
const t1 = fn.liveredScope("livered-t1", data.livered), s127 = fn.liveredScope("livered-s127", data.livered);
report.scopes = {t1, s127};
check(/one sector \(sector 255 of the planar T1 family, graphs D0935 \+ D0936\), n = 7 warm sampled points at 473–2,400 GeV/.test(t1) &&
  /not a gg channel rate and not a full two-loop amplitude/.test(t1), "T1 scope wrong");
check(/single input, the archived 500 GeV point with 26 surrogate seed words: a single-input surrogate test, not a rate across events/.test(s127), "s127 scope wrong");
const pillar = data.livered.programme_progress.pillars.find(item => item.id === "livered-symbolica");
check(/A full two-loop per-point time is not measured\.$/.test(fn.pillarTimingScope(pillar, data.livered) || ""), "pillar timing scope missing");
check(fn.pillarTimingScope({id: "public-graphs"}, data.livered) === null, "timing scope on an unrelated pillar");
check(fn.liveredScope("livered-t1", undefined) === null, "scope without the LiveRed block");

// Two-event ledger: the reason names both events and 1 TeV; no reason when the views agree.
const reasonCensus = fn.ledgerReason({status: "complete", ledger: "partial", basis: "census"});
const reasonCombo = fn.ledgerReason({status: "complete", ledger: "open", basis: "combination", qualified: true});
report.ledgerReason = {reasonCensus, reasonCombo};
check(/both archived events \(500 GeV and 1 TeV\) and stays Partial because this coefficient is not complete at 1 TeV/.test(reasonCensus), "ledger reason (census) wrong");
check(/qualified combination .*archived 500 GeV event only/.test(reasonCombo) && /stays Open/.test(reasonCombo), "ledger reason (combination) wrong");
check(fn.ledgerReason({status: "partial", ledger: "partial", basis: "catalogue"}) === "", "ledger reason without a difference");

// Static source checks: the stale literals and the HEAD label are gone from the script; no page-wide replace.
const script = readFileSync(join(dir, "dashboard.js"), "utf8");
check(!script.includes("Only D0937 = D0939 open"), "hand-written nₗ¹ KPI footer still in dashboard.js");
check(!script.includes("Public HEAD"), "\"Public HEAD\" label still in dashboard.js");
check(/heading\.textContent = closed \? "Retrospective"/.test(script), "D0937 closing heading is not marked retrospective once nₗ¹ is complete");
check(!/\.innerHTML\s*=|document\.body\.(?:innerHTML|textContent)\s*=|\.replaceAll\(/.test(script), "page-wide text replacement in dashboard.js");

report.failures = failures;
console.log(JSON.stringify(report, null, 1));
process.exit(failures.length ? 1 : 0);
