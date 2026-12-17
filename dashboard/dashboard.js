"use strict";

const channels = new Map([["gg", "Gluon fusion"], ["qqbar", "Quark annihilation"]]);
const flavours = new Map([["n_l^2", "nₗ²"], ["n_l^1", "nₗ"], ["n_l^0", "nₗ⁰"]]);
const observables = new Map([
  ["two_loop_born", "Born × two-loop"],
  ["one_loop_square", "One-loop square"],
  ["double_virtual", "Double virtual"]
]);
const statusNames = {complete: "Complete", partial: "Partial", open: "Open"};
const checkNames = {external: "External benchmark", independent: "Independent check", internal: "Internal check"};
const measurementKinds = {wall: "Wall time", cpu: "CPU time", accuracy: "Accuracy", count: "Count", other: "Other"};
const byId = id => document.getElementById(id);
const superscripts = Object.fromEntries(Array.from("-+0123456789", (char, index) => [char, "⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹"[index]]));
const dateFormat = new Intl.DateTimeFormat("en-GB", {year: "numeric", month: "short", day: "2-digit", timeZone: "UTC"});
const timeFormat = new Intl.DateTimeFormat("en-GB", {hour: "2-digit", minute: "2-digit", hourCycle: "h23", timeZone: "UTC"});

let snapshot;
let sourceById;
let selectedButton;
let refreshingCampaigns = false;
let lastObservation;

function element(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined && text !== null) node.textContent = text;
  return node;
}

function webURL(value) {
  if (!value) return null;
  try {
    const url = new URL(value, document.baseURI);
    return ["https:", "http:"].includes(url.protocol) && !url.username && !url.password ? url : null;
  } catch {
    return null;
  }
}

function sourceLink(label, value) {
  const url = webURL(value);
  if (!url) return element("span", "", label);
  const link = element("a", "", label);
  link.href = url.href;
  link.rel = "noreferrer";
  const arrow = element("span", "outbound", "↗");
  arrow.setAttribute("aria-hidden", "true");
  link.append(arrow);
  return link;
}

function timeElement(value, includeTime = false) {
  if (!value) return null;
  const date = new Date(value);
  if (Number.isNaN(date.getTime())) return element("span", "", value);
  const display = includeTime ? dateFormat.format(date) + " · " + timeFormat.format(date) + " UTC" : dateFormat.format(date);
  const time = element("time", "", display);
  time.dateTime = value;
  return time;
}

function displayValue(value, compact) {
  if (value === null || value === undefined) return "Unmeasured";
  if (typeof value === "number" && Number.isSafeInteger(value)) return value.toLocaleString("en-GB");
  let display = String(value);
  if (typeof value === "number") {
    const digits = compact ? 6 : 15;
    const rounded = Number(value.toPrecision(digits));
    display = Math.abs(rounded) < 0.001
      ? rounded.toExponential()
      : rounded.toLocaleString("en-GB", {maximumSignificantDigits: digits});
  }
  const scientific = display.match(/^([+-]?\d+(?:\.\d+)?)[eE]([+-]?\d+)$/);
  if (!scientific) return display;
  const power = String(Number(scientific[2])).split("").map(character => superscripts[character]).join("");
  return scientific[1] + " × 10" + power;
}

function measurementValue(measurement, compact = false) {
  if (measurement.value === null || measurement.value === undefined) return element("span", "unmeasured", "Unmeasured");
  const unit = measurement.unit ? " " + measurement.unit : "";
  const output = element("data", "numeric", displayValue(measurement.value, compact) + unit);
  output.value = String(measurement.value);
  return output;
}

function measurementTable(measurements) {
  const table = element("table", "measurement-table");
  table.append(element("caption", "sr-only", "Recorded measurements"));
  const head = table.createTHead().insertRow();
  const showKind = measurements.some(item => item.kind && item.kind !== "other");
  const columns = showKind ? ["Measurement", "Value and unit", "Quantity"] : ["Measurement", "Value and unit"];
  for (const label of columns) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  for (const measurement of measurements) {
    const row = body.insertRow();
    const label = element("th", "", measurement.label);
    label.scope = "row";
    if (measurement.detail) label.append(element("span", "measurement-detail", measurement.detail));
    row.append(label);
    row.insertCell().append(measurementValue(measurement));
    if (showKind) {
      const kind = row.insertCell();
      kind.className = "quantity-cell";
      kind.textContent = measurement.kind === "other" ? "—" : measurementKinds[measurement.kind] || measurement.kind || "—";
    }
  }
  return table;
}

function appendCitations(parent, ids) {
  const sources = [...new Set(ids || [])].map(id => sourceById.get(id)).filter(Boolean);
  if (!sources.length) return;
  const group = element("div", "citations");
  group.append(element("span", "source-caption", sources.length === 1 ? "Source" : "Sources"));
  for (const source of sources) group.append(sourceLink(source.title, source.url));
  parent.append(group);
}

function appendFacts(parent, entries) {
  const present = entries.filter(([, value]) => value !== null && value !== undefined && value !== "");
  if (!present.length) return;
  const list = element("dl", "fact-list");
  for (const [label, value] of present) {
    const group = element("div");
    const description = element("dd");
    description.append(value);
    group.append(element("dt", "", label), description);
    list.append(group);
  }
  parent.append(list);
}

function appendRecordBody(parent, record) {
  if (record.summary) parent.append(element("p", "result-summary", record.summary));
  appendFacts(parent, [["Scope", record.scope], ["Event", record.event], ["Convention", record.convention]]);
  if (record.measurements?.length) parent.append(measurementTable(record.measurements));
  appendCitations(parent, record.source_ids);
}

function statusContents(container, status) {
  const marker = element("span", "status-marker");
  marker.setAttribute("aria-hidden", "true");
  container.append(marker, element("span", "", statusNames[status] || "Unknown"));
}

// Owner request (top cards, 16 Dec 2026): the two coverage cards open the page and show the archived 500 GeV event by
// default. The catalogue statuses (the two-event ledger) are never changed: the event view is derived for display only,
// from the public per-graph census (every graph of the cell public at the archived event) and from the critical-path
// component that records the combined nₗ¹ double virtual at that event (release 8603879a). Both views stay one click apart.
const coverageViews = {
  archived: {label: "Archived 500 GeV event", short: "500 GeV event",
    note: "√s = 500 GeV, mₜ = 173.3 GeV · default view"},
  ledger: {label: "Two-event ledger", short: "Two-event ledger",
    note: "Catalogue status over both archived events (500 GeV and 1 TeV)"}
};
let coverageView = "archived";
let coverageNoteNode = null;
let selectedRecord;
const coverageEntries = [];

function archivedDoubleVirtual(livered) {
  const components = livered?.critical_path?.components || [];
  return components.find(component => component.id === "double-virtual-nl1" && component.state === "complete" &&
    /500 GeV/.test(component.title || "")) || null;
}

// The status of one catalogue cell at the archived 500 GeV event. Returns the catalogue status unless tracked data shows
// the whole cell at that event: the census for a Born × two-loop cell, the recorded combination for the nₗ¹ double virtual.
function eventStatus(record, census, livered) {
  const ledger = statusNames[record.status] ? record.status : "unknown";
  const same = {status: ledger, ledger, basis: "catalogue", qualified: false, note: ""};
  if (ledger === "complete") return same;
  if (record.observable === "two_loop_born" && census && census.total?.count > 0 &&
      census.tally?.complete === census.total.count) {
    return {status: "complete", ledger, basis: "census", qualified: false,
      note: "All " + count(census.total.count) + " graphs are public per graph at the archived 500 GeV event."};
  }
  const component = record.observable === "double_virtual" && record.flavour === "n_l^1" && archivedDoubleVirtual(livered);
  if (component && (record.source_ids || []).some(id => /^nl1-archived500-dv/.test(id))) {
    const cell = (component.cells || []).find(item => item.cell === record.channel + "-two_loop_born-1");
    if (cell && cell.graphs > 0 && cell.complete === cell.graphs) {
      return {status: "complete", ledger, basis: "combination", qualified: true, note: component.note || "",
        scope: component.scope || ""};
    }
  }
  return same;
}

// The release that records the combined nₗ¹ double virtual at the archived event (8603879a), read from its source record.
function combinationRevision() {
  const source = sourceById?.get("nl1-archived500-dv-readme") || sourceById?.get("nl1-archived500-dv-results");
  return source?.revision ? String(source.revision).slice(0, 8) : null;
}

// Why a cell's two views differ (owner request: show why the two-event ledger differs).
function ledgerReason(event) {
  if (event.status === event.ledger) return "";
  const basis = event.basis === "combination" ? "the qualified combination " + (combinationRevision() || "release") + ", archived 500 GeV event only"
    : event.basis === "census" ? "every graph public at the archived 500 GeV event" : "catalogue";
  return "Complete at the archived 500 GeV event (" + basis + "). The two-event ledger is the catalogue status over both archived events " +
    "(500 GeV and 1 TeV) and stays " + (statusNames[event.ledger] || event.ledger) + " because this coefficient is not complete at 1 TeV.";
}

// The note under the view toggle, with the cells that differ counted from the cards themselves.
function viewNote(view) {
  const base = coverageViews[view].note;
  const differing = coverageEntries.filter(entry => entry.event.status !== entry.event.ledger);
  if (!differing.length) return base;
  const qualified = differing.some(entry => entry.event.qualified);
  if (view === "archived") {
    return base + " · " + differing.length + " cells differ from the two-event ledger (marked under each card)" +
      (qualified ? "; nₗ¹ double virtual from the qualified combination " + (combinationRevision() || "release") + ", this event only" : "");
  }
  // v69 (review V67-O1): repeat "qualified" inline for the 500 GeV completions that carry a documented qualification.
  const qualifiedCount = differing.filter(entry => entry.event.qualified).length;
  return base + " · " + differing.length + " cells are complete at 500 GeV" + (qualifiedCount ? " (" + qualifiedCount + " qualified)" : "") +
    " but not at 1 TeV, so the ledger keeps them " +
    [...new Set(differing.map(entry => statusNames[entry.event.ledger] || entry.event.ledger))].join(" or ").toLowerCase();
}

// The other-view line under a coverage cell; a qualified 500 GeV completion says so inline in both views (V67-O1).
function otherViewText(event, view) {
  if (event.status === event.ledger) return "";
  return view === "archived" ? "Two-event ledger: " + statusNames[event.ledger]
    : "At 500 GeV: " + statusNames[event.status] + (event.qualified ? ", qualified" : "");
}

function shownStatus(entry) {
  return coverageView === "archived" ? entry.event.status : entry.event.ledger;
}

function paintCoverageCell(entry) {
  const {button, event, labels} = entry;
  const status = shownStatus(entry);
  button.className = "status-button status-" + status;
  button.dataset.view = coverageView;
  button.dataset.ledger = event.ledger;
  button.dataset.event = event.status;
  const contents = [];
  statusContents({append: (...nodes) => contents.push(...nodes)}, status);
  if (coverageView === "archived" && event.qualified) contents.push(element("span", "status-qualified", "· qualified"));
  button.replaceChildren(...contents);
  const differs = event.status !== event.ledger;
  const other = otherViewText(event, coverageView);
  entry.other.textContent = other;
  entry.other.hidden = !differs;
  const reason = ledgerReason(event);
  if (reason) entry.other.title = reason;
  else entry.other.removeAttribute("title");
  const statusText = (statusNames[status] || "Unknown") + (coverageView === "archived" && event.qualified ? ", with documented qualifications" : "");
  button.setAttribute("aria-label", [...labels, coverageViews[coverageView].short, statusText, other, reason, "show evidence"].filter(Boolean).join(", "));
}

function eventScopeBlock(record, event) {
  const block = element("div", "event-scope");
  block.dataset.basis = event.basis;
  const facts = element("dl", "event-scope-facts");
  const fact = (term, status, detail) => {
    const group = element("div");
    const chip = element("span", "status-chip status-" + status);
    statusContents(chip, status);
    const value = element("dd");
    value.append(chip);
    if (detail) value.append(element("span", "event-scope-detail", detail));
    group.append(element("dt", "", term), value);
    facts.append(group);
  };
  const basis = {census: "derived from the public per-graph census",
    combination: "recorded combination " + (combinationRevision() || "release") + ", release with label, qualified, archived 500 GeV event only",
    catalogue: "same as the catalogue"}[event.basis];
  fact("Archived 500 GeV", event.status, basis + (event.note && event.basis === "census" ? " · " + event.note : ""));
  fact("Two-event ledger", event.ledger, event.ledger === event.status ? "catalogue status" :
    "catalogue status over both archived events (500 GeV and 1 TeV); it differs because this coefficient is not complete at 1 TeV");
  block.append(facts);
  if (event.qualified) {
    const note = element("p", "event-scope-note");
    note.append(element("strong", "", "Documented qualification. "), event.note);
    block.append(note);
    if (event.scope) block.append(element("p", "event-scope-note", event.scope + "."));
    const links = element("p", "citations");
    for (const id of ["nl1-archived500-dv-readme", "nl1-archived500-dv-results"]) {
      const source = sourceById.get(id);
      if (source) links.append(sourceLink(source.title, source.url));
    }
    if (links.childElementCount) block.append(links);
  }
  block.append(element("p", "event-scope-guard", oneTeVGuard(record)));
  return block;
}

// v69: at 1 TeV only the one-loop × one-loop hard cross of the nₗ¹ double virtual is public (503a5c3b, method only), read
// from the cell's own sources; the coefficient and every other point stay open.
// v71: no generic any-point wording; a fresh point needs its own evaluation (see the nₗ¹ by-event block).
function oneTeVGuard(record) {
  const source = record?.observable === "double_virtual" && record.flavour === "n_l^1" &&
    (record.source_ids || []).includes("hard-cross-readme") ? sourceById?.get("hard-cross-readme") : null;
  const subset = !source && record?.id === "gg-two_loop_born-1" && (record.source_ids || []).includes("gg72-1tev-readme") ?
    sourceById?.get("gg72-1tev-readme") : null;
  if (subset) {
    return "Not complete at any other point. At 1 TeV only bare single-graph values of a 72-graph light-loop subset are public (" +
      String(subset.revision || "").slice(0, 8) + ", reference dependent, no channel total); the rest of the 1 TeV sector " +
      "and fresh phase-space points stay open.";
  }
  if (!source) return "Not complete at any other point: the 1 TeV event and fresh phase-space points stay open; each needs its own evaluation there.";
  return "Not complete at any other point. At 1 TeV only the one-loop × one-loop hard cross is public (" +
    String(source.revision || "").slice(0, 8) + ", μ = mₜ evaluated, μ² = 1 GeV² by analytic transport); the two-loop part " +
    "and fresh phase-space points stay open.";
}

function selectCoefficient(record, button, fromClick) {
  if (selectedButton) selectedButton.setAttribute("aria-pressed", "false");
  selectedButton = button;
  selectedRecord = record;
  selectedButton.setAttribute("aria-pressed", "true");
  const panel = byId("coefficient-detail");
  const heading = element("div", "detail-heading");
  const label = [channels.get(record.channel), flavours.get(record.flavour), observables.get(record.observable)].join(" · ");
  const title = element("h3", "", label);
  title.id = "detail-title";
  const entry = coverageEntries.find(item => item.record === record);
  const event = entry ? entry.event : eventStatus(record, null, null);
  const status = entry ? shownStatus(entry) : record.status;
  const chip = element("span", "status-chip status-" + status);
  statusContents(chip, status);
  heading.append(title, chip, element("span", "event-chip", coverageViews[coverageView].label));
  panel.replaceChildren(heading);
  if (event.status !== event.ledger || event.qualified) {
    panel.append(eventScopeBlock(record, event));
    const body = element("div");
    appendRecordBody(body, record);
    const summary = body.querySelector(".result-summary");
    if (summary) {
      const log = element("details", "release-log");
      log.append(element("summary", "", "Cumulative release log (catalogue text, oldest first; later entries supersede earlier statements)"), summary);
      body.prepend(log);
    }
    panel.append(...body.childNodes);
  } else {
    appendRecordBody(panel, record);
  }
  const target = remainingTargets.get(record.id);
  if (target) {
    const line = element("p", "breakdown-link");
    const link = element("a", "", "Remaining-work breakdown");
    link.href = "#" + target.anchor;
    line.append(link, element("span", "work-note", target.headline));
    panel.append(line);
  }
  if (fromClick) {
    byId("selection-announcement").textContent = label + ", " + coverageViews[coverageView].short + ", " + statusNames[status] + ". Evidence displayed.";
    if (panel.getBoundingClientRect().top > window.innerHeight - 45) panel.scrollIntoView({block: "start"});
  }
}

function setCoverageView(view) {
  if (!coverageViews[view] || view === coverageView) return;
  coverageView = view;
  for (const button of document.querySelectorAll(".view-toggle button")) button.setAttribute("aria-pressed", String(button.dataset.view === view));
  for (const chip of document.querySelectorAll(".matrix-event")) chip.textContent = coverageViews[view].label;
  const note = coverageNoteNode || byId("coverage-view-note");
  if (note) note.textContent = viewNote(view);
  for (const entry of coverageEntries) paintCoverageCell(entry);
  if (selectedRecord && selectedButton) selectCoefficient(selectedRecord, selectedButton, false);
  byId("selection-announcement").textContent = "Coverage cards now show the " + coverageViews[view].label.toLowerCase() + ".";
}

function coverageControls(remaining) {
  const box = byId("coverage-controls");
  const group = element("div", "view-toggle");
  group.setAttribute("role", "group");
  group.setAttribute("aria-label", "Event shown in the coverage cards");
  for (const [view, spec] of Object.entries(coverageViews)) {
    const button = element("button", "", spec.label);
    button.type = "button";
    button.dataset.view = view;
    button.setAttribute("aria-pressed", String(view === coverageView));
    button.addEventListener("click", () => setCoverageView(view));
    group.append(button);
  }
  const note = element("span", "coverage-view-note", coverageViews[coverageView].note);
  note.id = "coverage-view-note";
  coverageNoteNode = note;
  const meta = element("p", "coverage-meta");
  const revision = snapshot.snapshot.revision;
  if (revision) {
    const repository = webURL(snapshot.snapshot.repository);
    const url = repository && /^[a-f0-9]{7,64}$/i.test(revision) ? repository.href.replace(/\/$/, "") + "/commit/" + revision : null;
    const ref = sourceLink(String(revision).slice(0, 8), url);
    ref.classList.add("revision");
    meta.append("Scientific revision ", ref);
  }
  if (remaining?.cells?.length) {
    const total = remaining.cells.reduce((sum, cell) => sum + cell.total.count, 0);
    const complete = remaining.cells.reduce((sum, cell) => sum + cell.tally.complete, 0);
    const totals = element("span", "coverage-total");
    totals.dataset.complete = String(complete);
    totals.dataset.total = String(total);
    totals.append(element("strong", "numeric", count(complete) + " / " + count(total)),
      " Born × two-loop graphs public (" + percent(complete, total) + ", graph counts, not contributions)");
    if (meta.childNodes.length) meta.append(" · ");
    meta.append(totals);
  }
  box.replaceChildren(group, note, meta);
  box.hidden = false;
}

// The present per-point workflow, organised by integral family. Each step carries the basis chip of its strategy item.
const workflowSteps = [
  {title: "Signed Born projection", text: "Exact Born-projected numerators per graph, compiled once per family", items: ["compiled-kinematic-numerators", "numerator-coupled-reduction"]},
  {title: "Shared family reduction", text: "One IBP reduction per integral family and crossing chart, replayed per point (LiveRed)", items: ["select-once-restore-only", "livered-vs-prered"]},
  {title: "RustFlow AMF boundary", text: "Auxiliary-mass-flow boundary values for the masters, in pure Rust", items: ["rust-amflow-boundaries"]},
  {title: "Kinematic transport", text: "Master differential equations carried to the physical point, then UV and IR poles subtracted", items: ["livered-rustflow-tracks-1f-1i"]}
];

function workflowStrip(strategy) {
  const list = byId("workflow-strip");
  const items = new Map((strategy?.items || []).map(item => [item.id, item]));
  workflowSteps.forEach((step, index) => {
    const entry = element("li", "workflow-step");
    entry.dataset.step = String(index + 1);
    const head = element("span", "workflow-head");
    head.append(element("span", "workflow-index", String(index + 1)), element("span", "workflow-title", step.title));
    entry.append(head, element("span", "workflow-text", step.text));
    const basis = step.items.map(id => items.get(id)).filter(Boolean);
    if (basis.length) {
      const chips = element("span", "workflow-basis");
      const pub = basis.find(item => item.basis === "public");
      chips.append(basisBadge(pub || basis[0], Boolean(pub)));
      entry.append(chips);
    }
    list.append(entry);
  });
  const more = element("li", "workflow-more");
  const link = element("a", "", "How the reductions are organised");
  link.href = items.size ? "#pipeline-strategy" : "#remaining";
  more.append(link);
  list.append(more);
  list.hidden = false;
}

const formatSeconds = value => Number(value).toLocaleString("en-GB", {maximumFractionDigits: 3});

// Scope of the two LiveRed timings (owner request, 16 Dec 2026), read from the LiveRed block and shown wherever the
// figure appears: the T1 figure is one sector over sampled points, the sector-127 figure one archived input.
function liveredScope(id, livered) {
  const kpi = (livered?.kpis || []).find(item => item.id === id);
  if (!kpi) return null;
  const text = [kpi.kicker, kpi.secondary, kpi.kind_label, kpi.note].join(" ");
  if (id === "livered-t1") {
    const graphs = /\(([^)]*D\d+[^)]*)\)/.exec(kpi.kicker || "")?.[1];
    const points = /\bn\s*=\s*(\d+)/.exec(text)?.[1];
    const topology = (livered.topologies || []).map(item => item.scope || "").find(scope => /sector-255/.test(scope)) || "";
    const range = /\((\d[\d,]*–\d[\d,]* GeV)\)/.exec(topology)?.[1];
    return "Scope: one sector (sector 255 of the planar T1 family" + (graphs ? ", graphs " + graphs : "") + ")" +
      (points ? ", n = " + points + " warm sampled points" : "") + (range ? " at " + range : "") +
      "; CPU-s per point for that sector's replay only, not a gg channel rate and not a full two-loop amplitude.";
  }
  if (id === "livered-s127") {
    const seeds = /(\d+) surrogate seed/.exec(text)?.[1];
    return "Scope: one non-planar sector (127) at a single input, the archived 500 GeV point with " + (seeds ? seeds + " " : "") +
      "surrogate seed words: a single-input surrogate test, not a rate across events or phase-space points.";
  }
  return null;
}

// v69 (review V67-O2): the sector-127 figure is CPU time only when the LiveRed runtime chart, titled in CPU-s per point,
// records a sector-127 bar with exactly that total; otherwise the unit stays as written.
function s127CpuBasis(kpi, livered) {
  const chart = livered?.runtime_chart;
  const value = Number.parseFloat(kpi?.value);
  if (!chart || !/CPU-s/.test(chart.title || "") || !Number.isFinite(value)) return false;
  const group = (chart.groups || []).find(item => item.id === "s127");
  return Boolean(group && (group.bars || []).some(bar => bar.total === value));
}

function pillarTimingScope(pillar, livered) {
  if (pillar.id !== "livered-symbolica") return null;
  const scope = liveredScope("livered-t1", livered);
  return scope ? scope + " A full two-loop per-point time is not measured." : null;
}

// Representative per-point timings for one channel, read from tracked data only (the catalogue stages and the LiveRed
// block). Each row states its kind, its unit (wall or CPU) and its sample. Components are never added or scaled to a
// channel or full-process rate; the last row says so explicitly.
function timingRows(channel, data) {
  const rows = [];
  const stages = data.stages || [];
  const find = (stageId, label) => {
    const stage = stages.find(item => item.id === stageId);
    const measurement = stage?.measurements?.find(item => item.label === label);
    return measurement && typeof measurement.value === "number" ? {stage, value: measurement.value, unit: measurement.unit} : null;
  };
  const nl2 = find("nl2-hot", channel === "gg" ? "Warm gg projection" : "Warm qq̄ projection");
  if (nl2) {
    rows.push({id: "nl2-" + channel, kind: "measured", label: "nₗ² double virtual, full coefficient",
      value: formatSeconds(nl2.value) + " " + nl2.unit + " wall", short: "one point, warm median", detail: "warm, from the event momenta; median of 200 evaluations at one point",
      sources: nl2.stage.source_ids || []});
  }
  const transport = channel === "gg" ? "positive-transport-gg" : "positive-transport-qqbar";
  const warm = find(transport, "Full warm process"), warmCpu = find(transport, "Warm process CPU");
  const cold = find(transport, "Full cold process"), coldCpu = find(transport, "Cold process CPU");
  if (warm) {
    const stage = warm.stage;
    rows.push({id: "transport-" + channel, kind: "component", label: "Master transport · " + stage.workload.replace(/^(gg|qq̄) · /, ""),
      value: formatSeconds(warm.value) + " s wall" + (warmCpu ? " / " + formatSeconds(warmCpu.value) + " s CPU" : "") + " warm", short: "component of a point; cold run inside",
      detail: (cold ? "cold " + formatSeconds(cold.value) + " s wall" + (coldCpu ? " / " + formatSeconds(coldCpu.value) + " s CPU" : "") + "; " : "") +
        "one thread, one walk to the archived point; a component of a point evaluation",
      sources: stage.source_ids || []});
  }
  // v69: the published two-event bundle of the nₗ¹ one-loop × one-loop hard cross (503a5c3b): one run covers both events,
  // both channels and both scales, so it is shown as that run and never divided per point, event or channel.
  const crossRun = find("hard-cross-cost", "run.sh · both events in one run, both channels, both scales");
  const crossCpu = crossRun && crossRun.stage.measurements.find(item => item.label === "run.sh · both events in one run, both channels, both scales" && item.kind === "cpu");
  const crossWall = crossRun && crossRun.stage.measurements.find(item => item.label === "run.sh · both events in one run, both channels, both scales" && item.kind === "wall");
  if (crossCpu && crossWall) {
    const build = kind => crossRun.stage.measurements.find(item => /^build\.sh/.test(item.label) && item.kind === kind);
    const buildCpu = build("cpu"), buildWall = build("wall");
    rows.push({id: "hard-cross-" + channel, kind: "measured", label: "nₗ¹ one-loop × one-loop hard cross · 500 GeV calibration + 1 TeV, gg and q q̄ in one run",
      value: formatSeconds(crossCpu.value) + " s CPU / " + formatSeconds(crossWall.value) + " s wall per two-event run",
      short: "two-event bundle, never a per-point time",
      detail: "one table-generation run of both events, both channels and both scales (μ = mₜ evaluated, μ² = 1 GeV² by analytic transport); " +
        (buildCpu && buildWall ? "cold build " + formatSeconds(buildCpu.value) + " s CPU / " + formatSeconds(buildWall.value) + " s wall separate; " : "") +
        "one-loop × one-loop only, no two-loop part",
      sources: crossRun.stage.source_ids || []});
  }
  const oneLoopShort = find("nearby-amplitude", "Shortest full real-path event");
  const oneLoopLong = find("nearby-amplitude", "Longest full real-path event");
  if (oneLoopShort && oneLoopLong) {
    rows.push({id: "one-loop-" + channel, kind: "measured", label: "Complete one-loop interference, actual end-to-end run · gg and q q̄ together",
      value: formatSeconds(Math.floor(10 * oneLoopShort.value) / 10) + "–" + formatSeconds(Math.ceil(10 * oneLoopLong.value) / 10) + " s wall per event",
      short: "three nearby events, one loop only",
      detail: "measured on three nearby physical events, both channels in one run (fresh numerators, exact reduction, one shared master vector); not split per channel; one loop only, no two-loop part",
      sources: oneLoopShort.stage.source_ids || []});
  }
  const livered = data.livered;
  if (channel === "gg" && livered) {
    const kpi = id => (livered.kpis || []).find(item => item.id === id);
    const t1 = kpi("livered-t1");
    if (t1) {
      rows.push({id: "livered-t1", kind: "conditional", internal: true, label: t1.kicker.replace(/^LiveRed · /, "LiveRed + RustFlow · gg nₗ¹ ") + " · one sector",
        value: t1.value.replace(" s/pt", " CPU-s/pt") + " median", short: "sector 255 only, sampled points; not a channel rate", detail: t1.secondary.replace(/ · .*$/, "").replace(" s/pt", " CPU-s/pt") +
          "; " + t1.kind_label + ". " + (liveredScope("livered-t1", livered) || "Scope: one sector, not a channel rate.")});
    }
    const s127 = kpi("livered-s127");
    if (s127) {
      const cpu = s127CpuBasis(s127, livered);
      rows.push({id: "livered-s127", kind: "conditional", internal: true, label: s127.kicker.replace(/^LiveRed · /, "LiveRed · gg nₗ¹ ") + " (Md5b063bf99) · single-input test",
        value: (cpu ? s127.value.replace(" s/pt", " CPU-s/pt") : s127.value) + " at one input", short: "one archived input, surrogate seeds; not a rate",
        detail: s127.secondary + "; rule evaluation + F256 push" + (cpu ? "; CPU seconds, as recorded in the LiveRed runtime chart (CPU-s per point)" : "") + ". " +
          (liveredScope("livered-s127", livered) || "Scope: one sector at one archived input, not a rate.")});
    }
    const flow = (livered.pipeline_stages || []).find(item => /RustFlow/.test(item.stage));
    if (flow) {
      rows.push({id: "rustflow-transport", kind: "conditional", internal: true, label: "RustFlow DE preparation + transport inside LiveRed",
        value: flow.t1_current + " (T1, CPU-s/pt breakdown)", short: "stage mean inside the T1 point", detail: "producer stage means within the CPU-s per point breakdown; sector 127: " + flow.s127_current + "; share of the T1 point: " + flow.t1_share});
    }
  }
  if (channel !== "gg" && livered) {
    rows.push({id: "livered-none-" + channel, kind: "unmeasured", label: "LiveRed + RustFlow · q q̄ families",
      value: "not measured", short: "no benchmark recorded", detail: "no per-point LiveRed benchmark is recorded for a q q̄ family"});
  }
  rows.push({id: "e2e-" + channel, kind: "unmeasured", label: "Full two-loop · nₗ¹ or nₗ⁰ coefficient, end to end at a fresh point",
    value: "not measured", short: "never summed from the rows above", detail: "no complete two-loop time at a fresh point exists for this channel: " +
      "the graph weights depend on the event and are rebuilt there (see nₗ¹ by event); the single-sector and component rows above are never added or scaled to one"});
  return rows;
}

const timingKinds = {measured: "Measured", component: "Component", conditional: "Conditional", unmeasured: "Not measured"};

function timingBlock(channel) {
  const rows = timingRows(channel, snapshot);
  const box = element("div", "matrix-timing");
  box.dataset.channel = channel;
  const head = element("p", "matrix-timing-head");
  head.append(element("strong", "", "Representative evaluation time per point"), " · units as recorded (wall or CPU), never extrapolated");
  const list = element("ul", "timing-rows");
  for (const row of rows) {
    const item = element("li", "timing-row timing-" + row.kind);
    item.dataset.timing = row.id;
    item.dataset.kind = row.kind;
    const label = element("span", "timing-label");
    label.append(element("span", "mode-pill timing-kind mode-" + row.kind, timingKinds[row.kind]), " ", row.label);
    if (row.internal) label.append(" ", element("span", "ifamily-state ifamily-not-started basis-internal", internalBadge));
    // Compact by default (layout pass, 16 Dec 2026): label (with its scope) and value stay visible; the sample, scope and
    // source sit in a native disclosure that keeps the timing-detail selector.
    const detail = element("details", "timing-detail");
    detail.append(element("summary", "", row.short || "Sample and scope"));
    const body = element("span", "timing-detail-body", row.detail);
    for (const id of row.sources || []) {
      const source = sourceById.get(id);
      if (!source) continue;
      body.append(" ", sourceLink("source", source.url || null));
      break;
    }
    detail.append(body);
    item.append(label, element("span", "numeric timing-value", row.value), detail);
    list.append(item);
  }
  const more = element("a", "summary-more", "Runtime benchmarks and caveats");
  more.href = "#livered";
  box.append(head, list);
  if (snapshot.livered) box.append(more);
  return box;
}

// v71 (owner question, 16 Dec 2026): why 530 / 530 nₗ¹ graphs give no time at a new point. One compact block above the
// cards: the three pieces by event and channel, read from livered.json nl1_events, then what a fresh point still needs.
// The cards' two-event toggle is unchanged; this block shows both events at once and never alters a catalogue status.
function nl1EventsBlock(spec) {
  if (!spec || !Array.isArray(spec.events) || !Array.isArray(spec.pieces)) return null;
  const box = element("section", "nl1-events");
  box.setAttribute("aria-labelledby", "nl1-events-heading");
  const head = element("h3", "nl1-events-title", spec.title);
  head.id = "nl1-events-heading";
  box.append(head, element("p", "nl1-events-answer", spec.answer));
  const changing = changingMomentaCard(spec.changing_momenta);
  if (changing) box.append(changing);
  const grid = element("div", "nl1-events-grid");
  for (const event of spec.events) {
    const card = element("article", "nl1-event");
    card.dataset.event = event.id;
    const top = element("div", "nl1-event-head");
    const chip = element("span", "status-chip status-" + event.verdict);
    statusContents(chip, event.verdict);
    chip.lastChild.textContent = event.verdict_label;
    top.append(element("strong", "", event.label), chip);
    card.append(top, element("p", "nl1-event-detail", event.detail));
    const table = element("table", "nl1-event-table");
    table.append(element("caption", "sr-only", "nₗ¹ double-virtual pieces at the " + event.label + " event, by channel"));
    const header = table.createTHead().insertRow();
    for (const label of ["Piece", "q q̄", "gg"]) {
      const th = element("th", "", label);
      th.scope = "col";
      header.append(th);
    }
    const body = table.createTBody();
    spec.pieces.forEach((piece, index) => {
      const row = body.insertRow();
      const th = element("th", "", piece);
      th.scope = "row";
      row.append(th);
      for (const channel of ["qqbar", "gg"]) {
        const [status, text] = event.rows?.[index]?.[channel] || ["unknown", "—"];
        const cell = row.insertCell();
        cell.dataset.channel = channel;
        cell.dataset.status = status;
        const mark = element("span", "status-chip status-" + status);
        statusContents(mark, status);
        cell.append(mark, element("span", "nl1-cell-text", text));
      }
    });
    card.append(table, element("p", "nl1-event-note", event.note));
    const links = element("p", "citations");
    for (const id of event.source_ids || []) {
      const source = sourceById.get(id);
      if (source) links.append(sourceLink(source.title.split(" · ")[0], source.url));
    }
    if (links.childElementCount) card.append(links);
    grid.append(card);
  }
  const fresh = spec.fresh;
  if (fresh) {
    const card = element("article", "nl1-event nl1-fresh");
    card.dataset.event = "fresh";
    const top = element("div", "nl1-event-head");
    const chip = element("span", "status-chip status-open");
    statusContents(chip, "open");
    chip.lastChild.textContent = "End-to-end time: " + fresh.time;
    top.append(element("strong", "", fresh.label), chip);
    const list = element("ul", "nl1-missing");
    for (const item of fresh.missing || []) list.append(element("li", "", item));
    card.append(top, element("p", "nl1-event-detail", "Still needed at the new momenta:"), list,
      element("p", "nl1-event-note", fresh.grid_note), element("p", "nl1-event-note", fresh.time_note));
    grid.append(card);
  }
  // v74: the public fixed-mass q q̄ core (7a9d2cea) and crossline8 with its Taylor engine (4d1f13b4), kept apart from the numerical
  // work: one dated 66 / 87 driver run on two changed events with the older kernels, then the reusable parts timed one by one on one
  // core after one-time preparation (never added up), the kept misses and the earlier 58 / 87 timing as history. No status or count.
  // v75: the same card shows the later measured 81 / 87 run (live81); the 66 / 87 run stays in the dated timing history.
  const liveKey = spec.live81 ? "live81" : "live66";
  const live = spec[liveKey];
  if (live) {
    const card = element("article", "nl1-event nl1-live66 nl1-" + liveKey);
    card.dataset.event = liveKey;
    const top = element("div", "nl1-event-head");
    const chip = element("span", "status-chip status-" + live.verdict);
    statusContents(chip, live.verdict);
    chip.lastChild.textContent = live.verdict_label;
    top.append(element("strong", "", live.label), chip);
    card.append(top, element("p", "nl1-event-detail", live.detail));
    const core = element("div", "nl1-live-part nl1-live-core");
    core.append(element("p", "nl1-live-kicker", live.core_title), element("p", "nl1-event-note", live.core));
    const work = element("div", "nl1-live-part nl1-live-work");
    work.append(element("p", "nl1-live-kicker", live.work_title));
    for (const fact of live.facts || []) work.append(element("p", "nl1-event-note", fact));
    const timing = element("ul", "nl1-missing nl1-subset-timing");
    for (const line of live.timing || []) timing.append(element("li", "", line));
    work.append(element("p", "nl1-event-detail", live.timing_title), timing, element("p", "nl1-event-note", live.timing_note));
    const bench = element("div", "nl1-live-part nl1-live-bench");
    bench.append(element("p", "nl1-live-kicker", live.bench_title));
    const rows = element("ul", "nl1-bench");
    for (const row of live.bench || []) {
      const item = element("li", "nl1-bench-row");
      const head = element("p", "nl1-bench-head");
      head.append(element("strong", "", row.name), element("span", "nl1-bench-tag", row.tag));
      item.append(head, element("p", "nl1-bench-time", row.time), element("p", "nl1-event-note", row.note));
      rows.append(item);
    }
    bench.append(rows, element("p", "nl1-event-note", live.bench_note));
    const kept = element("div", "nl1-live-part nl1-live-misses");
    const misses = element("ul", "nl1-missing");
    for (const line of live.misses || []) misses.append(element("li", "", line));
    kept.append(element("p", "nl1-live-kicker", live.misses_title), misses);
    const more = element("details", "nl1-subset-more");
    more.append(element("summary", "", live.history_label), element("p", "nl1-event-note", live.history));
    const scope = element("details", "nl1-subset-more");
    scope.append(element("summary", "", live.more_label), element("p", "nl1-event-note", live.scope));
    kept.append(more, scope);
    card.append(core, work, bench, kept);
    const links = element("p", "citations");
    for (const id of live.source_ids || []) {
      const source = sourceById.get(id);
      if (source) links.append(sourceLink(source.title.split(" · ")[0], source.url));
    }
    if (links.childElementCount) card.append(links);
    grid.append(card);
  }
  // v72: the bare 36 / 87 q q̄ s-channel subset evaluated at new momenta (9f9503bd), beside the fresh-point card. One measured
  // shared-host run of that source is shown with its scope. It is not an end-to-end time and changes no status or count.
  const subset = spec.subset;
  if (subset) {
    const card = element("article", "nl1-event nl1-subset");
    card.dataset.event = "subset";
    const top = element("div", "nl1-event-head");
    const chip = element("span", "status-chip status-" + subset.verdict);
    statusContents(chip, subset.verdict);
    chip.lastChild.textContent = subset.verdict_label;
    top.append(element("strong", "", subset.label), chip);
    card.append(top, element("p", "nl1-event-detail", subset.detail));
    for (const fact of subset.facts || []) card.append(element("p", "nl1-event-note", fact));
    const timing = element("ul", "nl1-missing nl1-subset-timing");
    for (const line of subset.timing || []) timing.append(element("li", "", line));
    card.append(element("p", "nl1-event-detail", subset.timing_title), timing, element("p", "nl1-event-note", subset.timing_note));
    const more = element("details", "nl1-subset-more");
    more.append(element("summary", "", subset.more_label), element("p", "nl1-event-note", subset.checks),
      element("p", "nl1-event-note", subset.scope));
    card.append(more);
    const links = element("p", "citations");
    for (const id of subset.source_ids || []) {
      const source = sourceById.get(id);
      if (source) links.append(sourceLink(source.title.split(" · ")[0], source.url));
    }
    if (links.childElementCount) card.append(links);
    grid.append(card);
  }
  box.append(grid);
  const history = timingHistory(spec.timing_history);
  if (history) box.append(history);
  return box;
}

// v76 (owner question, 17 Dec 2026): what the changing-momenta q q̄ nₗ¹ calculation can and cannot do, at a glance. Two short
// lists, the three kinds of timing (differential matrices, transport, real integrals), one cost table with first and warm values,
// the process and the outcome of each row (never added up), why no full cost exists, dated progress by topic and the kept
// constraints. Private diagnostic tests only: the card sets no status and moves no count.
// v77 (live review, 17 Dec 2026): no blanket "first, with setup" column. Each row names its own setup, its first call in a fresh
// process, its later or shared-process calls and what its time covers, in the table header and in the stacked phone labels alike.
const COST_COLUMNS = [["what", "What was timed"], ["kind", "Kind"], ["process", "Process"], ["clock", "Clock"], ["setup", "Setup"],
  ["first", "First, fresh process"], ["warm", "Later or shared process"], ["covers", "What the time covers"], ["outcome", "Outcome"]];
const LEAD_COLUMNS = [["step", "Operation"], ["event", "Event"], ["wall", "Wall time"], ["outcome", "Outcome"]];

function costTable(rows, title, columns = COST_COLUMNS) {
  const table = element("table");
  table.append(element("caption", "sr-only", title));
  const head = table.createTHead().insertRow();
  for (const [, label] of columns) {
    const th = element("th", "", label);
    th.scope = "col";
    head.append(th);
  }
  const body = table.createTBody();
  for (const row of rows) {
    const tr = body.insertRow();
    for (const [key, label] of columns) {
      const td = tr.insertCell();
      td.dataset.label = label;
      td.append(row[key] ?? "—");
      if (key === "first" || key === "warm" || key === "wall") td.className = "th-value";
      if (key === "outcome" && /^(failed|refused)/i.test(row.outcome || "")) td.className = "th-failed";
    }
  }
  return table;
}

function changingMomentaCard(spec) {
  if (!spec || !Array.isArray(spec.costs) || !spec.costs.length) return null;
  const card = element("article", "nl1-event nl1-changing");
  card.id = "changing-momenta";
  card.dataset.event = "changing-momenta";
  const top = element("div", "nl1-event-head");
  const chip = element("span", "status-chip status-" + spec.verdict);
  statusContents(chip, spec.verdict);
  chip.lastChild.textContent = spec.verdict_label;
  const heading = element("h4", "nl1-changing-title", spec.label);
  heading.id = "changing-momenta-title";
  card.setAttribute("aria-labelledby", heading.id);
  const asOf = new Date(spec.as_of + "T00:00:00Z");
  top.append(heading, chip, element("span", "nl1-asof", "As of " + (Number.isNaN(asOf.getTime()) ? spec.as_of : dateFormat.format(asOf))));
  card.append(top, element("p", "nl1-event-detail", spec.detail));
  // v77: the latest measured run leads, one row per operation with its own clock boundary, then the scope notes.
  if (Array.isArray(spec.lead_rows) && spec.lead_rows.length) {
    const lead = element("section", "timing-history nl1-costs nl1-lead");
    const leadTitle = element("h5", "nl1-live-kicker", spec.lead_title);
    leadTitle.id = "changing-momenta-lead";
    lead.setAttribute("aria-labelledby", leadTitle.id);
    const notes = element("ul", "nl1-missing");
    for (const line of spec.lead_notes || []) notes.append(element("li", "", line));
    lead.append(leadTitle, element("p", "nl1-event-note", spec.lead), costTable(spec.lead_rows, spec.lead_title, LEAD_COLUMNS), notes);
    card.append(lead);
  }
  // v79: new private progress follows the latest run, in plain words with its limits and clocks, visible without a click.
  if (Array.isArray(spec.news_items) && spec.news_items.length) {
    const news = element("section", "nl1-live-part nl1-news");
    const newsTitle = element("h5", "nl1-live-kicker", spec.news_title);
    newsTitle.id = "changing-momenta-news";
    news.setAttribute("aria-labelledby", newsTitle.id);
    const list = element("dl", "nl1-kind-list");
    for (const item of spec.news_items) {
      const group = element("div");
      group.append(element("dt", "", item.topic), element("dd", "", item.text));
      list.append(group);
    }
    news.append(newsTitle, element("p", "nl1-event-note", spec.news_lead), list);
    if (spec.news_models) news.append(element("p", "nl1-news-models", spec.news_models));
    card.append(news);
  }
  // v78: a newly public package follows the latest run, with its tests, refusals, limits and clocks visible without a click.
  if (Array.isArray(spec.public_items) && spec.public_items.length) {
    const pub = element("section", "nl1-live-part nl1-public");
    const pubTitle = element("h5", "nl1-live-kicker", spec.public_title);
    pubTitle.id = "changing-momenta-public";
    pub.setAttribute("aria-labelledby", pubTitle.id);
    const list = element("dl", "nl1-kind-list");
    for (const item of spec.public_items) {
      const group = element("div");
      group.append(element("dt", "", item.topic), element("dd", "", item.text));
      list.append(group);
    }
    pub.append(pubTitle, element("p", "nl1-event-note", spec.public_lead), list);
    if (Array.isArray(spec.public_links) && spec.public_links.length) {
      const links = element("p", "nl1-public-links");
      for (const link of spec.public_links) links.append(sourceLink(link.label, link.url), " ");
      pub.append(links);
    }
    card.append(pub);
  }
  const lists = element("div", "nl1-cando");
  for (const [key, title, tone] of [["can", spec.can_title, "yes"], ["cannot", spec.cannot_title, "no"]]) {
    const part = element("div", "nl1-live-part nl1-cando-" + tone);
    const list = element("ul", "nl1-missing");
    for (const line of spec[key] || []) list.append(element("li", "", line));
    part.append(element("p", "nl1-live-kicker", title), list);
    lists.append(part);
  }
  card.append(lists);
  const kinds = element("div", "nl1-live-part nl1-kinds");
  kinds.append(element("p", "nl1-live-kicker", spec.kinds_title));
  const kindList = element("dl", "nl1-kind-list");
  for (const kind of spec.kinds || []) {
    const group = element("div");
    group.append(element("dt", "", kind.name), element("dd", "", kind.text));
    kindList.append(group);
  }
  kinds.append(kindList);
  card.append(kinds);
  const costs = element("section", "timing-history nl1-costs");
  const costTitle = element("h5", "nl1-live-kicker", spec.cost_title);
  costTitle.id = "changing-momenta-costs";
  costs.setAttribute("aria-labelledby", costTitle.id);
  const scroll = element("div", "");
  scroll.append(costTable(spec.costs, spec.cost_title));
  costs.append(costTitle, element("p", "nl1-event-note", spec.cost_note), scroll);
  card.append(costs);
  const why = element("div", "nl1-live-part nl1-why");
  why.append(element("p", "nl1-live-kicker", spec.why_title), element("p", "nl1-event-note", spec.why));
  card.append(why);
  // v77: dated limits from the independent reviews, visible without a click.
  if (Array.isArray(spec.limits) && spec.limits.length) {
    const limits = element("div", "nl1-live-part nl1-limits");
    const list = element("dl", "nl1-kind-list");
    for (const item of spec.limits) {
      const group = element("div");
      group.append(element("dt", "", item.topic), element("dd", "", item.text));
      list.append(group);
    }
    limits.append(element("p", "nl1-live-kicker", spec.limits_title), list);
    card.append(limits);
  }
  if (Array.isArray(spec.progress) && spec.progress.length) {
    const progress = element("details", "nl1-subset-more");
    const list = element("dl", "nl1-kind-list");
    for (const item of spec.progress) {
      const group = element("div");
      group.append(element("dt", "", item.topic), element("dd", "", item.text));
      list.append(group);
    }
    progress.append(element("summary", "", spec.progress_title), list);
    card.append(progress);
  }
  const kept = element("details", "nl1-subset-more");
  const keptList = element("ul", "nl1-missing");
  for (const line of spec.kept || []) keptList.append(element("li", "", line));
  kept.append(element("summary", "", spec.kept_title), keptList);
  card.append(kept);
  return card;
}

// v75: dated timing history of the q q̄ nₗ¹ driver runs and separately timed parts. One row per measurement with its date,
// event, run, clock (wall or CPU) and outcome. Rows are never added up; failed or refused rows stay with their reason.
function timingHistory(spec) {
  if (!spec || !Array.isArray(spec.rows) || !spec.rows.length) return null;
  const wrap = element("section", "timing-history");
  wrap.id = "timing-history";
  const title = element("h4", "nl1-live-kicker", spec.title);
  title.id = "timing-history-title";
  wrap.setAttribute("aria-labelledby", title.id);
  wrap.append(title, element("p", "nl1-event-note", spec.note));
  const table = element("table");
  table.append(element("caption", "sr-only", spec.title));
  const columns = [["date", "Date"], ["run", "Run"], ["event", "Event"], ["role", "What was timed"], ["clock", "Clock"], ["value", "Time"], ["outcome", "Outcome"]];
  const head = table.createTHead().insertRow();
  for (const [, label] of columns) {
    const th = element("th", "", label);
    th.scope = "col";
    head.append(th);
  }
  const body = table.createTBody();
  for (const row of spec.rows) {
    const tr = body.insertRow();
    tr.dataset.run = row.run;
    for (const [key, label] of columns) {
      const td = tr.insertCell();
      td.dataset.label = label;
      if (key === "date") {
        const date = new Date(row.date + "T00:00:00Z");
        td.append(Number.isNaN(date.getTime()) ? row.date : dateFormat.format(date));
      } else td.append(row[key] ?? "—");
      if (key === "value") td.className = "th-value";
      if (key === "outcome" && /^(failed|refused)/i.test(row.outcome || "")) td.className = "th-failed";
    }
  }
  const scroll = element("div", "");
  scroll.append(table);
  wrap.append(scroll);
  if (spec.scope) wrap.append(element("p", "nl1-event-note", spec.scope));
  return wrap;
}

function renderCoverage() {
  const matrices = byId("matrices");
  let initial;
  coverageControls(snapshot.remaining);
  const nl1Box = byId("nl1-events");
  const nl1Block = nl1Box && nl1EventsBlock(snapshot.livered?.nl1_events);
  if (nl1Block) {
    nl1Box.replaceChildren(nl1Block);
    nl1Box.hidden = false;
  }
  workflowStrip(snapshot.remaining?.families?.pipeline?.strategy);
  for (const [channel, name] of channels) {
    const matrix = element("article", "matrix");
    matrix.dataset.channel = channel;
    const header = element("div", "matrix-heading");
    const equation = element("span", "channel-process", channel === "gg" ? "gg → tt̄H" : "qq̄ → tt̄H");
    const titleGroup = element("div", "matrix-title");
    titleGroup.append(element("h3", "", name), element("span", "matrix-event", coverageViews[coverageView].label));
    header.append(titleGroup, equation);
    const table = element("table");
    table.append(element("caption", "sr-only", name + ", finite coefficients by light-flavour power"));
    const top = table.createTHead().insertRow();
    for (const label of ["Contribution", ...flavours.values()]) {
      const column = element("th", "", label);
      column.scope = "col";
      top.append(column);
    }
    const body = table.createTBody();
    for (const [observable, observableName] of observables) {
      const row = body.insertRow();
      const heading = element("th", "", observableName);
      heading.scope = "row";
      row.append(heading);
      for (const [flavour, flavourName] of flavours) {
        const record = snapshot.milestones.find(item => item.channel === channel && item.observable === observable && item.flavour === flavour);
        const cell = row.insertCell();
        if (!record) {
          cell.textContent = "—";
          cell.setAttribute("aria-label", "No record");
          continue;
        }
        const button = element("button", "status-button");
        button.type = "button";
        button.dataset.cell = record.id;
        button.setAttribute("aria-controls", "coefficient-detail");
        button.setAttribute("aria-pressed", "false");
        button.addEventListener("click", () => selectCoefficient(record, button, true));
        const census = observable === "two_loop_born" ? remainingCensus.get(record.id) : null;
        const other = element("span", "cell-ledger");
        const entry = {record, button, other, labels: [name, observableName, flavourName],
          event: eventStatus(record, census, snapshot.livered)};
        coverageEntries.push(entry);
        paintCoverageCell(entry);
        cell.append(button, other);
        const target = remainingTargets.get(record.id);
        if (target) {
          const link = element("a", "cell-breakdown", "Breakdown");
          link.href = "#" + target.anchor;
          link.setAttribute("aria-label", [name, observableName, flavourName, "remaining-work breakdown"].join(", "));
          cell.append(link);
        }
        if (census) cell.append(cellTracker(census, [name, observableName, flavourName].join(", ")));
        if (!initial || (channel === "gg" && observable === "double_virtual" && flavour === "n_l^1")) initial = [record, button];
      }
    }
    matrix.append(header, table, timingBlock(channel));
    matrices.append(matrix);
  }
  if (initial) selectCoefficient(initial[0], initial[1], false);
  const viewNoteNode = coverageNoteNode || byId("coverage-view-note");
  if (viewNoteNode) viewNoteNode.textContent = viewNote(coverageView);
  if (remainingCensus.size) {
    const legend = byId("tracker-legend");
    legend.append(element("span", "tracker-legend-label", "Graph counts in Born × two-loop cells with a census:"));
    for (const state of workStates) {
      const item = element("span", "tracker-legend-item");
      item.append(element("span", "work-swatch work-" + state), element("span", "", workStateNames[state]));
      legend.append(item);
    }
    legend.hidden = false;
  }
}

// The graph count tracker inside a coverage cell. Its numbers are the graph-by-graph section's own tally
// (snapshot.remaining.cells), so the card and the section cannot disagree.
function cellTracker(cell, label) {
  const link = element("a", "cell-tracker");
  link.href = "#remaining-" + cell.cell;
  link.dataset.cell = cell.cell;
  link.dataset.total = String(cell.total.count);
  link.setAttribute("aria-label", label + ": " + workHeadline(cell.tally, "graphs") + ". Open the graph-by-graph breakdown");
  const counts = element("span", "cell-tracker-counts");
  for (const state of workStates) {
    const item = element("span", "cell-tracker-count" + (cell.tally[state] ? "" : " work-zero"));
    item.dataset.state = state;
    item.dataset.count = String(cell.tally[state]);
    item.title = workStateNames[state] + ": " + count(cell.tally[state]);
    item.append(element("span", "work-swatch work-" + state), element("span", "numeric", count(cell.tally[state])));
    counts.append(item);
  }
  const bar = progressBar(cell.tally, "");
  bar.classList.add("cell-tracker-bar");
  bar.removeAttribute("role");
  bar.removeAttribute("aria-label");
  bar.setAttribute("aria-hidden", "true");
  link.append(counts, element("span", "cell-tracker-total", "of " + count(cell.total.count) + " graphs"), bar);
  return link;
}

const workStates = ["complete", "partial", "in_progress", "not_started"];
const workStateNames = {complete: "Complete", partial: "Partial", in_progress: "In progress", not_started: "Not started"};
const ingredientKinds = {reduction: "Reduction", boundary: "Boundary", transport: "Transport", numerator: "Numerator",
  renormalisation: "Renormalisation", assembly: "Assembly"};
const remainingTargets = new Map();
const remainingCensus = new Map();

const count = value => Number(value).toLocaleString("en-GB");

function cellName(id, short = false) {
  const record = snapshot.milestones.find(item => item.id === id);
  if (!record) return id;
  const channel = short ? (record.channel === "gg" ? "gg" : "qq̄") : channels.get(record.channel);
  return [channel, flavours.get(record.flavour), observables.get(record.observable)].join(" · ");
}

function workHeadline(progress, unit) {
  const total = workStates.reduce((sum, state) => sum + progress[state], 0);
  return count(progress.complete) + " of " + count(total) + " " + unit + " complete, " + count(progress.partial) +
    " partial, " + count(progress.in_progress) + " in progress, " + count(progress.not_started) + " not started";
}

// Owner clarity pass (16 Dec 2026; review B2, B4, B5): current counts are derived from the per-graph census in data.json
// at render time. Prose written at earlier releases is never rewritten; where it quotes a count that the census no longer
// supports, it is shown as dated history beside the derived figure. The checks below compare numbers in one named field
// each (no page-wide text replacement) and only ever add a note.

const parseCount = text => Number(String(text).replace(/,/g, ""));

function censusTotals(remaining) {
  const cells = remaining?.cells || [];
  const sum = (list, pick) => list.reduce((acc, cell) => acc + pick(cell), 0);
  const flavour = power => {
    const list = cells.filter(cell => cell.flavour === power);
    return {complete: sum(list, cell => cell.tally.complete), total: sum(list, cell => cell.total.count),
      channels: list.map(cell => ({channel: cell.channel, complete: cell.tally.complete, total: cell.total.count,
        open: cell.total.count - cell.tally.complete, partial: cell.tally.partial}))};
  };
  const complete = sum(cells, cell => cell.tally.complete), total = sum(cells, cell => cell.total.count);
  return {complete, total, open: total - complete, nl1: flavour("n_l^1"), nl0: flavour("n_l^0")};
}

function openGraphNames(remaining, power) {
  const names = [];
  for (const cell of remaining?.cells || []) {
    if (cell.flavour !== power) continue;
    for (const family of cell.families || []) {
      for (const graph of family.graphs || []) if (graph.status !== "complete") names.push(graph.name || graph.id.slice(0, 8));
    }
  }
  return names;
}

const channelShort = channel => channel === "gg" ? "gg" : "q q̄";

// The LiveRed coverage KPI footer, from the census (it replaces a hand-written footer that still listed two open nₗ¹ graphs).
function nl1KpiNote(remaining, milestones) {
  const totals = censusTotals(remaining);
  const parts = [];
  const nl1 = totals.nl1;
  if (nl1.total) {
    const open = nl1.total - nl1.complete;
    const names = openGraphNames(remaining, "n_l^1");
    parts.push(open === 0 ? "nₗ¹: all " + count(nl1.total) + " graphs public at the archived 500 GeV event, none open"
      : "nₗ¹: " + count(open) + " graph" + (open === 1 ? "" : "s") + " open" + (names.length && names.length <= 6 ? " (" + names.join(", ") + ")" : ""));
  }
  const nl2 = (milestones || []).filter(row => row.flavour === "n_l^2" && row.observable === "double_virtual");
  if (nl2.length) parts.push("nₗ² double virtual " + (nl2.every(row => row.status === "complete") ? "complete in " + (nl2.length === 2 ? "both channels" : "every channel") : "not complete in every channel"));
  const nl0 = totals.nl0;
  if (nl0.total) {
    parts.push("nₗ⁰: " + count(nl0.total - nl0.complete) + " graphs open (" + nl0.channels.map(item => channelShort(item.channel) + " " + count(item.open) +
      (item.partial ? " incl. " + count(item.partial) + " partial" : "")).join(", ") + ")");
  }
  return parts.join("; ") + ". Counted from the public per-graph census.";
}

// "N of [the] M" phrases in one text whose M is the family size: the counts a release note quoted for that family.
function quotedFractions(text, whole) {
  const found = [];
  for (const match of String(text || "").matchAll(/\b(\d[\d,]*) of (?:the )?(\d[\d,]*)\b/g)) {
    if (parseCount(match[2]) === whole) found.push({text: match[0], part: parseCount(match[1])});
  }
  return found;
}

// A diagram class (topology family of one cell): the lead clause comes from its tally; the recorded "Remains" prose is
// history. "In review" / "In production" tags are shown as current only while the tally has graphs in progress.
function classSummary(family) {
  const progress = family.progress;
  const open = family.count - progress.complete;
  const split = [["partial", "partial"], ["in_progress", "in progress"], ["not_started", "not started"]]
    .filter(([state]) => progress[state]).map(([state, word]) => count(progress[state]) + " " + word);
  const lead = count(progress.complete) + " of " + count(family.count) + " complete · " + count(open) + " open" + (split.length ? " (" + split.join(", ") + ")" : "");
  const active = progress.in_progress > 0;
  return {lead, open, stale: quotedFractions(family.remains, family.count).filter(item => item.part !== progress.complete),
    activeTags: active ? family.tags || [] : [], recordedTags: active ? [] : family.tags || []};
}

// Pipeline stage of a maximal integral family. "not started" in data.json means no family-wide public stage record;
// when graphs of the family are public through graph-level releases, that is shown as "no family-level record"
// (unreported in this snapshot), never as a completed or a not-started stage.
function stageView(family, state) {
  if (state === "not started" && family.progress.complete > 0) return {state: "no family-level record", kind: "unreported"};
  return {state, kind: "recorded"};
}

// Work recorded in flight on a maximal family: kept current only while the family still has graphs to finish.
function flightSplit(family) {
  const items = family.in_flight || [];
  const done = family.count > 0 && family.progress.complete === family.count;
  return {current: done ? [] : items, archived: done ? items : []};
}

// Counts of maximal families quoted in one text ("M8fe7e9b8b1 … 86 public … 54 open") that match neither the family's
// public total nor its public count in any one cell at this snapshot.
function staleFamilyCounts(text, families) {
  const out = [];
  const source = String(text || "");
  const ids = /\bM[0-9a-f]{10}\b/g;
  for (const match of source.matchAll(ids)) {
    const family = families.get(match[0]);
    if (!family || out.some(item => item.id === family.id)) continue;
    const rest = source.slice(match.index + match[0].length, match.index + match[0].length + 260);
    const next = rest.search(/\bM[0-9a-f]{10}\b/);
    const span = next >= 0 ? rest.slice(0, next) : rest;
    // "N public" or "N graphs public", but not the denominator of a ratio such as "196 / 214 public".
    const quoted = /(?<!\/\s?)\b(\d[\d,]*) (?:graphs )?public\b/.exec(span);
    if (!quoted) continue;
    const value = parseCount(quoted[1]);
    const byCell = Object.entries(family.by_cell || {}).map(([cell, entry]) => ({cell, complete: entry.progress.complete, total: entry.graphs}));
    if (value === family.progress.complete || byCell.some(entry => entry.complete === value)) continue;
    out.push({id: family.id, quoted: value, complete: family.progress.complete, total: family.count,
      open: family.count - family.progress.complete, byCell});
  }
  return out;
}

function staleFamilyNote(stale, asOf) {
  const when = asOf?.origin_main ? " at " + asOf.origin_main.slice(0, 8) + (asOf.utc ? " (" + asOf.utc.slice(0, 10) + ")" : "") : "";
  return "Current census" + when + ": " + stale.map(item => item.id + " " + count(item.complete) + " / " + count(item.total) + " public" +
    (item.byCell.length ? " (" + item.byCell.map(entry => channelShort(entry.cell.split("-")[0]) + " " + count(entry.complete) + " / " + count(entry.total)).join(", ") + ")" : "") +
    ", " + count(item.open) + " open; the text above quotes " + count(item.quoted) + " public as written then").join(". ") + ".";
}

// "the 441-graph gg nₗ¹ sum": a graph count of the gg nₗ¹ sum quoted in one text, against the census of that cell.
function staleGraphSum(text, remaining) {
  const match = /\b(\d[\d,]*)-graph (?:partial )?(?:gg nₗ¹|gg n_l\^1)/.exec(String(text || ""));
  const cell = (remaining?.cells || []).find(item => item.cell === "gg-two_loop_born-1");
  if (!match || !cell) return null;
  const quoted = parseCount(match[1]);
  if (quoted === cell.total.count) return null;
  return {quoted, complete: cell.tally.complete, total: cell.total.count};
}

function staleGraphSumNote(stale) {
  return "Dated: recorded on the " + count(stale.quoted) + "-graph partial gg nₗ¹ sum; the current census counts " + count(stale.complete) +
    " / " + count(stale.total) + " gg nₗ¹ graphs public.";
}

// The family-scoping caveat that ends "so N are open now": a running tally of one grouping refresh.
function runningTally(caveat, totals) {
  const match = /\bso (\d[\d,]*) are open now\b/.exec(String(caveat || ""));
  if (!match) return null;
  const dates = [...String(caveat).matchAll(/\b(\d{1,2}) (Dec|Nov) (\d{4})\b/g)].map(item => item[0]);
  return {quoted: parseCount(match[1]), open: totals.open, total: totals.total, stale: parseCount(match[1]) !== totals.open,
    first: dates[0] || null, last: dates.at(-1) || null};
}

function historyDisclosure(label, ...nodes) {
  const log = element("details", "release-log history-log");
  log.append(element("summary", "", label), ...nodes);
  return log;
}

function progressBar(progress, label, large = false) {
  const total = workStates.reduce((sum, state) => sum + progress[state], 0);
  const bar = element("div", large ? "work-bar work-bar-large" : "work-bar");
  bar.setAttribute("role", "img");
  bar.setAttribute("aria-label", label);
  for (const state of workStates) {
    if (!progress[state]) continue;
    const segment = element("span", "work-segment work-" + state);
    segment.style.width = (100 * progress[state] / total) + "%";
    segment.title = workStateNames[state] + ": " + count(progress[state]);
    bar.append(segment);
  }
  return bar;
}

function progressLegend(progress) {
  const list = element("ul", "work-legend");
  list.setAttribute("aria-hidden", "true");
  for (const state of workStates) {
    const item = element("li", progress[state] ? "" : "work-zero");
    item.append(element("span", "work-swatch work-" + state), element("span", "", workStateNames[state]),
      element("span", "numeric", count(progress[state])));
    list.append(item);
  }
  return list;
}

// In progress splits into graphs whose value is computed and waits on review or release, and graphs still being computed.
const productionNote = "production running";

function inProgressSplit(graphs) {
  const split = {computed: 0, production: 0, partialInFlight: 0, partialSince: null};
  for (const graph of graphs || []) {
    if (graph.status === "in_progress") split[graph.note === productionNote ? "production" : "computed"] += 1;
    else if (graph.status === "partial" && graph.waits_on) {
      split.partialInFlight += 1;
      if (graph.since && (!split.partialSince || graph.since < split.partialSince.since)) split.partialSince = graph;
    }
  }
  return split;
}

function splitText(split) {
  const parts = [];
  if (split.computed) parts.push(count(split.computed) + " computed, awaiting review or release");
  if (split.production) parts.push(count(split.production) + " being computed");
  return parts.join("; ");
}

function flightLine(split) {
  const parts = [];
  const total = split.computed + split.production;
  if (total) parts.push(count(total) + " in progress: " + splitText(split));
  if (split.partialInFlight) parts.push(count(split.partialInFlight) + " partial graph" + (split.partialInFlight === 1 ? " has" : "s have") +
    " further work recorded" + (split.partialSince ? " (since " + sinceText(split.partialSince) + ")" : ""));
  return parts.join(". ");
}

function workChip(state) {
  const chip = element("span", "work-chip");
  chip.append(element("span", "work-swatch work-" + state), element("span", "", workStateNames[state] || state));
  return chip;
}

function pinnedLink(label, url, commit) {
  const link = sourceLink(label, url);
  if (commit) link.title = "Pinned to commit " + commit.slice(0, 12);
  return link;
}

function workList(items, render) {
  if (!items?.length) return element("span", "work-none", "None recorded");
  const list = element("ul", "work-items");
  for (const item of items) list.append(render(item));
  return list;
}

function publicItem(item) {
  const entry = element("li");
  entry.append(pinnedLink(item.what, item.url, item.commit));
  const notes = element("span", "work-note");
  if (item.scope) notes.append(item.scope + " · ");
  const paths = item.paths || [];
  if (!paths.length) notes.append("commit " + item.commit.slice(0, 8));
  paths.forEach((path, index) => {
    if (index) notes.append(", ");
    notes.append(index ? pinnedLink(path.path, path.url, item.commit) : path.path);
  });
  if (paths.length) notes.append(" @ " + item.commit.slice(0, 8));
  if (item.board_post) notes.append(" · board post #" + item.board_post);
  entry.append(notes);
  return entry;
}

function sourceItems(sources, privateCount = 0) {
  const list = workList(sources, source => {
    const entry = element("li");
    entry.append(pinnedLink(source.path, source.url, source.commit));
    entry.append(element("span", "work-note", [source.how_counted, "@ " + source.commit.slice(0, 8)].filter(Boolean).join(" · ")));
    return entry;
  });
  if (privateCount) {
    list.append(element("li", "work-none", "Also " + privateCount + " private evidence file" + (privateCount === 1 ? "" : "s") + " (not public, not linked)"));
  }
  return list;
}

const tagNames = {in_review: "In review", in_production: "In production"};

function tagChip(tag) {
  return element("span", "family-tag tag-" + tag, tagNames[tag] || tag);
}

function flightItem(item) {
  const entry = element("li", "", item.what);
  for (const tag of item.tags || []) entry.append(" ", tagChip(tag));
  return entry;
}

// Drawings arrive separately (drawings.json) after the cards and tables have rendered; data.json lists which graphs have one.
// v76: a status line in the gallery index says while they load, when they are in and, on failure, offers a retry in place.
let drawingStore = null;
let drawingsLoading = false;
let drawingsComplete = false;
const pendingDrawings = [];
const drawingFailedText = "The drawing could not be loaded. Use Try again in the gallery index or reload the page.";

function drawingStatus(state, text) {
  const line = byId("drawing-status");
  if (!line) return;
  line.dataset.state = state;
  line.replaceChildren(element("span", "", text));
  if (state === "failed") {
    const retry = element("button", "secondary-button", "Try again");
    retry.type = "button";
    retry.addEventListener("click", () => { void loadDrawings(); });
    line.append(" ", retry);
  }
}

function hasDrawing(graphId) {
  const remaining = snapshot.remaining;
  return Boolean(remaining.drawings?.[graphId] || remaining.drawing_ids?.includes(graphId));
}

function drawingSource(graphId) {
  const svg = (snapshot.remaining.drawings || drawingStore)?.[graphId];
  if (!svg) return null;
  // The page is light only; keep each drawing in its light colours whatever the viewer's preference.
  return svg.replace("@media (prefers-color-scheme:dark){.hkd{color:#e6e0ec}.hkd .hk-accent{stroke:#c4aee0}}", "");
}

function isWide(svg) {
  const box = /viewBox="[-\d.]+ [-\d.]+ ([\d.]+) ([\d.]+)"/.exec(svg || "");
  return Boolean(box) && Number(box[1]) > 2.1 * Number(box[2]);
}

function fillDrawing(image, svg) {
  if (isWide(svg)) image.classList.add("graph-wide");
  image.classList.remove("drawing-pending");
  image.removeAttribute("aria-busy");
  image.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svg);
}

// v77 (live review optional item): before announcing success, check that the fetched file holds an SVG drawing for every
// expected graph id. Missing ids keep their images pending, the status names how many are missing and offers a retry.
function missingDrawingIds(expected, drawings) {
  return (expected || []).filter(id => typeof drawings?.[id] !== "string" || !drawings[id].trimStart().startsWith("<svg"));
}

async function loadDrawings() {
  const remaining = snapshot.remaining;
  if (!remaining || remaining.drawings || !remaining.drawing_ids?.length || drawingsLoading || drawingsComplete) return;
  drawingsLoading = true;
  const total = count(remaining.drawing_ids.length);
  document.documentElement.dataset.drawings = "pending";
  drawingStatus("pending", "Loading " + total + " drawings. Cards and counts are already complete.");
  for (const image of pendingDrawings) {
    image.alt = image.dataset.alt || image.alt;
    image.setAttribute("aria-busy", "true");
  }
  try {
    const file = await fetchJSON("drawings.json", 90000);
    if (file.revision !== snapshot.snapshot.revision || typeof file.drawings !== "object") throw new Error("Drawings do not match the snapshot");
    const missing = missingDrawingIds(remaining.drawing_ids, file.drawings);
    drawingStore = file.drawings;
    for (const image of pendingDrawings.splice(0)) {
      const svg = drawingSource(image.dataset.graph);
      if (svg) {
        image.alt = image.dataset.alt || image.alt;
        fillDrawing(image, svg);
      } else pendingDrawings.push(image);
    }
    if (missing.length) {
      for (const image of pendingDrawings) {
        image.alt = drawingFailedText;
        image.removeAttribute("aria-busy");
      }
      document.documentElement.dataset.drawings = "failed";
      drawingStatus("failed", count(missing.length) + " of " + total + " drawings are missing from the loaded file. The others, the cards and the counts are shown.");
      return;
    }
    drawingsComplete = true;
    document.documentElement.dataset.drawings = "loaded";
    drawingStatus("loaded", "All " + total + " drawings loaded.");
  } catch {
    for (const image of pendingDrawings) {
      image.alt = drawingFailedText;
      image.removeAttribute("aria-busy");
    }
    document.documentElement.dataset.drawings = "failed";
    drawingStatus("failed", "The drawings could not be loaded on this connection. Cards and counts are unaffected.");
  } finally {
    drawingsLoading = false;
  }
}

function drawingImage(graph, family, className) {
  const svg = drawingSource(graph.id);
  const label = graph.name || graph.id;
  if (!svg && !hasDrawing(graph.id)) {
    const placeholder = element("div", className + " graph-missing");
    placeholder.setAttribute("role", "img");
    placeholder.setAttribute("aria-label", "No drawing yet for graph " + label);
    placeholder.append(element("span", "", "No drawing yet"));
    placeholder.title = snapshot.remaining.missing_drawings?.reason || "No drawing yet";
    placeholder.dataset.graph = graph.id;
    return placeholder;
  }
  const image = element("img", className + " drawing-pending");
  image.alt = "Drawing of graph " + label + ", a representative graph of " + family.title;
  image.dataset.alt = image.alt;
  image.decoding = "async";
  image.loading = "lazy";
  image.dataset.graph = graph.id;
  if (svg) fillDrawing(image, svg);
  else {
    image.setAttribute("aria-busy", "true");
    pendingDrawings.push(image);
  }
  return image;
}

function drawingFigure(graph, family) {
  const figure = element("figure", "graph-figure");
  const label = graph.name || graph.id;
  const caption = element("figcaption");
  caption.append(element("span", "graph-id", label), element("span", "", " representative graph"));
  if (graph.name) caption.append(element("span", "graph-hash", "stable id " + graph.id));
  if (graph.why) caption.append(element("span", "graph-why", graph.why));
  figure.append(drawingImage(graph, family, "graph-drawing"), caption);
  return figure;
}

// v75 (owner request, 17 Dec 2026): every family slot shows its representative drawings at first view, without a click,
// hover or disclosure. One card per family: the HEPKit drawing of each representative graph with its cell-qualified name
// and the start of its stable id, the family title (a link to the full record and graph list), its graph count and bar.
let slotOwnersCache = null;

function slotOwners() {
  if (slotOwnersCache) return slotOwnersCache;
  slotOwnersCache = new Map();
  const add = (graphId, label) => slotOwnersCache.set(graphId, [...(slotOwnersCache.get(graphId) || []), label]);
  const remaining = snapshot.remaining || {};
  for (const cell of remaining.cells || []) {
    for (const family of cell.families) for (const graph of family.representative_graphs) add(graph.id, family.title);
  }
  for (const family of remaining.families?.maximal_families || []) add(family.representative_graph.id, family.title);
  return slotOwnersCache;
}

function cellShort(id) {
  const record = snapshot.milestones.find(item => item.id === id);
  return record ? (record.channel === "gg" ? "gg" : "qq̄") + " " + flavours.get(record.flavour) : id;
}

function galleryCard(entry) {
  const card = element("article", "fg-card");
  card.dataset.family = entry.familyId;
  const thumbs = element("div", "fg-thumbs");
  for (const graph of entry.graphs) {
    const figure = element("figure", "fg-figure");
    const caption = element("figcaption", "fg-caption");
    caption.append(element("span", "graph-id", graph.name || graph.id.slice(0, 8)), element("span", "fg-cell", cellShort(graph.cell)),
      element("span", "fg-hash", "id " + graph.id.slice(0, 8)));
    caption.title = "Stable graph id " + graph.id + (graph.name ? "; the name " + graph.name + " is per cell" : "");
    const others = (slotOwners().get(graph.id) || []).filter(title => title !== entry.title);
    if (others.length) caption.append(element("span", "fg-also", "Same graph also represents " + others.join(", ")));
    // v78: the drawing sits in its own pan box. In the larger view on a phone it is drawn wider than the card and can be
    // moved sideways inside the box, so narrow screens get a real enlargement without page scroll.
    const pan = element("div", "fg-pan");
    pan.append(drawingImage(graph, {title: entry.title}, "fg-drawing"));
    figure.append(pan, caption);
    thumbs.append(figure);
  }
  const title = element("a", "fg-title", entry.title);
  title.href = "#" + entry.anchor;
  const meta = element("p", "fg-meta");
  meta.append(element("span", "numeric", count(entry.progress.complete) + " / " + count(entry.count)),
    " " + (entry.count === 1 ? "graph" : "graphs") + " complete" + (entry.extra ? " · " + entry.extra : ""));
  // v77 (live review optional item): a larger view of this card's drawings, for small internal labels on phones.
  const larger = element("button", "fg-larger", "Larger drawing");
  larger.type = "button";
  larger.setAttribute("aria-pressed", "false");
  larger.addEventListener("click", () => {
    const on = card.classList.toggle("fg-card-large");
    larger.setAttribute("aria-pressed", on ? "true" : "false");
    larger.textContent = on ? "Smaller drawing" : "Larger drawing";
    // v78: a scrollable pan box is reachable by keyboard and named only while the larger view is on.
    for (const pan of card.querySelectorAll(".fg-pan")) {
      if (on) {
        pan.tabIndex = 0;
        pan.setAttribute("role", "region");
        pan.setAttribute("aria-label", "Larger drawing, scroll sideways to see all of it");
      } else {
        pan.removeAttribute("tabindex");
        pan.removeAttribute("role");
        pan.removeAttribute("aria-label");
        pan.scrollLeft = 0;
      }
    }
  });
  card.append(thumbs, title, progressBar(entry.progress, entry.title + ": " + workHeadline(entry.progress, "graphs")), meta, larger);
  return card;
}

function familyGallery(entries, heading, note, id) {
  const section = element("section", "family-gallery");
  section.id = id;
  const title = element("h4", "fg-heading", heading);
  title.id = id + "-title";
  section.setAttribute("aria-labelledby", title.id);
  const grid = element("div", "fg-grid");
  grid.append(...entries.map(galleryCard));
  const back = element("a", "fg-back", "Back to the gallery index");
  back.href = "#gallery-index";
  section.append(title, element("p", "fg-note", note), grid, back);
  return section;
}

// v76 (live review, 17 Dec 2026): one jump index to the five family galleries, the timing tables and the changing-momenta card,
// with the drawing status line. Each gallery ends with a link back here.
function galleryIndex(remaining) {
  const nav = element("nav", "gallery-index");
  nav.id = "gallery-index";
  nav.setAttribute("aria-labelledby", "gallery-index-title");
  const title = element("h3", "fg-heading", "Jump to the drawings and timings");
  title.id = "gallery-index-title";
  const list = element("ul", "gallery-jumps");
  const add = (id, label, detail) => {
    if (!byId(id)) return;
    const item = element("li");
    const link = element("a", "", label);
    link.href = "#" + id;
    item.append(link);
    if (detail) item.append(element("span", "gallery-jump-detail", " " + detail));
    list.append(item);
  };
  for (const cell of remaining.cells || []) {
    add("gallery-" + cell.cell, cellShort(cell.cell) + " Born × two-loop", count(cell.families.length) + " families");
  }
  add("gallery-integral-families", "Integral families", count(remaining.families?.maximal_families?.length || 0) + " drawings");
  add("changing-momenta", "Changing momenta, what works", "");
  add("timing-history", "Timing history", "");
  const status = element("p", "drawing-status");
  status.id = "drawing-status";
  status.setAttribute("role", "status");
  status.dataset.state = drawingStore || remaining.drawings ? "loaded" : "waiting";
  status.textContent = drawingStore || remaining.drawings ? "Drawings loaded." : "Drawings load after the cards.";
  nav.append(title, list, status);
  return nav;
}

const groupTitles = new Map();
const graphIndex = [];

function sinceText(graph) {
  const date = new Date(graph.since + "T00:00:00Z");
  return Number.isNaN(date.getTime()) ? graph.since : dateFormat.format(date);
}

function waitsOn(graph) {
  if (!graph.waits_on) return element("span", "work-zero", "—");
  const text = element("span", "graph-waits");
  text.append(graph.waits_on, element("span", "work-note", "since " + sinceText(graph)));
  return text;
}

function integralFamily(graph) {
  if (!graph.integral_family) return element("span", "work-zero", graph.group ? "— (treated with its group)" : "—");
  const link = element("a", "graph-hash", graph.integral_family);
  link.href = "#maximal-" + graph.integral_family;
  link.addEventListener("click", () => {
    reveal(byId("maximal-" + graph.integral_family));
  });
  return link;
}

function stableId(graph) {
  const code = element("code", "graph-hash", graph.id.slice(0, 8));
  code.title = "Stable id " + graph.id;
  code.setAttribute("aria-label", "Stable id " + graph.id);
  return code;
}

function graphRowId(cellId, graph) {
  return "graph-" + cellId + "-" + graph.id;
}

function graphTable(family) {
  const wrapper = element("div", "graph-table-wrap");
  const table = element("table", "graph-table");
  table.append(element("caption", "", "All " + count(family.graphs.length) + " graphs of this family, least complete first"));
  const head = table.createTHead().insertRow();
  for (const label of ["Graph", "Status", "Treatment group", "Integral family", "Waits on", "Stable id"]) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  for (const graph of family.graphs) {
    const row = body.insertRow();
    row.id = graphRowId(family.cellId, graph);
    row.tabIndex = -1;
    row.insertCell().append(element("span", "graph-id", graph.name || "—"));
    const status = row.insertCell();
    status.append(workChip(graph.status));
    if (graph.note) status.append(element("span", "work-note", graph.note));
    row.insertCell().append(element("span", "graph-group", groupTitles.get(graph.group) || graph.group || "—"));
    row.insertCell().append(integralFamily(graph));
    row.insertCell().append(waitsOn(graph));
    row.insertCell().append(stableId(graph));
  }
  wrapper.append(table);
  return wrapper;
}

function showGraph(entry) {
  const details = byId("family-" + entry.cell + "-" + entry.family.id);
  if (!details) return;
  reveal(details);
  details.buildGraphs?.();
  const row = byId(graphRowId(entry.cell, entry.graph));
  if (!row) return;
  for (const old of document.querySelectorAll(".graph-found")) old.classList.remove("graph-found");
  row.classList.add("graph-found");
  row.scrollIntoView({block: "center"});
  row.focus({preventScroll: true});
}

function graphResult(entry) {
  const item = element("li", "graph-result");
  const head = element("div", "graph-result-head");
  head.append(element("span", "graph-id", entry.graph.name || entry.graph.id.slice(0, 8)), workChip(entry.graph.status),
    element("span", "graph-result-cell", cellName(entry.cell)));
  item.append(head);
  const facts = element("dl", "graph-result-facts");
  const fact = (label, value) => {
    const group = element("div");
    const description = element("dd");
    description.append(value);
    group.append(element("dt", "", label), description);
    facts.append(group);
  };
  fact("Family", element("span", "", entry.family.title));
  fact("Treatment group", element("span", "", groupTitles.get(entry.graph.group) || entry.graph.group || "—"));
  fact("Integral family", integralFamily(entry.graph));
  fact("Waits on", waitsOn(entry.graph));
  if (entry.graph.note) fact("Note", element("span", "", entry.graph.note));
  fact("Stable id", element("code", "graph-hash", entry.graph.id));
  item.append(facts);
  const button = element("button", "secondary-button", "Show in its family");
  button.type = "button";
  button.addEventListener("click", () => showGraph(entry));
  item.append(button);
  return item;
}

function graphSearch() {
  const box = element("div", "graph-search");
  box.id = "graph-search";
  const label = element("label", "graph-search-label", "Find a graph");
  label.htmlFor = "graph-search-input";
  const input = element("input");
  input.id = "graph-search-input";
  input.type = "search";
  input.autocomplete = "off";
  input.spellcheck = false;
  input.placeholder = "Name, e.g. D0544, or stable id";
  const hint = element("p", "work-note", "Searches all " + count(graphIndex.length) +
    " graphs of the four cells by name or by the start of the stable id. Names repeat across cells, so every result names its cell.");
  hint.id = "graph-search-hint";
  input.setAttribute("aria-describedby", hint.id);
  const status = element("p", "graph-search-status");
  status.setAttribute("role", "status");
  const results = element("ol", "graph-results");
  const limit = 12;
  const run = () => {
    const query = input.value.trim().toLowerCase();
    results.replaceChildren();
    if (!query) {
      status.textContent = "";
      return;
    }
    const exact = [], prefix = [];
    for (const entry of graphIndex) {
      const name = (entry.graph.name || "").toLowerCase();
      if (name === query || entry.graph.id === query) exact.push(entry);
      else if (name.startsWith(query) || query.length >= 4 && entry.graph.id.startsWith(query)) prefix.push(entry);
    }
    const found = [...exact, ...prefix];
    status.textContent = found.length ? count(found.length) + " graph" + (found.length === 1 ? "" : "s") + " found" +
      (found.length > limit ? "; the first " + limit + " are shown, type more to narrow" : "") : "No graph has this name or stable id.";
    results.append(...found.slice(0, limit).map(graphResult));
  };
  input.addEventListener("input", run);
  box.append(label, input, hint, status, results);
  return box;
}

function familyRecord(family, unit) {
  const details = element("details", "family");
  details.id = "family-" + family.cellId + "-" + family.id;
  details.dataset.family = family.id;
  const summary = element("summary");
  const drawn = family.representative_graphs.find(graph => graph.drawn) || family.representative_graphs[0];
  const thumb = element("span", "family-thumb");
  thumb.append(drawingImage(drawn, family, "family-drawing"));
  const name = element("span", "family-name");
  name.append(element("span", "family-title", family.title));
  const classView = classSummary(family);
  const remains = element("span", "family-remains");
  remains.dataset.derived = "tally";
  remains.append(element("span", "family-remains-label", "Now: "), classView.lead);
  name.append(remains);
  if (classView.activeTags.length) {
    const tags = element("span", "family-tags");
    for (const tag of classView.activeTags) tags.append(tagChip(tag));
    name.append(tags);
  }
  const size = element("span", "family-count");
  size.append(element("span", "numeric", count(family.count)), element("span", "family-unit", family.count === 1 ? unit.replace(/s$/, "") : unit));
  const state = element("span", "family-state");
  const headline = workHeadline(family.progress, unit);
  // No family-level state word: the four state words are defined per graph only (review finding 4).
  state.append(progressBar(family.progress, family.title + ": " + headline),
    element("span", "family-complete", count(family.progress.complete) + " of " + count(family.count) + " complete"));
  const flight = flightLine(inProgressSplit(family.graphs));
  if (flight) state.append(element("span", "family-flight", flight));
  const disclosure = element("span", "disclosure");
  disclosure.setAttribute("aria-hidden", "true");
  summary.append(thumb, name, size, state, disclosure);
  const body = element("div", "family-body");
  body.append(element("p", "family-headline", headline + "."), element("p", "family-description-full", family.description));
  const facts = element("dl", "work-facts");
  const fact = (label, value) => {
    const group = element("div");
    const description = element("dd");
    description.append(value);
    group.append(element("dt", "", label), description);
    facts.append(group);
  };
  fact("Public", workList(family.public, publicItem));
  const asOfDate = family.asOf?.utc ? dateFormat.format(new Date(family.asOf.utc)) : null;
  if (family.progress.in_progress > 0 || !family.in_flight?.length) {
    fact("In progress", workList(family.in_flight, flightItem));
  } else {
    // Work notes without a graph in progress in the tally: shown as recorded, with their tags as text (review B4).
    const notes = workList(family.in_flight, item => {
      const entry = element("li", "", item.what);
      if (item.tags?.length) entry.append(element("span", "work-note", "recorded as: " + item.tags.map(tag => (tagNames[tag] || tag).toLowerCase()).join(", ")));
      return entry;
    });
    const partialWaits = (family.graphs || []).filter(graph => graph.status === "partial" && graph.waits_on);
    const tallyNote = element("span", "work-note", "The graph tally has 0 graphs in progress" +
      (partialWaits.length ? "; " + partialWaits.map(graph => (graph.name || graph.id.slice(0, 8)) + " is partial since " + sinceText(graph)).join(", ") : "") +
      ". These notes set no graph state.");
    const wrap = element("div", "");
    wrap.append(notes, tallyNote);
    fact("Work notes" + (asOfDate ? " (inventory of " + asOfDate + ")" : ""), wrap);
  }
  fact("Now", element("span", "", classView.lead + (asOfDate ? " (census of " + asOfDate + ")" : "")));
  const recorded = element("div", "");
  if (classView.stale.length) {
    recorded.append(element("p", "work-note stale-count", "This text quotes " + classView.stale.map(item => "“" + item.text + "”").join(", ") +
      " from the release it names; the census counts " + count(family.progress.complete) + " of " + count(family.count) + " complete."));
  }
  recorded.append(element("p", "", family.remains));
  fact("Release notes", historyDisclosure("Recorded “Remains” text (cumulative release notes" + (asOfDate ? ", inventory of " + asOfDate : "") +
    "; counts quoted inside date from the release named)", recorded));
  fact("Needs", workList(family.needs, need => element("li", "", need)));
  fact("Counted from", sourceItems(family.sources, family.private_sources));
  const integral = integralFamilyLinks(family.graphs);
  if (integral) fact("Integral families", integral);
  body.append(facts);
  const others = family.representative_graphs.filter(graph => graph !== drawn);
  const gallery = element("div", "graph-gallery");
  for (const graph of [drawn, ...others]) gallery.append(drawingFigure(graph, family));
  body.append(gallery);
  details.append(summary, body);
  if (family.graphs?.length) {
    let built = false;
    details.buildGraphs = () => {
      if (!built) {
        built = true;
        body.append(graphTable(family));
      }
    };
    details.addEventListener("toggle", () => {
      if (details.open) details.buildGraphs();
    });
  }
  return details;
}

function asOfLine(asOf, prefix) {
  const line = element("p", "as-of");
  line.append(prefix + " as of ");
  line.append(timeElement(asOf.utc, true) || asOf.utc);
  line.append(", taken at origin/main ");
  const commit = sourceLink(asOf.origin_main.slice(0, 8), snapshot.snapshot.repository.replace(/\/$/, "") + "/commit/" + asOf.origin_main);
  commit.classList.add("revision");
  line.append(commit, ".");
  return line;
}

function remainingCell(cell, shared) {
  const card = element("article", "remaining-cell");
  card.id = "remaining-" + cell.cell;
  const header = element("div", "remaining-cell-head");
  const title = element("h3", "", cellName(cell.cell));
  title.id = card.id + "-title";
  card.setAttribute("aria-labelledby", title.id);
  // Every graph public at the archived event while the two-event catalogue status is not complete: say both (clarity B3).
  const allPublic = cell.total.count > 0 && cell.tally.complete === cell.total.count && cell.milestone_status !== "complete";
  const chip = element("span", "status-chip status-" + (allPublic ? "complete" : cell.milestone_status));
  statusContents(chip, allPublic ? "complete" : cell.milestone_status);
  chip.prepend(element("span", "sr-only", allPublic ? "At the archived 500 GeV event: " : "Coverage status: "));
  if (allPublic) chip.append(element("span", "", "at 500 GeV"));
  header.append(title, chip);
  if (allPublic) header.append(element("span", "cell-ledger-note", "Two-event ledger: " + (statusNames[cell.milestone_status] || cell.milestone_status)));
  card.append(header);
  const headline = workHeadline(cell.tally, cell.unit);
  card.append(element("p", "cell-headline", headline), progressBar(cell.tally, headline, true), progressLegend(cell.tally));
  const cellFlight = flightLine(inProgressSplit(cell.families.flatMap(family => family.graphs || [])));
  if (cellFlight) card.append(element("p", "cell-flight", cellFlight + "."));
  const notes = element("div", "cell-notes");
  notes.append(asOfLine(cell.as_of, "Inventory"));
  const total = element("p");
  total.append(count(cell.total.count) + " " + cell.unit + " in " + cell.families.length + " families, counted from ");
  total.append(pinnedLink(cell.total.source.path, cell.total.source.url, cell.total.source.commit));
  notes.append(total);
  const method = element("details", "cell-method");
  method.append(element("summary", "", "How this was counted" + (cell.caveats.length ? " and " + cell.caveats.length + " caveat" + (cell.caveats.length === 1 ? "" : "s") : "")));
  method.append(element("p", "", cell.total.how_counted));
  if (cell.unit_note) method.append(element("p", "", "Counting unit: " + cell.unit + ", " + cell.unit_note + "."));
  for (const caveat of cell.caveats) method.append(element("p", "caveat", caveat));
  notes.append(method);
  const list = element("div", "family-list");
  list.append(element("p", "family-order", "All " + cell.families.length + " families, least complete first, each with one representative drawing. Open a family for its other drawings, public results, work in progress and the list of its graphs."));
  list.append(...cell.families.map(family => familyRecord({...family, cellId: cell.cell, asOf: cell.as_of}, cell.unit)));
  const drawings = cell.families.reduce((sum, family) => sum + family.representative_graphs.length, 0);
  card.append(familyGallery(cell.families.map(family => ({
    familyId: family.id, anchor: "family-" + cell.cell + "-" + family.id, title: family.title, count: family.count,
    progress: family.progress, graphs: family.representative_graphs.map(graph => ({...graph, cell: cell.cell}))})),
  count(cell.families.length) + " families · " + count(drawings) + " representative drawings",
  "Each card shows the HEPKit drawings of the family's representative graphs, named as in this cell (the start of the stable id tells " +
    "graphs with the same name in other cells apart), and its graph count. Select a title for the family record and its list of graphs.",
  "gallery-" + cell.cell));
  const more = element("details", "cell-more");
  more.id = card.id + "-more";
  more.append(element("summary", "", "Family records: how the " + cell.families.length + " families were counted, their work and graph lists"), notes, list);
  card.append(more);
  return card;
}

// Open every closed <details> around a target (cell card, family, integral family) so a link or search result is visible.
function reveal(target) {
  let node = target?.closest("details");
  while (node) {
    node.open = true;
    node = node.parentElement?.closest("details");
  }
}

const shortObservables = {two_loop_born: "Born", one_loop_square: "one-loop square", double_virtual: "double virtual"};

function cellLink(id, compact = false) {
  const target = remainingTargets.get(id);
  const record = snapshot.milestones.find(item => item.id === id);
  const label = compact && record
    ? [record.channel === "gg" ? "gg" : "qq̄", flavours.get(record.flavour), shortObservables[record.observable]].join(" ")
    : cellName(id, true);
  const link = element("a", "cell-link", label);
  if (compact) link.setAttribute("aria-label", cellName(id));
  link.href = "#" + (target ? target.anchor : "coverage");
  return link;
}

function waitCard(wait, ingredientsById) {
  const card = element("article", "wait-card");
  card.id = "remaining-" + wait.cell;
  const header = element("div", "remaining-cell-head");
  const title = element("h4", "", cellName(wait.cell));
  header.append(title);
  const chip = element("span", "status-chip status-" + wait.milestone_status);
  statusContents(chip, wait.milestone_status);
  header.append(chip);
  card.append(header);
  const facts = element("dl", "work-facts");
  const add = (label, value) => {
    const group = element("div");
    const description = element("dd");
    description.append(...value);
    group.append(element("dt", "", label), description);
    facts.append(group);
  };
  const born = remainingTargets.get(wait.born.cell);
  add("Born × two-loop", [cellLink(wait.born.cell), " · " + statusNames[wait.born.status] +
    (born?.headline ? " · " + born.headline : "")]);
  add("One-loop square", [cellLink(wait.one_loop_square.cell), " · " + statusNames[wait.one_loop_square.status]]);
  const waiting = wait.ingredients.map(id => ingredientsById.get(id)).filter(Boolean);
  add("Ingredients", [waiting.length ? workList(waiting, item => {
    const entry = element("li");
    const link = element("a", "", item.title);
    link.href = "#ingredient-" + item.id;
    entry.append(link, element("span", "work-note", ingredientKinds[item.kind] + " · " + count(item.progress.complete) + " of " + count(item.count) + " " + item.unit + " complete"));
    return entry;
  }) : element("span", "work-none", "No ingredient is recorded as blocking this cell beyond its Born cell")]);
  card.append(facts);
  return card;
}

function ingredientTable(ingredients) {
  const wrapper = element("div", "ingredient-table-wrap");
  const table = element("table", "ingredient-table");
  table.append(element("caption", "sr-only", "Method view: remaining ingredients with counts by state, the cells they block and measured costs"));
  const head = table.createTHead().insertRow();
  for (const label of ["Ingredient", "Unit", ...workStates.map(state => workStateNames[state]), "Blocks", "Measured cost"]) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  for (const item of ingredients.rows) {
    const row = body.insertRow();
    row.id = "ingredient-" + item.id;
    const name = element("th");
    name.scope = "row";
    name.append(element("span", "ingredient-kind", ingredientKinds[item.kind]), element("span", "ingredient-title", item.title));
    name.append(progressBar(item.progress, item.title + ": " + workHeadline(item.progress, item.unit)));
    const toggle = element("button", "ingredient-toggle", "Details");
    toggle.type = "button";
    toggle.setAttribute("aria-expanded", "false");
    name.append(toggle);
    row.append(name);
    const unit = row.insertCell();
    unit.dataset.label = "Unit";
    unit.className = "ingredient-unit";
    unit.append(element("span", "numeric", count(item.count)), " " + item.unit);
    for (const state of workStates) {
      const cell = row.insertCell();
      cell.dataset.label = workStateNames[state];
      cell.className = "state-count" + (item.progress[state] ? "" : " work-zero");
      cell.append(element("span", "work-swatch work-" + state), element("span", "numeric", count(item.progress[state])));
    }
    const blocks = row.insertCell();
    blocks.dataset.label = "Blocks";
    blocks.className = "ingredient-blocks";
    for (const id of item.blocks_cells) blocks.append(cellLink(id, true));
    if (!item.blocks_cells.length) blocks.append(element("span", "work-none", "No cell recorded"));
    const cost = row.insertCell();
    cost.dataset.label = "Measured cost";
    const costLine = (entry, full) => {
      const line = element("li", entry.estimate ? "cost-estimate" : "");
      const value = element("data", "numeric", displayValue(entry.value, true) + " " + entry.unit);
      value.value = String(entry.value);
      line.append(value);
      if (entry.estimate) line.append(element("span", "estimate-tag", "Estimate"));
      line.append(element("span", full ? "work-note" : "work-note cost-scope", full ? entry.what + " · source: " + entry.source : entry.what));
      return line;
    };
    const costs = item.measured_cost;
    cost.append(costs.length ? workList(costs.slice(0, 2), entry => costLine(entry, false)) : element("span", "work-none", "Not measured"));
    if (costs.length > 2) cost.append(element("span", "work-note", "+ " + (costs.length - 2) + " more in details"));
    const detail = body.insertRow();
    detail.className = "ingredient-detail";
    detail.hidden = true;
    const detailCell = detail.insertCell();
    detailCell.colSpan = 9;
    detailCell.id = row.id + "-detail";
    toggle.setAttribute("aria-controls", detailCell.id);
    detailCell.append(element("p", "result-summary", item.description));
    const facts = element("dl", "work-facts");
    for (const [label, value] of [["Public", workList(item.public, publicItem)], ["In flight", workList(item.in_flight, flightItem)],
      ["Remains", element("span", "", item.remains)],
      ["Measured cost", costs.length ? workList(costs, entry => costLine(entry, true)) : element("span", "work-none", "Not measured")],
      ["Counted from", sourceItems(item.sources, item.private_sources)]]) {
      const group = element("div");
      const description = element("dd");
      description.append(value);
      group.append(element("dt", "", label), description);
      facts.append(group);
    }
    detailCell.append(facts);
    toggle.addEventListener("click", () => {
      detail.hidden = !detail.hidden;
      toggle.setAttribute("aria-expanded", String(!detail.hidden));
      toggle.textContent = detail.hidden ? "Details" : "Hide details";
    });
  }
  wrapper.append(table);
  return wrapper;
}

function prepareRemaining() {
  const remaining = snapshot.remaining;
  if (!remaining) return;
  for (const cell of remaining.cells) {
    remainingTargets.set(cell.cell, {anchor: "remaining-" + cell.cell, headline: workHeadline(cell.tally, cell.unit)});
    remainingCensus.set(cell.cell, cell);
  }
  for (const wait of remaining.double_virtual || []) {
    remainingTargets.set(wait.cell, {anchor: "remaining-" + wait.cell, headline: "waits on " + cellName(wait.born.cell, true)});
  }
}

// The release that completed a cell: its README among the milestone sources, else its first source.
function releaseSource(cell) {
  const record = snapshot.milestones.find(item => item.id === cell);
  const sources = (record?.source_ids || []).map(id => snapshot.sources.find(source => source.id === id)).filter(Boolean);
  return sources.find(source => /README\.md$/.test(source.url || "")) || sources[0] || null;
}

function overviewTable(remaining) {
  const wrapper = element("div", "overview-wrap");
  const table = element("table", "overview-table");
  table.append(element("caption", "sr-only", "Born × two-loop cells: graphs by state"));
  const head = table.createTHead().insertRow();
  for (const label of ["Cell", "Graphs", "Progress", ...workStates.map(state => workStateNames[state])]) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  for (const row of remaining.overview) {
    const line = body.insertRow();
    line.dataset.cell = row.cell;
    const name = element("th");
    name.scope = "row";
    const target = remainingTargets.get(row.cell);
    const label = cellName(row.cell, true);
    if (target) {
      const link = element("a", "cell-link", label);
      link.href = "#" + target.anchor;
      name.append(link);
    } else {
      name.append(element("span", "cell-link", label));
    }
    if (row.as_of) {
      const when = element("span", "work-note");
      when.append("as of ", timeElement(row.as_of.utc) || row.as_of.utc.slice(0, 10), ", origin/main ");
      const commit = sourceLink(row.as_of.origin_main.slice(0, 8), snapshot.snapshot.repository.replace(/\/$/, "") + "/commit/" + row.as_of.origin_main);
      commit.classList.add("revision");
      when.append(commit);
      name.append(when);
    }
    line.append(name);
    const total = line.insertCell();
    total.dataset.label = "Graphs";
    total.className = "overview-total";
    const bar = line.insertCell();
    bar.dataset.label = "Progress";
    bar.className = "overview-bar";
    if (row.tally) {
      line.dataset.total = String(row.total);
      total.append(element("span", "numeric", count(row.total)));
      bar.append(progressBar(row.tally, label + ": " + workHeadline(row.tally, "graphs"), true));
      if (row.gauge_dependent) {
        const gauge = row.gauge_dependent;
        const marker = element("span", "gauge-marker", "◆ Complete includes gauge-dependent subsets (up to " +
          count(gauge.complete_upper) + " of " + count(row.tally.complete) + ")");
        marker.title = "Up to " + count(gauge.complete_upper) + " of the " + count(row.tally.complete) + " complete graphs are in " +
          count(gauge.families.length) + (gauge.families.length === 1 ? " family" : " families") +
          " whose public results are gauge-dependent subsets, not physical on their own: " +
          gauge.families.map(family => family.title + " (" + count(family.complete) + ")").join("; ") + ".";
        bar.append(marker);
        line.dataset.gaugeDependent = String(gauge.complete_upper);
      }
      for (const state of workStates) {
        const cell = line.insertCell();
        cell.dataset.label = workStateNames[state];
        cell.dataset.state = state;
        cell.dataset.count = String(row.tally[state]);
        cell.className = "state-count" + (row.tally[state] ? "" : " work-zero");
        cell.append(element("span", "work-swatch work-" + state), element("span", "numeric", count(row.tally[state])));
        const census = remainingCensus.get(row.cell);
        if (state === "in_progress" && row.tally.in_progress && census) {
          const split = inProgressSplit(census.families.flatMap(family => family.graphs || []));
          if (split.computed + split.production === row.tally.in_progress) {
            const detail = element("span", "state-split");
            detail.dataset.computed = String(split.computed);
            detail.dataset.production = String(split.production);
            detail.append(count(split.computed) + " computed", element("br"), count(split.production) + " being computed");
            cell.append(detail);
          }
        }
      }
    } else {
      total.append(element("span", "work-none", "—"));
      const chip = element("span", "status-chip status-" + row.milestone_status);
      statusContents(chip, row.milestone_status);
      bar.append(chip);
      const note = line.insertCell();
      note.colSpan = 4;
      note.className = "overview-complete";
      if (row.milestone_status === "complete") {
        const text = element("span", "work-note complete-all");
        text.append(element("strong", "", "Complete: all graphs."));
        const release = releaseSource(row.cell);
        if (release) text.append(" Release: ", pinnedLink(release.title, release.url, release.revision));
        note.append(text);
      } else {
        note.append(element("span", "work-note", "No graph inventory is published for this cell yet."));
      }
    }
  }
  wrapper.append(table);
  return wrapper;
}

function squareLine(squares) {
  const line = element("p", "square-line");
  line.append(element("span", "square-label", "One-loop square (separate ledger, not graphs of the table above): "));
  const open = squares.filter(row => row.status !== "complete");
  if (!open.length) {
    line.append("all " + squares.length + " cells are complete in the coverage flags, so it has no open graphs.");
  } else {
    line.append(open.length + " of " + squares.length + " cells are not complete: ");
    open.forEach((row, index) => {
      if (index) line.append(", ");
      line.append(cellName(row.cell, true) + " (" + (statusNames[row.status] || row.status) + ")");
    });
    line.append(".");
  }
  return line;
}

const familyTitles = new Map();

function stateChip(kind, state, view) {
  const chip = element("span", "ifamily-state ifamily-" + state.replace(/ /g, "-"));
  chip.append(element("span", "ifamily-state-kind", kind + ":"), state);
  if (view) chip.dataset.kind = view;
  return chip;
}

function integralFamilyRecord(family, view) {
  const details = element("details", "ifamily");
  details.id = "maximal-" + family.id;
  details.dataset.family = family.id;
  const summary = element("summary");
  const thumb = element("span", "family-thumb");
  const representative = family.representative_graph;
  thumb.append(drawingImage(representative, family, "family-drawing"));
  const name = element("span", "family-name");
  name.append(element("span", "family-title", family.title));
  const states = element("span", "family-tags");
  // Progress is the graph count beside the bar (measured from the census). A stage with no family-wide public record is
  // "no family-level record" while graphs of the family are public through graph-level releases (review B5).
  if (family.pipeline) {
    for (const stage of view.pipeline.stages) {
      const shown = stageView(family, family.pipeline.stages[stage.id].state);
      const chip = stateChip(stage.title, shown.state, shown.kind);
      if (shown.kind === "unreported") chip.title = "No family-wide public record for this stage in this snapshot; " + count(family.progress.complete) +
        " of " + count(family.count) + " graphs are public through graph-level releases. Not a completion claim.";
      states.append(chip);
    }
  } else {
    states.append(stateChip("Reduction", family.reduction.state), stateChip("Masters", family.masters.state));
  }
  name.append(states);
  const flights = flightSplit(family);
  const work = flights.current.map(item => item.what + " (since " + sinceText(item) + ")").join("; ");
  if (work) {
    const line = element("span", "family-remains");
    line.append(element("span", "family-remains-label", "Recorded in flight: "), work);
    name.append(line);
  }
  const size = element("span", "family-count");
  size.append(element("span", "numeric", count(family.count)), element("span", "family-unit", family.count === 1 ? "graph" : "graphs"));
  const state = element("span", "family-state");
  state.append(progressBar(family.progress, family.title + ": " + workHeadline(family.progress, "graphs")),
    element("span", "family-complete", count(family.progress.complete) + " of " + count(family.count) + " complete"),
    element("span", "family-flight", "Step " + family.unlocks.order_step + " of " + view.maximal_families.length + " in the order of attack"));
  const disclosure = element("span", "disclosure");
  disclosure.setAttribute("aria-hidden", "true");
  summary.append(thumb, name, size, state, disclosure);
  const body = element("div", "family-body");
  const facts = element("dl", "work-facts");
  const fact = (label, value) => {
    const group = element("div");
    const description = element("dd");
    description.append(value);
    group.append(element("dt", "", label), description);
    facts.append(group);
  };
  if (family.pipeline) {
    const stages = element("ul", "work-items pipeline-stages");
    for (const stage of view.pipeline.stages) {
      const entry = family.pipeline.stages[stage.id];
      const shown = stageView(family, entry.state);
      const item = element("li");
      item.dataset.kind = shown.kind;
      item.append(element("strong", "", stage.title + ": " + shown.state + ". "), element("span", "work-note", stage.meaning + "."));
      if (shown.kind === "unreported") {
        item.append(element("span", "work-note", "No family-wide public record of this stage in this snapshot (recorded state: " + entry.state +
          "); " + count(family.progress.complete) + " of " + count(family.count) + " graphs are public through graph-level releases, which this does not turn into a stage completion."));
      }
      if (entry.records.length) item.append(workList(entry.records, publicItem));
      stages.append(item);
    }
    fact("Pipeline", stages);
  } else {
    const reduction = element("span", "");
    reduction.append(element("strong", "", family.reduction.state + ". "), family.reduction.detail);
    fact("Reduction", reduction);
  }
  const masters = element("span", "");
  const counts = family.masters.counts;
  if (family.pipeline) masters.append(family.masters.detail);
  else masters.append(element("strong", "", family.masters.state + ". "), family.masters.detail);
  masters.append(element("span", "work-note", count(counts.masters_one_per_function_class) + " master integrals (one per function class), " +
    count(counts.shared_with_published_T1_T2_ZT2) + " of them shared with the published T1, T2 or ZT2 families, " +
    count(counts.new_genuine_masters) + " new; " + count(counts.sector_classes_nonzero) + " non-zero sector classes. Counts: " + family.masters.label + "."));
  if (family.masters.published) {
    const published = family.masters.published;
    masters.append(element("span", "work-note", "Published: " + ["T1", "T2", "ZT2"].filter(key => key in published)
      .map(key => count(published[key]) + " for " + key).join(", ") + " (" + published.label + ")."));
  }
  fact("Master integrals", masters);
  fact("Completed", workList(family.completed, publicItem));
  const flightEntry = item => {
    const entry = element("li", "", item.what);
    entry.append(element("span", "work-note", "since " + sinceText(item)));
    return entry;
  };
  fact("In flight", flights.archived.length ? element("span", "work-none", "None current: every graph of the family is public") : workList(flights.current, flightEntry));
  if (flights.archived.length) {
    fact("Earlier work notes", historyDisclosure("Recorded in flight before the family was complete (" +
      flights.archived.map(item => "since " + sinceText(item)).join(", ") + "); kept as history", workList(flights.archived, flightEntry)));
  }
  fact("Order of attack", element("span", "", "Step " + family.unlocks.order_step + " of " + view.maximal_families.length + ": covering this family " +
    (family.unlocks.graphs_newly_unlocked ? "unlocks " + count(family.unlocks.graphs_newly_unlocked) + " more graphs" : "unlocks no further graph by itself") +
    ". Order: " + family.unlocks.label + "."));
  const inventory = element("ul", "work-list");
  for (const [cell, families] of Object.entries(family.inventory_families)) {
    for (const [id, number] of Object.entries(families)) {
      const item = element("li");
      const link = element("a", "", familyTitles.get(cell + "/" + id) || id);
      link.href = "#family-" + cell + "-" + id;
      link.addEventListener("click", () => {
        reveal(byId("family-" + cell + "-" + id));
      });
      item.append(cellName(cell, true) + ": ", link, " (" + count(number) + " graph" + (number === 1 ? "" : "s") + ")");
      inventory.append(item);
    }
  }
  fact("Graphs, by cell and family", inventory);
  const sample = element("span", "");
  sample.append(cellName(representative.cell, true) + " graph " + representative.name + " ", element("code", "graph-hash", representative.id.slice(0, 8)));
  fact("Representative graph", sample);
  body.append(facts);
  details.append(summary, body);
  return details;
}

function integralFamilyLinks(graphs) {
  const counts = new Map();
  for (const graph of graphs || []) if (graph.integral_family) counts.set(graph.integral_family, (counts.get(graph.integral_family) || 0) + 1);
  const list = element("ul", "work-list");
  for (const [id, number] of [...counts.entries()].sort((a, b) => b[1] - a[1])) {
    const item = element("li");
    const link = element("a", "", id);
    link.href = "#maximal-" + id;
    link.addEventListener("click", () => {
      reveal(byId("maximal-" + id));
    });
    item.append(link, " (" + count(number) + " graph" + (number === 1 ? "" : "s") + ")");
    list.append(item);
  }
  return counts.size ? list : null;
}

// Work that is not in a public commit is badged as internal research and development, never as a graph count.
const internalBadge = "internal R&D / not yet public";

function basisBadge(item, withCommit = false) {
  const isPublic = item.basis === "public";
  const commit = isPublic && withCommit && item.public?.[0]?.commit ? " · " + item.public[0].commit.slice(0, 7) : "";
  const badge = element("span", "ifamily-state " + (isPublic ? "ifamily-public" : "ifamily-not-started basis-internal"),
    isPublic ? "public" + commit : internalBadge);
  badge.dataset.basis = item.basis;
  return badge;
}

function strategyBlock(strategy, maximalById = new Map(), asOf = null) {
  const box = element("div", "master-audit pipeline-strategy");
  box.id = "pipeline-strategy";
  box.append(element("h4", "strategy-title", strategy.title), element("p", "", strategy.summary));
  const list = element("ol", "work-items strategy-items");
  for (const item of strategy.items) {
    const entry = element("li");
    entry.dataset.strategy = item.id;
    const basis = basisBadge(item);
    entry.append(element("strong", "", item.title + " "), basis, " ", element("span", "", item.text));
    const staleSum = staleGraphSum(item.text, snapshot.remaining);
    if (staleSum) entry.append(element("span", "work-note stale-count", staleGraphSumNote(staleSum)));
    const staleFamilies = staleFamilyCounts(item.text, maximalById);
    if (staleFamilies.length) entry.append(element("span", "work-note stale-count", staleFamilyNote(staleFamilies, asOf)));
    if (item.public?.length) entry.append(workList(item.public, publicItem));
    list.append(entry);
  }
  box.append(list);
  return box;
}

function familiesBlock(view) {
  const block = byId("remaining-families");
  const totals = view.totals;
  const maximalById = new Map(view.maximal_families.map(family => [family.id, family]));
  block.append(element("p", "block-intro",
    "Graphs are only the unit used to track progress here. Reductions are organised by integral family and crossing chart and are coupled " +
    "to the exact Born-projected numerators of the graphs (the combined reduction), instead of blind generic proxy tables for each family; " +
    "one reduction of a family and chart serves every graph it contains."));
  if (view.pipeline?.strategy) block.append(strategyBlock(view.pipeline.strategy, maximalById, view.as_of));
  block.append(asOfLine(view.as_of, "Family scoping"));
  const facts = element("ul", "scoping-facts");
  const fact = (value, text, label) => {
    const item = element("li");
    item.append(element("span", "numeric scoping-value", value), element("span", "", text));
    if (label) item.append(element("span", "count-label", label));
    facts.append(item);
  };
  fact(count(totals.graphs.all), "graphs in the four open Born × two-loop cells, each in exactly one treatment group below", view.labels.counted);
  fact(count(totals.families.maximal_up_to_crossings), "maximal two-loop integral families, up to the beam and top-pair crossings (" +
    count(totals.families.non_planar_maximal_up_to_crossings) + " non-planar; " + count(totals.families.new_maximal_up_to_crossings) +
    " with no master integrals on record in this project)", totals.families.label);
  fact(count(totals.graphs_by_family_coverage.inside_T1_T2_ZT2_or_NP_D0937) + " / " + count(totals.graphs_by_family_coverage.need_a_new_family),
    "graphs inside the published T1, T2, ZT2 or the non-planar family of gg nₗ¹ graph D0937 / graphs that need at least one new family", totals.graphs_by_family_coverage.label);
  fact(count(totals.sectors.distinct_nonzero_up_to_crossings), "distinct non-zero sectors up to crossings, of which " +
    count(totals.sectors.new_up_to_crossings) + " new", totals.sectors.label);
  const audit = totals.masters.audit;
  if (audit) {
    fact("≤ " + count(audit.new_genuine_upper), "new genuine master integrals in the new families, up to crossings (estimate " + audit.estimate +
      "), plus at most " + count(audit.factorised_upper) + " one-loop products; " + count(audit.in_published_families) +
      " lie in families already published, so at most " + count(audit.not_in_published_upper) + " are in no published family found", totals.masters.label);
  } else {
    fact(count(totals.masters.new_genuine_up_to_crossings), "master integrals in the new families, up to crossings. Not yet audited.", view.labels.unaudited);
  }
  block.append(facts);
  if (audit) {
    const note = element("div", "master-audit");
    note.id = "master-audit";
    note.append(element("p", "", audit.statement));
    const gaps = element("details", "cell-method");
    gaps.append(element("summary", "", "What the audit did not check"));
    const list = element("ul", "work-items");
    for (const item of audit.not_checked) list.append(element("li", "", item));
    gaps.append(list, element("p", "work-note", "Audit verdict: " + audit.verdict + ". The record is private (" + audit.record + ", SHA-256 " +
      audit.sha256.slice(0, 12) + "…); the producer's count was " + count(totals.masters.new_genuine_up_to_crossings) + "."));
    note.append(gaps);
    block.append(note);
  }
  const groups = element("div", "overview-wrap");
  const table = element("table", "overview-table group-table");
  table.append(element("caption", "", "Treatment groups (graphs, " + view.labels.counted + ")"));
  const head = table.createTHead().insertRow();
  for (const label of ["Group", "Graphs", "Progress", ...workStates.map(state => workStateNames[state])]) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  for (const group of view.groups) {
    const row = body.insertRow();
    const name = element("th");
    name.scope = "row";
    name.append(element("span", "group-title", group.title), element("span", "work-note", group.description));
    row.append(name);
    const total = row.insertCell();
    total.dataset.label = "Graphs";
    total.className = "overview-total";
    total.append(element("span", "numeric", count(group.count)));
    const bar = row.insertCell();
    bar.dataset.label = "Progress";
    bar.className = "overview-bar";
    bar.append(progressBar(group.progress, group.title + ": " + workHeadline(group.progress, "graphs")));
    for (const state of workStates) {
      const cell = row.insertCell();
      cell.dataset.label = workStateNames[state];
      cell.className = "state-count" + (group.progress[state] ? "" : " work-zero");
      cell.append(element("span", "work-swatch work-" + state), element("span", "numeric", count(group.progress[state])));
    }
  }
  groups.append(table);
  block.append(groups);
  const maximal = element("details", "maximal-families");
  maximal.id = "integral-families";
  const detailed = view.maximal_families.every(family => family.title);
  maximal.append(element("summary", "", "The " + view.maximal_families.length + " integral families" +
    (detailed ? (view.pipeline ? ", in the order of attack, with their pipeline" : ", families with work first, then the most graphs")
      : " with their graph progress, least complete first")));
  maximal.append(element("p", "count-label", "Graph counts per family: " + view.labels.assigned + "."));
  if (detailed) {
    maximal.append(element("p", "family-order", view.pipeline
      ? "Each maximal two-loop integral family in the order of attack, with the state of each pipeline stage (" +
        view.pipeline.stages.map(stage => stage.title.toLowerCase()).join(", ") + "), the work in flight and its graph progress. " +
        view.pipeline.label + " Master counts per family: " + (view.labels.producer_upper || view.labels.unaudited) +
        ". Order of attack: " + view.labels.unaudited + "."
      : "Each maximal two-loop integral family, with how far its reduction and its master integrals " +
        "are (not started, plan, pilot, production, done, public), the work in flight, and its step in the order of attack. " +
        "Master counts per family: " + (view.labels.producer_upper || view.labels.unaudited) + ". Order of attack: " + view.labels.unaudited + "."));
    const list = element("div", "family-list ifamily-list");
    list.append(...view.maximal_families.map(family => integralFamilyRecord(family, view)));
    maximal.append(list);
  } else {
    const wrap = element("div", "graph-table-wrap");
    const list = element("table", "graph-table maximal-table");
    const top = list.createTHead().insertRow();
    for (const label of ["Family", "Kind", "Lines (top)", "Graphs assigned", "Progress"]) {
      const cell = element("th", "", label);
      cell.scope = "col";
      top.append(cell);
    }
    const rows = list.createTBody();
    for (const family of view.maximal_families) {
      const row = rows.insertRow();
      row.id = "maximal-" + family.id;
      row.insertCell().append(element("code", "graph-hash", family.id));
      row.insertCell().append(element("span", "", family.kind + (family.planar ? "" : ", non-planar")));
      row.insertCell().append(element("span", "numeric", family.lines + " (" + family.top_lines + ")"));
      row.insertCell().append(element("span", "numeric", count(family.count)));
      const cell = row.insertCell();
      cell.append(progressBar(family.progress, family.id + ": " + workHeadline(family.progress, "graphs assigned")));
      cell.append(element("span", "work-note", workHeadline(family.progress, "graphs")));
    }
    wrap.append(list);
    maximal.append(wrap);
  }
  // v75: the representative drawing of every maximal integral family, visible at first view (owner request, 17 Dec 2026).
  if (view.maximal_families.length && view.maximal_families.every(family => family.representative_graph)) {
    const ordered = view.maximal_families.slice().sort((a, b) => (a.unlocks?.order_step ?? 0) - (b.unlocks?.order_step ?? 0));
    block.append(familyGallery(ordered.map(family => ({
      familyId: family.id, anchor: "maximal-" + family.id, title: family.title || family.id, count: family.count, progress: family.progress,
      graphs: [family.representative_graph], extra: family.unlocks ? "step " + family.unlocks.order_step + " of " + view.maximal_families.length : ""})),
    count(view.maximal_families.length) + " integral families · one representative drawing each",
    "In the order of attack. The representative graph is drawn in the cell named under it. Select a title for the family's pipeline, " +
      "work and graph progress.", "gallery-integral-families"));
  }
  block.append(maximal);
  const censusNow = censusTotals(snapshot.remaining);
  for (const caveat of view.caveats) {
    const tally = runningTally(caveat, censusNow);
    if (!tally || !tally.stale) {
      block.append(element("p", "caveat", caveat));
      continue;
    }
    // A running tally of one grouping refresh (review B2): the current open count comes from the census; the tally is history.
    const current = element("p", "caveat running-tally");
    current.dataset.open = String(tally.open);
    current.append(count(tally.open) + " of " + count(tally.total) + " Born × two-loop graphs are open in the census at " +
      String(view.as_of?.origin_main || snapshot.snapshot.revision).slice(0, 8) + ". The family grouping and its running tally below were recorded earlier.");
    block.append(current, historyDisclosure("Running tally as recorded (releases " + (tally.first && tally.last && tally.first !== tally.last ? tally.first + " to " + tally.last : tally.first || "undated") +
      "; it ends at " + count(tally.quoted) + " open, superseded by the census)", element("p", "caveat", caveat)));
  }
  byId("remaining-families-block").hidden = false;
}

function historyBlock(entries) {
  // One row per cell and distinct state: identical consecutive lines are shown once, with what changed since the
  // cell's previous distinct line (review finding 3).
  const wrap = element("div", "graph-table-wrap history-wrap");
  const table = element("table", "graph-table history-table");
  table.append(element("caption", "sr-only", "Progress history: one row per cell and distinct count, with the change since the previous row of that cell"));
  const head = table.createTHead().insertRow();
  for (const label of ["Recorded", "Cell", "Inventory as of", ...workStates.map(state => workStateNames[state]), "Change"]) {
    const cell = element("th", "", label);
    cell.scope = "col";
    head.append(cell);
  }
  const body = table.createTBody();
  const repository = snapshot.snapshot.repository.replace(/\/$/, "");
  // Each cell repeats its column name for the stacked layout of narrow screens (dashboard.css).
  const labelled = (row, label) => { const cell = row.insertCell(); cell.dataset.label = label; return cell; };
  for (const entry of entries) {
    const row = body.insertRow();
    row.dataset.cell = entry.cell;
    row.dataset.lines = String(entry.lines);
    const when = labelled(row, "Recorded");
    when.append(element("span", "numeric", entry.first_date === entry.last_date ? entry.first_date : entry.first_date + " to " + entry.last_date));
    if (entry.lines > 1) when.append(element("span", "work-note", entry.lines + " identical lines"));
    labelled(row, "Cell").append(cellName(entry.cell, true));
    const link = sourceLink(entry.inventory_as_of.slice(0, 8), repository + "/commit/" + entry.inventory_as_of);
    link.classList.add("revision");
    labelled(row, "Inventory as of").append(link);
    for (const state of workStates) {
      labelled(row, workStateNames[state]).append(element("span", "numeric", count(entry[state])));
    }
    const change = labelled(row, "Change");
    change.className = "history-change";
    if (!entry.change) {
      change.append(element("span", "work-note", "first record"));
    } else {
      const moved = workStates.filter(state => entry.change[state]).map(state =>
        (entry.change[state] > 0 ? "+" : "−") + count(Math.abs(entry.change[state])) + " " + workStateNames[state].toLowerCase());
      change.append(element("span", "", moved.length ? moved.join(", ") : "counts unchanged"));
      if (entry.inventory_changed) change.append(element("span", "work-note", "new inventory"));
    }
  }
  wrap.append(table);
  byId("remaining-history").append(wrap);
  byId("remaining-history-block").hidden = false;
}

function renderRemaining() {
  const remaining = snapshot.remaining;
  if (!remaining) return;
  const intro = byId("remaining-intro");
  for (const group of remaining.families?.groups || []) groupTitles.set(group.id, group.title);
  for (const cell of remaining.cells) for (const family of cell.families) familyTitles.set(cell.cell + "/" + family.id, family.title);
  for (const cell of remaining.cells) {
    for (const family of cell.families) {
      for (const graph of family.graphs || []) graphIndex.push({cell: cell.cell, family, graph});
    }
  }
  intro.append(overviewTable(remaining));
  if (graphIndex.length) intro.append(graphSearch());
  if (remaining.one_loop_square?.length) intro.append(squareLine(remaining.one_loop_square));
  const states = element("dl", "state-legend");
  for (const state of remaining.states) {
    const group = element("div");
    const term = element("dt");
    term.append(element("span", "work-swatch work-" + state.id), element("span", "", workStateNames[state.id] || state.id));
    const meaning = element("dd", "", state.meaning);
    if (state.id === "in_progress" && remaining.cells.some(cell => cell.families.some(family => family.graphs))) {
      const split = inProgressSplit(remaining.cells.flatMap(cell => cell.families.flatMap(family => family.graphs || [])));
      meaning.append(" Of the " + count(split.computed + split.production) + " graphs in progress, " + count(split.computed) +
        " are computed and await an independent review or a public release, and " + count(split.production) + " are still being computed.");
    }
    group.append(term, meaning);
    states.append(group);
  }
  intro.append(states);
  byId("remaining-cells").replaceChildren(...remaining.cells.map(cell => remainingCell(cell, Boolean(remaining.as_of))));
  if (remaining.families) familiesBlock(remaining.families);
  if (remaining.history_changes?.length) historyBlock(remaining.history_changes);
  intro.append(galleryIndex(remaining));
  const waits = remaining.double_virtual || [];
  let hasLegacyRemaining = false;
  if (waits.length && remaining.ingredients) {
    const ingredientsById = new Map(remaining.ingredients.rows.map(item => [item.id, item]));
    byId("remaining-waits").replaceChildren(...waits.map(wait => waitCard(wait, ingredientsById)));
    byId("remaining-waits-block").hidden = false;
    hasLegacyRemaining = true;
  }
  if (remaining.ingredients) {
    const method = byId("remaining-ingredients");
    method.append(asOfLine(remaining.ingredients.as_of, "Method view"));
    method.append(ingredientTable(remaining.ingredients));
    for (const caveat of remaining.ingredients.caveats) method.append(element("p", "caveat", caveat));
    byId("remaining-method-block").hidden = false;
    hasLegacyRemaining = true;
  }
  if (hasLegacyRemaining && byId("archive-legacy-remaining")) {
    byId("archive-legacy-remaining").hidden = false;
  }
  const open = remaining.cells.reduce((sum, cell) => sum + cell.tally.partial + cell.tally.in_progress + cell.tally.not_started, 0);
  const pointer = byId("remaining-pointer");
  const link = element("a", "", "Graph-by-graph progress");
  link.href = "#remaining";
  const allPublic = remaining.cells.filter(cell => cell.total.count > 0 && cell.tally.complete === cell.total.count).length;
  pointer.replaceChildren(link, " of the " + remaining.cells.length + " Born × two-loop cells with a census" +
    (allPublic ? " (" + allPublic + " with every graph public at the archived 500 GeV event)" : "") + " is further down the page: " +
    count(open) + " graphs not yet complete, family by family, with drawings.");
  pointer.hidden = false;
  byId("remaining").hidden = false;
  byId("remaining-nav").hidden = false;
}

function percent(part, whole) {
  if (!whole) return "–";
  // Rounded to 0.1%, but only a finished set shows 100% (and nothing unfinished rounds up to it).
  return part === whole ? "100%" : Math.min(99.9, Math.round(1000 * part / whole) / 10).toFixed(1) + "%";
}

// Summary cards at the top of the coverage section: public graph progress (counted from the per-graph tables of the
// public releases) next to the production approaches (strategy items with a headline; internal work is badged).
function progressCard(remaining) {
  const card = element("article", "summary-card summary-progress");
  card.id = "summary-progress";
  card.setAttribute("aria-labelledby", "summary-progress-title");
  const title = element("h3", "summary-title", "Public graph progress");
  title.id = "summary-progress-title";
  const tally = Object.fromEntries(workStates.map(state => [state, remaining.cells.reduce((sum, cell) => sum + cell.tally[state], 0)]));
  const total = remaining.cells.reduce((sum, cell) => sum + cell.total.count, 0);
  const open = total - tally.complete;
  const big = element("p", "summary-big");
  big.append(element("span", "numeric summary-value", count(tally.complete) + " / " + count(total)),
    element("span", "summary-unit", " Born × two-loop graphs complete · " + percent(tally.complete, total) + " · " + count(open) + " open"));
  const rows = element("ul", "summary-rows");
  const row = (label, part, whole, id) => {
    const item = element("li");
    if (id) item.dataset.summary = id;
    item.append(element("span", "summary-label", label), element("span", "numeric", count(part) + " / " + count(whole)),
      element("span", "summary-percent", percent(part, whole)));
    rows.append(item);
  };
  const of = predicate => remaining.cells.filter(predicate);
  const sum = (cells, key) => cells.reduce((acc, cell) => acc + (key === "total" ? cell.total.count : cell.tally[key]), 0);
  const linear = of(cell => cell.flavour === "n_l^1");
  if (linear.length > 1) row("All nₗ¹ cells, archived 500 GeV", sum(linear, "complete"), sum(linear, "total"), "n_l^1");
  for (const flavour of ["n_l^1", "n_l^0"]) {
    for (const cell of of(item => item.flavour === flavour)) {
      row((cell.channel === "gg" ? "gg " : "q q̄ ") + (flavour === "n_l^1" ? "nₗ¹" : "nₗ⁰"), cell.tally.complete, cell.total.count, cell.cell);
    }
  }
  card.append(title, big, progressBar(tally, count(tally.complete) + " of " + count(total) + " graphs complete", true), rows);
  const maximal = remaining.families?.maximal_families || [];
  if (maximal.length) {
    const states = {public: 0, partial: 0, "not started": 0};
    for (const family of maximal) states[family.pipeline?.graph_values?.state || "not started"] += 1;
    const families = element("p", "summary-families");
    families.dataset.summary = "maximal-families";
    families.append(element("span", "numeric", count(maximal.length)), " maximal integral families: ",
      element("strong", "", count(states.public)), " with every graph public, ", element("strong", "", count(states.partial)),
      " partial, ", element("strong", "", count(states["not started"])), " not started");
    card.append(families);
  }
  card.append(element("p", "summary-note", countRevisionNote(snapshot.snapshot.latest_science || snapshot.snapshot.revision, remaining.families?.as_of?.origin_main)));
  return card;
}

// v69 (review V67-O3): the footer separates the latest science revision from the last revision that moved a graph count.
function countRevisionNote(science, counted) {
  const short = value => String(value).slice(0, 8);
  let basis = "Counted graph by graph from public releases on origin/main";
  if (counted && science && counted !== science) {
    basis += ", as of " + short(counted) + " (last count change); later science up to " + short(science) + " moves no graph";
  } else if (counted || science) {
    basis += " at " + short(counted || science);
  }
  return basis + "; the nₗ² cells are complete and not counted in graphs. Graph counts are never contributions.";
}

function approachesCard(strategy) {
  const items = (strategy?.items || []).filter(item => item.headline);
  if (!items.length) return null;
  const card = element("article", "summary-card summary-approaches");
  card.id = "approach-strip";
  card.setAttribute("aria-labelledby", "approach-strip-title");
  const title = element("h3", "summary-title", "Production approaches: PreRed vs LiveRed + shared RustRed");
  title.id = "approach-strip-title";
  const internal = items.filter(item => item.basis !== "public").length;
  card.append(title, element("p", "summary-note", count(items.length - internal) + " public, " + count(internal) +
    " marked " + internalBadge + ": measured engineering milestones that set no state and count no graph."));
  const list = element("ul", "approach-items");
  for (const item of items) {
    const entry = element("li");
    entry.dataset.strategy = item.id;
    const head = element("span", "approach-head");
    if (item.track) head.append(element("span", "approach-track", item.track));
    head.append(basisBadge(item, true));
    entry.append(head, element("span", "approach-text", item.headline));
    const staleSum = staleGraphSum(item.headline, snapshot.remaining);
    if (staleSum) entry.append(element("span", "work-note stale-count", staleGraphSumNote(staleSum)));
    list.append(entry);
  }
  const more = element("a", "summary-more", "Details and what is not measured yet");
  more.href = "#pipeline-strategy";
  card.append(list, more);
  return card;
}

function renderSummaryCards() {
  const remaining = snapshot.remaining;
  const target = byId("summary-cards");
  if (!remaining?.cells?.length || !target) return;
  const cards = [progressCard(remaining), approachesCard(remaining.families?.pipeline?.strategy)].filter(Boolean);
  target.replaceChildren(...cards);
  target.hidden = false;
}

function renderSnapshot() {
  const metadata = snapshot.snapshot;
  const meta = byId("snapshot-meta");
  if (metadata.timestamp || metadata.date) {
    // A static committed snapshot, not live telemetry (review B6).
    const group = element("span", "", "Static snapshot (does not auto-refresh)");
    group.append(timeElement(metadata.timestamp || metadata.date, Boolean(metadata.timestamp)));
    meta.append(group);
  }
  if (metadata.revision) {
    const group = element("span", "", "Science revision");
    group.title = "Commit of the public science results counted here; the dashboard record that publishes them is a later commit.";
    const repository = webURL(metadata.repository);
    const revision = metadata.revision;
    const revisionURL = repository && /^[a-f0-9]{7,64}$/i.test(revision)
      ? repository.href.replace(/\/$/, "") + "/commit/" + revision
      : null;
    const ref = sourceLink(String(revision).slice(0, 8), revisionURL);
    ref.classList.add("revision");
    group.append(ref);
    meta.append(group);
    if (metadata.latest_science && metadata.latest_science !== revision) {
      const latest = element("span", "", "Latest science change");
      latest.title = "The snapshot commit adds no new science; the newest public science result is this earlier commit.";
      const latestURL = repository ? repository.href.replace(/\/$/, "") + "/commit/" + metadata.latest_science : null;
      const link = sourceLink(String(metadata.latest_science).slice(0, 8), latestURL);
      link.classList.add("revision");
      latest.append(link);
      meta.append(latest);
    }
  }
  meta.hidden = !meta.childElementCount;
  const totals = snapshot.milestones.filter(row => row.observable === "double_virtual");
  const channelsHaveStatus = (power, status) => Array.from(channels.keys()).every(channel =>
    totals.some(row => row.channel === channel && row.flavour === power && row.status === status));
  if (snapshot.livered?.programme_progress) {
    byId("headline").textContent = "Finite-coefficient coverage first, then four-pillar programme progress, recent releases and workstreams, and LiveRed + RustFlow per-point benchmarks, all from the committed snapshot.";
  } else if (snapshot.livered) {
    byId("headline").textContent = "LiveRed + RustFlow per-point reduction & master transport, HEPKit topology benchmarks, and public two-loop finite-coefficient coverage.";
  } else if (channelsHaveStatus("n_l^2", "complete") && channelsHaveStatus("n_l^1", "open") && channelsHaveStatus("n_l^0", "open")) {
    byId("headline").textContent = "The finite nₗ² coefficient is complete in both partonic channels. The linear and constant double-virtual coefficients remain open.";
  }
  byId("snapshot-scope").textContent = metadata.scope || "Project evidence and benchmark records for this calculation.";
}

function primaryMeasurement(record, priority) {
  const measurements = record.measurements || [];
  const relevant = measurements.filter(item => priority.includes(item.kind));
  const candidates = relevant.length ? relevant : measurements;
  return candidates.find(item => item.value !== null && item.value !== undefined) || candidates[0];
}

function createRecords(records, filterId, targetId, dimension, groupName, labels, priority) {
  const select = byId(filterId);
  const target = byId(targetId);
  const groups = [...new Set(records.map(record => record[dimension]))];
  select.add(new Option(labels.all, ""));
  for (const group of groups) select.add(new Option(groupName(group), group));
  const expanded = new Set();
  const render = () => {
    const header = element("div", "record-head");
    header.setAttribute("aria-hidden", "true");
    header.append(element("span", "", labels.group), element("span", "", labels.record), element("span", "", "Recorded measurement"));
    target.replaceChildren(header);
    const selected = records.filter(record => !select.value || record[dimension] === select.value);
    if (!selected.length) target.append(element("p", "empty", "No records in this selection."));
    for (const record of selected) {
      const details = element("details", "record");
      details.open = expanded.has(record.id);
      const summary = element("summary");
      const name = element("span", "record-title", record.workload || record.label);
      const metric = element("span", "record-primary");
      const measurement = primaryMeasurement(record, priority);
      if (measurement) {
        const isTime = measurement.kind === "wall" || measurement.kind === "cpu";
        const quantity = measurementKinds[measurement.kind];
        const addKind = isTime && !measurement.label.toLowerCase().includes(quantity.toLowerCase());
        const label = addKind ? measurement.label + " · " + quantity : measurement.label;
        metric.append(measurementValue(measurement, true), element("span", "primary-label", label));
      } else {
        metric.append(element("span", "primary-label", "See record"));
      }
      const disclosure = element("span", "disclosure");
      disclosure.setAttribute("aria-hidden", "true");
      summary.append(element("span", "record-group", groupName(record[dimension])), name, metric, disclosure);
      const body = element("div", "record-body");
      appendRecordBody(body, record);
      details.append(summary, body);
      details.addEventListener("toggle", () => {
        if (details.open) expanded.add(record.id);
        else expanded.delete(record.id);
      });
      target.append(details);
    }
  };
  select.addEventListener("change", render);
  render();
}

function campaignCard(campaign, expanded) {
  const card = element("article", "campaign-card");
  card.append(element("h3", "", campaign.label), element("p", "campaign-stage", campaign.stage));
  if (campaign.summary) card.append(element("p", "result-summary", campaign.summary));
  appendFacts(card, [
    ["Checkpoint", timeElement(campaign.checkpoint_at, true) || "Unavailable"],
    ["Last progress report", timeElement(campaign.progress_at, true)],
    ["Observed", timeElement(campaign.observed_at, true) || "Unavailable"]
  ]);
  if (campaign.measurements?.length || campaign.source_ids?.length) {
    const details = element("details");
    details.dataset.campaign = campaign.id;
    details.open = expanded.has(campaign.id);
    details.append(element("summary", "", "Evidence"));
    if (campaign.measurements?.length) details.append(measurementTable(campaign.measurements));
    appendCitations(details, campaign.source_ids);
    card.append(details);
  }
  return card;
}

function renderCampaigns(records, message) {
  const area = byId("campaign-records");
  const expanded = new Set(Array.from(area.querySelectorAll("details[open]"), details => details.dataset.campaign));
  byId("campaign-provenance").textContent = message;
  area.replaceChildren(...records.map(campaign => campaignCard(campaign, expanded)));
  if (!records.length) area.append(element("p", "empty", "No campaign observations are available in this snapshot."));
}

async function fetchJSON(filename, timeout) {
  const control = new AbortController();
  const timer = window.setTimeout(() => control.abort(), timeout);
  try {
    const response = await fetch("./" + filename, {cache: "no-store", credentials: "same-origin", referrerPolicy: "no-referrer", signal: control.signal});
    if (!response.ok) throw new Error("Snapshot unavailable");
    return await response.json();
  } finally {
    window.clearTimeout(timer);
  }
}

async function refreshCampaigns() {
  if (refreshingCampaigns) return;
  const button = byId("refresh-campaigns");
  refreshingCampaigns = true;
  button.disabled = true;
  try {
    const feed = await fetchJSON("campaigns.json", 12000);
    if (feed.schema_version !== 1 || !Array.isArray(feed.campaigns)) throw new Error("Unrecognised observations");
    const observed = timeElement(feed.observed_at, true);
    const message = observed ? "Observation feed updated " + observed.textContent + "." : "Most recent observations from the campaign feed.";
    const contents = JSON.stringify(feed);
    if (contents !== lastObservation || byId("campaign-provenance").textContent !== message) renderCampaigns(feed.campaigns, message);
    lastObservation = contents;
  } catch {
    if (lastObservation) {
      byId("campaign-provenance").textContent = "Refresh unavailable. Showing the last observations received on this page.";
    } else {
      renderCampaigns(snapshot.campaigns || [], "Observation feed unavailable. Showing the archived campaign snapshot.");
    }
  } finally {
    button.disabled = false;
    refreshingCampaigns = false;
  }
}

function renderSources() {
  const search = byId("source-search");
  const sources = snapshot.sources.map(source => {
    const url = webURL(source.url);
    const filename = url?.pathname.split("/").filter(Boolean).at(-1) || "";
    return {source, filename};
  });
  byId("source-count").textContent = sources.length.toLocaleString("en-GB") + " source records";
  const render = () => {
    const query = search.value.trim().toLocaleLowerCase();
    const filtered = sources.filter(({source, filename}) => (source.title + " " + filename).toLocaleLowerCase().includes(query));
    const list = byId("source-list");
    list.replaceChildren();
    for (const {source, filename} of filtered) {
      const item = element("li");
      const link = sourceLink(source.title, source.url);
      link.classList.add("source-list-link");
      item.append(link);
      const metadata = [filename, source.revision?.slice(0, 8), source.date].filter(Boolean);
      if (metadata.length) item.append(element("span", "source-meta", metadata.join(" · ")));
      list.append(item);
    }
    byId("search-count").textContent = query ? filtered.length + " of " + sources.length + " sources match." : "";
  };
  search.addEventListener("input", render);
  render();
}

const SVG_NS = "http://www.w3.org/2000/svg";

function svgEl(tag, attrs = {}, text) {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== undefined && v !== null) node.setAttribute(k, String(v));
  }
  if (text !== undefined && text !== null) node.textContent = text;
  return node;
}

function hepkitFigure(drawingId, captionText, altLabel) {
  const figure = element("figure", "topo-figure");
  const img = drawingImage({id: drawingId, name: altLabel}, {title: altLabel}, "topo-drawing");
  img.loading = "eager";
  figure.append(img, element("figcaption", "", captionText));
  return figure;
}

function reviewBadge(label, tone) {
  const cls = {pass: "rev-pass", partial: "rev-partial", in_flight: "rev-flight", planned: "rev-planned",
    public: "rev-public", internal: "rev-partial"}[tone] || "rev-planned";
  return element("span", "rev-badge " + cls, label);
}

function buildCoverageKpi(remaining) {
  if (!remaining?.cells?.length) return null;
  const card = element("article", "kpi-card");
  card.id = "kpi-coverage";
  const allComplete = remaining.cells.reduce((s, c) => s + c.tally.complete, 0);
  const allTotal = remaining.cells.reduce((s, c) => s + c.total.count, 0);
  const linear = remaining.cells.filter(c => c.flavour === "n_l^1");
  const linComplete = linear.reduce((s, c) => s + c.tally.complete, 0);
  const linTotal = linear.reduce((s, c) => s + c.total.count, 0);
  const ggNl1 = remaining.cells.find(c => c.cell === "gg-two_loop_born-1");
  const qqNl1 = remaining.cells.find(c => c.cell === "qqbar-two_loop_born-1");
  card.append(element("span", "kpi-kicker", "Public Benchmark Coverage (origin/main)"));
  const valRow = element("div", "kpi-value-row");
  valRow.append(element("span", "numeric kpi-value", count(allComplete) + " / " + count(allTotal)),
    element("span", "kpi-sub", "(" + percent(allComplete, allTotal) + ")"));
  card.append(valRow);
  const mini = element("ul", "kpi-mini-rows");
  const addRow = (k, v) => {
    const li = element("li");
    li.append(element("span", "", k), element("span", "numeric", v));
    mini.append(li);
  };
  addRow("All nₗ¹", count(linComplete) + " / " + count(linTotal) + " (" + percent(linComplete, linTotal) + ")");
  if (ggNl1) addRow("gg nₗ¹", count(ggNl1.tally.complete) + " / " + count(ggNl1.total.count) + " (" + percent(ggNl1.tally.complete, ggNl1.total.count) + ")");
  if (qqNl1) addRow("q q̄ nₗ¹", count(qqNl1.tally.complete) + " / " + count(qqNl1.total.count) + " (+ H^(2,nₗ¹))");
  const note = element("p", "kpi-note", nl1KpiNote(remaining, snapshot.milestones));
  note.dataset.derived = "census";
  card.append(mini, note);
  return card;
}

function buildRuntimeChart(spec) {
  const card = element("article", "chart-card");
  card.id = "chart-runtime";
  card.append(element("h3", "", spec.title), element("p", "chart-sub", spec.subtitle));
  const legend = element("div", "chart-legend");
  for (const seg of spec.segments) {
    const item = element("span", "chart-legend-item");
    const sw = element("span", "chart-swatch");
    sw.style.background = seg.color;
    item.append(sw, seg.label);
    legend.append(item);
  }
  const expItem = element("span", "chart-legend-item");
  expItem.append(element("span", "chart-swatch chart-swatch-expected"), "Expected target range");
  legend.append(expItem);
  card.append(legend);

  const segColor = Object.fromEntries(spec.segments.map(s => [s.id, s.color]));
  const segLabel = Object.fromEntries(spec.segments.map(s => [s.id, s.label]));
  const W = 600, labelX = 124, trackX = 132, trackW = 342, valX = 482, rowH = 25, barH = 15;
  let y = 12;
  const totalHeight = spec.groups.reduce((acc, grp) => acc + 30 + grp.bars.length * rowH + 14, 16);
  const svg = svgEl("svg", {class: "chart-svg", viewBox: `0 0 ${W} ${totalHeight}`, role: "img",
    "aria-label": "Horizontal stacked per-point runtime chart in CPU-seconds per point"});
  const defs = svgEl("defs");
  const pat = svgEl("pattern", {id: "lr-hatch-teal", width: 8, height: 8, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)"});
  pat.append(svgEl("rect", {width: 8, height: 8, fill: "#fdf6e8"}));
  pat.append(svgEl("line", {x1: 0, y1: 0, x2: 0, y2: 8, stroke: "#b8873a", "stroke-width": 2.4}));
  defs.append(pat);
  svg.append(defs);

  for (const grp of spec.groups) {
    svg.append(svgEl("text", {x: 4, y: y + 11, "font-size": 11.5, "font-weight": 650}, grp.title));
    y += 18;
    const ticks = grp.max_s <= 250 ? [0, 50, 100, 150, 200] : [0, 100, 200, 300, 400];
    const gridTop = y + 4;
    const gridBottom = gridTop + grp.bars.length * rowH;
    for (const t of ticks) {
      const tx = trackX + (t / grp.max_s) * trackW;
      svg.append(svgEl("line", {x1: tx, y1: gridTop - 2, x2: tx, y2: gridBottom, stroke: "#e4eae6", "stroke-width": 1}));
      svg.append(svgEl("text", {x: tx, y: gridBottom + 11, "text-anchor": "middle", "font-size": 9, class: "svg-muted svg-mono"}, t + "s"));
    }
    y = gridTop;
    for (const bar of grp.bars) {
      const by = y + (rowH - barH) / 2;
      const lbl = svgEl("text", {x: labelX, y: by + 11, "text-anchor": "end", "font-size": 10.5,
        "font-weight": bar.kind === "measured" ? 680 : bar.kind === "expected" ? 600 : 500,
        fill: bar.kind === "measured" ? "#114b3c" : null,
        class: bar.kind === "expected" ? "svg-muted" : ""}, bar.label);
      svg.append(lbl);
      svg.append(svgEl("rect", {x: trackX, y: by, width: trackW, height: barH, rx: 2.5, fill: "#f2f5f3"}));
      if (bar.kind === "expected" && bar.range) {
        const [lo, hi] = bar.range;
        const xLo = trackX + (lo / grp.max_s) * trackW;
        const xHi = trackX + (hi / grp.max_s) * trackW;
        const rBase = svgEl("rect", {x: trackX, y: by, width: Math.max(4, xHi - trackX), height: barH, rx: 2.5,
          fill: "url(#lr-hatch-teal)", stroke: "#9c6615", "stroke-width": 1.2, "stroke-dasharray": "4 2.5"});
        rBase.append(svgEl("title", {}, `${bar.label}: expected ${lo}–${hi} CPU-s/pt (${bar.note || "target"})`));
        svg.append(rBase);
        svg.append(svgEl("rect", {x: xLo, y: by + 1, width: Math.max(3, xHi - xLo), height: barH - 2,
          fill: "#c89d54", "fill-opacity": 0.35}));
        svg.append(svgEl("line", {x1: xLo, y1: by - 1, x2: xLo, y2: by + barH + 1, stroke: "#77470d", "stroke-width": 1.6}));
        svg.append(svgEl("line", {x1: xHi, y1: by - 1, x2: xHi, y2: by + barH + 1, stroke: "#77470d", "stroke-width": 1.6}));
        svg.append(svgEl("text", {x: valX, y: by + 11, "font-size": 10.2, "font-weight": 620, fill: "#77470d", class: "svg-mono"},
          `~${lo}–${hi} s`));
        svg.append(svgEl("text", {x: W - 4, y: by + 11, "text-anchor": "end", "font-size": 8.8, fill: "#8a560f"}, "expected"));
      } else {
        let cx = trackX;
        for (const seg of spec.segments) {
          const val = bar.parts?.[seg.id] || 0;
          if (val <= 0) continue;
          const w = (val / grp.max_s) * trackW;
          const rect = svgEl("rect", {x: cx, y: by, width: Math.max(1.5, w), height: barH, fill: segColor[seg.id]});
          rect.append(svgEl("title", {}, `${bar.label} · ${segLabel[seg.id]}: ${val.toFixed(2)} CPU-s/pt`));
          svg.append(rect);
          cx += w;
        }
        if (bar.kind === "measured") {
          svg.append(svgEl("rect", {x: trackX, y: by, width: Math.max(2, cx - trackX), height: barH, rx: 1.5,
            fill: "none", stroke: "#114b3c", "stroke-width": 1.3}));
        }
        const totalText = bar.total.toFixed(1) + " s";
        svg.append(svgEl("text", {x: valX, y: by + 11, "font-size": 10.4, "font-weight": bar.kind === "measured" ? 700 : 620,
          fill: bar.kind === "measured" ? "#114b3c" : null, class: "svg-mono"}, totalText));
        svg.append(svgEl("text", {x: W - 4, y: by + 11, "text-anchor": "end", "font-size": 8.6,
          "font-weight": bar.kind === "measured" ? 650 : 400, fill: bar.kind === "measured" ? "#114b3c" : null,
          class: bar.kind === "measured" ? "" : "svg-muted"}, bar.tag));
      }
      y += rowH;
    }
    y += 22;
  }

  const wrap = element("div", "chart-svg-wrap");
  wrap.append(svg);
  card.append(wrap);
  return card;
}

function buildScalingChart(spec, rate) {
  const card = element("article", "chart-card");
  card.id = "chart-scaling";
  card.append(element("h3", "", spec.title), element("p", "chart-sub", spec.subtitle));
  const legend = element("div", "chart-legend");
  for (const s of spec.series) {
    const item = element("span", "chart-legend-item");
    const sw = element("span", "chart-swatch");
    if (s.kind === "band") {
      sw.style.background = "rgba(168, 100, 15, 0.22)";
      sw.style.border = "1px solid " + s.color;
    } else if (s.dashed) {
      sw.style.background = "repeating-linear-gradient(90deg, " + s.color + " 0 4px, transparent 4px 7px)";
      sw.style.height = "0.22rem";
    } else {
      sw.style.background = s.color;
      sw.style.height = "0.22rem";
    }
    item.append(sw, s.label);
    legend.append(item);
  }
  card.append(legend);

  const W = 600, H = 342, x0 = 58, x1 = 528, y0 = 24, y1 = 296;
  const minLogX = Math.log10(10), maxLogX = Math.log10(150000);
  const minLogY = 0, maxLogY = 6; // 1 to 1,000,000 core-h
  const px = n => x0 + ((Math.log10(n) - minLogX) / (maxLogX - minLogX)) * (x1 - x0);
  const py = ch => y1 - ((Math.log10(Math.max(1, ch)) - minLogY) / (maxLogY - minLogY)) * (y1 - y0);

  const svg = svgEl("svg", {class: "chart-svg", viewBox: `0 0 ${W} ${H}`, role: "img",
    "aria-label": "Log-log cumulative core-hours and CHF scaling chart from 10 to 150,000 phase-space points"});

  // Vertical highlight at 15,000 points
  const x15k = px(15000);
  svg.append(svgEl("rect", {x: x15k - 14, y: y0, width: 28, height: y1 - y0, fill: "#e6f4ee", "fill-opacity": 0.7}));
  svg.append(svgEl("line", {x1: x15k, y1: y0, x2: x15k, y2: y1, stroke: "#0e665b", "stroke-width": 1, "stroke-dasharray": "3 3"}));
  svg.append(svgEl("text", {x: x15k, y: y0 - 7, "text-anchor": "middle", "font-size": 9.5, "font-weight": 650, fill: "#0e665b"}, "15k target"));

  // Horizontal grid + Y labels (core-h left, CHF right)
  const yLabels = ["1", "10", "100", "1k", "10k", "100k", "1M"];
  const chfLabels = ["0.002", "0.02", "0.2", "2", "20", "200", "2k"];
  for (let p = 0; p <= 6; p++) {
    const yy = py(10 ** p);
    svg.append(svgEl("line", {x1: x0, y1: yy, x2: x1, y2: yy, stroke: p === 0 ? "#9cb0ac" : "#e4eae6", "stroke-width": 1}));
    svg.append(svgEl("text", {x: x0 - 6, y: yy + 3.5, "text-anchor": "end", "font-size": 9.5, class: "svg-muted svg-mono"}, yLabels[p]));
    svg.append(svgEl("text", {x: x1 + 6, y: yy + 3.5, "text-anchor": "start", "font-size": 9.2, fill: "#0e665b", class: "svg-mono"}, chfLabels[p] + " CHF"));
  }
  svg.append(svgEl("text", {x: 8, y: y0 - 7, "font-size": 9.2, "font-weight": 600, class: "svg-muted"}, "core-h"));
  svg.append(svgEl("text", {x: W - 6, y: y0 - 7, "text-anchor": "end", "font-size": 9.2, "font-weight": 600, fill: "#0e665b"}, "cost (CHF)"));

  // X ticks
  const tickLabel = n => n >= 1000 ? (n / 1000) + "k" : String(n);
  for (const n of spec.points_ticks) {
    const xx = px(n);
    svg.append(svgEl("line", {x1: xx, y1: y1, x2: xx, y2: y1 + 5, stroke: "#7f9490", "stroke-width": 1}));
    svg.append(svgEl("text", {x: xx, y: y1 + 17, "text-anchor": "middle", "font-size": 9.5,
      "font-weight": n === 15000 ? 700 : 500, class: "svg-mono"}, tickLabel(n)));
  }
  svg.append(svgEl("text", {x: (x0 + x1) / 2, y: H - 6, "text-anchor": "middle", "font-size": 10, class: "svg-muted"},
    "Phase-space points evaluated (log scale)"));

  const samples = [10, 30, 100, 300, 1000, 3000, 15000, 50000, 150000];
  for (const s of spec.series) {
    if (s.kind === "band" && s.band_core_h) {
      const [lo, hi] = s.band_core_h;
      const yTop = py(hi), yBot = py(lo);
      const band = svgEl("rect", {x: x0, y: yTop, width: x1 - x0, height: yBot - yTop, fill: s.color, "fill-opacity": 0.13});
      band.append(svgEl("title", {}, `${s.label}: ${lo}–${hi} core-h`));
      svg.append(band);
      svg.append(svgEl("text", {x: x0 + 6, y: yTop + 12, "font-size": 9, fill: "#77470d", "font-weight": 600},
        "PreRed deg ≤ 12 hybrid (20–478 core-h)"));
      continue;
    }
    const evalY = (n, sp) => (s.upfront_core_h || 0) + (n * sp) / 3600;
    if (s.per_point_range_s) {
      const [loS, hiS] = s.per_point_range_s;
      const topPts = samples.map(n => `${px(n).toFixed(1)},${py(evalY(n, hiS)).toFixed(1)}`);
      const botPts = [...samples].reverse().map(n => `${px(n).toFixed(1)},${py(evalY(n, loS)).toFixed(1)}`);
      svg.append(svgEl("polygon", {points: [...topPts, ...botPts].join(" "), fill: s.color, "fill-opacity": s.dashed ? 0.09 : 0.14}));
    }
    const pts = samples.map(n => `${px(n).toFixed(1)},${py(evalY(n, s.per_point_s)).toFixed(1)}`).join(" ");
    const line = svgEl("polyline", {points: pts, fill: "none", stroke: s.color, "stroke-width": s.dashed ? 1.8 : 2.5,
      "stroke-dasharray": s.dashed ? "6 4" : null});
    const at15k = evalY(15000, s.per_point_s);
    line.append(svgEl("title", {}, `${s.label} · 15k pts: ${at15k.toFixed(1)} core-h (${(at15k * rate).toFixed(2)} CHF)`));
    svg.append(line);
    if (!s.dashed || s.kind === "nogo") {
      const dotY = py(at15k);
      svg.append(svgEl("circle", {cx: x15k, cy: dotY, r: 3.8, fill: s.color, stroke: "#fff", "stroke-width": 1.4}));
    }
  }

  // Direct callout for PreRed NO-GO vs LiveRed at 15k (data-driven via spec.callout with fallback)
  const co = spec.callout || {t1_y_core_h: 339, gap_text: "~319–369× cheaper", box_text: "314–364 core-h"};
  const yPre = py(115972);
  const yT1 = py(co.t1_y_core_h);
  svg.append(svgEl("text", {x: x0 + 6, y: yPre - 6, "font-size": 9.8, "font-weight": 680, fill: "#9c2b21"},
    "PreRed 5D T1 s191 (NO-GO): 115,972 core-h (232 CHF)"));
  svg.append(svgEl("line", {x1: x15k - 22, y1: yPre + 5, x2: x15k - 22, y2: yT1 - 5, stroke: "#9c2b21", "stroke-width": 1.3}));
  svg.append(svgEl("text", {x: x15k - 28, y: (yPre + yT1) / 2 + 3, "text-anchor": "end", "font-size": 9.5, "font-weight": 680, fill: "#9c2b21"},
    co.gap_text));
  const boxH = co.sub_text ? 26 : 15;
  const boxW = co.sub_text ? 116 : 92;
  svg.append(svgEl("rect", {x: x15k - boxW - 26, y: yT1 - boxH - 8, width: boxW, height: boxH, rx: 2.5, fill: "#ffffff", "fill-opacity": 0.94, stroke: "#b7d5cc", "stroke-width": 0.8}));
  svg.append(svgEl("text", {x: x15k - boxW / 2 - 26, y: yT1 - boxH + 3, "text-anchor": "middle", "font-size": 8.6, "font-weight": 660, fill: "#0e665b", class: "svg-mono"},
    co.box_text));
  if (co.sub_text) {
    svg.append(svgEl("text", {x: x15k - boxW / 2 - 26, y: yT1 - boxH + 14, "text-anchor": "middle", "font-size": 8.1, "font-weight": 580, fill: "#2b7a78", class: "svg-mono"},
      co.sub_text));
  }

  const wrap = element("div", "chart-svg-wrap");
  wrap.append(svg);
  card.append(wrap);
  const foot = element("p", "lr-footnote", "Note: sector-127 curves show per-point + 287.5 s compile (161–174 core-h at 15k pts); adding the one-off 189.7 core-h AMFlow boundary brings 15k total to 350–363 core-h (still > 315× below 5D PreRed).");
  card.append(foot);
  return card;
}

const provenanceLabels = {public: "Public", certified: "Certified", review: "In review", active: "Active"};

function provenancePill(status, label) {
  const cls = {public: "prov-public", certified: "prov-certified", review: "prov-review", active: "prov-active"}[status] || "prov-active";
  const pill = element("span", "prov-pill " + cls, label || provenanceLabels[status] || status);
  pill.dataset.status = status;
  return pill;
}

function renderProgrammeProgress() {
  const lr = snapshot.livered;
  const prog = lr?.programme_progress;
  const section = byId("programme-progress");
  if (!prog || !section) return;

  byId("programme-progress-heading").textContent = prog.title;
  byId("programme-progress-subtitle").textContent = prog.subtitle;
  const revPill = byId("programme-rev-pill");
  if (revPill && snapshot.snapshot?.revision) {
    // The science revision whose public releases are counted, not the repository HEAD: dashboard records are committed
    // after it (review B6).
    revPill.textContent = "Science revision · " + String(snapshot.snapshot.revision).slice(0, 8);
    revPill.title = "Commit of the public science results counted on this page" + (snapshot.snapshot.timestamp ? " (" + snapshot.snapshot.timestamp.replace("T", " ").replace(/:\d\dZ$/, " UTC") + ")" : "") +
      ". The dashboard record that publishes this snapshot is a later commit; this is a static snapshot, not live telemetry." +
      (snapshot.snapshot.latest_science && snapshot.snapshot.latest_science !== snapshot.snapshot.revision
        ? " The newest science change in it is " + String(snapshot.snapshot.latest_science).slice(0, 8) + "." : "");
    revPill.hidden = false;
  }

  // 1. 4-Pillar Programme Progress Strip
  const strip = byId("pillar-strip");
  const cards = prog.pillars.map(pillar => {
    const card = element("article", "pillar-card pillar-" + pillar.status);
    card.id = "pillar-" + pillar.id;
    card.dataset.pillar = pillar.id;
    card.dataset.status = pillar.status;

    const top = element("div", "pillar-top");
    top.append(element("span", "pillar-kicker", pillar.kicker), provenancePill(pillar.status, pillar.status_label));
    card.append(top);

    const metricRow = element("div", "pillar-metric-row");
    metricRow.append(
      element("span", "numeric pillar-metric", pillar.metric),
      element("span", "numeric pillar-pct-chip", pillar.percent_text)
    );
    card.append(metricRow);

    const barWrap = element("div", "pillar-bar-wrap");
    const barMeta = element("div", "pillar-bar-meta");
    barMeta.append(element("span", "pillar-bar-label", pillar.bar_label), element("span", "numeric pillar-bar-val", pillar.bar_value));
    const track = element("div", "pillar-bar-track");
    track.setAttribute("role", "progressbar");
    track.setAttribute("aria-label", pillar.kicker + ": " + pillar.bar_label + " " + pillar.bar_value);
    track.setAttribute("aria-valuemin", "0");
    track.setAttribute("aria-valuemax", "100");
    track.setAttribute("aria-valuenow", String(pillar.progress_pct));
    const fill = element("span", "pillar-bar-fill pillar-fill-" + pillar.status);
    fill.style.width = Math.max(0, Math.min(100, Number(pillar.progress_pct))) + "%";
    track.append(fill);
    barWrap.append(barMeta, track);
    card.append(barWrap);

    card.append(element("p", "pillar-delta", pillar.delta));
    const scope = pillarTimingScope(pillar, lr);
    if (scope) {
      const line = element("p", "pillar-delta timing-scope", scope);
      line.dataset.scope = "livered-t1";
      card.append(line);
    }

    const ul = element("ul", "pillar-bullets");
    for (const line of pillar.details) ul.append(element("li", "", line));
    card.append(ul);

    const foot = element("div", "pillar-footer");
    const jump = element("a", "pillar-jump", pillar.link_label);
    jump.href = pillar.link;
    jump.addEventListener("click", () => {
      const target = byId(pillar.link.slice(1));
      if (target) reveal(target);
    });
    foot.append(jump);
    if (pillar.external_links?.length) {
      const ext = element("span", "pillar-ext-links");
      for (const item of pillar.external_links) {
        const a = sourceLink(item.label, item.url);
        a.classList.add("pillar-ext-chip");
        ext.append(a);
      }
      foot.append(ext);
    }
    card.append(foot);
    return card;
  });
  strip.replaceChildren(...cards);

  // 2. Compact Recent Milestones & Active Workstreams Timeline
  const ms = lr.recent_milestones;
  const tlBlock = byId("milestone-timeline");
  if (ms && tlBlock) {
    const head = element("div", "timeline-head");
    const titleGroup = element("div");
    titleGroup.append(element("h3", "", ms.title), element("p", "", ms.subtitle));
    const activeCount = ms.items.filter(item => item.status === "active").length;
    const publicCount = ms.items.filter(item => item.status === "public").length;
    const certCount = ms.items.filter(item => item.status === "certified").length;
    const reviewCount = ms.items.filter(item => item.status === "review").length;
    const counts = element("span", "timeline-counts numeric",
      activeCount + " active · " + (reviewCount ? reviewCount + " in review · " : "") + publicCount + " public · " + certCount + " certified");
    head.append(titleGroup, counts);

    const wrap = element("div", "timeline-wrap");
    const table = element("table", "timeline-table");
    table.append(element("caption", "sr-only", ms.title));
    const thead = table.createTHead().insertRow();
    for (const col of ["Status", "Timestamp (UTC)", "Workstream", "Milestone & measured delta", "Models & links"]) {
      const th = element("th", "", col);
      th.scope = "col";
      thead.append(th);
    }
    const tbody = table.createTBody();
    for (const item of ms.items) {
      const row = tbody.insertRow();
      row.id = "milestone-" + item.id;
      row.dataset.status = item.status;
      if (item.status === "active" || item.status === "review") row.className = "timeline-row-" + item.status;

      const cStatus = row.insertCell();
      cStatus.dataset.label = "Status";
      cStatus.append(provenancePill(item.status));

      const cTime = row.insertCell();
      cTime.dataset.label = "Timestamp (UTC)";
      cTime.className = "timeline-time numeric";
      cTime.append(timeElement(item.utc, true) || item.utc);

      const cStream = row.insertCell();
      cStream.dataset.label = "Workstream";
      cStream.className = "timeline-stream";
      cStream.textContent = item.stream;

      const cSummary = row.insertCell();
      cSummary.dataset.label = "Milestone & measured delta";
      cSummary.className = "timeline-summary";
      cSummary.textContent = item.summary;

      const cMeta = row.insertCell();
      cMeta.dataset.label = "Models & links";
      cMeta.className = "timeline-meta";
      cMeta.append(element("span", "timeline-models", item.models));
      if (item.links?.length) {
        const linkWrap = element("span", "timeline-links");
        for (const l of item.links) {
          const a = sourceLink(l.label, l.url);
          a.classList.add("timeline-link-chip");
          linkWrap.append(a);
        }
        cMeta.append(linkWrap);
      }
    }
    wrap.append(table);
    tlBlock.replaceChildren(head, wrap);
    tlBlock.hidden = false;
  }

  renderCriticalPath();
  section.hidden = false;
  if (byId("progress-nav")) byId("progress-nav").hidden = false;
}

// Critical path to the first full double-virtual matrix element. Every count comes from data.json, which
// generate.py computes from the remaining-work inventories; only the estimate ranges are written by hand.
function renderCriticalPath() {
  const cp = snapshot.livered?.critical_path;
  const block = byId("critical-path");
  if (!cp || !block) return;
  const sum = cp.summary;
  const maximalById = new Map((snapshot.remaining?.families?.maximal_families || []).map(family => [family.id, family]));
  const familiesAsOf = snapshot.remaining?.families?.as_of || null;
  const head = element("div", "cp-head");
  const titleGroup = element("div", "cp-title");
  const h3 = element("h3", "", cp.title);
  h3.id = "critical-path-heading";
  titleGroup.append(h3, element("p", "", cp.subtitle));
  const kpis = element("div", "cp-kpis");
  const kpi = (value, label) => {
    const box = element("div", "cp-kpi");
    box.append(element("span", "numeric cp-kpi-value", value), element("span", "cp-kpi-label", label));
    return box;
  };
  kpis.append(
    kpi(count(sum.complete) + " / " + count(sum.graphs), "graphs public (" + sum.percent.toFixed(1) + "%)"),
    kpi(count(sum.open), "graphs open"),
    kpi(count(sum.maximal_open) + " / " + count(sum.maximal_families), "maximal families still open"),
    kpi(cp.eta_headline, cp.eta_headline_label));
  head.append(titleGroup, kpis);

  // 1. Six-component completion matrix
  const matrix = element("div", "cp-block");
  const mHead = element("div", "cp-block-head");
  mHead.append(element("h4", "", "1 · Six-component physical completion"), element("code", "cp-formula", cp.formula));
  const grid = element("div", "cp-components");
  const stateLabel = {complete: "100% complete", final: "Final pair", open: "Open", bottleneck: "Main bottleneck", ready: "Verified · ready"};
  for (const comp of cp.components) {
    const card = element("article", "cp-comp cp-state-" + comp.state);
    card.id = "cp-" + comp.id;
    const top = element("div", "cp-comp-top");
    top.append(element("span", "cp-comp-title", comp.title), element("span", "cp-chip cp-chip-" + comp.state, stateLabel[comp.state] || comp.state));
    card.append(top);
    if (comp.cells?.length) {
      const pct = comp.graphs ? 100 * comp.complete / comp.graphs : 0;
      const meta = element("div", "cp-comp-count");
      meta.append(element("span", "numeric cp-comp-num", count(comp.complete) + " / " + count(comp.graphs)),
        element("span", "numeric cp-comp-open", count(comp.open) + " open"));
      const track = element("div", "pillar-bar-track cp-track");
      track.setAttribute("role", "progressbar");
      track.setAttribute("aria-label", comp.title + ": " + count(comp.complete) + " of " + count(comp.graphs) + " graphs");
      track.setAttribute("aria-valuemin", "0");
      track.setAttribute("aria-valuemax", "100");
      track.setAttribute("aria-valuenow", pct.toFixed(1));
      const fill = element("span", "pillar-bar-fill cp-fill-" + comp.state);
      fill.style.width = pct.toFixed(2) + "%";
      track.append(fill);
      card.append(meta, track);
      const parts = comp.cells.map(c => (c.cell.startsWith("gg") ? "gg" : "q q̄") + " " + count(c.complete) + " / " + count(c.graphs) +
        (c.cell.endsWith("-1") && c.partial_names.length ? " (open: " + c.partial_names.join(" = ") + ")" : ""));
      if (comp.nonplanar_open != null) parts.push("only " + count(comp.nonplanar_open) + " open non-planar graphs");
      card.append(element("p", "cp-comp-cells numeric", parts.join(" · ")));
    } else {
      const meta = element("div", "cp-comp-count");
      meta.append(element("span", "numeric cp-comp-num", comp.state === "complete" ? "100%" : "Ready"),
        element("span", "cp-comp-open", comp.milestones.length ? comp.milestones.length + " public coefficients" : ""));
      card.append(meta);
    }
    card.append(element("p", "cp-comp-scope", comp.scope));
    const staleSum = staleGraphSum(comp.scope, snapshot.remaining);
    if (staleSum) {
      const note = element("p", "work-note stale-count", staleGraphSumNote(staleSum) + " Census of the q q̄ nₗ¹ cell: " +
        (censusTotals(snapshot.remaining).nl1.channels.filter(item => item.channel !== "gg").map(item => count(item.complete) + " / " + count(item.total)).join(", ") || "none") + " public.");
      note.dataset.stale = "graph-sum";
      card.append(note);
    }
    const eta = element("dl", "cp-eta");
    const pair = (k, v) => { const row = element("div"); row.append(element("dt", "", k), element("dd", "numeric", v)); return row; };
    eta.append(pair("ETA", comp.eta), pair("Cost", comp.cost));
    card.append(eta, element("p", "cp-comp-note", comp.note));
    const staleComp = staleFamilyCounts(comp.note, maximalById);
    if (staleComp.length) card.append(element("p", "work-note stale-count", staleFamilyNote(staleComp, familiesAsOf)));
    grid.append(card);
  }
  matrix.append(mHead, grid);

  // 2. Tier table: why graph share is not compute share
  const tiersBlock = element("div", "cp-block");
  const tHead = element("div", "cp-block-head");
  tHead.append(element("h4", "", "2 · " + cp.tiers_title));
  tiersBlock.append(tHead);
  tiersBlock.append(element("p", "cp-block-sub",
    cp.tiers_subtitle + " Audited " + count(sum.maximal_families) + " maximal 8-propagator families: " + count(sum.maximal_closed) +
    " closed, " + count(sum.maximal_open) + " open; new genuine masters " + sum.masters_estimate.replace(/^about /, "~") +
    " estimated (upper count " + count(sum.masters_new_upper) + ", ≤ " + count(sum.masters_not_in_published_upper) +
    " outside published literature)."));
  const wrap = element("div", "timeline-wrap cp-tier-wrap");
  const table = element("table", "timeline-table cp-tier-table");
  table.append(element("caption", "sr-only", cp.tiers_title));
  const thead = table.createTHead().insertRow();
  for (const col of ["Tier", "Open families", "Open graphs", "New masters (upper)", "Difficulty"]) {
    const th = element("th", "", col);
    th.scope = "col";
    thead.append(th);
  }
  const tbody = table.createTBody();
  const addRow = (tone, title, families, graphs, masters, difficulty, note) => {
    const row = tbody.insertRow();
    row.className = "cp-tier cp-tone-" + tone;
    const cells = [["Tier", title, "cp-tier-title"], ["Open families", families, "numeric"], ["Open graphs", graphs, "numeric cp-tier-graphs"],
      ["New masters (upper)", masters, "numeric"]];
    for (const [label, text, cls] of cells) {
      const td = row.insertCell();
      td.dataset.label = label;
      td.className = cls;
      td.textContent = text;
    }
    const td = row.insertCell();
    td.dataset.label = "Difficulty";
    td.append(element("span", "cp-chip cp-tone-chip-" + tone, difficulty), element("span", "cp-tier-note", note));
  };
  const nf = cp.non_family;
  addRow("now", nf.title, "—", count(nf.open) + " (" + count(nf.not_started) + " not started + " + count(nf.partial) + " partial" +
    (nf.partial_names.length ? " " + nf.partial_names.join(", ") : "") + ")", "—", nf.difficulty, nf.note);
  for (const tier of cp.tiers) {
    const split = tier.by_top_lines.length > 1
      ? " (" + tier.by_top_lines.map(b => count(b.families) + " " + b.top_lines + "-top").join(" + ") + ")" : "";
    let note = tier.note;
    if (tier.tone === "hardest") note += " " + count(sum.elliptic_flag_classes) + " sector classes across the " + count(sum.maximal_open) + " open families carry an elliptic-sunrise flag.";
    addRow(tier.tone, tier.title, count(tier.families) + split, count(tier.graphs_open), "≤ " + count(tier.masters_new_upper), tier.difficulty, note);
  }
  wrap.append(table);
  tiersBlock.append(wrap);

  // 3. Calibration basis and unmeasured risks
  const cal = element("div", "cp-block cp-calibration");
  const cHead = element("div", "cp-block-head");
  cHead.append(element("h4", "", "3 · " + cp.calibration.title));
  const list = element("ul", "cp-cal-list");
  for (const item of cp.calibration.items) {
    const li = element("li");
    let text = item.text;
    if (/unmeasured risk/i.test(item.label)) {
      text += " Scope of that risk: " + count(sum.hardest_families) + " open non-planar 5–6-top families (" + count(sum.hardest_graphs_open) +
        " open graphs) and " + count(sum.gg_closed_top_loop_open) + " open gg nₗ⁰ closed-top-loop graphs.";
    }
    li.append(element("strong", "", item.label + ": "), document.createTextNode(text));
    const staleItem = staleFamilyCounts(item.text, maximalById);
    if (staleItem.length) {
      const note = element("span", "work-note stale-count", staleFamilyNote(staleItem, familiesAsOf));
      note.dataset.stale = "family-count";
      li.append(note);
    }
    list.append(li);
  }
  cal.append(cHead, list);

  block.replaceChildren(head, matrix, tiersBlock, cal);
  block.hidden = false;
  if (byId("critical-nav")) byId("critical-nav").hidden = false;
}

function renderLiveRed() {
  const lr = snapshot.livered;
  if (!lr) return;
  byId("livered-heading").textContent = lr.title;
  byId("livered-subtitle").textContent = lr.subtitle;
  const basisBadgeNode = byId("livered-basis");
  if (basisBadgeNode) basisBadgeNode.textContent = lr.basis === "public" ? "public" : internalBadge;

  // 1. Executive KPI Strip (Coverage + 3 LiveRed/PreRed KPIs)
  const kpiWrap = byId("kpi-strip");
  const kpiNodes = [];
  const covCard = buildCoverageKpi(snapshot.remaining);
  if (covCard) kpiNodes.push(covCard);
  for (const kpi of lr.kpis) {
    const cls = kpi.kind === "verdict_nogo" ? "kpi-card kpi-nogo" : kpi.kind === "measured" ? "kpi-card" : "kpi-card kpi-component";
    const card = element("article", cls);
    card.id = "kpi-" + kpi.id;
    card.append(element("span", "kpi-kicker", kpi.kicker));
    const vr = element("div", "kpi-value-row");
    vr.append(element("span", "numeric kpi-value", kpi.value));
    card.append(vr, element("span", "kpi-sub", kpi.secondary), element("span", "kpi-cost", kpi.cost_15k));
    const tagRow = element("div", "kpi-tag-row");
    const pillCls = kpi.kind === "verdict_nogo" ? "rev-badge rev-partial" : kpi.kind === "measured" ? "mode-pill mode-measured" : "mode-pill mode-component";
    tagRow.append(element("span", pillCls, kpi.kind_label));
    card.append(tagRow, element("div", "kpi-expected", kpi.expected), element("p", "kpi-note", kpi.note));
    const scope = liveredScope(kpi.id, lr);
    if (scope) {
      const line = element("p", "kpi-note timing-scope", scope);
      line.dataset.scope = kpi.id;
      card.append(line);
    }
    kpiNodes.push(card);
  }
  kpiWrap.replaceChildren(...kpiNodes);

  // 2. HEPKit Topology Benchmark Cards
  const topoWrap = byId("livered-topologies");
  const topoCards = lr.topologies.map(topo => {
    const card = element("article", "topo-card");
    card.id = "topo-" + topo.id;
    const head = element("div", "topo-head");
    const tg = element("div", "topo-title-group");
    const famLink = element("a", "topo-family-link", "Family " + topo.family_id + " ↓");
    famLink.href = topo.family_link;
    famLink.addEventListener("click", () => {
      const el = byId(topo.family_link.slice(1));
      if (el) reveal(el);
    });
    tg.append(element("h3", "topo-title", topo.title), famLink);
    head.append(tg, reviewBadge(topo.review_badge, topo.review_tone));
    card.append(head);

    const visual = element("div", "topo-visual-row");
    visual.append(hepkitFigure(topo.drawing_id, topo.drawing_caption, topo.title));
    const metrics = element("div", "topo-metrics");
    const addM = (label, value, isMono = false) => {
      const block = element("div", "topo-metric-line");
      block.append(element("span", "topo-metric-label", label),
        element("span", isMono ? "topo-metric-value numeric" : "topo-metric-value", value));
      metrics.append(block);
    };
    addM(topo.current_kind === "measured" ? "Current (measured e2e)" : "Current (" + topo.current_kind + " model)", topo.current_measured, true);
    addM("15k-point cost", topo.cost_15k, true);
    addM("Baseline", topo.baseline);
    addM("Topology & scale", topo.scope);
    addM("Verified accuracy", topo.accuracy);
    visual.append(metrics);
    card.append(visual);

    const expBox = element("div", "topo-expected-box");
    expBox.append(element("strong", "", "Expected targets (not yet measured): "), topo.expected_1j + " → " + topo.expected_sym + ".");
    card.append(expBox);

    const cav = element("details", "topo-caveats");
    cav.append(element("summary", "", "Disclosed caveats & review findings (" + topo.caveats.length + ")"));
    const ul = element("ul");
    for (const c of topo.caveats) ul.append(element("li", "", c));
    cav.append(ul);
    card.append(cav);
    return card;
  });
  topoWrap.replaceChildren(...topoCards);

  // 3. Pure SVG Charts (Runtime Progression + Log-Log Cost Scaling)
  byId("livered-charts").replaceChildren(
    buildRuntimeChart(lr.runtime_chart),
    buildScalingChart(lr.scaling_chart, lr.rate_chf_per_core_h)
  );

  // 4. Accuracy & Verification Strip
  byId("livered-accuracy").replaceChildren(...lr.accuracy_strip.map(item => {
    const pill = element("div", "acc-pill" + (item.status === "partial" ? " acc-partial" : ""));
    pill.append(element("span", "acc-label", item.label), element("span", "acc-value", item.value),
      element("span", "acc-detail", item.detail));
    return pill;
  }));

  // 5. 5-Asset One-Off Preparation Strip
  const assetsBlock = byId("livered-assets");
  const aHead = element("div", "livered-subhead");
  aHead.append(element("h3", "", "One-off preparation assets (amortised across all phase-space points)"),
    element("p", "", "Five reusable family assets built once before Monte Carlo evaluation; per-point replay pays only the 6-stage pipeline below."));
  const aGrid = element("div", "assets-grid");
  for (const a of lr.one_off_assets) {
    const card = element("article", "asset-card" + (a.status === "planned" ? " asset-planned" : ""));
    const top = element("div", "asset-top");
    const badgeLabel = a.status === "verified" ? "verified" : a.status === "in_flight" ? "Track 1J" : "planned";
    const badgeTone = a.status === "verified" ? "pass" : a.status === "in_flight" ? "in_flight" : "planned";
    top.append(element("span", "asset-step", a.step), reviewBadge(badgeLabel, badgeTone));
    card.append(top, element("h4", "asset-title", a.title), element("span", "asset-cost", a.cost),
      element("p", "asset-detail", a.detail));
    aGrid.append(card);
  }
  assetsBlock.replaceChildren(aHead, aGrid);

  // 6. 6-Stage Per-Point Pipeline Matrix
  const pipeBlock = byId("livered-pipeline");
  const pHead = element("div", "livered-subhead");
  pHead.append(element("h3", "", "6-stage per-point pipeline matrix (current measured vs expected targets)"),
    element("p", "", "Stage-by-stage breakdown of certified sf_eval CPU-s/pt, bottleneck share, independent review status (Claude Opus 5.5 / Gemini 4 Neon / GPT 6.3 Astra), and active Symbolica / MC-grid optimization levers."));
  const pWrap = element("div", "lr-table-wrap");
  const pTable = element("table", "lr-table");
  const pThead = pTable.createTHead().insertRow();
  for (const col of ["Stage", "Planar T1 (1P-d sf_eval)", "Sector 127 (1P-d sf / 1H)", "Review status", "Active lever (1P-d / Symbolica)", "Expected target"]) {
    const th = element("th", "", col);
    th.scope = "col";
    pThead.append(th);
  }
  const pBody = pTable.createTBody();
  for (const st of lr.pipeline_stages) {
    const row = pBody.insertRow();
    const c1 = row.insertCell();
    c1.dataset.label = "Stage";
    c1.append(element("span", "lr-stage-name", st.step + ". " + st.stage));
    const c2 = row.insertCell();
    c2.dataset.label = "Planar T1 (1P-d sf_eval)";
    c2.append(element("span", "numeric", st.t1_current), element("span", "lr-share", st.t1_share));
    const c3 = row.insertCell();
    c3.dataset.label = "Sector 127 (1P-d sf / 1H)";
    c3.append(element("span", "numeric", st.s127_current));
    if (st.s127_share !== "—") c3.append(element("span", "lr-share", st.s127_share));
    const c4 = row.insertCell();
    c4.dataset.label = "Review status";
    c4.append(reviewBadge(st.review, st.review_tone));
    const c5 = row.insertCell();
    c5.dataset.label = "Active lever";
    c5.textContent = st.lever;
    const c6 = row.insertCell();
    c6.dataset.label = "Expected target (not measured)";
    c6.className = "lr-expected-cell numeric";
    c6.textContent = st.expected;
  }
  pWrap.append(pTable);
  pipeBlock.replaceChildren(pHead, pWrap, element("p", "lr-footnote", lr.pipeline_footnote));

  // 7. Granular Track Progression (v16b -> 1F -> 1G -> 1H -> 1I -> 1J -> 1K -> 1L -> Symbolica)
  const trBlock = byId("livered-tracks");
  const tHead = element("div", "livered-subhead");
  tHead.append(element("h3", "", "Development track progression (v16b → 1F–1K → 1L-b/1M held → 1O-c sf_eval → 1P–1P-c → 1P-d certified → Symbolica)"),
    element("p", "", "Complete track-by-track record with before/after timings, verified digits, independent cross-model verdicts (Claude Opus 5.5 / Gemini 4 Neon / GPT 6.3 Astra), and every disclosed caveat or hardening item."));
  const tWrap = element("div", "lr-table-wrap");
  const tTable = element("table", "lr-table");
  const tThead = tTable.createTHead().insertRow();
  for (const col of ["Track", "Scope", "Before → after timing", "Accuracy & controls", "Review / status"]) {
    const th = element("th", "", col);
    th.scope = "col";
    tThead.append(th);
  }
  const tBody = tTable.createTBody();
  for (const tr of lr.tracks) {
    const row = tBody.insertRow();
    if (tr.status === "in_flight") row.className = "track-row-flight";
    else if (tr.status === "planned") row.className = "track-row-planned";
    const c1 = row.insertCell();
    c1.dataset.label = "Track";
    c1.append(element("span", "lr-stage-name numeric", tr.name));
    const c2 = row.insertCell();
    c2.dataset.label = "Scope & caveats";
    c2.append(element("span", "", tr.scope));
    const cav = element("details", "track-caveat-details");
    cav.append(element("summary", "", "Caveats & hardening"), element("p", "", tr.caveats));
    c2.append(cav);
    const c3 = row.insertCell();
    c3.dataset.label = "Before → after timing";
    c3.className = tr.status === "in_flight" || tr.status === "planned" ? "lr-expected-cell" : "";
    c3.textContent = tr.before_after;
    const c4 = row.insertCell();
    c4.dataset.label = "Accuracy & controls";
    c4.textContent = tr.accuracy;
    const c5 = row.insertCell();
    c5.dataset.label = "Review / status";
    const tone = (tr.review.includes("PASS") || tr.review.includes("CERTIFIED")) ? "pass" : (tr.review.includes("PARTIAL") || tr.review.includes("FAIL")) ? "partial" :
      tr.status === "in_flight" ? "in_flight" : "planned";
    c5.append(reviewBadge(tr.review, tone));
  }
  tWrap.append(tTable);
  trBlock.replaceChildren(tHead, tWrap);

  byId("livered").hidden = false;
  if (byId("livered-nav")) byId("livered-nav").hidden = false;
}

function renderClosingPath() {
  const cp = snapshot.livered?.closing_path;
  if (!cp) return;
  // Once every nₗ¹ graph is public the closing path is history: the heading says so (owner request, 16 Dec 2026).
  const nl1 = censusTotals(snapshot.remaining).nl1;
  const closed = nl1.total > 0 && nl1.complete === nl1.total;
  const closure = (snapshot.livered.programme_progress?.pillars || []).find(item => item.id === "d0937-closure");
  const commit = /\b[0-9a-f]{8}\b/.exec(closure?.status_label || "")?.[0];
  const heading = byId("closing-heading");
  heading.textContent = closed ? "Retrospective" + (commit ? " (closed at " + commit + ")" : "") + " · " + cp.title : cp.title;
  heading.dataset.retrospective = String(closed);
  byId("closing-subtitle").textContent = (closed ? "Completed work, kept as dated history: " : "") + cp.subtitle;
  const cards = cp.cards.map(card => {
    const art = element("article", "closing-card");
    art.id = "closing-" + card.id;
    const head = element("div", "closing-head");
    const tg = element("div");
    tg.append(element("span", "closing-kicker", card.kicker), element("h3", "", card.title));
    head.append(tg, reviewBadge(card.badge, card.badge_tone));
    art.append(head);

    const drawBox = element("div", "closing-drawings" + (card.secondary_drawing_id ? " two-up" : ""));
    drawBox.append(hepkitFigure(card.drawing_id, card.drawing_caption, card.title));
    if (card.secondary_drawing_id) {
      drawBox.append(hepkitFigure(card.secondary_drawing_id, card.secondary_drawing_caption, card.title + " secondary"));
    }
    art.append(drawBox);

    const dl = element("dl", "closing-metrics");
    for (const m of card.metrics) {
      const div = element("div");
      div.append(element("dt", "", m.label), element("dd", "", m.value));
      dl.append(div);
    }
    art.append(dl);

    const link = element("a", "topo-family-link", "Inspect family / cell details ↑");
    link.href = card.family_link;
    link.addEventListener("click", () => {
      const target = byId(card.family_link.slice(1));
      if (target) reveal(target);
    });
    art.append(link);
    return art;
  });
  byId("closing-cards").replaceChildren(...cards);
  byId("closing-path").hidden = false;
  if (byId("closing-nav")) byId("closing-nav").hidden = false;
}

async function start() {
  try {
    snapshot = await fetchJSON("data.json", 90000);
    if (snapshot.schema_version !== 1 || !snapshot.snapshot ||
        !["milestones", "stages", "checks", "sources"].every(key => Array.isArray(snapshot[key]))) {
      throw new Error("Unrecognised snapshot");
    }
    sourceById = new Map(snapshot.sources.map(source => [source.id, source]));
    renderSnapshot();
    prepareRemaining();
    renderProgrammeProgress();
    renderLiveRed();
    renderCoverage();
    renderRemaining();
    renderClosingPath();
    renderSummaryCards();
    renderCampaigns(snapshot.campaigns || [], "Archived campaign observations. Checking for an update…");
    createRecords(snapshot.stages, "stage-filter", "timing-records", "stage", name => name,
      {all: "All stages", group: "Stage", record: "Workload"}, ["wall", "cpu"]);
    createRecords(snapshot.checks, "check-filter", "check-records", "kind", key => checkNames[key] || key,
      {all: "All comparisons", group: "Comparison", record: "Benchmark or test"}, ["accuracy"]);
    renderSources();
    byId("load-state").hidden = true;
    byId("results").hidden = false;
    byId("refresh-campaigns").addEventListener("click", refreshCampaigns);
    void refreshCampaigns();
    window.setInterval(() => { if (!document.hidden) void refreshCampaigns(); }, 60000);
    void loadDrawings();
    const scrollTarget = id => {
      const target = byId(id);
      if (!target) return;
      if (/^(family|maximal|gallery|changing|campaigns|timings|validation|sources)/.test(id)) reveal(target);
      target.scrollIntoView();
    };
    const hash = location.hash.slice(1);
    if (hash) scrollTarget(hash);
    window.addEventListener("hashchange", () => {
      const id = location.hash.slice(1);
      if (id) scrollTarget(id);
    });
  } catch {
    const link = element("a", "", "Open the JSON snapshot");
    link.href = "./data.json";
    const retry = element("button", "secondary-button", "Try again");
    retry.type = "button";
    retry.addEventListener("click", () => location.reload());
    byId("load-state").replaceChildren("The evidence snapshot could not be displayed. ", link, " or ", retry);
  }
}

void start();
