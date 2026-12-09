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

function selectCoefficient(record, button, fromClick) {
  if (selectedButton) selectedButton.setAttribute("aria-pressed", "false");
  selectedButton = button;
  selectedButton.setAttribute("aria-pressed", "true");
  const panel = byId("coefficient-detail");
  const heading = element("div", "detail-heading");
  const label = [channels.get(record.channel), flavours.get(record.flavour), observables.get(record.observable)].join(" · ");
  const title = element("h3", "", label);
  title.id = "detail-title";
  const chip = element("span", "status-chip status-" + record.status);
  statusContents(chip, record.status);
  heading.append(title, chip);
  panel.replaceChildren(heading);
  appendRecordBody(panel, record);
  if (fromClick) {
    byId("selection-announcement").textContent = label + ", " + statusNames[record.status] + ". Evidence displayed.";
    if (panel.getBoundingClientRect().top > window.innerHeight - 45) panel.scrollIntoView({block: "start"});
  }
}

function renderCoverage() {
  const matrices = byId("matrices");
  let initial;
  for (const [channel, name] of channels) {
    const matrix = element("article", "matrix");
    const header = element("div", "matrix-heading");
    const equation = element("span", "channel-process", channel === "gg" ? "gg → tt̄H" : "qq̄ → tt̄H");
    header.append(element("h3", "", name), equation);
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
        const status = statusNames[record.status] ? record.status : "unknown";
        const button = element("button", "status-button status-" + status);
        button.type = "button";
        button.setAttribute("aria-controls", "coefficient-detail");
        button.setAttribute("aria-pressed", "false");
        button.setAttribute("aria-label", [name, observableName, flavourName, statusNames[status] || "Unknown", "show evidence"].join(", "));
        statusContents(button, status);
        button.addEventListener("click", () => selectCoefficient(record, button, true));
        cell.append(button);
        if (!initial || (channel === "gg" && observable === "double_virtual" && flavour === "n_l^2")) initial = [record, button];
      }
    }
    matrix.append(header, table);
    matrices.append(matrix);
  }
  if (initial) selectCoefficient(initial[0], initial[1], false);
}

function renderSnapshot() {
  const metadata = snapshot.snapshot;
  const meta = byId("snapshot-meta");
  if (metadata.timestamp || metadata.date) {
    const group = element("span", "", "Evidence snapshot");
    group.append(timeElement(metadata.timestamp || metadata.date, Boolean(metadata.timestamp)));
    meta.append(group);
  }
  if (metadata.revision) {
    const group = element("span", "", "Revision");
    const repository = webURL(metadata.repository);
    const revision = metadata.revision;
    const revisionURL = repository && /^[a-f0-9]{7,64}$/i.test(revision)
      ? repository.href.replace(/\/$/, "") + "/commit/" + revision
      : null;
    const ref = sourceLink(String(revision).slice(0, 8), revisionURL);
    ref.classList.add("revision");
    group.append(ref);
    meta.append(group);
  }
  meta.hidden = !meta.childElementCount;
  const totals = snapshot.milestones.filter(row => row.observable === "double_virtual");
  const channelsHaveStatus = (power, status) => Array.from(channels.keys()).every(channel =>
    totals.some(row => row.channel === channel && row.flavour === power && row.status === status));
  if (channelsHaveStatus("n_l^2", "complete") && channelsHaveStatus("n_l^1", "open") && channelsHaveStatus("n_l^0", "open")) {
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

async function start() {
  try {
    snapshot = await fetchJSON("data.json", 20000);
    if (snapshot.schema_version !== 1 || !snapshot.snapshot ||
        !["milestones", "stages", "checks", "sources"].every(key => Array.isArray(snapshot[key]))) {
      throw new Error("Unrecognised snapshot");
    }
    sourceById = new Map(snapshot.sources.map(source => [source.id, source]));
    renderSnapshot();
    renderCoverage();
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
    const hash = location.hash.slice(1);
    if (["coverage", "campaigns", "timings", "validation", "sources"].includes(hash)) byId(hash).scrollIntoView();
  } catch {
    const link = element("a", "", "Open the JSON snapshot");
    link.href = "./data.json";
    byId("load-state").replaceChildren("The evidence snapshot could not be displayed. ", link, " or reload this page to try again.");
  }
}

void start();
