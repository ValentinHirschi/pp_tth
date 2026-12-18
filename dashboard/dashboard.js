"use strict";

(() => {
  const names = {qqbar: "q q̄", gg: "gg"};
  const powers = ["nₗ⁰", "nₗ¹", "nₗ²"];
  const graphStates = {complete: "Complete", partial: "Partial", in_progress: "In progress", not_started: "Not started"};
  const stages = ["LiveRed", "Transport setup", "Boundary data", "New point"];
  const status = {
    partial: "Partial", local: "Local test", checked: "Checked", input: "Input available",
    open: "Open", missing: "No result", unknown: "Unknown", diagnostic: "Diagnostic",
    direct: "Direct", other: "Other method", zero: "Exact zero", fixed: "Fixed only",
    complete: "Complete", qualified: "Qualified", ready: "Available", central: "Central", varied: "By subset", refused: "Refused", joint: "Included"
  };
  const cellOf = row => row.channel + "-" + row.power;
  const label = row => names[row.channel] + " " + powers[row.power];
  const natural = n => Number.isSafeInteger(n) && n >= 0;
  const count = n => n.toLocaleString("en-US");
  const graphId = g => "D" + String(g.n).padStart(g.cell.channel === "gg" ? 4 : 3, "0");
  const time = n => n === null ? "Unmeasured" : n < .001 ? (n * 1e6).toFixed(3) + " µs" :
    n < 1 ? Number((n * 1000).toFixed(3)) + " ms" : Number(n.toFixed(3)) + " s";
  const memory = n => n === null ? "Unmeasured" : (n / 1048576).toFixed(2) + " MiB";
  const fraction = summary => count(summary.complete) + " / " + count(summary.total);
  const stateText = (s, i) => s === "direct" && i > 0 ? "Not required" : status[s];
  const byId = id => document.getElementById(id);

  function check(value) {
    if (!value) throw new Error("Inconsistent dashboard data");
  }

  function summarize(graphs) {
    const counts = {complete: 0, partial: 0, in_progress: 0, not_started: 0};
    for (const g of graphs) counts[g.status]++;
    return {...counts, total: graphs.length, open: graphs.length - counts.complete};
  }

  function safeSvg(svg) {
    return typeof svg === "string" && svg.startsWith("<svg ") && svg.includes('class="hkd"') &&
      !/<(?:script|foreignObject|image|iframe)\b|\son\w+\s*=|(?:href|src)\s*=|url\s*\(/i.test(svg);
  }

  const PUBLIC_ROOT = "https://github.com/ValentinHirschi/pp_tth/blob/";
  const selections = ["both", "qqbar", "gg"];
  const pointTimes = cell => [(cell.wall_ns / 1e6).toFixed(3), (cell.worker_cpu_us / 1000).toFixed(3)];
  const fields = (row, keys) => row && typeof row === "object" && !Array.isArray(row) &&
    Object.keys(row).length === keys.length && keys.every(key => Object.hasOwn(row, key));

  function checkPointCosts(costs) {
    const scope = {
      revision: "90353ff34376667fb352df4ebaadd2c52432a732", reviewed_utc: "2026-12-18",
      power: 2, observable: "double_virtual", harness: "private", process: "fresh_one_event",
      pinned_logical_cpus: 1, host: "shared_linux", cache: "warm_executable", independent_ir_check: "separate",
      launches_per_cell: 11, statistic: "separate_medians", wall: "spawn_through_wait4",
      cpu: "worker_user_plus_system", peak_rss_bytes: null
    };
    check(fields(costs, [...Object.keys(scope), "events"]) && Object.keys(scope).every(k => costs[k] === scope[k]));
    // The joint selection is measured separately. Wall and CPU are ranked independently.
    const medians = [
      [[7475162, 7056], [5558104, 5145], [6104345, 5680]],
      [[7802733, 7351], [5661564, 5174], [6064325, 5641]]
    ];
    check(Array.isArray(costs.events) && costs.events.length === 2);
    costs.events.forEach((event, i) => {
      check(fields(event, ["energy_GeV", ...selections]) && event.energy_GeV === [500, 1000][i]);
      selections.forEach((key, j) => {
        const pair = event[key];
        check(fields(pair, ["wall_ns", "worker_cpu_us"]) &&
          pair.wall_ns === medians[i][j][0] && pair.worker_cpu_us === medians[i][j][1]);
      });
    });
  }

  function checkSources({sources, snapshot, point_costs}) {
    const base = PUBLIC_ROOT + snapshot.revision + "/";
    const measured = PUBLIC_ROOT + point_costs.revision + "/";
    const required = {
      "Gluon error erratum": base + "light_squared_double_virtual/HARD_ERROR_ERRATUM.md",
      "Public calculation": measured + "examples/light_squared_double_virtual.rs",
      "500 GeV event": measured + "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
      "1 TeV event": measured + "one_loop_squared/fixtures/squared_amplitudes_1tev.json"
    };
    check(Object.keys(sources).length === 12 && Object.keys(required).every(k => sources[k] === required[k]));
    for (const [label, url] of Object.entries(sources)) {
      if (!Object.hasOwn(required, label)) {
        check(typeof url === "string" && url.startsWith(base) &&
          url.slice(base.length).split("/").every(part => /^[\w-][\w.-]*$/.test(part)));
      }
    }
  }

  function checkMetrics(data) {
    const {coefficients, refusal, joint, snapshot, programme, components} = data;
    check(data.schema === 4 && /^[a-f0-9]{64}$/.test(data.drawingsSha256));
    check(snapshot.revision === "70e5c43cb5b2d108ef881b18839710bfb5376c7e" &&
      snapshot.date === "2026-12-18" && snapshot.timestamp === "2026-12-18T04:37:07Z" &&
      snapshot.latest_science === "e2930e396b1d469234ac588443145b99c392e3b4");
    checkPointCosts(data.point_costs);
    checkSources(data);
    const cells = ["qqbar-1", "gg-1", "qqbar-2", "gg-2", "qqbar-0", "gg-0"];
    check(coefficients.length === 6 && programme.length === 12);
    coefficients.forEach((r, i) => {
      check(cellOf(r) === cells[i] && natural(r.power));
      check(r.reference.join() === ["partial,complete,open", "qualified,complete,qualified", "complete,complete,complete"][r.power]);
      check(r.published.join() === ["open,complete,open", "partial,complete,open", "complete,complete,complete"][r.power]);
      check(r.fresh.join() === (r.power === 2 ? "ready,joint,ready" : r.power === 0 ? "open,fixed,open" :
        i === 0 ? "diagnostic,diagnostic,refused" : "partial,fixed,open"));
      check(fields(r, ["channel", "power", "fresh", "reference", "published"]));
      check(programme.filter(p => cellOf(p) === cells[i]).map(p => p.term).sort().join() === "born,square");
    });
    check(cellOf(refusal) === cells[0] && refusal.terms === 77 && refusal.total === 87 &&
      refusal.refusals === 7 && refusal.groups === 6 && refusal.missing.length === 2);
    check(joint.scope === "both_channels_from_momenta" && joint.thread_count === 1 &&
      joint.pinned_cores === null && joint.statistic === "warm_median" && joint.events.length === 2);
    joint.events.forEach((m, i) => {
      check(m.energy_GeV === [500, 1000][i] && m.wall_s === [.000381751, .000376831][i] &&
        m.cpu_s === null && m.peak_rss_bytes === null);
    });
    check(components.length === 4 && components.every(c => c.scope === "one_core" && c.samples.length));
    for (const item of components) {
      for (const m of item.samples) {
        check(Number.isFinite(m.wall_s) && m.wall_s > 0 &&
          (m.cpu_s === null || Number.isFinite(m.cpu_s) && m.cpu_s > 0) &&
          (m.peak_rss_bytes === null || natural(m.peak_rss_bytes) && m.peak_rss_bytes > 0));
      }
    }
    check(data.lower.peak_rss_bytes === null);
  }

  // Build both family indexes from the same graph instances. The setup method
  // belongs to a cell and a subset, never automatically to the whole family.
  function prepare(data) {
    checkMetrics(data);
    const cells = new Map();
    for (const row of data.census) {
      check(Object.hasOwn(names, row.channel) && [0, 1].includes(row.power) && !cells.has(cellOf(row)));
      cells.set(cellOf(row), {...row, byNumber: new Map()});
    }
    check(cells.size === 4);
    const methods = data.methods.map((m, index) => {
      check(m.steps.length === 4 && m.steps.every(([s, note]) => Object.hasOwn(status, s) &&
        typeof note === "string" && note.length > 0));
      return {...m, index, graphs: [], examples: []};
    });
    const methodById = new Map(methods.map(m => [m.id, m]));
    check(methodById.size === methods.length);
    for (const p of data.programme) check(p.rows.length && p.rows.every(k => methodById.has(k)));
    const slots = new Map();
    function bind(graph, slot) {
      check(natural(slot) && (!slots.has(slot) || slots.get(slot) === graph));
      slots.set(slot, graph);
      return {graph, slot};
    }
    const integrals = data.integrals.map((family, index) => {
      check(typeof family.planar === "boolean" && natural(family.topLines) && natural(family.lines) &&
        family.lines >= family.topLines);
      const title = (family.t1 ? "T1 · " : "") + (family.planar ? "Planar" : "Non-planar") + " · " +
        family.lines + " lines · " + family.topLines + " top lines";
      return {kind: "integral", index, title, graphs: [], planar: family.planar, t1: family.t1};
    });
    const families = data.families.map((family, index) => {
      const cell = cells.get(cellOf(family));
      check(cell && family.graphs.length && family.examples.length && family.title);
      const group = {kind: "graph", index, title: family.title, cell, graphs: []};
      for (const [n, state, integral, route, zero] of family.graphs) {
        check(natural(n) && n <= 9999 && !cell.byNumber.has(n) && Object.hasOwn(graphStates, state));
        check(integral === null || natural(integral) && integrals[integral]);
        check(natural(route) && methods[route] && (!zero || ["colour", "scaleless"].includes(zero)));
        const graph = {n, status: state, cell, group, integral: integrals[integral], method: methods[route], zero};
        group.graphs.push(graph);
        cell.byNumber.set(n, graph);
        graph.integral?.graphs.push(graph);
        graph.method.graphs.push(graph);
      }
      group.examples = family.examples.map(([n, slot]) => {
        const graph = cell.byNumber.get(n);
        check(graph && graph.group === group);
        return bind(graph, slot);
      });
      group.counts = summarize(group.graphs);
      return group;
    });
    for (const family of integrals) {
      const [group, n, slot] = data.integrals[family.index].example;
      check(natural(group) && families[group]);
      const graph = families[group].graphs.find(g => g.n === n);
      check(graph && graph.integral === family);
      family.examples = [bind(graph, slot)];
      family.counts = summarize(family.graphs);
    }
    const all = [];
    for (const cell of cells.values()) {
      const graphs = Array.from(cell.byNumber.values());
      cell.summary = summarize(graphs);
      check(graphs.length && Object.keys(graphStates).every(k => cell.counts[k] === cell.summary[k]));
      all.push(...graphs);
    }
    for (const [slot, graph] of slots) graph.method.examples.push({graph, slot});
    for (const m of methods) {
      if (m.count) check(m.graphs.length === m.count && m.examples.length);
    }
    const refusal = data.refusal;
    const missing = refusal.missing.map(({family, terms}, i) => {
      const group = families[family];
      check(group && cellOf(group.cell) === "qqbar-1" && group.counts.total === terms && terms === [6, 4][i]);
      const pic = group.examples[0];
      check(graphId(pic.graph) === ["D111", "D108"][i] && safeSvg(data.priority[pic.slot]));
      check(group.graphs.every(g => g.method.steps[3][0] === "missing"));
      return {group, terms, pic, title: i ? "pentabubbles" : "triangles"};
    });
    check(slots.size === 214 && Math.max(...slots.keys()) === slots.size - 1 &&
      families.length === 49 && integrals.length === 99 && all.length === 4482);
    const total = summarize(all);
    check(total.complete === 2935 && total.partial === 1 && total.open === 1547);
    const linear = summarize(all.filter(g => g.cell.power === 1));
    check(linear.complete === 530 && linear.total === 530);
    return {data, cells, families, integrals, slots, methods, methodById, missing, total, linear};
  }

  function selectedGraphs(family, cell) {
    return cell === "all" ? family.graphs : family.graphs.filter(g => cellOf(g.cell) === cell);
  }

  function matches(family, {kind, cell, coverage, query}) {
    if (kind !== "all" && kind !== family.kind) return false;
    const graphs = selectedGraphs(family, cell);
    if (!graphs.length) return false;
    if (coverage !== "all" && (coverage === "open") !== graphs.some(g => g.status !== "complete")) return false;
    const needle = query.trim().toLowerCase().replaceAll("‑", "-");
    if (!needle) return true;
    const numeric = /^(?:graph\s*|d)?(\d{1,4})$/.exec(needle);
    if (numeric) return graphs.some(g => g.n === Number(numeric[1]));
    if (needle === "planar" || needle === "nonplanar") return family.planar === (needle === "planar");
    if (needle === "t1") return family.t1 || graphs.some(g => g.integral?.t1);
    return family.title.toLowerCase().includes(needle) || graphs.some(g => g.method.title.toLowerCase().includes(needle));
  }

  function articleGroups(model, mode) {
    const primary = model.data.programme.find(r => r.channel === mode && r.term === "born" && r.power === 1);
    const keys = primary ? primary.rows.slice() : mode === "square" ?
      ["quark_square", "one_loop_amplitudes", "square_all"] : ["two_light", "quark_no_light", "gluon_no_light"];
    const groups = keys.map(id => model.methodById.get(id));
    if (mode === "qqbar") groups.sort((a, b) => Number(b.steps[3][0] === "missing") - Number(a.steps[3][0] === "missing"));
    return groups;
  }

  function familySteps(graphs) {
    // A checked subset cannot confer its status on a whole family.
    return stages.map((_, i) => {
      const states = new Set(graphs.map(g => g.zero ? "zero" : g.method.steps[i][0]));
      return states.size === 1 ? [...states][0] : "varied";
    });
  }

  async function unpackDrawings(bytes, model) {
    if (globalThis.crypto?.subtle) {
      const digest = await crypto.subtle.digest("SHA-256", bytes);
      const hex = Array.from(new Uint8Array(digest), n => n.toString(16).padStart(2, "0")).join("");
      check(hex === model.data.drawingsSha256);
    }
    const file = JSON.parse(new TextDecoder("utf-8", {fatal: true}).decode(bytes));
    const keys = Object.keys(file.drawings).sort();
    check(file.schema_version === 1 && keys.length === model.slots.size);
    return keys.map((key, slot) => {
      const svg = file.drawings[key];
      check(/^[0-9a-f]{32}$/.test(key) && safeSvg(svg) && model.slots.has(slot));
      if (Object.hasOwn(model.data.priority, slot)) check(svg === model.data.priority[slot]);
      return svg;
    });
  }

  if (typeof module === "object" && module.exports) {
    module.exports = {prepare, matches, summary: summarize, graphId, articleGroups, time, memory, pointTimes, unpackDrawings, selectedGraphs, familySteps};
    return;
  }

  // Run in the head so the first styled frame already uses the saved choice.
  const themeKey = "pp-tth.theme";
  const themes = ["light", "dark", "system"];
  let preference = "system";
  let darkMode;
  try {
    const saved = localStorage.getItem(themeKey);
    if (themes.includes(saved)) preference = saved;
  } catch { /* Storage can be unavailable. */ }

  function applyTheme() {
    const system = darkMode?.matches ? "dark" : "light";
    document.documentElement.dataset.theme = preference === "system" ? system : preference;
  }
  try {
    darkMode = window.matchMedia?.("(prefers-color-scheme: dark)");
    if (darkMode?.addEventListener) darkMode.addEventListener("change", applyTheme);
    else darkMode?.addListener?.(applyTheme);
  } catch { /* Manual selection still works without media queries. */ }
  applyTheme();

  function wireTheme() {
    const group = byId("theme");
    for (const option of group.querySelectorAll("input")) {
      option.checked = option.value === preference;
      option.onchange = () => {
        if (!option.checked || !themes.includes(option.value)) return;
        preference = option.value;
        applyTheme();
        try {
          localStorage.setItem(themeKey, preference);
        } catch { /* Keep the choice for this page. */ }
      };
    }
    group.hidden = false;
  }

  function el(tag, cls, ...parts) {
    const node = document.createElement(tag);
    if (cls) node.className = cls;
    node.append(...parts);
    return node;
  }
  const tag = (s, i) => el("span", "state " + s, stateText(s, i));
  const write = (id, ...parts) => byId(id).replaceChildren(...parts);
  const button = (cls, text, action) => {
    const b = el("button", cls, text);
    b.type = "button";
    b.addEventListener("click", action);
    return b;
  };
  function jump(id) {
    const node = byId(id);
    node.tabIndex = -1;
    node.focus({preventScroll: true});
    node.scrollIntoView({block: "start"});
  }
  function select(id, key, value) {
    for (const b of byId(id).querySelectorAll("button")) b.setAttribute("aria-pressed", b.dataset[key] === value);
  }

  let model;
  let images = {};
  let artState = "loading";
  const textFor = entry => label(entry.graph.cell) + " · " + graphId(entry.graph);
  function drawing(entry, cls = "") {
    const box = el("span", "drawing " + cls);
    box.dataset.slot = entry.slot;
    box.dataset.caption = textFor(entry);
    fillDrawing(box);
    return box;
  }
  function fillDrawing(box) {
    const svg = images[box.dataset.slot];
    if (!svg) {
      box.textContent = artState === "error" ? "Drawing unavailable" : "Loading HEPKit…";
      return;
    }
    const img = el("img");
    img.src = "data:image/svg+xml;charset=UTF-8," + encodeURIComponent(svg);
    img.alt = "HEPKit drawing of " + box.dataset.caption;
    img.decoding = "async";
    box.replaceChildren(img);
  }
  function pictureLink(example, family = example.graph.group) {
    const card = button("picture-link", drawing(example), () => openDetail(family, example));
    card.append(el("span", "pic-label", textFor(example), el("span", "", " ↗")));
    card.setAttribute("aria-label", "Inspect " + family.title + ", " + textFor(example));
    return card;
  }

  function overview() {
    const {refusal, point_costs, snapshot} = model.data;
    const readable = new Date(snapshot.timestamp).toLocaleDateString("en-GB", {
      day: "numeric", month: "short", year: "numeric", timeZone: "UTC"
    });
    write("stamp", "As of " + readable);
    write("held", refusal.terms, el("span", "", " / " + refusal.total));
    write("fixed-count", model.linear.complete, el("span", "", " / " + model.linear.total));
    write("split-count", ["qqbar-1", "gg-1"].map(k => {
      const cell = model.cells.get(k);
      return names[cell.channel] + " " + cell.summary.complete + "/" + cell.summary.total;
    }).join("  ·  "));
    const [wall, cpu] = pointTimes(point_costs.events[0].both);
    write("quick-time", wall + " ms wall");
    write("quick-cpu", cpu + " ms CPU");
    write("quick-open", count(model.total.open) + " graphs open");
    write("gap-pair", ...model.missing.map(({pic, terms, title, group}) => {
      const card = button("gap", drawing(pic), () => openDetail(group, pic));
      card.append(el("span", "gap-copy", el("b", "", terms + " " + title), el("span", "", "Missing · " + graphId(pic.graph) + " ↗")));
      return card;
    }));
    write("provenance", "As of " + readable + " UTC · Science snapshot ", el("code", "", snapshot.revision.slice(0, 10)),
      " · Published evaluator ", el("code", "", snapshot.latest_science.slice(0, 10)));
    write("links", ...Object.keys(model.data.sources).map(title => sourceLink(title)));
  }

  function sourceLink(title, text = title) {
    const link = el("a", "", text + " ↗");
    link.href = model.data.sources[title];
    link.target = "_blank";
    link.rel = "noopener noreferrer";
    return link;
  }

  function hardCaveat() {
    return [el("b", "", "gg nₗ². "), "Central values are unchanged. Error estimates for the hard Born × two-loop interference and the signed sum have no general enclosure guarantee. ",
      sourceLink("Gluon error erratum", "Erratum")];
  }

  function results(event) {
    select("event-switch", "event", event);
    const notes = {
      fresh: ["New momenta", "Diagnostic runs lack full validation. Fixed only means the square is established at the two benchmarks. The nₗ² evaluator includes the square in its combined call."],
      reference: ["500 GeV · one fixed event", "Qualified results meet the acceptance limits with single-pole caveats. Changing the scale reuses the same momenta. The nₗ⁰ interference is incomplete."],
      published: ["1 TeV · published point", "Here mₜ = μ = 175 GeV. The nₗ¹ interference has subsets only. The square and a separate finite hard cross do not complete the missing interference."]
    };
    write("matrix-caption", notes[event][0] + " by channel and light-flavour power");
    write("matrix-rows", ...model.data.coefficients.map(r => {
      const head = el("th", "", el("span", "", names[r.channel]), " ", el("span", "power", powers[r.power]));
      head.scope = "row";
      return el("tr", "", head, ...r[event].map((s, i) =>
        el("td", "", tag(r.channel === "gg" && r.power === 2 && i !== 1 ? "central" : s))));
    }));
    write("event-note", el("b", "", notes[event][0] + ". "), notes[event][1],
      el("p", "", ...hardCaveat()));
  }

  const illustrated = {
    quark_current: [91, 140], quark_top: [128, 40], quark_product: [125], quark_boxes: [113],
    quark_triangles: [111], quark_pentagons: [108], gluon_planar: [934], gluon_planar_crossed: [981],
    gluon_one_beam: [976], gluon_nonplanar: [937], gluon_bubbles: [140], gluon_unassigned: [435]
  };
  function stepCells(m) {
    return m.steps.map(([s, text], i) => el("div", "step" + (i === 3 ? " point" : ""),
      el("span", "step-label", stages[i]), tag(s, i), el("p", "", text)));
  }
  function routeRow(m) {
    const left = el("div", "route-name", el("h3", "", m.title));
    if (m.count) {
      const examples = illustrated[m.id].map(n => m.examples.find(e => e.graph.n === n));
      check(examples.every(Boolean));
      left.append(el("div", "route-pics", ...examples.map(e => pictureLink(e))),
        el("b", "term-count", m.count + (m.count === 1 ? " term" : " terms")));
    } else {
      const matches = {quark_no_light: ["qqbar-0", 539], gluon_no_light: ["gg-0", 544]};
      const where = matches[m.id];
      if (where) {
        const entry = [...model.slots].find(([, g]) => cellOf(g.cell) === where[0] && g.n === where[1]);
        if (entry) left.append(pictureLink({slot: entry[0], graph: entry[1]}));
      } else {
        left.append(el("p", "caption", "No matching HEPKit drawing in this inventory."));
      }
    }
    return el("article", "route", left, ...stepCells(m));
  }
  function routes(mode) {
    select("route-switch", "route", mode);
    const groups = articleGroups(model, mode);
    const descriptions = {
      qqbar: "Ten terms block the sum. The other four rows group 77 terms from six diagnostics.",
      gg: "Six groups partition 443 graphs. A check on one sector does not establish a complete new event.",
      other: "The nₗ² evaluator accepts event inputs. Both nₗ⁰ channels still need two-loop terms.",
      square: "The square uses one-loop amplitudes. Higher powers of ε can contribute to its finite term."
    };
    const notes = {
      qqbar: [
        "The exact top and Higgs masses are 173.3 GeV and 125 GeV. A projected 500 GeV input can have different momenta from the stored event. All seven joined operations refused the sum. One input also failed checks in the 11-term and eight-box groups.",
        "The 47-master check shares the published start and equations with the 111-master calculation. A reduction replay applied phase and scale twice and was rejected. Agreement in modular samples cannot validate the signed sum.",
        "The four lower equations belong to a candidate vector of 19. Two methods share conventions at the Euclidean start. Synthetic propagation cannot verify a physical contour. Direct integration returned no usable pentabubble value."
      ],
      gg: [
        "The drawing of D0934 represents the T1 family only. The two-graph check used D0935 and D0936, which have no matching drawings here.",
        "A separate test has poles for 33 graph IDs and finite terms for just six. The other 27 lack verified finite terms. All five scalar checks missed. This subset supplies no complete-channel timing.",
        "Six of the 12 non-planar graphs vanish by colour. The 36 reported starts cover one sector only. The 50 mixed graphs and the one-scale examples are already counted."
      ],
      other: [
        "Checks of the quadratic Born interference cover 15 events. A published finite quark benchmark differs from the closed formula. The point costs cover each channel and a joint run at both benchmarks.",
        "For nₗ⁰ there are 188 open quark graphs and 1,359 open gluon graphs. One gluon graph, D0544, is partial."
      ],
      square: [
        "At the two fixed benchmarks the square is available through ε⁰ for all three powers in both channels. At new momenta the nₗ² calculation includes its square. The linear quark square comes from a diagnostic lower-order calculation.",
        "A one-loop amplitude checked through its finite term can still lack orders needed for the square. For the hard coefficient use the matching finite cross once."
      ]
    };
    write("route-intro", descriptions[mode]);
    const limit = mode === "qqbar" ? 2 : mode === "gg" ? 3 : groups.length;
    write("route-rows", ...groups.slice(0, limit).map(routeRow));
    const more = byId("more-routes");
    const extra = byId("extra-routes");
    const text = mode === "qqbar" ? "Show the other 77 terms · 44 + 14 + 11 + 8" :
      mode === "gg" ? "Show the other three gluon groups" : "";
    more.hidden = groups.length <= limit;
    more.setAttribute("aria-expanded", "false");
    more.textContent = text;
    extra.hidden = true;
    extra.replaceChildren();
    more.onclick = () => {
      if (!extra.childElementCount) extra.append(...groups.slice(limit).map(routeRow));
      extra.hidden = !extra.hidden;
      more.setAttribute("aria-expanded", !extra.hidden);
      more.textContent = extra.hidden ? text : "Hide additional groups";
    };
    write("route-notes", ...notes[mode].map(t => el("p", "", t)));
  }

  function costTable(event) {
    const energy = event.energy_GeV === 500 ? "500 GeV" : "1 TeV";
    const caption = el("caption", "", energy, el("span", "sr", " · nₗ² fresh process medians by channel"));
    const header = el("tr", "", ...["Run", "Wall (ms)", "CPU (ms)"].map(label => {
      const th = el("th", "", label);
      th.scope = "col";
      return th;
    }));
    const rows = selections.map(key => {
      const th = el("th", "", key === "both" ? "Both" : names[key]);
      th.scope = "row";
      return el("tr", key === "both" ? "combined" : "", th, ...pointTimes(event[key]).map(ms => el("td", "", ms)));
    });
    const table = el("table", "point-table", caption, el("thead", "", header), el("tbody", "", ...rows));
    table.setAttribute("aria-describedby", "timing-scope timing-stat timing-host clock-scope point-ram");
    return table;
  }

  function measurements() {
    const {point_costs, joint, components, lower} = model.data;
    write("point-times", ...point_costs.events.map(costTable));
    const reviewed = new Date(point_costs.reviewed_utc).toLocaleDateString("en-GB", {
      day: "numeric", month: "short", year: "numeric", timeZone: "UTC"
    });
    write("point-source", "Timings reviewed " + reviewed + " UTC · ",
      sourceLink("Public calculation", "Calculation at " + point_costs.revision.slice(0, 8)), " · ",
      sourceLink("500 GeV event"), " · ", sourceLink("1 TeV event"));
    write("point-erratum", ...hardCaveat());
    write("times", ...joint.events.map(m => el("div", "", el("small", "", m.energy_GeV === 500 ? "500 GeV · median" : "1 TeV · median"),
      el("strong", "", time(m.wall_s)))));
    write("initialization", "Separate setup takes " + time(joint.setup.prepare_weights) + " to prepare the weights and " +
      time(joint.setup.parse_bubble) + " to read the starting data.");
    const metric = (value, format) => el("td", value === null ? "no-data" : "", value === null ? "No data" : format(value));
    const rows = components.map(item => {
      const group = model.families[item.family];
      const head = el("div", "component-name", pictureLink(group.examples[0]), el("h3", "", item.title));
      const table = el("table", "sample-table",
        el("caption", "sr", item.title + ", one core"),
        el("thead", "", el("tr", "", ...["Input", "Wall", "CPU", "Peak RAM"].map(k => el("th", "", k)))),
        el("tbody", "", ...item.samples.map(m => el("tr", "", el("th", "", m.label),
          metric(m.wall_s, time), metric(m.cpu_s, time), metric(m.peak_rss_bytes, memory)))));
      return el("article", "component", head, el("div", "", table, el("p", "caption", item.note)));
    });
    const range = ns => ns.map(n => n.toFixed(2)).join("–") + " s";
    rows.push(el("article", "component", el("h3", "", "Lower orders · multiple outputs"), el("div", "",
      el("p", "", "Cold commands used " + range(lower.cold_wall_s) + " wall and " + range(lower.cold_cpu_s) +
        " CPU. Changed inputs after setup used " + range(lower.warm_wall_s) + " wall and " + range(lower.warm_cpu_s) + " CPU."),
      el("p", "caption", "Per-input peak RAM is unmeasured. The calculation includes square, subtraction and hard cross at μ = mₜ. Its error estimates can vary across repeats."))));
    write("component-rows", ...rows);
  }

  function bar(counts) {
    const line = el("progress");
    line.max = counts.total;
    line.value = counts.complete;
    line.setAttribute("aria-label", fraction(counts) + " graphs complete at 500 GeV");
    return line;
  }
  function census() {
    const {total} = model;
    write("overall", el("h3", "", "Completed graphs"), el("strong", "", fraction(total)), bar(total),
      el("p", "", count(total.open) + " open · " + total.partial + " partial"));
    write("bars", ...["qqbar-1", "gg-1", "qqbar-0", "gg-0"].map(key => {
      const r = model.cells.get(key);
      const b = button("coverage-link", el("b", "", label(r)), () => showAtlas("graph", key));
      b.append(bar(r.summary), el("strong", "", fraction(r.summary)), el("span", "", count(r.summary.open) + " open ↗"));
      b.title = "Browse " + label(r) + " graph families";
      return b;
    }));
  }
  const pageSize = 6;
  let pageIndex = 0;
  let filter;
  function showAtlas(kind, cell = "all") {
    byId("kind").value = kind;
    byId("cell").value = cell;
    byId("coverage").value = "all";
    byId("query").value = "";
    gallery();
    jump("atlas");
  }
  function gallery(reset = true) {
    if (reset) pageIndex = 0;
    filter = Object.fromEntries(["query", "kind", "cell", "coverage"].map(id => [id, byId(id).value]));
    const graphSort = f => (f.cell.power ? 0 : 10) + (f.cell.channel === "gg" ? 4 : 0) +
      (f.graphs.some(g => g.method.steps[3][0] === "missing") ? 0 : 1);
    const entries = [...model.families].sort((a, b) => graphSort(a) - graphSort(b))
      .concat([...model.integrals].sort((a, b) => Number(b.t1) - Number(a.t1))).filter(f => matches(f, filter));
    const pages = Math.ceil(entries.length / pageSize);
    const start = pageIndex * pageSize;
    byId("gallery-end").hidden = pages <= 1;
    byId("back-page").disabled = byId("prev").disabled = !pageIndex;
    byId("next-page").disabled = byId("next").disabled = pageIndex + 1 >= pages;
    byId("no-matches").hidden = entries.length > 0;
    write("result-count", count(entries.length) + (entries.length === 1 ? " family" : " families"));
    write("page", pages ? (pageIndex + 1) + " / " + pages : "0 / 0");
    write("atlas-key", filter.kind === "graph" ?
      "49 graph families group diagrams by topology. Coverage counts refer to the fixed 500 GeV event." :
      "99 maximal families group 2,805 graphs by propagators. Counts at 500 GeV and setup stages follow the selected channel. A labelled drawing can come from another channel. Open a family to compare subsets.");
    write("gallery", ...entries.slice(start, start + pageSize).map(family => {
      const selected = selectedGraphs(family, filter.cell);
      const counts = summarize(selected);
      const query = /^(?:d|graph\s*)?(\d{1,4})$/i.exec(filter.query.trim());
      const exact = query && selected.find(g => g.n === Number(query[1]));
      const examples = availablePictures(family);
      const example = examples.find(e => e.graph === exact) ||
        examples.find(e => filter.cell !== "all" && cellOf(e.graph.cell) === filter.cell) || examples[0];
      const card = button("family-card", drawing(example), () => openDetail(family, example, exact));
      const kind = family.kind === "graph" ? "Graph family" : "Integral family";
      card.append(el("span", "card-type", kind + " · " + textFor(example)), el("strong", "", family.title),
        el("span", "card-number", fraction(counts) + " at 500 GeV", el("span", "", count(counts.open) + " open")),
        bar(counts));
      if (family.kind === "integral") {
        const summary = familySteps(selected);
        card.append(el("span", "card-stages", ...summary.map((state, i) =>
          el("span", "", stages[i], tag(state, i)))));
      }
      if (exact && exact !== example.graph) card.append(el("span", "match", graphId(exact) + " in group · representative shown"));
      card.setAttribute("aria-label", "Inspect " + family.title + ", " + textFor(example) + ", " + fraction(counts) +
        " complete at 500 GeV" +
        (exact && exact !== example.graph ? ". " + graphId(exact) + " in group, representative shown" : "") +
        (family.kind === "integral" ?
          ". " + familySteps(selected).map((s, i) => stages[i] + " " + stateText(s, i)).join(", ") : ""));
      return card;
    }));
  }

  function availablePictures(family) {
    const primary = new Set(family.examples.map(e => e.slot));
    const other = [...model.slots].filter(([slot, graph]) =>
      (family.kind === "graph" ? graph.group : graph.integral) === family && !primary.has(slot));
    return family.examples.concat(other.map(([slot, graph]) => ({slot, graph})));
  }
  function detailPicture(family, example) {
    const examples = availablePictures(family);
    const index = examples.findIndex(e => e.slot === example.slot);
    const pane = el("div", "zoom-pane", drawing(example));
    const zoom = button("zoom", "Enlarge", () => {
      const large = pane.classList.toggle("large");
      zoom.textContent = large ? "Fit" : "Enlarge";
      zoom.setAttribute("aria-pressed", large);
      if (large) {
        pane.tabIndex = 0;
        pane.scrollLeft = (pane.scrollWidth - pane.clientWidth) / 2;
      } else pane.removeAttribute("tabindex");
    });
    zoom.setAttribute("aria-pressed", false);
    const tools = el("div", "row art-tools", el("b", "", textFor(example)), zoom);
    if (examples.length > 1) {
      const cycle = button("", (index + 1) + " / " + examples.length + "  Next →", () => {
        detailPicture(family, examples[(index + 1) % examples.length]);
        byId("cycle").focus({preventScroll: true});
      });
      cycle.id = "cycle";
      tools.append(cycle);
    }
    write("detail-pic", pane, tools);
  }
  function openDetail(family, example, match) {
    const detail = byId("detail");
    const group = family.kind === "graph";
    write("detail-kind", group ? "Graph family · " + label(family.cell) : "Integral family · all assigned graphs");
    write("detail-title", family.title);
    detailPicture(family, example);
    const counts = family.counts;
    const items = [el("p", "detail-total", el("strong", "", fraction(counts) + " complete"),
      " at 500 GeV · " + count(counts.open) + " open, including " + counts.partial + " partial")];
    if (match) {
      const exact = availablePictures(family).some(e => e.graph === match);
      items.push(el("p", "match", label(match.cell) + " · " + graphId(match) + " · " + graphStates[match.status] +
        (exact ? "" : ". No exact drawing in this family. Showing the representative.")));
    }
    const partitions = new Map();
    for (const g of family.graphs) {
      const key = cellOf(g.cell) + "|" + g.method.id;
      if (!partitions.has(key)) partitions.set(key, []);
      partitions.get(key).push(g);
    }
    for (const graphs of partitions.values()) {
      const first = graphs[0];
      const m = first.method;
      const part = el("section", "detail-part", el("h3", "", label(first.cell) + " · " + m.title),
        el("p", "caption", fraction(summarize(graphs)) + " complete in this subset"));
      // A representative for the entire family may be in another cell.
      // Only display a second drawing when its exact graph belongs to this subset.
      const selected = availablePictures(family).find(e => graphs.includes(e.graph));
      if (partitions.size > 1) {
        if (selected) {
          const link = button("picture-link subset-pic", drawing(selected), () => {
            detailPicture(family, selected);
            detail.scrollTop = 0;
            byId("close").focus({preventScroll: true});
          });
          link.append(el("span", "pic-label", textFor(selected) + " ↗"));
          part.append(link);
        } else part.append(el("p", "caption", "No matching drawing for this subset."));
      }
      const zeros = graphs.filter(g => g.zero);
      if (zeros.length) part.append(el("p", "caption", zeros.map(graphId).join(", ") +
        (zeros[0].zero === "colour" ? " vanish by colour." : " are scaleless.") + " Already included in the count."));
      part.append(el("div", "detail-steps", ...stepCells(m)));
      const list = el("details", "graph-list", el("summary", "", "Graph IDs and status · " + graphs.length));
      for (const [key, text] of Object.entries(graphStates)) {
        const ids = graphs.filter(g => g.status === key).map(graphId);
        if (ids.length) list.append(el("p", "", el("b", "", text + " · "), ids.join(", ")));
      }
      part.append(list);
      items.push(part);
    }
    const related = [...new Set(family.graphs.map(g => group ? g.integral : g.group).filter(Boolean))];
    const other = el("details", "related", el("summary", "", (group ? "Assigned integral families" : "Graph families") + " · " + related.length));
    if (related.length) {
      for (const f of related) other.append(button("", f.title + " · " + textFor(f.examples[0]) + " →", () => openDetail(f, f.examples[0])));
      items.push(other);
    } else if (group) items.push(el("p", "caption", "The census assigns no maximal integral family to this group."));
    write("detail-content", ...items);
    if (!detail.open) detail.showModal();
    byId("close").focus({preventScroll: true});
    detail.scrollTop = 0;
  }

  async function request(path) {
    const response = await fetch(path, {credentials: "same-origin", cache: "no-store", redirect: "error"});
    check(response.ok && /^application\/json\b/i.test(response.headers.get("content-type") || ""));
    return response;
  }
  async function loadArt() {
    byId("asset-error").hidden = true;
    artState = "loading";
    try {
      const response = await request("/drawings.json");
      images = await unpackDrawings(await response.arrayBuffer(), model);
      artState = "ready";
    } catch {
      artState = "error";
      byId("asset-error").hidden = false;
    }
    for (const node of document.querySelectorAll(".drawing")) if (!node.firstElementChild) fillDrawing(node);
  }
  function wire() {
    for (const b of document.querySelectorAll("[data-event]")) b.onclick = () => results(b.dataset.event);
    for (const b of document.querySelectorAll("[data-route]")) b.onclick = () => routes(b.dataset.route);
    byId("filters").oninput = () => gallery();
    byId("filters").onsubmit = e => { e.preventDefault(); gallery(); };
    byId("filters").onreset = event => {
      // Native activation can run microtasks before restoring the controls.
      // A newer input or page change already rendered the current values.
      const previous = filter;
      setTimeout(() => {
        if (!event.defaultPrevented && filter === previous) gallery();
      }, 0);
    };
    byId("to-integrals").onclick = e => { e.preventDefault(); showAtlas("integral"); };
    byId("prev").onclick = () => { pageIndex--; gallery(false); };
    byId("next").onclick = () => { pageIndex++; gallery(false); };
    byId("next-page").onclick = () => { pageIndex++; gallery(false); jump("result-count"); };
    byId("back-page").onclick = () => { pageIndex--; gallery(false); jump("result-count"); };
    byId("close").onclick = () => byId("detail").close();
    byId("detail").onclick = e => {
      if (e.target !== byId("detail")) return;
      const r = e.target.getBoundingClientRect();
      if (e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom) e.target.close();
    };
    byId("retry-art").onclick = loadArt;
  }
  async function start() {
    byId("loading").hidden = false;
    byId("load-error").hidden = true;
    try {
      model = prepare(await (await request("/data.json")).json());
      images = model.data.priority;
      overview();
      results("fresh");
      routes("qqbar");
      measurements();
      census();
      gallery();
      wire();
      byId("content").hidden = false;
      byId("stamp").hidden = false;
      document.querySelector("nav").hidden = false;
      const target = document.getElementById(location.hash.slice(1));
      if (target) target.scrollIntoView();
      void loadArt();
    } catch {
      byId("load-error").hidden = false;
    } finally {
      byId("loading").hidden = true;
    }
  }
  function boot() {
    wireTheme();
    byId("retry").onclick = start;
    void start();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot, {once: true});
  else boot();
})();
