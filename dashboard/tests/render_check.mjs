// Headless DOM and layout check of the dashboard page over the Chrome DevTools protocol.
//
//   node dashboard/tests/render_check.mjs <page URL> <chrome DevTools websocket URL> <screenshot dir|-> [expect]
//
// Start chrome-headless-shell with --remote-debugging-port and a page server on 127.0.0.1 yourself;
// this script only drives an existing browser. `expect` is "remaining" (the section must render) or
// "none" (no remaining block: the section must stay hidden). Exit status 1 on any failed check.

import {writeFileSync} from "node:fs";

const [pageURL, browserURL, shots = "-", expect = "remaining"] = process.argv.slice(2);
const failures = [];
const check = (condition, message) => { if (!condition) failures.push(message); };
const origin = new URL(pageURL).origin;

const browser = new WebSocket(browserURL);
await new Promise((resolve, reject) => { browser.onopen = resolve; browser.onerror = reject; });
let nextId = 1;
const pending = new Map();
const listeners = [];
browser.onmessage = event => {
  const message = JSON.parse(event.data);
  if (message.id && pending.has(message.id)) {
    const {resolve, reject} = pending.get(message.id);
    pending.delete(message.id);
    message.error ? reject(new Error(JSON.stringify(message.error))) : resolve(message.result);
  } else {
    for (const listener of listeners) listener(message);
  }
};
const send = (method, params = {}, sessionId) => new Promise((resolve, reject) => {
  const id = nextId++;
  pending.set(id, {resolve, reject});
  browser.send(JSON.stringify({id, method, params, sessionId}));
});

const {targetId} = await send("Target.createTarget", {url: "about:blank"});
const {sessionId} = await send("Target.attachToTarget", {targetId, flatten: true});
const page = (method, params) => send(method, params, sessionId);
const requests = [];
const errors = [];
listeners.push(message => {
  if (message.sessionId !== sessionId) return;
  if (message.method === "Network.requestWillBeSent") requests.push(message.params.request.url);
  if (message.method === "Runtime.exceptionThrown") errors.push(message.params.exceptionDetails.text);
  // The optional runtime feed campaigns.json is absent on a static preview server; the page falls back by design.
  if (message.method === "Log.entryAdded" && message.params.entry.level === "error" &&
      !String(message.params.entry.url || "").endsWith("/campaigns.json")) errors.push(message.params.entry.text + " " + (message.params.entry.url || ""));
});
await page("Network.enable");
await page("Runtime.enable");
await page("Log.enable");
await page("Page.enable");
// The declared no-drawing list comes from the page's own data.json, so the check needs no copy of it.
const missingSetup = "fetch('data.json').then(r => r.json()).then(d => { window.__missing = d.remaining?.missing_drawings?.graphs || []; " +
  "window.__census = Object.fromEntries((d.remaining?.cells || []).map(c => [c.cell, {total: c.total.count, ...c.tally}])); })";

const evaluate = async expression => {
  const result = await page("Runtime.evaluate", {expression, awaitPromise: true, returnByValue: true});
  if (result.exceptionDetails) throw new Error(result.exceptionDetails.exception?.description || result.exceptionDetails.text);
  return result.result.value;
};
const waitFor = async (expression, timeout = 20000) => {
  const start = Date.now();
  while (Date.now() - start < timeout) {
    if (await evaluate(expression).catch(() => false)) return true;
    await new Promise(resolve => setTimeout(resolve, 100));
  }
  return false;
};
const key = async (code, shift = false) => {
  const base = {key: code, code, windowsVirtualKeyCode: code === "Tab" ? 9 : 13, modifiers: shift ? 8 : 0};
  await page("Input.dispatchKeyEvent", {type: "keyDown", ...base, text: code === "Enter" ? "\r" : undefined});
  await page("Input.dispatchKeyEvent", {type: "keyUp", ...base});
};

const report = {};
for (const width of [1920, 1440, 1280, 1024, 768, 390]) {
  await page("Emulation.setDeviceMetricsOverride", {width, height: 900, deviceScaleFactor: 1, mobile: width < 500});
  await page("Page.navigate", {url: pageURL});
  check(await waitFor("location.href !== 'about:blank' && document.readyState === 'complete' && !document.getElementById('results').hidden"), `${width}px: page did not render`);
  // Cards and tables render first; drawings follow from drawings.json when data.json does not carry them.
  report[`drawingsAtRender${width}`] = await evaluate("document.documentElement.dataset.drawings || 'inline'");
  check(await waitFor("!['pending'].includes(document.documentElement.dataset.drawings || 'inline')"), `${width}px: drawings did not load`);
  check((await evaluate("document.documentElement.dataset.drawings || 'inline'")) !== "failed", `${width}px: drawings failed to load`);
  await new Promise(resolve => setTimeout(resolve, 300));
  await evaluate(missingSetup);
  // Each cell card loads collapsed to its headline and bar; one click on its summary shows the families.
  const collapsed = await evaluate(`(() => ({
    cards: document.querySelectorAll(".remaining-cell").length,
    more: document.querySelectorAll(".remaining-cell > details.cell-more").length,
    open: document.querySelectorAll(".cell-more[open]").length,
    heights: Array.from(document.querySelectorAll(".remaining-cell"), node => Math.round(node.getBoundingClientRect().height)),
    completeAll: Array.from(document.querySelectorAll(".overview-complete .complete-all"),
      node => ({text: node.textContent, links: node.querySelectorAll("a[href^='https://']").length})),
    barOverflow: Array.from(document.querySelectorAll(".work-bar")).filter(bar => bar.offsetParent).map(bar => {
      const inner = bar.clientWidth;
      const used = Array.from(bar.children).reduce((sum, child) => sum + child.getBoundingClientRect().width, 0);
      return Math.round((used - inner) * 10) / 10;
    }).filter(excess => excess > 0.5)
  }))()`);
  report["collapsed" + width] = collapsed;
  if (expect !== "none") {
    check(collapsed.more === collapsed.cards && collapsed.open === 0, `${width}px: cell cards not collapsed on load (${collapsed.open} of ${collapsed.more} open)`);
    check(collapsed.completeAll.length === 2 && collapsed.completeAll.every(row => row.text.startsWith("Complete: all graphs.") && row.links === 1),
      `${width}px: the complete nₗ² rows do not say "Complete: all graphs." with a link to their release`);
    check(collapsed.heights.every(height => height <= 520), `${width}px: a collapsed cell card is taller than 520px: ${collapsed.heights.join(", ")}`);
  }
  check(!collapsed.barOverflow.length, `${width}px: bar segments exceed their bar by ${collapsed.barOverflow.join(", ")}px`);
  await evaluate(`document.querySelectorAll(".cell-more").forEach(node => { node.open = true; })`);
  await new Promise(resolve => setTimeout(resolve, 200));
  const state = await evaluate(`(() => {
    const section = document.getElementById("remaining");
    return {
      overflow: document.documentElement.scrollWidth - window.innerWidth,
      hidden: section.hidden,
      cells: document.querySelectorAll(".remaining-cell").length,
      headlines: Array.from(document.querySelectorAll(".cell-headline"), node => node.textContent),
      families: document.querySelectorAll(".family").length,
      visibleFamilies: Array.from(document.querySelectorAll(".family")).filter(node => !node.hidden).length,
      openFamilies: document.querySelectorAll(".family[open]").length,
      // Every collapsed family row must show a drawing (or the declared no-drawing placeholder) without interaction.
      rowsWithoutDrawing: Array.from(document.querySelectorAll(".family > summary")).filter(summary => {
        const image = summary.querySelector("img.family-drawing[src^='data:image/svg+xml']");
        const placeholder = summary.querySelector(".graph-missing");
        const shown = image || placeholder;
        const box = shown && shown.getBoundingClientRect();
        const missing = new Set(window.__missing || []);
        return !shown || box.width < 40 || box.height < 12 || (placeholder && !image && !missing.has(placeholder.dataset.graph));
      }).map(summary => summary.parentElement.id),
      placeholders: document.querySelectorAll(".family > summary .graph-missing").length,
      // Overview: the four numbers of each row add up to its total and the bar segments split the bar in proportion.
      overview: Array.from(document.querySelectorAll(".overview-table:not(.group-table) tbody tr")).map(row => {
        const counts = Array.from(row.querySelectorAll("td[data-count]"), cell => Number(cell.dataset.count));
        const bar = row.querySelector(".work-bar");
        const segments = bar ? Array.from(bar.querySelectorAll(".work-segment")) : [];
        const titled = segments.reduce((sum, segment) => sum + Number(segment.title.split(": ")[1].replace(/,/g, "")), 0);
        return {cell: row.dataset.cell, total: row.dataset.total ? Number(row.dataset.total) : null,
                shownTotal: row.querySelector(".overview-total")?.textContent || "",
                sum: counts.reduce((a, b) => a + b, 0), counts: counts.length, titled,
                barWidth: bar ? bar.clientWidth : 0,
                segmentWidth: segments.reduce((sum, segment) => sum + segment.getBoundingClientRect().width, 0),
                gauge: row.querySelector(".gauge-marker")?.textContent || "",
                gaugeExpected: (snapshot.remaining.overview.find(entry => entry.cell === row.dataset.cell) || {}).gauge_dependent?.complete_upper ?? null};
      }),
      squareLine: document.querySelector(".square-line")?.textContent || "",
      pointer: (() => { const node = document.getElementById("remaining-pointer"); return node && !node.hidden ? node.textContent : ""; })(),
      navShown: !document.getElementById("remaining-nav").hidden,
      // Owner request (16 Dec 2026): the coverage cards open the page; the graph-by-graph section stays further down.
      followsCoverage: Boolean(document.getElementById("coverage").compareDocumentPosition(document.getElementById("remaining")) & Node.DOCUMENT_POSITION_FOLLOWING),
      familiesBlock: !document.getElementById("remaining-families-block").hidden,
      historyRows: document.querySelectorAll(".history-table tbody tr").length,
      historyRowsData: Array.from(document.querySelectorAll(".history-table tbody tr"), tr => tr.dataset.cell + "|" + tr.cells[2].textContent + "|" + tr.querySelector(".history-change").textContent),
      // Narrow screens stack each history row; no word may be split across lines (a cell narrower than its longest word).
      historySplitWords: Array.from(document.querySelectorAll(".history-table tbody td"), td => {
        return Array.from(td.querySelectorAll("span, a")).some(node => node.getClientRects().length > 1 && !/\\s/.test(node.textContent.trim()));
      }).filter(Boolean).length,
      historySplitTexts: Array.from(document.querySelectorAll(".history-table tbody td span, .history-table tbody td a"))
        .filter(node => node.getClientRects().length > 1 && !/\\s/.test(node.textContent.trim())).map(node => node.textContent.trim()).slice(0, 5),
      historyStacked: getComputedStyle(document.querySelector(".history-table tbody tr") || document.body).display === "grid",
      waits: document.querySelectorAll(".wait-card").length,
      ingredients: document.querySelectorAll(".ingredient-table tbody tr:not(.ingredient-detail)").length,
      estimates: document.querySelectorAll(".estimate-tag").length,
      gridLinks: Array.from(document.querySelectorAll(".cell-breakdown"), node => node.getAttribute("href")),
      brokenLinks: Array.from(document.querySelectorAll("#remaining a[href^='#'], .cell-breakdown, .breakdown-link a"))
        .map(node => node.getAttribute("href").slice(1)).filter(id => id && !document.getElementById(id)),
      // Owner request (board 262): the two coverage cards stacked, and each census cell's four graph counts in the card.
      cards: Array.from(document.querySelectorAll(".matrix"), node => { const r = node.getBoundingClientRect(); return {top: r.top, bottom: r.bottom, width: r.width}; }),
      matricesWidth: document.getElementById("matrices").getBoundingClientRect().width,
      trackers: Array.from(document.querySelectorAll(".matrix .cell-tracker"), node => {
        const td = node.closest("td").getBoundingClientRect();
        const items = Array.from(node.querySelectorAll(".cell-tracker-count"));
        const row = document.querySelector(\`.overview-table tbody tr[data-cell="\${node.dataset.cell}"]\`);
        return {cell: node.dataset.cell, total: Number(node.dataset.total), href: node.getAttribute("href"),
                counts: Object.fromEntries(items.map(item => [item.dataset.state, Number(item.dataset.count)])),
                shown: items.map(item => item.querySelector(".numeric").textContent.replace(/,/g, "")),
                section: row ? Object.fromEntries(Array.from(row.querySelectorAll("td[data-count]"), cell => [cell.dataset.state, Number(cell.dataset.count)])) : null,
                sectionTotal: row ? Number(row.dataset.total) : null,
                data: window.__census?.[node.dataset.cell] || null,
                status: node.closest("td").querySelector(".status-button").className.replace(/.*status-/, ""),
                breakdown: Boolean(node.closest("td").querySelector(".cell-breakdown")),
                outside: items.concat([node]).some(item => { const r = item.getBoundingClientRect(); return r.left < td.left - 0.5 || r.right > td.right + 0.5; }),
                fontPx: Math.min(...items.map(item => parseFloat(getComputedStyle(item).fontSize)))};
      }),
      censusCells: Object.keys(window.__census || {}),
      trackerLegend: !document.getElementById("tracker-legend").hidden,
      familyChips: document.querySelectorAll(".family > summary .work-chip").length,
      familyCompleteTexts: Array.from(document.querySelectorAll(".family > summary .family-complete"), node => node.textContent),
      // In progress split: computed (awaiting review or release) plus being computed equals the in-progress count, per cell and family.
      splitRows: Array.from(document.querySelectorAll(".overview-table:not(.group-table) tbody tr")).filter(row => row.querySelector("td[data-state='in_progress']")).map(row => {
        const cell = row.querySelector("td[data-state='in_progress']");
        const split = cell.querySelector(".state-split");
        return {cell: row.dataset.cell, count: Number(cell.dataset.count), split: split ? Number(split.dataset.computed) + Number(split.dataset.production) : null};
      }),
      familyFlight: Array.from(document.querySelectorAll(".family")).map(node => {
        const text = node.querySelector(".family-flight")?.textContent || "";
        const shown = Number((text.match(/^([\d,]+) in progress/) || [0, "0"])[1].replace(/,/g, ""));
        const title = node.querySelector(".work-bar")?.getAttribute("aria-label") || "";
        const expected = Number((title.match(/([\d,]+) in progress/) || [0, "0"])[1].replace(/,/g, ""));
        return {id: node.id, shown, expected};
      }).filter(entry => entry.shown !== entry.expected),
      wideElements: Array.from(document.querySelectorAll("#programme-progress *, #livered *, #remaining *, #coverage *, #closing-path *, #archive *")).filter(node => node.getBoundingClientRect().right > window.innerWidth + 1)
        .slice(0, 5).map(node => node.className || node.tagName),
      // The navigation is one line that may scroll on its own: a link past the edge counts only outside a scroll container.
      navOverflow: (() => {
        const nav = document.querySelector(".topbar nav");
        const scroller = ["auto", "scroll"].includes(getComputedStyle(nav).overflowX);
        return nav.getBoundingClientRect().right > window.innerWidth + 0.5 ||
          (!scroller && Array.from(nav.querySelectorAll("a")).some(node => node.getBoundingClientRect().right > window.innerWidth));
      })(),
      programme: (() => {
        const sec = document.getElementById("programme-progress");
        const lr = document.getElementById("livered");
        if (!sec || sec.hidden) return {present: false};
        const pillars = Array.from(sec.querySelectorAll(".pillar-card"));
        const barsOk = pillars.every(card => {
          const track = card.querySelector(".pillar-bar-track");
          const fill = card.querySelector(".pillar-bar-fill");
          const val = Number(track?.getAttribute("aria-valuenow"));
          return track && fill && Number.isFinite(val) && val >= 0 && val <= 100;
        });
        const rows = Array.from(sec.querySelectorAll("#milestone-timeline tbody tr"));
        const statuses = new Set(rows.map(r => r.dataset.status));
        const extLinks = Array.from(sec.querySelectorAll("a[href^='https://']"));
        return {
          present: true,
          beforeLiveRed: Boolean(lr) && Boolean(sec.compareDocumentPosition(lr) & Node.DOCUMENT_POSITION_FOLLOWING),
          pillars: pillars.length,
          barsOk,
          timelineRows: rows.length,
          activeRows: rows.filter(r => r.dataset.status === "active" || r.dataset.status === "review").length,
          hasAllStatuses: ["public", "certified", "active"].every(s => statuses.has(s)),
          extLinksSafe: extLinks.length >= 4 && extLinks.every(a => a.rel === "noreferrer"),
          critical: (() => {
            const cp = document.getElementById("critical-path");
            const strip = document.getElementById("pillar-strip");
            const timeline = document.getElementById("milestone-timeline");
            if (!cp || cp.hidden) return {present: false};
            const box = cp.getBoundingClientRect();
            const text = cp.innerText || "";
            return {
              present: true,
              afterPillars: Boolean(strip.compareDocumentPosition(cp) & Node.DOCUMENT_POSITION_FOLLOWING),
              beforeTimeline: Boolean(cp.compareDocumentPosition(timeline) & Node.DOCUMENT_POSITION_FOLLOWING),
              components: cp.querySelectorAll(".cp-comp").length,
              tierRows: cp.querySelectorAll(".cp-tier-table tbody tr").length,
              calibration: cp.querySelectorAll(".cp-cal-list li").length,
              fits: box.left >= -1 && box.right <= window.innerWidth + 1,
              wide: Array.from(cp.querySelectorAll("*")).filter(node => node.getBoundingClientRect().right > box.right + 1).length,
              bareScheme: /\\bHV\\b/.test(text)
            };
          })()
        };
      })(),
      livered: (() => {
        const sec = document.getElementById("livered");
        const cov = document.getElementById("coverage");
        if (!sec || sec.hidden) return {present: false};
        const imgs = Array.from(sec.querySelectorAll("img.topo-drawing[src^='data:image/svg+xml']"));
        const closingImgs = Array.from(document.querySelectorAll("#closing-path img.topo-drawing[src^='data:image/svg+xml']"));
        const charts = ["#chart-runtime svg", "#chart-scaling svg"].map(sel => {
          const el = document.querySelector(sel);
          const r = el?.getBoundingClientRect();
          return r ? {w: Math.round(r.width), h: Math.round(r.height)} : null;
        });
        const archiveDrawers = Array.from(document.querySelectorAll("#archive details.archive-drawer:not([hidden])"));
        const text = document.body.innerText || "";
        return {
          present: true,
          afterCoverage: Boolean(cov.compareDocumentPosition(sec) & Node.DOCUMENT_POSITION_FOLLOWING),
          kpis: sec.querySelectorAll(".kpi-card").length,
          topoDrawings: imgs.length,
          topoDecoded: imgs.filter(img => img.complete && img.naturalWidth > 0).length,
          closingDrawings: closingImgs.length,
          closingDecoded: closingImgs.filter(img => img.complete && img.naturalWidth > 0).length,
          charts,
          pipelineRows: sec.querySelectorAll("#livered-pipeline tbody tr").length,
          trackRows: sec.querySelectorAll("#livered-tracks tbody tr").length,
          archiveDrawers: archiveDrawers.length,
          archiveOpenOnLoad: archiveDrawers.filter(d => d.open).length,
          badLiveRed: text.includes("live" + "Red"),
          bad127Bit: /127[- ]bit/i.test(text)
        };
      })()
    };
  })()`);
  report[width] = state;
  check(state.overflow <= 0, `${width}px: horizontal page scroll of ${state.overflow}px`);
  check(!state.navOverflow, `${width}px: navigation links overflow`);
  check(!state.wideElements.length, `${width}px: elements wider than the viewport: ${state.wideElements.join(", ")}`);
  check(!state.brokenLinks.length, `${width}px: in-page links without a target: ${state.brokenLinks.join(", ")}`);
  if (state.programme?.present) {
    check(state.programme.beforeLiveRed, `${width}px: #programme-progress must appear before #livered`);
    check(state.programme.pillars === 4 && state.programme.barsOk, `${width}px: expected 4 pillar cards with valid bars, got ${state.programme.pillars}`);
    check(state.programme.timelineRows >= 6 && state.programme.activeRows === 2 && state.programme.hasAllStatuses,
      `${width}px: milestone timeline rows (${state.programme.timelineRows}) or statuses incomplete`);
    check(state.programme.extLinksSafe, `${width}px: external milestone/PR links missing or unsafe rel`);
    const cp = state.programme.critical;
    check(cp?.present && cp.afterPillars && cp.beforeTimeline, `${width}px: critical-path panel missing or not between the pillars and the timeline`);
    if (cp?.present) {
      check(cp.components === 6 && cp.tierRows >= 6 && cp.calibration >= 3,
        `${width}px: critical-path blocks incomplete (${cp.components} components, ${cp.tierRows} tier rows, ${cp.calibration} notes)`);
      check(cp.fits && cp.wide === 0, `${width}px: critical-path panel overflows (${cp.wide} wide nodes)`);
      check(!cp.bareScheme, `${width}px: bare scheme abbreviation in the critical-path panel`);
    }
  }
  if (state.livered?.present) {
    check(state.livered.afterCoverage, `${width}px: #coverage (the two top cards) must appear before #livered`);
    check(state.livered.kpis >= 4, `${width}px: expected >= 4 KPI cards, got ${state.livered.kpis}`);
    check(state.livered.topoDrawings >= 2 && state.livered.topoDecoded === state.livered.topoDrawings,
      `${width}px: #livered HEPKit drawings (${state.livered.topoDecoded}/${state.livered.topoDrawings})`);
    check(state.livered.closingDrawings >= 4 && state.livered.closingDecoded === state.livered.closingDrawings,
      `${width}px: #closing-path HEPKit drawings (${state.livered.closingDecoded}/${state.livered.closingDrawings})`);
    check(state.livered.charts.every(c => c && c.w > 200 && c.h > 100),
      `${width}px: charts did not render with non-zero boxes (${JSON.stringify(state.livered.charts)})`);
    check(state.livered.pipelineRows === 6 && state.livered.trackRows >= 7,
      `${width}px: pipeline (${state.livered.pipelineRows}) or tracks (${state.livered.trackRows}) missing`);
    check(state.livered.archiveDrawers >= 4 && state.livered.archiveOpenOnLoad === 0,
      `${width}px: legacy archive drawers not collapsed on load (${state.livered.archiveOpenOnLoad}/${state.livered.archiveDrawers})`);
    check(!state.livered.badLiveRed && !state.livered.bad127Bit, `${width}px: forbidden terminology in rendered DOM`);
  }
    check(state.cards.length === 2 && state.cards[1].top >= state.cards[0].bottom &&
      state.cards.every(card => Math.abs(card.width - state.matricesWidth) <= 1), `${width}px: the two coverage cards are not stacked at full width`);
  if (expect === "none") {
    check(state.hidden && !state.cells && !state.gridLinks.length, `${width}px: remaining section should be hidden`);
    check(!state.trackers.length && !state.trackerLegend, `${width}px: graph counts shown in the coverage cards without a census`);
  } else {
    check(!state.hidden && state.cells > 0, `${width}px: remaining section missing`);
    check(state.openFamilies === 0, `${width}px: families open on load`);
    check(state.families > 0 && state.visibleFamilies === state.families, `${width}px: some families are hidden`);
    check(!state.rowsWithoutDrawing.length, `${width}px: family rows without a visible drawing: ${state.rowsWithoutDrawing.slice(0, 5).join(", ")}`);
    check(state.overview.length === 6, `${width}px: expected six Born x two-loop rows in the overview, got ${state.overview.length}`);
    for (const row of state.overview) {
      check(row.gaugeExpected === null ? !row.gauge : row.gauge.includes("gauge-dependent") && row.gauge.includes("up to " + row.gaugeExpected.toLocaleString("en-US")),
        `${width}px: gauge-dependent marker of ${row.cell} wrong (${row.gauge || "none"})`);
      if (row.total === null) { check(row.counts === 0, `${width}px: ${row.cell} shows counts without a graph view`); continue; }
      check(row.counts === 4 && row.sum === row.total && row.titled === row.total,
        `${width}px: overview ${row.cell}: the four numbers (${row.sum}) or bar segments (${row.titled}) do not add up to ${row.total}`);
      check(Number(row.shownTotal.replace(/,/g, "")) === row.total, `${width}px: overview ${row.cell} shows total ${row.shownTotal}`);
      check(Math.abs(row.segmentWidth - row.barWidth) <= 8, `${width}px: overview ${row.cell} bar segments span ${row.segmentWidth} of ${row.barWidth}px`);
    }
    check(state.pointer.includes("Graph-by-graph progress") && state.navShown && state.followsCoverage,
      `${width}px: pointer, nav link or placement below the coverage cards missing`);
    check(state.squareLine.startsWith("One-loop square"), `${width}px: one-loop-square line missing`);
    check(state.historyRows > 0, `${width}px: history table missing`);
    check(new Set(state.historyRowsData).size === state.historyRowsData.length, `${width}px: history shows identical rows twice`);
    check(state.historySplitWords === 0, `${width}px: ${state.historySplitWords} history cells split a word across lines (${state.historySplitTexts.join(", ")})`);
    check(state.historyStacked === (width <= 848), `${width}px: history rows ${state.historyStacked ? "" : "not "}stacked`);
    check(state.trackers.length === state.censusCells.length && state.censusCells.every(cell => state.trackers.some(t => t.cell === cell)),
      `${width}px: ${state.trackers.length} trackers for ${state.censusCells.length} census cells (a cell without a census must show no numbers)`);
    for (const t of state.trackers) {
      const same = t.section && t.data && ["complete", "partial", "in_progress", "not_started"].every(k => t.counts[k] === t.section[k] && t.counts[k] === t.data[k] && String(t.counts[k]) === t.shown[["complete", "partial", "in_progress", "not_started"].indexOf(k)]);
      check(same && t.total === t.sectionTotal && t.total === t.data.total, `${width}px: tracker ${t.cell} disagrees with the section`);
      check(t.href === "#remaining-" + t.cell && t.breakdown, `${width}px: tracker ${t.cell} link or Breakdown link missing`);
      check(!t.outside, `${width}px: tracker ${t.cell} overflows its cell`);
      check(t.fontPx >= 10, `${width}px: tracker ${t.cell} text below 10px`);
    }
    check(state.trackerLegend, `${width}px: tracker legend missing`);
    check(state.splitRows.every(row => row.count === 0 || row.split === row.count), `${width}px: in-progress split does not add up: ${JSON.stringify(state.splitRows)}`);
    check(!state.familyFlight.length, `${width}px: family in-progress lines disagree with the bar: ${state.familyFlight.slice(0, 3).map(entry => entry.id).join(", ")}`);
    check(state.familyChips === 0, `${width}px: ${state.familyChips} family rows carry a graph-state chip`);
    check(state.familyCompleteTexts.length === state.families && state.familyCompleteTexts.every(text => /^[\d,]+ of [\d,]+ complete$/.test(text)),
      `${width}px: family rows without their "k of N complete"`);
    check(state.headlines.every(text => /^[\d,]+ of [\d,]+ graphs complete, [\d,]+ partial, [\d,]+ in progress, [\d,]+ not started$/.test(text)),
      `${width}px: unexpected headline format ${state.headlines[0]}`);
    // Find a graph: every graph with the typed name, in every cell, each naming its cell; "Show in its family" opens the row.
    const search = await evaluate(`(() => {
      const input = document.getElementById("graph-search-input");
      if (!input) return {missing: true};
      const all = snapshot.remaining.cells.flatMap(cell => cell.families.flatMap(family => (family.graphs || []).map(graph => ({cell: cell.cell, family: family.id, graph}))));
      const names = new Map();
      for (const entry of all) if (entry.graph.name) names.set(entry.graph.name, (names.get(entry.graph.name) || []).concat([entry]));
      const repeated = Array.from(names.entries()).find(([, list]) => new Set(list.map(entry => entry.cell)).size > 1);
      const probe = snapshot.remaining.cells.some(cell => cell.cell === "gg-two_loop_born-0") && names.has("D0496") ? "D0496" : (repeated || [all[0].graph.name])[0];
      const run = value => { input.value = value; input.dispatchEvent(new Event("input")); return Array.from(document.querySelectorAll(".graph-result")); };
      const results = run(probe);
      const expected = names.get(probe) || [];
      const cells = results.map(item => item.querySelector(".graph-result-cell").textContent);
      const overflow = document.documentElement.scrollWidth - window.innerWidth;
      const resultWide = results.some(item => item.getBoundingClientRect().right > window.innerWidth + 1);
      const target = expected.find(entry => entry.graph.status !== "complete") || expected[0];
      const index = expected.indexOf(target);
      results[index]?.querySelector("button").click();
      const row = document.getElementById("graph-" + target.cell + "-" + target.graph.id);
      const rect = row && row.getBoundingClientRect();
      const familyOpen = Boolean(row && row.closest("details.family")?.open && row.closest("details.family").dataset.family === target.family);
      const columns = row ? row.cells.length : 0;
      const heads = row ? Array.from(row.closest("table").tHead.rows[0].cells, cell => cell.textContent) : [];
      const waitsShown = row ? row.cells[4].textContent : "";
      const byId = run(target.graph.id.slice(0, 10)).length;
      const nothing = run("no-such-graph-zz").length;
      const status = document.querySelector(".graph-search-status").textContent;
      run("");
      document.querySelector("details.family[open]")?.removeAttribute("open");
      return {probe, found: results.length, expected: Math.min(expected.length, 12), distinctCells: new Set(cells).size,
              expectedCells: new Set(expected.map(entry => entry.cell)).size, overflow, resultWide, familyOpen,
              rowVisible: Boolean(rect && rect.top >= 0 && rect.bottom <= window.innerHeight), found_class: row?.classList.contains("graph-found"),
              columns, heads, waits: target.graph.waits_on || null, waitsShown, byId, nothing, status};
    })()`);
    report[width].search = search;
    check(!search.missing, `${width}px: no graph search box`);
    if (!search.missing) {
      check(search.found === search.expected && search.distinctCells === search.expectedCells,
        `${width}px: search ${search.probe} gave ${search.found} results in ${search.distinctCells} cells, expected ${search.expected} in ${search.expectedCells}`);
      check(search.overflow <= 0 && !search.resultWide, `${width}px: search results overflow`);
      check(search.familyOpen && search.found_class && search.rowVisible, `${width}px: "Show in its family" did not open and show the row`);
      check(search.columns === 6 && search.heads.join("|") === "Graph|Status|Treatment group|Integral family|Waits on|Stable id",
        `${width}px: graph table columns ${search.heads.join("|")}`);
      check(!search.waits || search.waitsShown.startsWith(search.waits), `${width}px: waits-on text not shown in the graph row`);
      check(search.byId >= 1 && search.nothing === 0 && search.status.startsWith("No graph"), `${width}px: search by stable id or empty result wrong`);
    }
    // Integral families: one row per maximal family, families with work first then the most graphs, each with both states;
    // a graph row's integral-family link opens that family, and the family links back to its inventory families.
    const integral = await evaluate(`(() => {
      const view = snapshot.remaining.families;
      if (!view || !view.maximal_families.every(family => family.title)) return {skip: true};
      const rows = Array.from(document.querySelectorAll(".ifamily"));
      const counts = rows.map(row => Number(row.querySelector(".family-count .numeric").textContent.replace(/,/g, "")));
      const chipsOf = row => Array.from(row.querySelectorAll(".ifamily-state"), chip => chip.textContent.replace(/\\s+/g, " "));
      const busy = rows.map(row => { const [reduction, masters] = chipsOf(row); return !/^Reduction: ?not started$/.test(reduction) || /^Masters: ?(pilot|production|done)$/.test(masters); });
      const firstIdle = busy.indexOf(false);
      const idleSorted = counts.slice(firstIdle).every((value, index, list) => index === 0 || list[index - 1] >= value);
      const pipeline = view.pipeline;
      const byId = new Map(view.maximal_families.map(family => [family.id, family]));
      // A stage recorded "not started" on a family whose graphs are already public through graph-level releases is shown
      // as "no family-level record" (data-kind "unreported"), never as not started or complete; every other stage is
      // shown exactly as recorded (data-kind "recorded").
      const shownStage = (family, state) => state === "not started" && family.progress.complete > 0
        ? {state: "no family-level record", kind: "unreported"} : {state, kind: "recorded"};
      let unreportedExpected = 0, unreportedShown = 0;
      const chips = pipeline
        ? rows.every(row => { const family = byId.get(row.dataset.family);
            const want = pipeline.stages.map(stage => shownStage(family, family.pipeline.stages[stage.id].state));
            const got = Array.from(row.querySelectorAll(".ifamily-state"));
            unreportedExpected += want.filter(item => item.kind === "unreported").length;
            unreportedShown += got.filter(chip => chip.dataset.kind === "unreported").length;
            return chipsOf(row).map(text => text.replace(/: ?/, ": ")).join("|") ===
              pipeline.stages.map((stage, index) => stage.title + ": " + want[index].state).join("|") &&
              got.length === want.length && got.every((chip, index) => chip.dataset.kind === want[index].kind); })
        : rows.every(row => row.querySelectorAll(".ifamily-state").length === 2);
      const steps = rows.map(row => byId.get(row.dataset.family)?.unlocks.order_step);
      const stepSorted = steps.every((value, index) => value === index + 1);
      const wide = rows.some(row => row.getBoundingClientRect().right > window.innerWidth + 1);
      const graph = snapshot.remaining.cells.flatMap(cell => cell.families.flatMap(family => (family.graphs || []).map(g => ({cell: cell.cell, family: family.id, graph: g})))).find(entry => entry.graph.integral_family);
      const details = document.getElementById("family-" + graph.cell + "-" + graph.family);
      details.open = true; details.buildGraphs?.();
      const link = document.getElementById("graph-" + graph.cell + "-" + graph.graph.id).querySelector("a[href^='#maximal-']");
      link.click();
      const target = document.getElementById("maximal-" + graph.graph.integral_family);
      const opened = Boolean(target?.open && target.closest("details.maximal-families")?.open);
      const facts = target ? target.querySelectorAll(".work-facts > div").length : 0;
      const back = target ? Array.from(target.querySelectorAll(".work-facts a[href^='#family-']")).every(a => document.getElementById(a.getAttribute("href").slice(1))) : false;
      const family = view.maximal_families.find(entry => entry.id === graph.graph.integral_family);
      const masterLabel = target && family ? target.textContent.includes(family.masters.label) : false;
      const after = document.documentElement.scrollWidth - window.innerWidth;
      target && (target.open = false); details.open = false; document.getElementById("integral-families").open = false;
      history.replaceState(null, "", location.pathname);
      return {rows: rows.length, expected: view.maximal_families.length, firstIdle, busyAfterIdle: busy.slice(Math.max(firstIdle, 0)).some(Boolean),
              idleSorted, chips, unreportedExpected, unreportedShown, wide, opened, facts, back, masterLabel, after, pipeline: Boolean(pipeline), stepSorted};
    })()`);
    report[width].integral = integral;
    if (!integral.skip) {
      check(integral.rows === integral.expected && integral.chips, `${width}px: ${integral.rows} integral families for ${integral.expected}, or state chips missing or not as recorded`);
      check(integral.unreportedShown === integral.unreportedExpected,
        `${width}px: ${integral.unreportedShown} stage chips marked "no family-level record", expected ${integral.unreportedExpected}`);
      if (integral.pipeline) check(integral.stepSorted, `${width}px: integral families not in the order of attack`);
      else check(integral.firstIdle > 0 && !integral.busyAfterIdle && integral.idleSorted, `${width}px: integral families not ordered by work, then graphs`);
      check(integral.opened && integral.facts >= 6 && integral.back && integral.masterLabel, `${width}px: integral-family link, facts, back links or master-count label wrong`);
      check(!integral.wide && integral.after <= 0, `${width}px: integral families overflow`);
    }
    // Combined-reduction strategy block: every item once, in order, with its basis chip; public items carry pinned links,
    // items that are not yet public carry none; the block stays inside the viewport.
    const strategy = await evaluate(`(() => {
      const spec = snapshot.remaining.families?.pipeline?.strategy;
      if (!spec) return {skip: true};
      const box = document.getElementById("pipeline-strategy");
      if (!box) return {present: false};
      const items = Array.from(box.querySelectorAll(".strategy-items > li"));
      const ok = items.length === spec.items.length && items.every((item, index) => {
        const want = spec.items[index];
        const chip = item.querySelector(".ifamily-state");
        const links = item.querySelectorAll("a[href*='github.com']").length;
        const label = want.basis === "public" ? "public" : "internal R&D / not yet public";
        return item.dataset.strategy === want.id && chip?.dataset.basis === want.basis && chip?.textContent === label && item.textContent.includes(want.text) &&
          (want.basis === "public" ? links >= want.public.length : links === 0);
      });
      const heading = document.querySelector("#remaining-families-block .block-heading")?.textContent || "";
      return {present: true, ok, title: box.querySelector(".strategy-title")?.textContent === spec.title, heading,
              wide: box.getBoundingClientRect().right > window.innerWidth + 1};
    })()`);
    report[width].strategy = strategy;
    if (!strategy.skip) {
      check(strategy.present && strategy.ok && strategy.title, `${width}px: combined-reduction strategy block missing or wrong`);
      check(strategy.heading === "Reductions by integral family and crossing chart", `${width}px: family block heading is ${strategy.heading}`);
      check(!strategy.wide, `${width}px: strategy block overflows`);
    }
  }
  // Summary cards below the coverage matrices (the matrices open the page): the progress card recounts every cell from the snapshot (total, nₗ¹ cells,
  // each cell, maximal families by graph-value state); the approaches card lists every strategy item with a headline,
  // in order, public items with the public chip and all others with the internal R&D chip; neither card overflows.
  const summary = await evaluate(`(() => {
    const remaining = snapshot.remaining;
    if (!remaining?.cells?.length) return {skip: true};
    const box = document.getElementById("summary-cards");
    const progress = document.getElementById("summary-progress");
    if (!box || box.hidden || !progress) return {present: false};
    const firstMatrix = document.querySelector("#matrices > *");
    const below = Boolean(firstMatrix) && Boolean(firstMatrix.compareDocumentPosition(box) & Node.DOCUMENT_POSITION_FOLLOWING);
    const sum = (cells, key) => cells.reduce((acc, c) => acc + (key === "total" ? c.total.count : c.tally[key]), 0);
    const fmt = v => Number(v).toLocaleString("en-GB");
    const all = remaining.cells, linear = all.filter(c => c.flavour === "n_l^1");
    const big = progress.querySelector(".summary-value")?.textContent;
    const rowText = id => progress.querySelector("[data-summary='" + id + "'] .numeric")?.textContent;
    const rows = [["n_l^1", linear], ...all.map(c => [c.cell, [c]])].every(([id, cells]) => rowText(id) === fmt(sum(cells, "complete")) + " / " + fmt(sum(cells, "total")));
    const states = {public: 0, partial: 0, "not started": 0};
    for (const f of remaining.families?.maximal_families || []) states[f.pipeline?.graph_values?.state || "not started"] += 1;
    const famText = progress.querySelector("[data-summary='maximal-families']")?.textContent || "";
    const families = !remaining.families || famText.includes(states.public + " with every graph public, " + states.partial + " partial, " + states["not started"] + " not started");
    const spec = (remaining.families?.pipeline?.strategy?.items || []).filter(item => item.headline);
    const strip = document.getElementById("approach-strip");
    const items = strip ? Array.from(strip.querySelectorAll(".approach-items > li")) : [];
    const approaches = !spec.length ? !strip : items.length === spec.length && items.every((li, i) => {
      const want = spec[i], chip = li.querySelector(".ifamily-state");
      const label = want.basis === "public" ? chip?.textContent.startsWith("public") : chip?.textContent === "internal R&D / not yet public";
      return li.dataset.strategy === want.id && chip?.dataset.basis === want.basis && label && li.textContent.includes(want.headline);
    }) && strip.querySelector("a[href='#pipeline-strategy']") !== null;
    const wide = [progress, strip].filter(Boolean).some(card => card.getBoundingClientRect().right > window.innerWidth + 1);
    return {present: true, below, big, expectBig: fmt(sum(all, "complete")) + " / " + fmt(sum(all, "total")), rows, families, approaches,
            items: items.length, wide};
  })()`);
  report[width].summary = summary;
  if (!summary.skip) {
    check(summary.present && summary.below, `${width}px: summary cards missing or not below the coverage matrices`);
    check(summary.big === summary.expectBig && summary.rows && summary.families, `${width}px: summary progress card disagrees with the snapshot (${summary.big})`);
    check(summary.approaches, `${width}px: production-approaches card missing, out of order or mislabelled`);
    check(!summary.wide, `${width}px: summary cards overflow`);
  }
  // Owner request (16 Dec 2026): the two coverage cards are the first content under the header, show the archived
  // 500 GeV event by default, keep the two-event catalogue status one click away and discoverable in each differing cell,
  // carry the per-point workflow and per-point timings (with an explicit unmeasured end-to-end row), and never mark a
  // cell complete that the census or the recorded combination does not support.
  const top = await evaluate(`(() => {
    const results = document.getElementById("results");
    const first = Array.from(results.children).find(node => node.tagName === "SECTION" && !node.hidden);
    const coverage = document.getElementById("coverage");
    const pulse = document.getElementById("programme-progress");
    const firstCard = document.querySelector("#matrices .matrix");
    const pressed = Array.from(document.querySelectorAll(".view-toggle button")).map(b => b.dataset.view + ":" + b.getAttribute("aria-pressed"));
    const cells = () => Object.fromEntries(Array.from(document.querySelectorAll("#matrices .status-button"), b => [b.dataset.cell,
      {shown: b.className.replace(/.*status-/, ""), ledger: b.dataset.ledger, other: b.parentElement.querySelector(".cell-ledger")?.hidden ? "" : b.parentElement.querySelector(".cell-ledger")?.textContent || "",
       label: b.getAttribute("aria-label")}]));
    const archived = cells();
    const catalogue = Object.fromEntries(snapshot.milestones.map(m => [m.id, m.status]));
    const census = window.__census || {};
    const chips = Array.from(document.querySelectorAll(".matrix-event"), node => node.textContent);
    const timing = Array.from(document.querySelectorAll(".matrix .matrix-timing"), box => ({channel: box.dataset.channel,
      rows: Array.from(box.querySelectorAll(".timing-row"), row => ({id: row.dataset.timing, kind: row.dataset.kind,
        value: row.querySelector(".timing-value")?.textContent || ""}))}));
    const workflow = document.querySelectorAll("#workflow-strip .workflow-step").length;
    document.querySelector(".view-toggle button[data-view='ledger']").click();
    const ledger = cells();
    const ledgerChips = Array.from(document.querySelectorAll(".matrix-event"), node => node.textContent);
    document.querySelector(".view-toggle button[data-view='archived']").click();
    const text = document.getElementById("coverage").innerText || "";
    return {firstIsCoverage: first === coverage, cardsAbovePulse: !pulse || pulse.hidden || firstCard.getBoundingClientRect().top < pulse.getBoundingClientRect().top,
      cardTop: Math.round(firstCard.getBoundingClientRect().top + window.scrollY), pressed, archived, ledger, catalogue, census, chips, ledgerChips, timing, workflow,
      claims683: /683\.28[^.]*complete/i.test(text)};
  })()`);
  report[width].top = top;
  check(top.firstIsCoverage && top.cardsAbovePulse, `${width}px: the coverage cards are not the first section above the programme pulse`);
  check(top.pressed.join() === "archived:true,ledger:false", `${width}px: archived 500 GeV view is not the default (${top.pressed.join()})`);
  check(top.chips.length === 2 && top.chips.every(chip => chip === "Archived 500 GeV event") && top.ledgerChips.every(chip => chip === "Two-event ledger"),
    `${width}px: event label missing or not updated on the cards`);
  for (const [id, cell] of Object.entries(top.ledger)) {
    check(cell.shown === top.catalogue[id] && cell.ledger === top.catalogue[id], `${width}px: ledger view of ${id} shows ${cell.shown}, catalogue says ${top.catalogue[id]}`);
  }
  for (const [id, cell] of Object.entries(top.archived)) {
    const want = top.catalogue[id];
    if (cell.shown === want) { check(!cell.other, `${width}px: ${id} carries a ledger note without a difference`); continue; }
    const c = top.census[id];
    const censusComplete = c && c.total > 0 && c.complete === c.total;
    const recordedDV = /^(gg|qqbar)-double_virtual-1$/.test(id);
    check(cell.shown === "complete" && (censusComplete || recordedDV), `${width}px: ${id} shown ${cell.shown} at 500 GeV without tracked support`);
    check(cell.other === "Two-event ledger: " + {partial: "Partial", open: "Open"}[want], `${width}px: ${id} hides its two-event status (${cell.other})`);
    if (recordedDV) check(/qualif/.test(cell.label), `${width}px: ${id} lacks its qualification in the accessible label`);
  }
  for (const id of ["gg-two_loop_born-0", "qqbar-two_loop_born-0", "gg-double_virtual-0", "qqbar-double_virtual-0"]) {
    if (top.archived[id]) check(top.archived[id].shown === top.catalogue[id], `${width}px: nₗ⁰ cell ${id} changed in the 500 GeV view`);
  }
  check(top.timing.length === 2 && top.timing.every(box => box.rows.some(row => row.kind === "unmeasured" && row.id.startsWith("e2e-"))),
    `${width}px: per-point timing block or its unmeasured end-to-end row missing`);
  // The unit must be in the always-visible value, not only in the collapsed sample-and-scope disclosure.
  check(top.timing.every(box => box.rows.every(row => /\b(wall|CPU|CPU-s\/pt|s\/pt)\b|^not measured$/.test(row.value))), `${width}px: a timing value without a stated unit`);
  check(top.workflow === 4, `${width}px: workflow strip has ${top.workflow} steps`);
  check(!top.claims683, `${width}px: 683.28 GeV shown as complete`);
  if (shots !== "-") {
    const shot = await page("Page.captureScreenshot", {format: "png", captureBeyondViewport: true});
    writeFileSync(`${shots}/page-${width}.png`, Buffer.from(shot.data, "base64"));
  }
}

// Owner first screen (16 Dec 2026 follow-up): at 1280 x 800 and 375 x 812 the two channel matrices come straight after the
// compact header and the event switch, the gg table's data rows are above the fold, the workflow strip sits below both
// matrices, the navigation is a single line that scrolls on its own and every link is reachable (and shown) by Tab, the
// D0937 link reads as a retrospective, and no timing row collides with itself or is clipped.
for (const [width, height] of [[1280, 800], [375, 812]]) {
  await page("Emulation.setDeviceMetricsOverride", {width, height, deviceScaleFactor: 1, mobile: width < 500});
  await page("Page.navigate", {url: pageURL});
  await waitFor("!document.getElementById('results').hidden && document.querySelectorAll('#matrices .matrix').length === 2");
  await new Promise(resolve => setTimeout(resolve, 300));
  const first = await evaluate(`(() => {
    const rect = node => node.getBoundingClientRect();
    const cards = Array.from(document.querySelectorAll("#matrices .matrix"));
    const ggRows = cards[0] ? Array.from(cards[0].querySelectorAll("tbody tr")) : [];
    const strip = document.getElementById("workflow-strip");
    const controls = document.getElementById("coverage-controls");
    const nav = document.querySelector(".topbar nav");
    const links = Array.from(nav.querySelectorAll("a")).filter(a => !a.hidden);
    const tops = links.map(a => rect(a).top);
    const overlap = (a, b) => a.width > 0 && b.width > 0 && a.left < b.right - 0.5 && b.left < a.right - 0.5 && a.top < b.bottom - 0.5 && b.top < a.bottom - 0.5;
    const collisions = [], clipped = [], empty = [];
    for (const row of document.querySelectorAll("#matrices .timing-row")) {
      const parts = [".timing-label", ".timing-value", ".timing-detail"].map(s => row.querySelector(s)).filter(Boolean);
      for (let i = 0; i < parts.length; i++) for (let j = i + 1; j < parts.length; j++) if (overlap(rect(parts[i]), rect(parts[j]))) collisions.push(row.dataset.timing);
      const card = rect(row.closest(".matrix"));
      for (const part of parts.concat([row])) if (part.scrollWidth > part.clientWidth + 1 || rect(part).right > card.right + 0.5 || rect(part).left < card.left - 0.5) clipped.push(row.dataset.timing);
      if (!row.querySelector(".timing-value")?.textContent.trim()) empty.push(row.dataset.timing);
    }
    const closing = document.getElementById("closing-nav");
    return {innerHeight, cards: cards.length,
      mastheadHeight: Math.round(rect(document.querySelector(".masthead")).height),
      ggHeadingTop: cards[0] ? Math.round(rect(cards[0].querySelector("h3")).top) : null,
      qqHeadingTop: cards[1] ? Math.round(rect(cards[1].querySelector("h3")).top) : null,
      ggRowsVisible: ggRows.filter(row => rect(row).bottom <= innerHeight).length, ggRows: ggRows.length,
      controlsAbove: Boolean(controls && !controls.hidden && cards[0] && rect(controls).bottom <= rect(cards[0]).top),
      stripAfter: cards.length === 2 && Boolean(cards[1].compareDocumentPosition(strip) & Node.DOCUMENT_POSITION_FOLLOWING) && rect(strip).top >= rect(cards[1]).bottom,
      stripShown: !strip.hidden && rect(strip).height > 0,
      navLine: links.length > 0 && Math.max(...tops) - Math.min(...tops) <= 2,
      navInside: rect(nav).left >= -0.5 && rect(nav).right <= innerWidth + 0.5,
      navScroller: nav.scrollWidth <= nav.clientWidth + 1 || ["auto", "scroll"].includes(getComputedStyle(nav).overflowX),
      navHeight: Math.round(rect(nav).height),
      closingLabel: closing && !closing.hidden ? closing.textContent : null,
      timingRows: document.querySelectorAll("#matrices .timing-row").length, collisions, clipped, empty,
      overflow: document.documentElement.scrollWidth - innerWidth};
  })()`);
  // Real keyboard traversal from the top of the page: each focused navigation link is fully shown inside the navigation.
  await evaluate("document.activeElement?.blur(); window.scrollTo(0, 0); true");
  const focused = [];
  for (let step = 0; step < 14; step++) {
    await key("Tab");
    const hit = await evaluate(`(() => { const a = document.activeElement; const nav = document.querySelector(".topbar nav");
      if (!nav.contains(a)) return null; const r = a.getBoundingClientRect(), n = nav.getBoundingClientRect();
      return {href: a.getAttribute("href"), shown: r.left >= n.left - 1 && r.right <= n.right + 1 && r.right <= innerWidth + 1 && r.left >= -1}; })()`);
    if (hit) focused.push(hit);
  }
  first.keyboard = focused;
  first.navLinks = await evaluate("Array.from(document.querySelectorAll('.topbar nav a')).filter(a => !a.hidden).length");
  report["first-" + width + "x" + height] = first;
  const at = `${width}x${height}`;
  check(first.cards === 2 && first.controlsAbove, `${at}: the event switch is not directly above the two channel matrices`);
  check(first.ggRows > 0 && first.ggRowsVisible >= 1, `${at}: no gg table data row above the fold (gg heading at ${first.ggHeadingTop}px)`);
  check(first.stripShown && first.stripAfter, `${at}: workflow strip missing or not below both matrices`);
  check(first.navLine && first.navInside && first.navScroller, `${at}: navigation is not one contained line (height ${first.navHeight}px)`);
  check(new Set(first.keyboard.map(hit => hit.href)).size === first.navLinks && first.keyboard.every(hit => hit.shown),
    `${at}: not every navigation link is reached and shown by Tab (${first.keyboard.length} of ${first.navLinks})`);
  check(first.closingLabel === null || (/retrospective/i.test(first.closingLabel) && !/closing path/i.test(first.closingLabel)),
    `${at}: D0937 navigation label still reads as a live closing path (${first.closingLabel})`);
  check(first.timingRows > 0 && !first.collisions.length && !first.clipped.length && !first.empty.length,
    `${at}: timing rows collide (${first.collisions.join(", ")}), clip (${first.clipped.join(", ")}) or lack a value (${first.empty.join(", ")})`);
  check(first.overflow <= 0, `${at}: horizontal page scroll of ${first.overflow}px`);
}

if (expect !== "none") {
  // Keyboard: Tab from the coverage grid's breakdown link, follow it, then reach and open a family.
  await page("Emulation.setDeviceMetricsOverride", {width: 1280, height: 900, deviceScaleFactor: 1, mobile: false});
  await page("Page.navigate", {url: pageURL});
  await waitFor("!document.getElementById('results').hidden");
  await evaluate("document.querySelector('.cell-breakdown').focus()");
  await key("Enter");
  await new Promise(resolve => setTimeout(resolve, 200));
  report.afterLink = await evaluate("location.hash");
  check(report.afterLink.startsWith("#remaining-"), "Enter on a grid breakdown link did not navigate to its breakdown");
  let more = null;
  for (let step = 0; step < 200 && !more; step++) {
    await key("Tab");
    more = await evaluate("document.activeElement.matches('.cell-more > summary') ? document.activeElement.parentElement.id : null");
  }
  check(more, "Tab never reached a cell card's 'Show the families' summary");
  if (more) {
    await key("Enter");
    await new Promise(resolve => setTimeout(resolve, 200));
    check(await evaluate(`document.getElementById(${JSON.stringify(more)}).open`), "Enter did not open the focused cell card");
  }
  let reached = null;
  for (let step = 0; step < 400 && !reached; step++) {
    await key("Tab");
    reached = await evaluate("document.activeElement.matches('.family > summary') ? document.activeElement.parentElement.id : null");
  }
  check(reached, "Tab never reached a family summary");
  if (reached) {
    await key("Enter");
    // Lazily decoded data: images can take longer than a fixed delay on a loaded host; wait (bounded) for them.
    await waitFor(`(() => { const node = document.getElementById(${JSON.stringify(reached)});
      const images = Array.from(node.querySelectorAll("img.graph-drawing"));
      const pending = images.find(image => !(image.complete && image.naturalWidth > 0));
      if (pending) pending.scrollIntoView({block: "center"});  // new-headless Chromium never loads off-screen lazy images
      return node.open && images.length > 0 && !pending; })()`, 8000);
    const opened = await evaluate(`(() => { const node = document.getElementById(${JSON.stringify(reached)});
      const images = Array.from(node.querySelectorAll("img.graph-drawing"));
      return {open: node.open, images: images.length, figures: node.querySelectorAll(".graph-figure").length,
              graphRows: node.querySelectorAll(".graph-table tbody tr").length,
              decoded: images.filter(image => image.complete && image.naturalWidth > 0).length,
              captions: Array.from(node.querySelectorAll("figcaption"), caption => caption.textContent)}; })()`);
    report.keyboard = {family: reached, ...opened};
    check(opened.open, "Enter did not open the focused family");
    check(opened.figures >= 1 && opened.figures <= 3 && opened.decoded === opened.images, "family drawings did not decode");
    check(opened.graphRows > 0, "the opened family lists no graphs");
    check(opened.captions.every(text => text.includes("representative graph")), "drawing caption lacks the words 'representative graph'");
  }
  // Open every family: all drawings decode and the page still has no horizontal scroll.
  const start = Date.now();
  report.all = await evaluate(`(async () => {
    for (const node of document.querySelectorAll(".cell-more")) node.open = true;
    for (const button of document.querySelectorAll(".family-more")) button.click();
    for (const node of document.querySelectorAll(".family")) node.open = true;
    for (const button of document.querySelectorAll(".ingredient-toggle")) button.click();
    // Lazy drawings load as they approach the viewport: scroll through the section.
    const section = document.getElementById("remaining").getBoundingClientRect();
    for (let y = section.top + scrollY; y < section.bottom + scrollY; y += innerHeight / 2) {
      scrollTo(0, y);
      await new Promise(resolve => setTimeout(resolve, 60));
    }
    await new Promise(resolve => setTimeout(resolve, 800));
    const images = Array.from(document.querySelectorAll("img.graph-drawing, img.family-drawing"));
    const families = Array.from(document.querySelectorAll(".family"));
    const lists = families.filter(node => node.querySelector(".graph-table"));
    const listed = lists.reduce((sum, node) => sum + node.querySelectorAll(".graph-table tbody tr").length, 0);
    const counted = families.reduce((sum, node) => sum + Number(node.querySelector(".family-count .numeric").textContent.replace(/,/g, "")), 0);
    return {images: images.length, decoded: images.filter(image => image.complete && image.naturalWidth > 0).length,
            families: families.length, familiesWithList: lists.length, listed, counted,
            sizes: [...new Set(images.map(image => Math.round(image.getBoundingClientRect().width) + "x" + Math.round(image.getBoundingClientRect().height)))],
            overflow: document.documentElement.scrollWidth - window.innerWidth};
  })()`);
  report.all.milliseconds = Date.now() - start;
  check(report.all.decoded === report.all.images, `only ${report.all.decoded} of ${report.all.images} drawings decoded`);
  check(report.all.overflow <= 0, "horizontal scroll with every family open");
  check(report.all.familiesWithList === report.all.families && report.all.listed === report.all.counted,
    `per-graph lists: ${report.all.familiesWithList} of ${report.all.families} families, ${report.all.listed} of ${report.all.counted} graphs`);
  if (shots !== "-") {
    for (const width of [1280, 390]) {
      await page("Emulation.setDeviceMetricsOverride", {width, height: 900, deviceScaleFactor: 1, mobile: width < 500});
      await new Promise(resolve => setTimeout(resolve, 300));
      const box = await evaluate("(() => { const r = document.getElementById('remaining').getBoundingClientRect(); return {x: 0, y: r.top + scrollY, width: innerWidth, height: Math.min(r.height, 9000)}; })()");
      const shot = await page("Page.captureScreenshot", {format: "png", captureBeyondViewport: true, clip: {...box, scale: 1}});
      writeFileSync(`${shots}/remaining-open-${width}.png`, Buffer.from(shot.data, "base64"));
    }
  }
}

const external = requests.filter(url => !url.startsWith(origin) && !url.startsWith("data:"));
check(!external.length, `external requests: ${[...new Set(external)].join(", ")}`);
check(!errors.length, `console errors: ${errors.join(" | ")}`);
report.requests = [...new Set(requests.map(url => url.startsWith("data:") ? "data:" : url))].length;
console.log(JSON.stringify(report, null, 1));
await send("Target.closeTarget", {targetId});
browser.close();
if (failures.length) {
  console.error("FAILED:\n- " + failures.join("\n- "));
  process.exit(1);
}
console.log("render check passed");
