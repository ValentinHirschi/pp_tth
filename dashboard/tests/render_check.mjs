// Run the offline checks with Node. --browser-script emits a self-contained
// expression for an already loaded, isolated dashboard page. It does no I/O.
export async function checkPage() {
  const one = selector => document.querySelector(selector);
  const all = selector => [...document.querySelectorAll(selector)];
  const text = selector => one(selector).textContent.trim().replace(/\s+/g, " ");
  const click = selector => one(selector).click();
  const change = (selector, value) => {
    one(selector).value = value;
    one(selector).dispatchEvent(new Event("input", {bubbles: true}));
  };
  const assertions = [];
  // v117: page text without the parts added since 22 Dec 2026 or marked as overtaken, for the older date guards.
  const olderText = () => { const c = document.body.cloneNode(true); c.querySelectorAll("#quark-status, #status-link, .overtaken").forEach(e => e.remove()); return c.textContent; };
  const check = (condition, name) => {
    if (!condition) throw new Error(name + " at " + innerWidth + "px");
    assertions.push(name);
  };
  const fits = name => {
    const elems = all(".wrap, #theme, #theme label, .route, .step, .component, .sample-table, .matrix, .family-card, .gap, " +
      ".overview, .fresh, .fixed, .brief, .progress-jump, .progress, .progress-steps, .progress-facts, #progress-limits, #grouping-correction, #triangle-poles, #shifted-poles, #engineering-summary, #corrected-poles, #engineering-details, #progress-notes, #correction-link, #quark-status, #quark-groups, .quark-facts > div, #quark-details, #status-link, .overtaken, #failed-link, #corrected-link, #offline-check, #offline-link, #engineering-update, #engineering-update-details, #implementation-checks, #implementation-checks-details, #progress-answer, #error-propagation, #error-propagation-details, #partial-answer, #partial-execution, #partial-execution-details, #family-timing, #grouped-timing, #joined-timing, #engineering-timing, #reduction-example, #solver-example, #solver-followup, " +
      ".clocks, .point-table, #point-source, #filters, #bars, .coverage-link, #detail, .detail-part, .dialog-main");
    const overflow = elems.filter(e => e.offsetWidth && e.scrollWidth > e.clientWidth + 2);
    check(document.documentElement.scrollWidth <= innerWidth + 1 && !overflow.length,
      name + " width " + overflow.slice(0, 3).map(e => (e.id || e.className) + " " + e.scrollWidth + "/" + e.clientWidth).join(", "));
  };
  await document.fonts.ready;
  check(!one("#content").hidden && one("#asset-error").hidden && one("#load-error").hidden, "Loaded");
  const options = all('#theme input[type="radio"]');
  check(options.length === 3 && options.filter(r => r.checked).length === 1 &&
    options.every(r => r.labels[0].textContent.trim().toLowerCase() === r.value &&
      r.offsetWidth >= 44 && r.offsetHeight >= 44), "Theme controls");
  check(text("#held") === "77 / 87" && text("#fixed-count") === "530 / 530", "Distinct events");
  check(text("#quick-time") === "7.475 ms wall" && text("#quick-cpu") === "7.056 ms CPU" &&
    text("#quick-open") === "1,547 graphs open" && one(".brief a").hash === "#cost", "Summary");
  check(all("#gap-pair img").every(e => e.alt.includes("HEPKit")) && all("#gap-pair img").length === 2, "HEPKit");
  check(all(".gap img").every(img => {
    const style = getComputedStyle(img);
    return style.colorScheme.includes("light") && style.filter === "none";
  }), "HEPKit preserves dark ink on light surfaces");
  const stages = all("#route-rows .route:first-child .step-label");
  check(stages.map(label => label.textContent).join() === "LiveRed,Transport setup,Boundary data,New point" &&
    stages.every(label => getComputedStyle(label).display !== "none" && getComputedStyle(label).visibility === "visible"),
    "Setup stage labels available");
  for (const mode of ["reference", "published", "fresh"]) {
    click('[data-event="' + mode + '"]');
    check(all("#matrix-rows tr").length === 6 && all("#matrix-rows td").length === 18, mode + " cells");
    check(text("#matrix-rows tr:first-child td:last-child") ===
      {fresh: "Refused", reference: "Qualified", published: "Open"}[mode], mode + " total");
    check(all("#matrix-rows .central").length === 2 && text("#event-note").includes("no general enclosure guarantee"), mode + " hard caveat");
    fits(mode);
  }
  const tables = all("#point-times table");
  check(tables.length === 2 && tables.every((table, i) => {
    const values = [...table.querySelectorAll("tbody td")].map(e => e.textContent).join();
    return table.caption.textContent.startsWith(["500 GeV", "1 TeV"][i]) &&
      [...table.querySelectorAll("th[scope=col]")].map(e => e.textContent).join() === "Run,Wall (ms),CPU (ms)" &&
      [...table.querySelectorAll("th[scope=row]")].map(e => e.textContent).join() === "Both,q q̄,gg" &&
      table.getAttribute("aria-describedby").split(" ").every(id => document.getElementById(id)) &&
      values === ["7.475,7.056,5.558,5.145,6.104,5.680", "7.803,7.351,5.662,5.174,6.064,5.641"][i];
  }), "One-event timing tables");
  check(text("#timing-scope").includes("private harness") && text("#timing-scope").includes("11 fresh") &&
    text("#timing-stat").includes("single launch") && text("#point-ram").includes("unresolved") &&
    text("#timing-host").includes("warm executable cache"), "Measurement scope");
  check(one("#point-erratum a").href === one("#event-note a").href &&
    one("#point-erratum a").pathname.endsWith("/light_squared_double_virtual/HARD_ERROR_ERRATUM.md") &&
    text("#point-source").includes("90353ff3"), "Calculation and erratum");
  one("#warm-calls").open = true;
  one("#limits").open = true;
  one("#diagnostics").open = true;
  check(text("#diagnostics").includes("6.47 MiB") && text("#diagnostics").includes("No data"), "Measurement limits");
  check(text("#times").includes("376.831 µs") && text("#limits").includes("μ² = 1 GeV²"), "Scope");
  one("#joined-timing").open = true;
  one("#engineering-timing").open = true;
  one("#reduction-example").open = true;
  one("#solver-example").open = true;
  one("#solver-followup").open = true;
  one("#family-timing").open = true;
  one("#progress-notes").open = true;
  const jump = one("#progress-jump");
  check(jump.hash === "#progress" && jump.offsetHeight >= 44 && jump.getBoundingClientRect().top + scrollY + jump.offsetHeight <= 800 &&
    one("#progress-jump strong").textContent === one("#progress-steps strong").firstChild.textContent.trim() &&
    all(".progress-links a, .progress-steps a, #progress-notes summary").every(e => e.offsetHeight >= 44) &&
    all(".progress-missing .state").every(e => e.getClientRects().length === 1 && e.offsetHeight < 2 * parseFloat(getComputedStyle(e).lineHeight) + 10),
    "First-screen progress shortcut");
  check(text("#progress-time") === "Engineering evidence · 20 Dec 2026, 06:35 UTC" &&
    text("#progress-jump").includes("20 Dec 2026, 06:35 UTC") && text("#progress-jump").includes("Diagnostic only") &&
    ["unreleased core", "stored pentabubble values", "no values shown"].every(v => text("#progress-jump").includes(v)) &&
    text("#progress-jump").includes("The same 81 of 87 quark graphs returned together at each of two known events") &&
    jump.getAttribute("aria-label").includes("The same 81 of 87 quark graphs returned together at each of two known events") &&
    jump.getAttribute("aria-label").includes("Diagnostic only, on an unreleased core version") &&
    text("#progress").includes("Five suppliers at B and A · 19 Dec 2026, 22:31 and 22:33 UTC") &&
    text("#progress").includes("Independent repeat · 20 Dec 2026, 06:27 to 06:32 UTC") &&
    all("#progress-limits li").length === 6 && all("#progress-limits li").every(e => e.offsetHeight > 0) &&
    ["Not a completion, not a total and not a validation", "unreleased working version of the core",
      "evaluates nothing when called", "this page shows none of them", "checked against their recorded checksums",
      "No outside observer witnessed", "Claude Opus 5.5 reviewed this independently"].every(v => text("#progress-limits").includes(v)) &&
    one("#progress-steps").compareDocumentPosition(one("#progress-limits")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#progress").includes("Joined run at A · 19 Dec 2026, 02:33 to 02:35 UTC") &&
    text("#progress").includes("Joined run at B · 19 Dec 2026") && text("#progress-notes").includes("2,915 bytes") &&
    text("#progress-notes").includes("passed 38 of 38 checks") && text("#progress-notes").includes("passed 17 of 17 checks") &&
    !/\b154\b|\b162\b/.test(text("#progress") + " " + text("#progress-jump") + " " + text("#joined-timing")) &&
    !text("#progress").includes("02:39") && !text("#progress").includes("05:12") &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87" &&
    one("#progress").compareDocumentPosition(one("#results")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#progress").offsetHeight > 0 && one(".nest-gap").offsetWidth > 0 &&
    one(".nest-added").offsetWidth < one(".nest-first").offsetWidth && one(".nest-gap").offsetWidth < one(".nest-added").offsetWidth &&
    one(".nest-penta").offsetWidth > 0 && one(".nest-penta").offsetWidth < one(".nest-gap").offsetWidth,
    "Engineering progress");
  // The triangle pole check is separate, dated and conditional. It never advances the joined count of 81.
  check(one("#triangle-poles").offsetHeight > 0 && text("#triangle-poles-title") === "Triangle pole check · 20 Dec 2026, 11:38 UTC" &&
    text("#triangle-poles").includes("All 16 comparisons agreed within the combined error allowance.") &&
    text("#triangle-poles").includes("The joined diagnostic stays at 81 of 87, and no triangle graph has returned in a joined run.") &&
    text("#triangle-poles").includes("the check is not blind and is no independent validation of the stored inputs") &&
    all("#triangle-poles-conditions li").length === 7 && all("#triangle-poles-conditions li").every(e => e.offsetHeight > 0) &&
    one("#progress-limits").compareDocumentPosition(one("#triangle-poles")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#triangle-poles").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#progress-time") === "Engineering evidence · 20 Dec 2026, 06:35 UTC" && !text("#progress-jump").includes("Triangle") &&
    !text("#progress").includes("Neither has run yet"),
    "Triangle pole check");
  // The grouping correction sits next to the counts and is linked from the top. The failed changed-energy test is
  // as prominent as the A and B check. The engineering summary keeps its scopes. No count changes.
  const link = one("#correction-link");
  check(link.hash === "#grouping-correction" && link.offsetHeight >= 44 &&
    link.getBoundingClientRect().top + scrollY + link.offsetHeight <= 860 &&
    text("#progress-jump").includes("Correction · 19 of the 81 integrated graph by graph · pole test at a changed energy failed · count unchanged") &&
    jump.getAttribute("aria-label").includes("A pole test at a changed collision energy failed on 20 Dec 2026, 13:11 UTC.") &&
    jump.getAttribute("aria-label").includes("The count stays at 81.") &&
    one("#progress-steps").compareDocumentPosition(one("#grouping-correction")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#grouping-correction").compareDocumentPosition(one("#progress-limits")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#triangle-poles").compareDocumentPosition(one("#shifted-poles")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#shifted-poles").compareDocumentPosition(one("#engineering-summary")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#engineering-summary").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    ["#grouping-correction", "#shifted-poles", "#engineering-summary"].every(s => one(s).offsetHeight > 0) &&
    one("#shifted-poles").offsetWidth === one("#triangle-poles").offsetWidth &&
    text("#shifted-poles-title") === "Pole test at a changed energy · 20 Dec 2026, 13:11 UTC Failed" &&
    text("#shifted-poles").includes("All three sensitive comparisons failed, even at three times the combined error estimate.") &&
    all("#shifted-poles-review li").every(e => e.offsetHeight > 0) &&
    text("#grouping-correction").includes("19 of the 81 were integrated separately") &&
    text("#engineering-summary").includes("178.69 s elapsed on one core") &&
    text("#family-timing").includes("7,764 s wall and 171,160 CPU-s, including") &&
    text("#family-timing").includes("Its record names 24 threads, and up to 28 threads were observed in the process during that run.") &&
    text("#engineering-summary").includes("Signed one-loop Born projection at the changed energy, ε⁻² to ε⁰.") &&
    !document.body.textContent.includes("Finite one-loop input") &&
    text("#engineering-summary").includes("The one-loop square is a separate contribution, and these 18 comparisons do not test it.") &&
    !text("#engineering-summary").includes("One-loop square at the changed energy") &&
    text("#triangle-poles").includes("That prediction used inputs that include the 19 graphs integrated graph by graph") &&
    all("#shifted-poles-review li").length === 5 &&
    one("#failed-link").hash === "#shifted-poles" && one("#failed-link").offsetHeight >= 44 &&
    one("#failed-link").getBoundingClientRect().left >= 0 &&
    one("#correction-link").compareDocumentPosition(one("#failed-link")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#correction-link").startsWith("Correction to how the 81 were computed") &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Grouping correction and failed test");
  // v99: the separate corrected pole test follows the failure as its own conditional section, linked from the top. The
  // failure keeps its full text and the grouped review details sit with the timing disclosures.
  one("#engineering-details").open = true;
  one("#grouped-timing").open = true;
  const corrected = one("#corrected-link");
  check(corrected.hash === "#corrected-poles" && corrected.offsetHeight >= 44 && corrected.getBoundingClientRect().left >= 0 &&
    one("#failed-link").compareDocumentPosition(corrected) === Node.DOCUMENT_POSITION_FOLLOWING &&
    corrected.compareDocumentPosition(one("#fresh-title")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#corrected-link") === "Separate corrected pole test · conditional · 20 Dec 2026 ↓" &&
    one("#shifted-poles").compareDocumentPosition(one("#corrected-poles")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#corrected-poles").compareDocumentPosition(one("#engineering-summary")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#corrected-poles").offsetHeight > 0 && one("#corrected-poles").offsetWidth === one("#shifted-poles").offsetWidth &&
    text("#corrected-poles-title") === "Separate corrected pole test · 20 Dec 2026, 14:27 UTC Conditional" &&
    text("#corrected-poles").includes("All eight signed parts agreed within one combined allowance, and so also within three.") &&
    text("#corrected-poles").includes("leaves the earlier failure on record") &&
    all("#corrected-poles-facts li").length === 4 && all("#corrected-poles-conditions li").length === 5 &&
    all("#corrected-poles li").every(e => e.offsetHeight > 0) &&
    text("#shifted-poles-title") === "Pole test at a changed energy · 20 Dec 2026, 13:11 UTC Failed" &&
    all("#shifted-poles-review li").length === 5 && text("#shifted-poles").includes("After the test · to 20 Dec 2026, 14:16 UTC") &&
    text("#engineering-summary-title") === "Engineering summary · to 20 Dec 2026, 16:34 UTC" &&
    text("#engineering-summary").includes("An independent review completed on 20 Dec 2026, 16:32 UTC, and the error question stays open.") &&
    !text("#engineering-summary").includes("Independent checks are pending.") &&
    one("#engineering-details").offsetHeight > 0 && one("#grouped-timing").offsetHeight > 0 &&
    text("#grouped-timing").includes("74.53 s wall") && text("#grouped-timing").includes("2.61 default reported uncertainties") &&
    one("#family-timing").compareDocumentPosition(one("#grouped-timing")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    jump.getAttribute("aria-label").includes("A separate corrected pole test at the same energy passed conditionally on 20 Dec 2026, 14:27 UTC.") &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Separate corrected pole test");
  // v100: the grouped offline check follows the corrected test as its own diagnostic section, linked from the top, and
  // the engineering update with the limits of real execution follows the summary. The 81 and the failure are unchanged.
  one("#engineering-update-details").open = true;
  const offline = one("#offline-link");
  check(offline.hash === "#offline-check" && offline.offsetHeight >= 44 && offline.getBoundingClientRect().left >= 0 &&
    corrected.compareDocumentPosition(offline) === Node.DOCUMENT_POSITION_FOLLOWING &&
    offline.compareDocumentPosition(one("#fresh-title")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#offline-link") === "Grouped offline check · stored records only · 20 Dec 2026 ↓" &&
    one("#corrected-poles").compareDocumentPosition(one("#offline-check")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#offline-check").compareDocumentPosition(one("#engineering-summary")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#engineering-summary").compareDocumentPosition(one("#engineering-update")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#engineering-update").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#offline-check").offsetWidth === one("#corrected-poles").offsetWidth &&
    text("#offline-check-title") === "Grouped offline check at the changed energy · 20 Dec 2026, 17:07 UTC Diagnostic" &&
    text("#offline-check").includes("This is no fresh run of 87 graphs and no increase over the earlier diagnostic coverage.") &&
    all("#offline-check-facts li").length === 5 && all("#offline-check-conditions li").length === 5 &&
    all("#offline-check li, #engineering-update li").every(e => e.offsetHeight > 0) &&
    text("#engineering-update-title") === "Engineering update · to 20 Dec 2026, 17:23 UTC" &&
    text("#engineering-update").includes("All 1,632 signed comparisons met their stated allowance.") &&
    one("#engineering-update-details").offsetHeight > 0 &&
    jump.getAttribute("aria-label").includes("It is no new run and gives no new count. The count stays at 81.") &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Grouped offline check and engineering update");
  // v101: the implementation checks follow the engineering update with three labelled triangle comparisons. The offline
  // check reaches them through one short internal link, no fifth top link is added and the 81 is unchanged.
  one("#implementation-checks-details").open = true;
  check(one("#engineering-update").compareDocumentPosition(one("#implementation-checks")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#implementation-checks").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#implementation-checks").offsetWidth === one("#engineering-update").offsetWidth &&
    text("#implementation-checks-title") === "Implementation checks · to 20 Dec 2026, 18:54 UTC" &&
    all("#triangle-comparisons li").length === 3 && all("#triangle-comparisons-facts li").length === 4 &&
    all("#implementation-state li").length === 7 && all("#implementation-next li").length === 4 &&
    all("#implementation-checks li").every(e => e.offsetHeight > 0) &&
    one("#implementation-checks-details").offsetHeight > 0 &&
    one("#offline-check-later a").hash === "#triangle-comparisons-title" && one("#offline-check-later").offsetHeight > 0 &&
    all(".correction-link").length === 4 &&
    text("#triangle-comparisons").includes("Direct precision check · failed.") &&
    text("#triangle-comparisons-facts").includes("The failed test of 13:11 UTC stands.") &&
    text("#implementation-state").includes("Real use of the combined caller stays on hold.") &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Implementation checks");
  // v102: the error propagation and run decision follow the implementation checks. A short answer in the upper progress
  // area links to it without a new jump link. The direct precision failure is marked at the offline check and the stamp.
  one("#error-propagation-details").open = true;
  check(one("#implementation-checks").compareDocumentPosition(one("#error-propagation")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#error-propagation").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#error-propagation").offsetWidth === one("#implementation-checks").offsetWidth &&
    one("#progress-answer").offsetHeight > 0 && one("#progress-answer a").hash === "#error-propagation-title" &&
    one("#progress-answer").compareDocumentPosition(one("#progress-figure")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    text("#error-propagation-title") === "Error propagation and run decision · to 20 Dec 2026, 20:14 UTC" &&
    all("#run-decision li").length === 4 && all("#box-propagation li").length === 3 && all("#lower-limits li").length === 4 &&
    all("#triangle-limits li").length === 5 && all("#follow-ups li").length === 3 &&
    all("#error-propagation li").every(e => e.offsetHeight > 0) && one("#error-propagation-details").offsetHeight > 0 &&
    text("#offline-check-later").startsWith("Direct check · failed.") &&
    text("#progress").includes("Implementation checks · to 20 Dec 2026, 18:54 UTC · direct check failed") &&
    text("#box-propagation").includes("about 0.50 times") && text("#triangle-limits").includes("nineteen further zeros") &&
    all(".correction-link").length === 4 &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Error propagation and run decision");
  // v111: content of the closed fold is skipped by rendering, so its offsetHeight and rectangles are stale layout, not what a reader
  // sees. While the fold is closed, each earlier answer must be invisible to checkVisibility and must not take a hit at its reported
  // centre. Its placement above the date stamps is measured after the fold opens.
  const closedInFold = selector => {
    const e = one(selector), r = e.getBoundingClientRect();
    const x = r.left + r.width / 2, y = r.top + Math.min(r.height, 20) / 2;
    const hit = x >= 0 && y >= 0 && x < innerWidth && y < innerHeight ? document.elementFromPoint(x, y) : null;
    return !one("#earlier-fold").open && e.closest("#earlier-fold") === one("#earlier-fold") && !e.checkVisibility() && !(hit && e.contains(hit));
  };
  // v103: the partial run on known inputs follows the run decision. Its short answer stands above the date stamps and
  // links to it without a new jump link. Counts read and accepted, elapsed times and limits stay in the section.
  one("#partial-execution-details").open = true;
  check(one("#error-propagation").compareDocumentPosition(one("#partial-execution")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#partial-execution").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#partial-answer").compareDocumentPosition(one(".progress-dates")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    closedInFold("#partial-answer") &&
    one("#partial-execution").offsetWidth === one("#error-propagation").offsetWidth &&
    all("#partial-answer a").length === 1 &&
    one("#partial-answer a").hash === "#partial-execution-title" &&
    text("#partial-execution-title") === "Partial run on known inputs · to 20 Dec 2026, 21:44 UTC" &&
    all("#partial-intake li").length === 7 && all("#partial-times li").length === 4 && all("#partial-speed li").length === 5 &&
    all("#partial-execution li").every(e => e.offsetHeight > 0) && one("#partial-execution-details").offsetHeight > 0 &&
    all("#partial-execution-details p").length === 11 &&
    ["partial-intake", "partial-times", "partial-speed"].every(k => one("#" + k).getAttribute("aria-labelledby") === k + "-title") &&
    text("#partial-execution").includes("has no measured time") && !/imaginary/i.test(text("#partial-execution")) &&
    text("#partial-intake").includes("This is no new checked count of 83.") && all(".correction-link").length === 4 &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Partial run on known inputs");
  // v104: the solver update follows the partial run with the same width. Its short answer stands above the date stamps and
  // links to it without a new jump link. The table and four named lists are visible.
  check(one("#partial-execution").compareDocumentPosition(one("#solver-update")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#solver-update").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    closedInFold("#solver-answer") &&
    one("#solver-update").offsetWidth === one("#partial-execution").offsetWidth &&
    all("#solver-answer a").length === 1 &&
    one("#solver-answer a").hash === "#solver-update-title" &&
    text("#solver-update-title") === "Solver update and corrections · to 21 Dec 2026, 00:40 UTC" &&
    all("#solver-speed li").length === 2 && all("#solver-limits li").length === 6 && all("#solver-corrections li").length === 3 &&
    all("#solver-triangles li").length === 5 && all("#solver-update li").every(e => e.offsetHeight > 0) &&
    one("#solver-table").offsetHeight > 0 && one("#solver-table").scrollWidth <= one("#solver-update").clientWidth &&
    all("#solver-table tbody tr").length === 2 &&
    ["solver-speed", "solver-limits", "solver-corrections", "solver-triangles"].every(k => one("#" + k).getAttribute("aria-labelledby") === k + "-title") &&
    text("#solver-update").includes("There is no measured gain for the complete calculation") &&
    text("#solver-corrections").includes("So 9 of 18 components agree at one times the uncertainty and all 18 at three times.") &&
    all(".correction-link").length === 4 &&
    all("#progress-steps strong").map(e => e.textContent.trim()).join() === "81 / 87,77 of the 81,4 of the 81,6 / 87",
    "Solver update and corrections");
  // v105: the direct timing follows the solver update with the same width. Its short answer stands above the date stamps
  // with one internal link, the table fits its section and the corrected cause of the 5 of 8 stands in place.
  check(one("#solver-update").compareDocumentPosition(one("#timing-update")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#timing-update").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    closedInFold("#timing-answer") &&
    one("#timing-update").offsetWidth === one("#solver-update").offsetWidth &&
    all("#timing-answer a").length === 1 &&
    one("#timing-answer a").hash === "#timing-update-title" &&
    text("#timing-update-title") === "Direct timing and precision correction · to 21 Dec 2026, 01:58 UTC" &&
    all("#timing-limits li").length === 4 && all("#timing-precision li").length === 4 &&
    all("#timing-update li").every(e => e.offsetHeight > 0) && one("#timing-table").offsetHeight > 0 &&
    one("#timing-table").scrollWidth <= one("#timing-update").clientWidth && all("#timing-table tbody tr").length === 3 &&
    !/5 of 8[^.]*\bwid/i.test(text("#solver-triangles")) && text("#timing-precision").includes("brought it to 5 of 8"),
    "Direct timing and precision correction");
  // v109: the qualified count itself links to the limits of the 81, which are open and readable with their label after the jump.
  const limitsLink = one('#sources-answer a[href="#progress-limits"]');
  check(limitsLink && limitsLink.offsetHeight > 0 && limitsLink.getBoundingClientRect().height >= 40 &&
    JSON.stringify(limitsLink.textContent.replace(/\s+/g, " ").match(/\bdiagnostic 81 of 87 at [AB]\b/gi)) ===
      JSON.stringify(["Diagnostic 81 of 87 at A", "diagnostic 81 of 87 at B"]) &&
    !one("#progress-limits").closest("details") && one("#progress-limits").offsetHeight > 0 &&
    all("#progress-limits li").length === 6 && all("#progress-limits li").every(e => e.offsetHeight > 0),
    "Limits link at the diagnostic count");
  limitsLink.click();
  const limitsTop = one("#progress-limits").getBoundingClientRect().top;
  const limitsLabel = one("#progress-limits").closest("div").querySelector("dt").getBoundingClientRect();
  check(location.hash === "#progress-limits" && limitsTop >= 0 && limitsTop < innerHeight && limitsLabel.top >= 0 &&
    limitsLabel.bottom <= innerHeight, "Limits reached with their label");
  history.replaceState(null, "", location.pathname + location.search);
  window.scrollTo(0, 0);
  // v108: the current answer names the diagnostic 81 of 87 at each of the two inputs outside every fold, visible without interaction.
  check(one("#sources-answer").offsetHeight > 0 && !one("#sources-answer").closest("details") &&
    (text("#sources-answer").match(/\bdiagnostic 81 of 87 at [AB]\b/gi) || []).length === 2 &&
    one("#sources-answer").scrollWidth <= one("#sources-answer").clientWidth,
    "Visible diagnostic count in the current answer");
  // v107: the eleven-graph answer stands first with one easy-to-tap internal link, the four earlier answers sit in one
  // closed fold above the date stamps, and the source checks follow the independent checks with the same width.
  check(!one("#earlier-fold").open && one("#sources-answer").offsetHeight > 0 && all("#sources-answer a").length === 2 &&
    all('#sources-answer a[href="#sources-update-title"]').length === 1 &&
    one('#sources-answer a[href="#sources-update-title"]').getBoundingClientRect().height >= 40 &&
    one("#earlier-fold > summary").offsetHeight >= 44 && closedInFold("#checks-answer") &&
    one("#sources-answer").getBoundingClientRect().bottom <= one("#earlier-fold").getBoundingClientRect().top &&
    one("#earlier-fold").getBoundingClientRect().bottom <= one(".progress-dates").getBoundingClientRect().top &&
    one("#checks-update").compareDocumentPosition(one("#sources-update")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#sources-update").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#sources-update").offsetWidth === one("#checks-update").offsetWidth &&
    text("#sources-update-title") === "Eleven-graph discrepancy and source checks · to 21 Dec 2026, 06:09 UTC" &&
    all("#sources-eleven li").length === 5 && all("#sources-solver li").length === 5 && all("#sources-signs li").length === 3 &&
    all("#sources-bound li").length === 3 && all("#sources-update li").every(e => e.offsetHeight > 0) &&
    all('#sources-update a[href="#progress-limits"], #sources-update a[href="#solver-corrections"]').length === 2 &&
    one("#sources-update").scrollWidth <= one("#sources-update").clientWidth,
    "Eleven-graph discrepancy and source checks");
  // v116: the note on shared quark integrals stands between the closed fold of the earlier answers and the 03:46 UTC precision note.
  // The guards of v112, v114 and v115 asked for the fold directly before that note. Each now asks for exactly this chain, read in
  // both directions. The v115 guard also counted this day on the whole page. It now counts the stamp of the new note apart from its own.
  // Every other condition of those guards is unchanged.
  const foldNotePrecision = () => {
    const f = one("#earlier-fold"), n = one("#engineering-integrals"), p = one("#engineering-precision");
    return !!f && !!n && !!p && !f.open && f.nextElementSibling === n && n.nextElementSibling === p && p.previousElementSibling === n &&
      n.previousElementSibling === f;
  };
  // v112: the dated engineering progress to 21 Dec 2026, 16:50 UTC follows the closed fold of the earlier answers in normal flow,
  // above the date stamps and outside every fold. Its scope, six labelled items with their limits and the attribution by model
  // name are readable without interaction. The lead with both links stays first and directly above the fold summary. Whole-pixel
  // lines give the section a whole-pixel height, so every anchor below keeps its v111 sub-pixel offset and jump position.
  const eng = one("#engineering-progress");
  const engText = eng ? eng.textContent.replace(/\s+/g, " ").trim() : "";
  const engStyle = eng ? getComputedStyle(eng) : null;
  check(!!eng && !one("#earlier-fold").open && !eng.closest("details") && eng.checkVisibility() && eng.offsetHeight > 0 &&
    eng.parentElement === one("#progress") && all("#engineering-interfaces").length === 1 &&
    foldNotePrecision() && one("#engineering-precision").nextElementSibling === one("#engineering-interfaces") &&
    one("#engineering-interfaces").previousElementSibling === one("#engineering-precision") && one("#engineering-interfaces").parentElement === one("#progress") &&
    one("#engineering-interfaces").nextElementSibling === eng && eng.previousElementSibling === one("#engineering-interfaces") &&
    eng.nextElementSibling === one(".progress-dates") && one("#sources-answer").nextElementSibling === one("#earlier-fold") &&
    ["static", "relative"].includes(engStyle.position) && engStyle.float === "none" && engStyle.display === "block" &&
    one("#sources-answer").getBoundingClientRect().bottom <= one("#earlier-fold").getBoundingClientRect().top &&
    one("#earlier-fold").getBoundingClientRect().bottom <= eng.getBoundingClientRect().top &&
    eng.getBoundingClientRect().bottom <= one(".progress-dates").getBoundingClientRect().top &&
    text("#engineering-progress-title") === "Engineering progress · to 21 Dec 2026, 16:50 UTC" &&
    one("#engineering-progress-title time").dateTime === "2026-12-21T16:50Z" &&
    all("#engineering-progress .pole-scope").map(e => e.textContent.replace(/\s+/g, " ").trim()).join("|") ===
      "Unpublished tests on invented inputs · independent checks still needed · no graph credit · no values shown|" +
      "Implementation and routine reviews after the 06:09 UTC reference cut by Claude Opus 5.5 · independent assessment of the " +
      "external spin prescription and coordination by GPT 6.3 Astra · a model name does not establish correctness" &&
    all("#engineering-progress-facts li").length === 6 &&
    all("#engineering-progress-facts li b").map(e => e.textContent).join("|") ===
      "What ran.|Two one-loop pilots.|Why the positive order matters.|Risks.|Runtime.|What remains." &&
    all("#engineering-progress-facts li, #engineering-progress .pole-scope").every(e => e.checkVisibility() && e.offsetHeight > 0 &&
      e.scrollWidth <= e.clientWidth + 1) &&
    ["No overall physical normalization follows.", "still need independent review.",
      "so the two routes are no independent confirmation of each other.", "Two analytic signs were changed after the first ninjars run.",
      "TIRust refused its integration-by-parts route and kept unmet predictions.", "No amplitude value is shown.",
      "Neither pilot supplies that order, so neither provides the finite two-loop answer.",
      "How often real inputs come that close is unknown, and an amended tolerance was disputed.",
      "The row relation it tests is built into the implementation, and the test did not run the full lower-order calculation.",
      "That fault is still open.", "says nothing about the time of the amplitude.",
      "There is still no checked end-to-end single-core time or peak memory for a changed physical input at the requested precision.",
      "Independent reviews of the new parts are still needed.", "The diagnostic count and all earlier results, dates and limits are unchanged."]
      .every(v => engText.split(v).length === 2) &&
    !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private)\b/i.test(engText) &&
    !/\b(?:81|87|77|44)\b|\d\s*%|\b(?:cq|aa|hh|jj|pp)\d+\b/i.test(engText) && !eng.querySelector("a, img, svg, figure, details") &&
    eng.offsetWidth === one("#sources-update").offsetWidth && eng.scrollWidth <= eng.clientWidth &&
    engStyle.lineHeight === "22px" && Number.isInteger(eng.getBoundingClientRect().height) && engStyle.marginTop === "16px",
    "Engineering progress follows the closed fold");
  // v110: every wrapped text line of both lead links takes its own taps. After each line is scrolled into view and layout has
  // settled, 7 x 5 interior points of its text Range rectangle must hit the intended anchor through document.elementFromPoint.
  const settle = () => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(() => setTimeout(resolve, 50))));
  const textLines = link => {
    const rects = [];
    const walker = document.createTreeWalker(link, NodeFilter.SHOW_TEXT);
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      const range = document.createRange();
      range.selectNodeContents(node);
      rects.push(...[...range.getClientRects()].filter(r => r.width >= 1 && r.height >= 1));
    }
    const lines = [];
    for (const r of rects) {
      const line = lines.find(l => Math.abs(l.top - r.top) < 2 && Math.abs(l.bottom - r.bottom) < 2);
      if (line) {
        line.left = Math.min(line.left, r.left);
        line.right = Math.max(line.right, r.right);
      } else lines.push({top: r.top, bottom: r.bottom, left: r.left, right: r.right});
    }
    return lines.sort((a, b) => a.top - b.top || a.left - b.left);
  };
  const leadLinks = ["#progress-limits", "#sources-update-title"].map(href => one('#sources-answer a[href="' + href + '"]'));
  const taps = [];
  for (const link of leadLinks) {
    const count = textLines(link).length;
    const tap = {href: link.getAttribute("href"), lines: count, points: 0, own: 0, other: []};
    for (let i = 0; i < count; i++) {
      const before = textLines(link)[i];
      window.scrollBy(0, (before.top + before.bottom) / 2 - innerHeight / 2);
      await settle();
      const line = textLines(link)[i];
      for (let j = 0; j < 5; j++) for (let i = 0; i < 7; i++) {
        const x = line.left + (line.right - line.left) * (i + 0.5) / 7, y = line.top + (line.bottom - line.top) * (j + 0.5) / 5;
        const hit = x > 0 && y > 0 && x < innerWidth && y < innerHeight ? document.elementFromPoint(x, y) : null;
        const anchor = hit && hit.closest("a");
        tap.points++;
        if (anchor === link) tap.own++;
        else tap.other.push(anchor ? anchor.getAttribute("href") : "none");
      }
    }
    taps.push(tap);
  }
  window.scrollTo(0, 0);
  await settle();
  check(all("#sources-answer a").length === 2 &&
    taps.every(t => t.lines >= 1 && t.points === 35 * t.lines && t.own === t.points),
    "Each lead link owns every tap on its text" + (taps.every(t => t.own === t.points && t.lines >= 1) ? "" :
      " " + taps.map(t => t.href + " " + t.own + "/" + t.points + " to " + [...new Set(t.other)].join(" ")).join("; ")));
  // v110: both lead links keep a 40 px tap height, take focus with an unclipped outline and reach their own section heading.
  const clipped = link => {
    const box = link.getBoundingClientRect();
    for (let e = link.parentElement; e && e !== document.documentElement; e = e.parentElement) {
      const style = getComputedStyle(e);
      if (style.overflowX === "visible" && style.overflowY === "visible") continue;
      const r = e.getBoundingClientRect();
      if (box.left - 5 < r.left || box.right + 5 > r.right || box.top - 5 < r.top || box.bottom + 5 > r.bottom) return true;
    }
    return false;
  };
  for (const [link, target, label] of [[leadLinks[0], "#progress-limits", "#progress-limits"], [leadLinks[1], "#sources-update-title", "#sources-update-title"]]) {
    link.scrollIntoView({block: "center"});
    await settle();
    link.focus();
    const focused = document.activeElement === link && link.getBoundingClientRect().height >= 40 && !clipped(link);
    link.blur();
    link.click();
    await settle();
    const top = one(target).getBoundingClientRect();
    const head = target === "#progress-limits" ? one(target).closest("div").querySelector("dt").getBoundingClientRect() : top;
    check(focused && location.hash === target && top.top >= 0 && top.top < innerHeight && head.top >= 0 && head.bottom <= innerHeight &&
      head.height > 0, "Lead link to " + label + " focuses and reaches its heading");
    history.replaceState(null, "", location.pathname + location.search);
    window.scrollTo(0, 0);
    await settle();
  }
  fits("Lead links");
  // v111: the whole fold summary takes its own taps. In v110 the lower padding of the eleven-graph link reached about 9 px into
  // the top of the summary and took taps there. With the summary scrolled into view and layout settled, a 22 x 11 grid of cell
  // centres, points 1 px inside each of its four edges and a dense 1 px grid over its upper 11 px wherever a fragment of either
  // lead link shares its horizontal range must all hit the summary and no link. Both links end above the summary. A tap at the
  // measured hit 1 px below the summary top opens the fold and a repeat closes it, and so do two taps on the summary text.
  const fold = one("#earlier-fold"), summary = one("#earlier-fold > summary");
  const hash0 = location.hash;
  summary.scrollIntoView({block: "center"});
  await settle();
  const sBox = summary.getBoundingClientRect();
  const foldGuard = {summary_total: 0, summary_wrong: 0, dense_total: 0, dense_wrong: 0, edge_opens: 0, edge_closes: 0, text_toggle: 0, routed: {}};
  const summaryProbe = (x, y, kind) => {
    const hit = x >= 0 && y >= 0 && x < innerWidth && y < innerHeight ? document.elementFromPoint(x, y) : null;
    foldGuard[kind + "_total"]++;
    if (!hit || hit.closest("summary") !== summary || hit.closest("a")) {
      foldGuard[kind + "_wrong"]++;
      const a = hit && hit.closest("a"), key = a ? a.getAttribute("href") : hit ? hit.tagName.toLowerCase() : "none";
      foldGuard.routed[key] = (foldGuard.routed[key] || 0) + 1;
    }
  };
  for (let j = 0; j < 11; j++) for (let i = 0; i < 22; i++)
    summaryProbe(sBox.left + sBox.width * (i + 0.5) / 22, sBox.top + sBox.height * (j + 0.5) / 11, "summary");
  for (let i = 0; i < 22; i++) {
    summaryProbe(sBox.left + sBox.width * (i + 0.5) / 22, sBox.top + 1, "summary");
    summaryProbe(sBox.left + sBox.width * (i + 0.5) / 22, sBox.bottom - 1, "summary");
  }
  for (let j = 0; j < 11; j++) {
    summaryProbe(sBox.left + 1, sBox.top + sBox.height * (j + 0.5) / 11, "summary");
    summaryProbe(sBox.right - 1, sBox.top + sBox.height * (j + 0.5) / 11, "summary");
  }
  const shared = [];
  for (const link of leadLinks) for (const r of link.getClientRects()) {
    const lo = Math.max(r.left, sBox.left), hi = Math.min(r.right, sBox.right);
    if (hi > lo) shared.push([lo, hi]);
  }
  for (const [lo, hi] of shared) for (let x = Math.floor(lo) + 0.5; x < hi; x++) for (let k = 1; k <= 11; k++) summaryProbe(x, sBox.top + k, "dense");
  const linksEndAbove = leadLinks.every(link => [...link.getClientRects()].every(r =>
    r.bottom <= sBox.top || r.top >= sBox.bottom || r.right <= sBox.left || r.left >= sBox.right));
  const fragments = [...leadLinks[1].getClientRects()], below = fragments[fragments.length - 1];
  const edgeX = (Math.max(below.left, sBox.left) + Math.min(below.right, sBox.right)) / 2, edgeY = sBox.top + 1;
  const tap = (x, y) => {
    const hit = x >= 0 && y >= 0 && x < innerWidth && y < innerHeight ? document.elementFromPoint(x, y) : null;
    if (!hit) return;
    for (const type of ["pointerdown", "mousedown", "pointerup", "mouseup", "click"])
      hit.dispatchEvent(new (type.startsWith("pointer") ? PointerEvent : MouseEvent)(type, {bubbles: true, cancelable: true, composed: true,
        clientX: x, clientY: y, view: window, button: 0, buttons: type.endsWith("down") ? 1 : 0}));
  };
  tap(edgeX, edgeY);
  await settle();
  if (fold.open && location.hash === hash0) {
    foldGuard.edge_opens++;
    tap(edgeX, edgeY);
    await settle();
    if (!fold.open && location.hash === hash0) foldGuard.edge_closes++;
  }
  summary.scrollIntoView({block: "center"});
  await settle();
  const label = textLines(summary)[0];
  const textX = (label.left + label.right) / 2, textY = (label.top + label.bottom) / 2;
  tap(textX, textY);
  await settle();
  const openedByText = fold.open;
  tap(textX, textY);
  await settle();
  if (openedByText && !fold.open && location.hash === hash0) foldGuard.text_toggle++;
  window.scrollTo(0, 0);
  await settle();
  check(foldGuard.summary_total === 308 && foldGuard.summary_wrong === 0 && foldGuard.dense_total >= 11 && foldGuard.dense_wrong === 0 &&
    linksEndAbove && foldGuard.edge_opens === 1 && foldGuard.edge_closes === 1 && foldGuard.text_toggle === 1 &&
    !fold.open && location.hash === hash0 && sBox.height >= 44,
    "Fold summary takes every tap below the lead links" + (foldGuard.summary_wrong || foldGuard.dense_wrong || !linksEndAbove ?
      " " + foldGuard.summary_wrong + "/" + foldGuard.summary_total + " and " + foldGuard.dense_wrong + "/" + foldGuard.dense_total +
      " to " + Object.keys(foldGuard.routed).join(" ") : ""));
  one("#earlier-fold").open = true;
  // v111: opened, the three earlier answers in the fold are visible and stand inside it above the date stamps.
  check(["#partial-answer", "#solver-answer", "#timing-answer"].every(s => one(s).checkVisibility() && one(s).offsetHeight > 0 &&
      one("#earlier-fold").getBoundingClientRect().top < one(s).getBoundingClientRect().top &&
      one(s).getBoundingClientRect().top < one(".progress-dates").getBoundingClientRect().top),
    "Earlier answers placed in the open fold");
  // v106: the current answer stands first with one internal link, the earlier answers follow as a group above the date
  // stamps, and the independent checks follow the direct timing with the same width. Since v107 they sit in the opened fold.
  check(one("#checks-answer").compareDocumentPosition(one("#earlier-answers")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#checks-answer").getBoundingClientRect().top < one("#partial-answer").getBoundingClientRect().top &&
    one("#earlier-answers").getBoundingClientRect().bottom <= one(".progress-dates").getBoundingClientRect().top &&
    one("#checks-answer").offsetHeight > 0 && all("#checks-answer a").length === 1 &&
    one("#checks-answer a").hash === "#checks-update-title" &&
    one("#timing-update").compareDocumentPosition(one("#checks-update")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#checks-update").compareDocumentPosition(one("#progress-notes")) === Node.DOCUMENT_POSITION_FOLLOWING &&
    one("#checks-update").offsetWidth === one("#timing-update").offsetWidth &&
    text("#checks-update-title") === "Independent checks and matched pentabubble cost · to 21 Dec 2026, 03:25 UTC" &&
    all("#checks-solver li").length === 4 && all("#checks-cost li").length === 3 && all("#checks-triangle li").length === 8 &&
    all("#checks-update li").every(e => e.offsetHeight > 0) &&
    one("#checks-update").scrollWidth <= one("#checks-update").clientWidth,
    "Independent checks and matched cost");
  check(text("#joined-timing").includes("146.9 s") && text("#joined-timing").includes("231,280 KiB") &&
    text("#joined-timing").includes("sampled, not a kernel peak") &&
    ["141.9 s", "235,808 KiB", "0.844 s", "95.438 s", "17.234 s", "28.374 s", "same public event with different code"]
      .every(value => text("#joined-timing").includes(value)) && !text("#joined-timing").includes("different event") &&
    ["153.3 s", "157.4 s", "144,844 KiB", "about 0.73 s", "about 109.99 s", "about 17.76 s", "about 28.84 s", "2.48 s", "2.53 s",
      "Values are approximate", "not included above"].every(value => text("#joined-timing").includes(value)) &&
    !/156\.5|99\.1|4\.468/.test(text("#joined-timing")) &&
    ["149.9 s", "151.9 s", "141.7 s", "143.0 s", "37,438 s", "74,783 s", "different scopes and are not added"]
      .every(value => text("#joined-timing").includes(value)) && !/291\.6|294\.9|112,221/.test(text("#joined-timing")) &&
    text("#solver-followup").includes("median of the 12 differences in peak memory within each block") &&
    text("#solver-followup").includes("1.18 s wall") && text("#solver-followup").includes("3,930"), "Joined run cost and follow-up");
  check(text("#engineering-timing").includes("1.947 s") && text("#engineering-timing").includes("15.00 MiB") &&
    text("#reduction-example").includes("657 right-hand sides") && text("#reduction-example").includes("3.615 s") &&
    text("#solver-example").includes("0.203 to 0.270 s") && text("#solver-example").includes("542,812 to 549,880 KiB"), "Engineering timing scope");
  fits("Measurements");
  one("#warm-calls").open = false;
  one("#earlier-fold").open = false;
  one("#limits").open = false;
  one("#diagnostics").open = false;
  one("#joined-timing").open = false;
  one("#solver-followup").open = false;
  one("#engineering-update-details").open = false;
  one("#implementation-checks-details").open = false;
  for (const mode of ["gg", "other", "square", "qqbar"]) {
    click('[data-route="' + mode + '"]');
    const first = all("#route-rows .route").length;
    check(first === (mode === "qqbar" ? 2 : 3), mode + " layout");
    if (["qqbar", "gg"].includes(mode)) {
      click("#more-routes");
      check(!one("#extra-routes").hidden && all(".route").length === 6, mode + " expansion");
      check(all(".route").every(r => r.querySelector(".picture-link img") && r.querySelectorAll(".step").length === 4),
        mode + " representative and four stages");
      const counts = all(".term-count").map(e => parseInt(e.textContent, 10));
      check(counts.join() === (mode === "qqbar" ? "6,4,44,14,11,8" : "38,80,16,12,142,155"), mode + " partition");
      if (mode === "qqbar") check(text("#extra-routes").includes("Not required"), "Bypassed stage");
      fits(mode + " expanded");
      click("#more-routes");
    } else check(one("#more-routes").hidden && text("#route-rows").includes("No matching"), mode + " scope");
    fits(mode + " collapsed");
  }
  click(".gap");
  check(one("#detail").open && text("#detail-pic").includes("D111"), "Triangle dialog");
  click(".zoom");
  check(one(".zoom-pane").classList.contains("large"), "Enlarge");
  click(".zoom");
  click(".graph-list summary");
  check(one(".graph-list").open && text(".graph-list").includes("D124"), "Graph IDs");
  fits("Graph dialog");
  click(".related summary");
  click(".related button");
  check(text("#detail-kind").includes("Integral family") && text("#detail-title").includes("T1"), "Related T1");
  check(all(".detail-part").length >= 3 && one("#cycle"), "Cell-specific subsets");
  const initial = text(".art-tools b");
  click("#cycle");
  check(initial !== text(".art-tools b"), "Next drawing");
  fits("Integral dialog");
  click("#close");
  check(!one("#detail").open, "Close");
  const cardLabels = () => all("#gallery .family-card").map(card => card.getAttribute("aria-label")).join("\n");
  const firstCards = cardLabels();
  const graphKey = text("#atlas-key");
  const reset = async () => {
    const button = one("#filters [type=reset]");
    button.focus({preventScroll: true});
    button.click();
    // The refresh was queued during reset. Observe it in the next timer callback.
    await new Promise(resolve => setTimeout(resolve, 0));
    check(one("#kind").value === "graph" && one("#cell").value === "all" &&
      one("#coverage").value === "all" && !one("#query").value, "Default filters");
    check(text("#result-count[role=status]") === "49 families" && text("#page") === "1 / 9" &&
      all(".family-card").length === 6 && cardLabels() === firstCards && text("#atlas-key") === graphKey,
      "Default graph results");
    check(one("#no-matches").hidden && !one("#gallery-end").hidden && one("#prev").disabled &&
      one("#back-page").disabled && !one("#next").disabled && !one("#next-page").disabled, "Reset pagers");
    check(document.activeElement === button, "Reset focus");
  };
  click("#to-integrals");
  check(text("#result-count") === "99 families" && one("#kind").value === "integral", "Integral index");
  check(all(".card-stages").length === 6 && all(".card-stages .state").length === 24, "Four stages per integral");
  fits("Integral gallery");
  change("#coverage", "open");
  check(text("#result-count") === "96 families", "Open integrals");
  click("#next");
  check(text("#page").startsWith("2 / "), "Next");
  click("#back-page");
  check(one("#prev").disabled, "Previous");
  change("#query", "XYZ-no-result");
  check(!one("#no-matches").hidden && !all(".family-card").length, "No matches");
  await reset();
  change("#kind", "all");
  change("#query", "D0935");
  check(text("#result-count") === "4 families" && all(".family-card").length === 4, "All families by graph");
  await reset();
  click(".coverage-link");
  check(one("#cell").value === "qqbar-1", "Census shortcut");
  change("#query", "D111");
  check(text("#result-count") === "1 family" && text(".family-card").includes("D111"), "Graph filter");
  click(".family-card");
  check(text("#detail-content .match").includes("D111"), "Matched drawing");
  click("#close");
  await reset();
  const images = all("img");
  await Promise.all(images.map(img => img.decode()));
  check(images.length >= 14 && images.every(img => img.naturalWidth && img.src.startsWith("data:image/svg+xml")), "Decoded images");
  fits("Gallery");
  // v113: the dated engineering checks to 21 Dec 2026, 20:27 UTC follow the date stamps in normal flow, outside every fold and
  // before the fixed-event lead. Its scope, four labelled items with their limits and the attribution by model name are readable
  // without interaction at every size, with sufficient text contrast, the same width as the earlier engineering progress, no
  // control, no clipping and no horizontal overflow. The v112 section and the date stamps keep their places directly above it.
  const chk = one("#engineering-checks");
  const chkText = chk ? chk.textContent.replace(/\s+/g, " ").trim() : "";
  const chkStyle = chk ? getComputedStyle(chk) : null;
  const opaqueBg = e => {
    for (; e; e = e.parentElement) {
      const c = getComputedStyle(e).backgroundColor;
      if (c && c !== "transparent" && !/^rgba\([^)]*,\s*0\)$/.test(c)) return c;
    }
    return matchMedia("(prefers-color-scheme: dark)").matches ? "rgb(0, 0, 0)" : "rgb(255, 255, 255)";
  };
  const lum = c => {
    const v = c.match(/[\d.]+/g).slice(0, 3).map(Number).map(x => x / 255).map(x => x <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4);
    return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2];
  };
  const contrast = e => {
    const a = lum(getComputedStyle(e).color), b = lum(opaqueBg(e));
    return (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
  };
  const chkParts = all("#engineering-checks-title, #engineering-checks-facts li, #engineering-checks-facts li b, #engineering-checks .pole-scope");
  check(!!chk && !chk.closest("details") && chk.checkVisibility() && chk.offsetHeight > 0 && chk.parentElement === one("#progress") &&
    chk.previousElementSibling === one(".progress-dates") && one(".progress-dates").previousElementSibling === one("#engineering-progress") &&
    !!chk.nextElementSibling && chk.nextElementSibling.textContent.includes("530 / 530") &&
    ["static", "relative"].includes(chkStyle.position) && chkStyle.float === "none" && chkStyle.display === "block" &&
    one(".progress-dates").getBoundingClientRect().bottom <= chk.getBoundingClientRect().top &&
    chk.getBoundingClientRect().bottom <= one("#progress-answer").getBoundingClientRect().top &&
    text("#engineering-checks-title") === "Engineering checks · to 21 Dec 2026, 20:27 UTC" &&
    one("#engineering-checks-title time").dateTime === "2026-12-21T20:27Z" &&
    all("#engineering-checks .pole-scope").map(e => e.textContent.replace(/\s+/g, " ").trim()).join("|") ===
      "Engineering note · unpublished tests on invented inputs outside production · independent checks still open · " +
      "no graph credit · no values shown|Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · " +
      "a model name does not establish correctness" &&
    all("#engineering-checks-facts li").length === 4 &&
    all("#engineering-checks-facts li b").map(e => e.textContent).join("|") === "What ran.|What broke.|What was checked.|What must still work." &&
    chkParts.length === 11 && chkParts.every(e => e.checkVisibility() && e.offsetHeight > 0 && e.scrollWidth <= e.clientWidth + 1 && contrast(e) >= 4.5) &&
    ["They share one library for the scalar integrals, so agreement alone cannot settle the finite master values or higher orders.",
      "A missing transverse term can pass a test through the finite part and change the next term, which contributes when multiplied by a pole.",
      "The scalar test failed at its default settings and has no rigorous error bound.",
      "The original lower interface can silently drop a missing helicity or stop with a panic on an extra one.",
      "Its origin and any compensation further down are unresolved.",
      "leave precision near a rotated beam and checks of the inputs open.",
      "with some unnecessary refusals and extra checking cost.", "The grouped continuation to physical inputs is open.",
      "The proposed input checks for the lower interface are separate work, and independent reviews of the new parts are still needed.",
      "None of this gives a time for a full calculation.",
      "Local timings are not the run of one full point, and the earlier timed evidence on this page stands.",
      "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."]
      .every(v => chkText.split(v).length === 2) &&
    !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|soon|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|complete[sd]?|completion|history|tasks?|legacy|steward|agent|account)\b/i
      .test(chkText.replace("no graph credit", "")) &&
    !/\d/.test(chkText.replace("21 Dec 2026, 20:27 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")) &&
    !chk.querySelector("a, img, svg, figure, details, summary, button, input, [tabindex]") &&
    chk.offsetWidth === one("#engineering-progress").offsetWidth && chk.scrollWidth <= chk.clientWidth &&
    document.documentElement.scrollWidth <= innerWidth && chkStyle.lineHeight === "22px" && chkStyle.marginTop === "16px" &&
    Number.isInteger(chk.getBoundingClientRect().height),
    "Engineering checks follow the date stamps");
  // v114: the dated interface checks to 21 Dec 2026, 23:45 UTC stand directly after the closed fold of the earlier answers and
  // directly before the 16:50 UTC progress, in normal flow and outside every fold, with scope, four labelled items, their limits
  // and the attribution readable without interaction. Whole-pixel lines keep every later anchor offset.
  const ifc = one("#engineering-interfaces");
  const ifcText = ifc ? ifc.textContent.replace(/\s+/g, " ").trim() : "";
  const ifcStyle = ifc ? getComputedStyle(ifc) : null;
  const ifcColor = s => { const m = s.match(/[\d.]+/g).slice(0, 3).map(Number).map(v => v / 255).map(v => v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4); return 0.2126 * m[0] + 0.7152 * m[1] + 0.0722 * m[2]; };
  const ifcContrast = e => { let b = e; while (b && getComputedStyle(b).backgroundColor.replace(/\s/g, "").match(/rgba\(\d+,\d+,\d+,0\)|transparent/)) b = b.parentElement;
    const l1 = ifcColor(getComputedStyle(e).color), l2 = ifcColor(getComputedStyle(b || document.body).backgroundColor); return (Math.max(l1, l2) + 0.05) / (Math.min(l1, l2) + 0.05); };
  let ifcOwn = 0, ifcProbe = 0;
  if (ifc) { ifc.scrollIntoView({block: "center"}); const r = ifc.getBoundingClientRect(); const y0 = Math.max(r.top, innerHeight * 0.25), y1 = Math.min(r.bottom, innerHeight * 0.75);
    for (let j = 0; j < 5; j++) for (let i = 0; i < 7; i++) { const y = y0 + (y1 - y0) * (j + 0.5) / 5; const h = document.elementFromPoint(r.left + r.width * (i + 0.5) / 7, y);
      ifcProbe++; if (h && ifc.contains(h) && !h.closest("a, button, summary")) ifcOwn++; }
    window.scrollTo(0, 0); }
  check(!!ifc && all("#engineering-interfaces").length === 1 && !one("#earlier-fold").open && !ifc.closest("details") && ifc.checkVisibility() &&
    ifc.offsetHeight > 0 && ifc.parentElement === one("#progress") && ifc.previousElementSibling === one("#engineering-precision") && foldNotePrecision() &&
    one("#engineering-precision").nextElementSibling === ifc && ifc.nextElementSibling === one("#engineering-progress") &&
    one("#engineering-progress").nextElementSibling === one(".progress-dates") && one(".progress-dates").nextElementSibling === one("#engineering-checks") &&
    one("#sources-answer").nextElementSibling === one("#earlier-fold") &&
    ["static", "relative"].includes(ifcStyle.position) && ifcStyle.float === "none" && ifcStyle.display === "block" &&
    one("#earlier-fold").getBoundingClientRect().bottom <= ifc.getBoundingClientRect().top &&
    ifc.getBoundingClientRect().bottom <= one("#engineering-progress").getBoundingClientRect().top &&
    text("#engineering-interfaces-title") === "Interface checks · to 21 Dec 2026, 23:45 UTC" &&
    one("#engineering-interfaces-title time").dateTime === "2026-12-21T23:45Z" &&
    all("#engineering-interfaces .pole-scope").map(e => e.textContent.replace(/\s+/g, " ").trim()).join("|") ===
      "Unpublished tests on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result|Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · a model name does not establish correctness" &&
    all("#engineering-interfaces-facts li").length === 4 &&
    all("#engineering-interfaces-facts li b").map(e => e.textContent).join("|") === "What ran.|What broke.|Soft terms.|What must still work." &&
    all("#engineering-interfaces-title, #engineering-interfaces-facts li, #engineering-interfaces .pole-scope").every(e => e.checkVisibility() &&
      e.offsetHeight > 0 && e.scrollWidth <= e.clientWidth + 1 && ifcContrast(e) >= 4.5) &&
    ["refuses numerical overflow, where an earlier guard could take inconsistent rows.", "A corrected copy of the lower package passed its own local checks.", "which stopped an earlier independent test from running unchanged.", "passed one series length silently and stopped with a panic on a shorter one.", "In exact text records a stated orientation could still be flipped through another path.", "The incoming massless spinors missed their precision targets at one invented point.", "printed a failed accuracy check near threshold and still returned values, as its independent review found.", "missed its resolution and controls and was refused.", "was inconclusive, and its first positive order stays unknown.", "withheld the product, since one finite term was unresolved.", "One generated coefficient table was checked at one synthetic geometry modulo one prime.", "It gives no reduction, overall normalization or checked physical sign.", "Fresh independent reviews of the new guards are still needed.", "Error spreads are estimates, not bounds.", "None of this gives a time for a full calculation.", "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."]
      .every(v => ifcText.split(v).length === 2) &&
    !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|soon|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|complete[sd]?|completion|history|tasks?|legacy|steward|agent|account)\b/i
      .test(ifcText.replace("no graph credit", "")) &&
    !/\d/.test(ifcText.replace("21 Dec 2026, 23:45 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")) &&
    !ifc.querySelector("a, img, svg, figure, details, summary, button, input, [tabindex]") && ifcProbe === 35 && ifcOwn === 35 &&
    ifc.offsetWidth === one("#engineering-progress").offsetWidth && ifc.scrollWidth <= ifc.clientWidth &&
    document.documentElement.scrollWidth <= innerWidth && ifcStyle.lineHeight === "22px" && ifcStyle.marginTop === "16px" &&
    Number.isInteger(ifc.getBoundingClientRect().height),
    "Interface checks follow the closed fold");
  window.scrollTo(0, 0);
  // v115: the dated precision and signs section to 22 Dec 2026, 03:46 UTC stands directly after the closed fold of the earlier
  // answers and directly before the 23:45 UTC interface checks, in normal flow and outside every fold, with scope, four labelled
  // items, their limits and the attribution readable without interaction. Whole-pixel lines keep every later anchor offset.
  const prc = one("#engineering-precision");
  const prcText = prc ? prc.textContent.replace(/\s+/g, " ").trim() : "";
  const prcStyle = prc ? getComputedStyle(prc) : null;
  let prcOwn = 0, prcProbe = 0;
  if (prc) { prc.scrollIntoView({block: "center"}); const r = prc.getBoundingClientRect(); const y0 = Math.max(r.top, innerHeight * 0.25), y1 = Math.min(r.bottom, innerHeight * 0.75);
    for (let j = 0; j < 5; j++) for (let i = 0; i < 7; i++) { const y = y0 + (y1 - y0) * (j + 0.5) / 5; const h = document.elementFromPoint(r.left + r.width * (i + 0.5) / 7, y);
      prcProbe++; if (h && prc.contains(h) && !h.closest("a, button, summary")) prcOwn++; }
    window.scrollTo(0, 0); }
  check(!!prc && all("#engineering-precision").length === 1 && !one("#earlier-fold").open && !prc.closest("details") && prc.checkVisibility() &&
    prc.offsetHeight > 0 && prc.parentElement === one("#progress") && foldNotePrecision() &&
    prc.nextElementSibling === one("#engineering-interfaces") &&
    one("#engineering-interfaces").previousElementSibling === prc && one("#engineering-interfaces").nextElementSibling === one("#engineering-progress") &&
    one("#engineering-progress").nextElementSibling === one(".progress-dates") && one(".progress-dates").nextElementSibling === one("#engineering-checks") &&
    one("#sources-answer").nextElementSibling === one("#earlier-fold") &&
    ["static", "relative"].includes(prcStyle.position) && prcStyle.float === "none" && prcStyle.display === "block" &&
    one("#earlier-fold").getBoundingClientRect().bottom <= prc.getBoundingClientRect().top &&
    prc.getBoundingClientRect().bottom <= one("#engineering-interfaces").getBoundingClientRect().top &&
    text("#engineering-precision-title") === "Quark-channel precision and signs · to 22 Dec 2026, 03:46 UTC" &&
    one("#engineering-precision-title time").dateTime === "2026-12-22T03:46Z" &&
    all("#engineering-precision .pole-scope").map(e => e.textContent.replace(/\s+/g, " ").trim()).join("|") ===
      "Unpublished engineering on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result|Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · a model name does not establish correctness" &&
    all("#engineering-precision-facts li").length === 4 &&
    all("#engineering-precision-facts li b").map(e => e.textContent).join("|") === "What blocks a signed result.|Precision.|Signs and tolerances.|What must still work." &&
    all("#engineering-precision-title, #engineering-precision-facts li, #engineering-precision .pole-scope").every(e => e.checkVisibility() &&
      e.offsetHeight > 0 && e.scrollWidth <= e.clientWidth + 1 && ifcContrast(e) >= 4.5) &&
    ["the number left once the divergent poles cancel", "was refused, since one finite term stayed unresolved.", "A refusal never stands in for a zero.", "That remaining integral still missed the requested precision at both tested geometries.", "because the poles can carry them into the finite answer.", "up to one overall phase at one invented point.", "The overall external sign is still undecided.", "even when it cancels in other products.", "so some returned terms exceeded it without a refusal.", "Still needed are one trusted signed handoff", "and a measured time for a full event.", "Error spreads are estimates, not bounds.", "None of this gives a time for a full calculation.", "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."]
      .every(v => prcText.split(v).length === 2) &&
    !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|soon|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|complete[sd]?|completion|history|tasks?|legacy|steward|agent|account|integrated)\b/i
      .test(prcText.replace("no graph credit", "")) &&
    !/\d/.test(prcText.replace("22 Dec 2026, 03:46 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")) &&
    olderText().split("22 Dec 2026").length === 3 && text("#engineering-integrals").split("22 Dec 2026").length === 2 &&
    !prc.querySelector("a, img, svg, figure, details, summary, button, input, [tabindex]") && prcProbe === 35 && prcOwn === 35 &&
    prc.offsetWidth === one("#engineering-interfaces").offsetWidth && prc.scrollWidth <= prc.clientWidth &&
    document.documentElement.scrollWidth <= innerWidth && prcStyle.lineHeight === "22px" && prcStyle.marginTop === "16px" &&
    Number.isInteger(prc.getBoundingClientRect().height),
    "Precision and signs follow the closed fold");
  window.scrollTo(0, 0);
  // v115: reached only after every check above, the unchanged v114 checks with the one amended fold chain and the v115 check, has passed.
  const sentinel = "V115_FULL_PASS " + assertions.length;
  // v115a: the 20:27 UTC note and the fold of notes to 20 Dec no longer call themselves the newest, which turned wrong when later notes
  // were added. Both labels are readable with their dates without interaction, and the fold still opens and closes from every point of
  // its label. These checks run last and are counted apart from the v115 checks above.
  const counted = assertions.length;
  const noteLabel = one("#engineering-checks-title + .pole-scope"), notesFold = one("#progress-notes"), notesLabel = one("#progress-notes > summary");
  const readable = e => !!e && e.checkVisibility() && e.offsetHeight > 0 && e.scrollWidth <= e.clientWidth + 1 && ifcContrast(e) >= 4.5;
  check(readable(noteLabel) && noteLabel === one("#engineering-checks .pole-scope") && !noteLabel.closest("details") &&
    noteLabel.textContent.replace(/\s+/g, " ").trim() ===
      "Engineering note · unpublished tests on invented inputs outside production · independent checks still open · no graph credit · no values shown" &&
    text("#engineering-checks-title") === "Engineering checks · to 21 Dec 2026, 20:27 UTC", "Engineering note label");
  let notesOwn = 0, notesProbe = 0;
  if (notesLabel) { notesLabel.scrollIntoView({block: "center"}); const r = notesLabel.getBoundingClientRect();
    for (let j = 0; j < 5; j++) for (let i = 0; i < 7; i++) { const h = document.elementFromPoint(r.left + r.width * (i + 0.5) / 7, r.top + r.height * (j + 0.5) / 5);
      notesProbe++; if (h && h.closest("summary") === notesLabel && !h.closest("a, button")) notesOwn++; } }
  const notesWere = notesFold && notesFold.open;
  if (notesLabel) notesLabel.click();
  const notesTurned = !!notesFold && notesFold.open === !notesWere;
  if (notesLabel) notesLabel.click();
  window.scrollTo(0, 0);
  check(readable(notesLabel) && all("#progress-notes").length === 1 && notesFold.parentElement === one("#progress") && !notesFold.parentElement.closest("details") &&
    text("#progress-notes > summary") === "Notes on the checks · to 20 Dec 2026, 06:35 UTC" && notesLabel.offsetHeight >= 44 &&
    readable(one("#progress-notes > summary span")) && notesProbe === 35 && notesOwn === 35 && notesTurned && notesFold.open === notesWere, "Notes label");
  check(!/\b(?:newest|latest|most recent)\b/i.test(all("#progress h2, #progress h3, #progress .pole-scope, #progress summary").map(e => e.textContent).join(" | ")) &&
    !/\bnewest\b/i.test(document.body.textContent), "No label names its own age");
  const labelSentinel = "V115A_FULL_PASS " + (assertions.length - counted), labelAssertions = assertions.length - counted;
  // v116: the dated note on shared quark integrals and their cost on one core to 22 Dec 2026, 16:10 UTC. These checks run after every
  // guard above and are counted apart. Each holds one rule, so a fault names the rule it breaks: place, scope and date, statements,
  // timing as the cost of one component, reading.
  const beforeNote = assertions.length;
  const itg = one("#engineering-integrals"), itgStyle = getComputedStyle(itg), itgScopes = all("#engineering-integrals .pole-scope");
  const plain = e => e.textContent.replace(/\s+/g, " ").trim(), itgText = plain(itg);
  check(foldNotePrecision() && all("#engineering-integrals").length === 1 && itg.parentElement === one("#progress") && !itg.closest("details") &&
    one("#sources-answer").nextElementSibling === one("#earlier-fold") && one("#engineering-precision").nextElementSibling === one("#engineering-interfaces") &&
    ["static", "relative"].includes(itgStyle.position) && itgStyle.float === "none" && itgStyle.display === "block" &&
    one("#earlier-fold").getBoundingClientRect().bottom <= itg.getBoundingClientRect().top &&
    itg.getBoundingClientRect().bottom <= one("#engineering-precision").getBoundingClientRect().top,
    "Integrals note between the closed fold and the precision note");
  check(text("#engineering-integrals-title") === "Shared quark integrals and timing · to 22 Dec 2026, 16:10 UTC" &&
    one("#engineering-integrals-title time").dateTime === "2026-12-22T16:10Z" && itgScopes.length === 2 &&
    plain(itgScopes[0]) === plain(one("#engineering-precision .pole-scope")) &&
    plain(itgScopes[0]) === "Unpublished engineering on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result" &&
    plain(itgScopes[1]) === "Earlier engineering by Claude Opus 5.5 · this calculation, its review and the reference build by Claude Opus 5.6 · coordination by GPT 6.3 Astra · a model name does not establish correctness" &&
    !/(?:2[3-9]|3[01]) Dec 2026|22 Dec 2026, (?:1[7-9]|2\d):|22 Dec 2026, 16:(?:1[1-9]|[2-5]\d)/.test(olderText()),
    "Integrals note scope and date");
  const itgItems = all("#engineering-integrals-facts li");
  check(itgItems.map(li => plain(li.querySelector("b"))).join("|") === "Shared integrals.|One core.|Outside comparison.|What must still work." &&
    ["This still falls short of a signed physical result.", "Three terms of the eleven-term current share one integral calculation, called F0.", "Moving that integration into the complex plane let their grouped result meet accuracy limits fixed in advance at ten invented inputs of moderate energy.", "At five of six inputs of higher energy some or all of its results were withheld.", "A separate reference build of OneLOop, a library of one-loop integrals, used the Symbolica Community algebra package.", "It agreed with the F0 calculation at four invented points for the scalar integrals it supplies.", "Its triangles and box stop at the finite term.", "The next order is still needed for this comparison, since it can feed the finite result when multiplied by a pole.", "This separate build says nothing about what the main code uses.", "The review asked for changes, including to the precision checks.", "One check let a zero pass with a large uncertainty, and a later check stopped it.", "The overall sign and an independent check that the poles cancel remain open.", "Error spreads are estimates, not bounds.", "No new physical output or graph credit follows.", "The diagnostic count and all earlier results, dates and limits are unchanged."]
      .every(v => itgText.split(v).length === 2) &&
    !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|soon|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|complete[sd]?|completion|history|tasks?|legacy|steward|agent|account|integrated|newest|latest)\b/i
      .test(itgText.replace("22 Dec 2026, 16:10 UTC", "")), "Integrals note statements");
  // Both measured costs stand once, side by side and directly before their two limits. No other sentence of the note holds a number or
  // names an event or a speed, so neither cost can be read as the time of a full event.
  const said = itgItems.flatMap(li => plain(li).slice(plain(li.querySelector("b")).length).trim().split(/(?<=\.)\s+(?=[A-Z])/));
  const costs = ["The reviewed F0 calculation took 4.7 to 5.7 CPU seconds for one test input and peaked at 18 MiB of memory.", "The separate export of exact inputs took 3 to 6 CPU seconds and is excluded, as is compilation."];
  const limits = ["These are component costs only.", "They give no time for a full event and no basis to extrapolate to one."];
  const at = said.indexOf(costs[0]);
  check(at >= 0 && [...costs, ...limits].every((s, i) => said[at + i] === s) &&
    said.filter(s => /\d/.test(s.replaceAll("F0", ""))).join("|") === costs.join("|") &&
    said.filter(s => /\bevents?\b|\bspeed|\bfast|\bquick|\brate\b|\bper second\b/i.test(s)).join("|") === limits[1],
    "Integrals note timing is the cost of one component");
  let itgOwn = 0, itgProbe = 0;
  itg.scrollIntoView({block: "center"});
  { const r = itg.getBoundingClientRect(), y0 = Math.max(r.top, innerHeight * 0.25), y1 = Math.min(r.bottom, innerHeight * 0.75);
    for (let j = 0; j < 5; j++) for (let i = 0; i < 7; i++) { const h = document.elementFromPoint(r.left + r.width * (i + 0.5) / 7, y0 + (y1 - y0) * (j + 0.5) / 5);
      itgProbe++; if (h && itg.contains(h) && !h.closest("a, button, summary")) itgOwn++; } }
  window.scrollTo(0, 0);
  check([one("#engineering-integrals-title"), ...itgItems, ...itgScopes].every(readable) && itgProbe === 35 && itgOwn === 35 &&
    !itg.querySelector("a, img, svg, figure, details, summary, button, input, [tabindex]") &&
    itg.offsetWidth === one("#engineering-precision").offsetWidth && itg.scrollWidth <= itg.clientWidth && document.documentElement.scrollWidth <= innerWidth &&
    itgStyle.lineHeight === "22px" && itgStyle.marginTop === "16px" && Number.isInteger(itg.getBoundingClientRect().height), "Integrals note reading");
  // v117: the block on the 87 quark graphs opens the section. One square per graph, filled or empty by the state of its row, sums and
  // counts that fit, a key for the states in use only, readable text and all overtaken leads marked directly above them. Counted apart from the checks above.
  const integralsCount = assertions.length - beforeNote, beforeStatus = assertions.length;
  const qRows = all("#quark-groups tbody tr"), num = e => Number(e.querySelector("b").textContent);
  const sumOf = s => qRows.filter(e => e.dataset.second === s).reduce((n, e) => n + num(e), 0);
  check(one("#progress > .row").nextElementSibling === one("#quark-status") && one("#quark-status").nextElementSibling === one("#sources-overtaken") &&
    one("#sources-overtaken").nextElementSibling === one("#sources-answer") && one("#count-overtaken").nextElementSibling === one("#progress-figure") &&
    one("#fresh-overtaken").nextElementSibling === one(".fresh .hero-number") && one("#status-link").hash === "#quark-status" && one("#status-link").offsetHeight >= 44, "Quark status place and marks");
  check(qRows.length === 8 && sumOf("agrees") + sumOf("open") === 87 && all("#quark-groups tbody i").length === 87 &&
    Number(text("#quark-agree")) + Number(text("#quark-zero")) === sumOf("agrees") && text("#quark-zero") === "2" && Number(text("#quark-open")) === sumOf("open") &&
    ["agrees", "open"].every(s => all(`#quark-groups .quark-key[data-second="${s}"]`).length === Number(sumOf(s) > 0)) &&
    qRows.every(e => e.querySelectorAll("i").length === num(e) && [...e.querySelectorAll("i")].every(i => i.offsetWidth >= 8 &&
      (getComputedStyle(i).backgroundColor === "rgba(0, 0, 0, 0)") === (e.dataset.second === "open"))), "Quark status squares");
  check(all("#quark-status :is(h3, h4, p, li, td, tbody th, dt, dd, .state, summary), #status-link span, #status-link small, .overtaken, .overtaken a").filter(e => !e.matches("#quark-details > p")).every(e => e.checkVisibility() && e.scrollWidth <= e.clientWidth + 1 && ifcContrast(e) >= 4.5) &&
    Number.isInteger(one("#quark-status").getBoundingClientRect().height) && !one("#quark-status").closest("details") && document.documentElement.scrollWidth <= innerWidth, "Quark status reading");
  // v119: the comparison with published numbers stands open before the pole test, with its four paragraphs.
  check(one("#quark-published").nextElementSibling === one("#quark-poles").parentElement && one("#quark-poles").parentElement.matches(".quark-facts") && all("#quark-published > p.quark-note").length === 4 &&
    one("#quark-published").childElementCount === 4 && text("#quark-published").includes("S_ε²"), "Quark published comparison");
  // v120: what is missing and the test at new events stand open above the table by group. The details start closed, open without script and are readable then.
  { const more = one("#quark-details"), paragraphs = all("#quark-details > p"), closed = !more.open && paragraphs.every(e => !e.checkVisibility()), now = one("#quark-now");
    more.open = true;
    // v121: the test at new events stands first with its table, then what is missing, the fault and the stability test, all above the table by group.
    const fresh = one("#quark-new"), byEvent = one("#quark-events"), inside = byEvent.getBoundingClientRect(), frame = one("#quark-status").getBoundingClientRect();
    check(one("#quark-verdict").nextElementSibling === byEvent && fresh.contains(byEvent) && byEvent.querySelectorAll("tbody tr").length === 4 && [...byEvent.querySelectorAll("tbody tr")].every(e => e.children.length === 3 && [...e.children].every(readable)) &&
      inside.left >= frame.left && inside.right <= frame.right && text("#quark-new h4") === "Test at new events: incomplete" && text("#quark-new").includes("We make no statement above 3 times the threshold energy."), "Quark table by event");
    check(closed && one("#quark-status > .quark-lead").nextElementSibling === fresh && fresh.nextElementSibling === now && now.nextElementSibling === one("#quark-scope") && all("#quark-status > .quark-table, #quark-status > #quark-now")[0] === now &&
      ["quark-missing", "quark-fault", "quark-stability"].every((id, k) => now.children[k].id === id) && now.children.length === 3 &&
      paragraphs.length === 15 && paragraphs.every(readable) && one("#quark-details > summary").offsetHeight >= 44 && more.scrollWidth <= more.clientWidth && document.documentElement.scrollWidth <= innerWidth, "Quark status order and details");
    more.open = false; }
  const integralsSentinel = "V116_FULL_PASS " + integralsCount, statusSentinel = "V117_FULL_PASS " + (assertions.length - beforeStatus);
  return {sentinel, labelSentinel, integralsSentinel, statusSentinel, width: innerWidth, height: innerHeight, assertions: counted, labelAssertions,
    integralsAssertions: integralsCount, images: images.length,
    overflow: document.documentElement.scrollWidth - innerWidth, alerts: all('[role="alert"]:not([hidden])').length,
    foldGuard, leadTaps: taps.map(t => ({href: t.href, lines: t.lines, points: t.points, own: t.own}))};
}

if (typeof document === "undefined") {
  if (process.argv.includes("--browser-script")) {
    process.stdout.write("(" + checkPage.toString() + ")()");
  } else {
    const {default: assert} = await import("node:assert/strict");
    const {readFileSync} = await import("node:fs");
    const {createHash} = await import("node:crypto");
    const {runInNewContext} = await import("node:vm");
    const read = path => readFileSync(new URL("../" + path, import.meta.url));
    // v117: the v116 page is rebuilt by removing the block on the 87 quark graphs, its link and the three dated notes, all whole lines,
    // proven by the digest of the v116 bytes. Every older static check reads those bytes.
    const pageV117 = read("index.html").toString(), v117Re = / *<section class="quark-status" id="quark-status"[\s\S]*?\n          <\/section>\n| *<p class="overtaken" id="(?:fresh|sources|count)-overtaken">[^\n]*\n| *<a class="status-link" id="status-link"[^\n]*\n/g;
    assert.equal(pageV117.match(v117Re).length, 5);
    // v120: one sentence outside the block and the notes is no longer true for the quark graphs. The older text is put back here.
    assert.equal(pageV117.split("A general program for both channels that accepts changing momenta is still missing.").length, 2);
    const pageV116 = pageV117.replace(v117Re, "").replace("A general program for both channels that accepts changing momenta is still missing.", "A general program that accepts changing momenta is still being built.");
    assert.equal(createHash("sha256").update(pageV116).digest("hex"), "8137f9bc6db9610b17de2ed15a8f35dbdc4fbc241a0a7d3649f297635d9fba21");
    // v116: the v115a page is rebuilt from the current page by removing exactly the one note on shared quark integrals, proven below by
    // the digest of its bytes. Every v115a and older static check reads those bytes. The note is checked at the end.
    const v116Re = /(          <\/details>\n)(          <section class="pole-check" id="engineering-integrals" aria-labelledby="engineering-integrals-title">\n[\s\S]*?\n          <\/section>\n)(          <section class="pole-check" id="engineering-precision" )/;
    const v116Match = pageV116.match(v116Re);
    assert.ok(v116Match && pageV116.split('id="engineering-integrals"').length === 2);
    const pageV115 = pageV116.replace(v116Re, (_m, a, _s, c) => a + c);
    assert.equal(createHash("sha256").update(pageV115).digest("hex"), "2f0129eda30529957600fdaaeb1b4151b586b00bb104a2473572a95b9e0012fb");
    // v115a: two labels that named their own age are corrected on the page, "Engineering note" and "Notes on the checks", each with
    // its date unchanged. Every static check below reads the corrected text. The recorded digest of an older page is compared with
    // exactly these two older labels put back. A page that still shows an older label, or repeats a corrected one, has no digest.
    const datedLabels = [['<p class="pole-scope">Newest engineering note · ', '<p class="pole-scope">Engineering note · '],
      ["<summary>Notes on the newest checks <span>", "<summary>Notes on the checks <span>"]];
    const publishedDigest = html => datedLabels.some(([stale, label]) => html.includes(stale) || html.split(label).length > 2) ? "" :
      createHash("sha256").update(datedLabels.reduce((page, [stale, label]) => page.replace(label, stale), html)).digest("hex");
    assert.equal(publishedDigest(pageV115), "8daa24c04248d7947edb6e304b6171dd165606839f33b6b2411e1002016744a4");
    // v115: the v114 page is rebuilt from the current page by removing exactly the one precision and signs section, proven by the
    // SHA-256 of the v114 bytes. Every v114 and older static check below reads those bytes. The section is checked at the end.
    const v115Re = /(          <\/details>\n)(          <section class="pole-check" id="engineering-precision" aria-labelledby="engineering-precision-title">\n[\s\S]*?\n          <\/section>\n)(          <section class="pole-check" id="engineering-interfaces" )/;
    const v115Match = pageV115.match(v115Re);
    assert.ok(v115Match && pageV115.split('id="engineering-precision"').length === 2);
    const pageV114 = pageV115.replace(v115Re, (_m, a, _s, c) => a + c);
    assert.equal(publishedDigest(pageV114), "12b86c462e7a28d626b9761b3503f40e46b8483e6a7920f82f3761c813c8d884");
    // v114: the v113 page is rebuilt from the current page by removing exactly the one interface checks section, proven by the
    // SHA-256 of the v113 bytes. Every v113 and older static check below reads those bytes. The section is checked at the end.
    const v114Re = /(          <\/details>\n)(          <section class="pole-check" id="engineering-interfaces" aria-labelledby="engineering-interfaces-title">\n[\s\S]*?\n          <\/section>\n)(          <section class="pole-check" id="engineering-progress" )/;
    const v114Match = pageV114.match(v114Re);
    assert.ok(v114Match && pageV114.split('id="engineering-interfaces"').length === 2);
    const pageV113 = pageV114.replace(v114Re, (_m, a, _s, c) => a + c);
    assert.equal(publishedDigest(pageV113), "8fb274812e2ba5a332bc9d2705a89a5607104e7aaced92b442a5107f9b3303cc");
    // v113: the v112 page is rebuilt from the current page by removing exactly the one engineering checks section, proven by
    // the SHA-256 of the v112 bytes. Every v112 and older static check below reads those bytes. The section is checked at the end.
    const v113Re = /(<p class="progress-dates">[^\n]*<\/p>\n)(          <section class="pole-check" id="engineering-checks" aria-labelledby="engineering-checks-title">\n[\s\S]*?\n          <\/section>\n)(          <p class="progress-lead">The <b>530 \/ 530<\/b>)/;
    const v113Match = pageV113.match(v113Re);
    assert.ok(v113Match && pageV113.split('id="engineering-checks"').length === 2);
    const pageV112 = pageV113.replace(v113Re, (_m, a, _s, c) => a + c);
    assert.equal(publishedDigest(pageV112), "bbc0ecdadaf00d00c3b6b37aca2663ca572d84a05026e079b9d4e298946f3d54");
    // v112: the older static checks below read the v111 page rebuilt from the current page by removing exactly the one
    // engineering progress section, proven by the SHA-256 of the v111 bytes. The section and its place are checked at the end.
    const v112Re = /(          <\/div>\n          <\/details>\n)(          <section class="pole-check" id="engineering-progress" aria-labelledby="engineering-progress-title">\n[\s\S]*?\n          <\/section>\n)(          <p class="progress-dates">)/;
    const v112Match = pageV112.match(v112Re);
    assert.ok(v112Match && pageV112.split('id="engineering-progress"').length === 2);
    const page = pageV112.replace(v112Re, (_m, a, _s, c) => a + c);
    assert.equal(publishedDigest(page), "d4a187841f51c0d0b26c95e18e08fdc1fb31211cb40b8c00c564e8980215530b");
    const css = read("dashboard.css").toString();
    const script = read("dashboard.js").toString();
    const data = JSON.parse(read("data.json"));
    assert.equal(createHash("sha256").update(read("drawings.json")).digest("hex"), data.drawingsSha256);
    assert.equal(read("fonts/inter.woff2").subarray(0, 4).toString(), "wOF2");
    assert.ok(!/https?:\/\//.test(page + css));
    assert.ok(!/innerHTML|document\.write|eval\(/.test(script));
    const ids = [...page.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    assert.equal(new Set(ids).size, ids.length);
    for (const [, id] of script.matchAll(/(?:write|byId|jump|select)\("([^"]+)"/g)) {
      assert.ok(ids.includes(id) || id === "cycle", "Unknown element " + id);
    }
    assert.ok(css.includes("@media") && css.includes(":focus-visible"));
    assert.ok(page.includes('name="viewport"') && page.includes('role="alert"'));
    // Both joined runs used the same public event. The v91 wording must not return.
    assert.ok(!page.includes("different event") && page.includes("used the same public event with different code"));
    // The same 77 graphs returned at two known events. They are counted once and the v92 status must not return.
    // 81 of 87 at two known events is a diagnostic with the review limits next to it. The v93 status must not return.
    assert.match(page, /aria-label="[^"]*The same 81 of 87 quark graphs returned together at each of two known events, counted once\. Diagnostic only/);
    assert.ok(!page.includes("returned together on one known event") && !page.includes("02:39 UTC") && !/\b154\b|\b162\b/.test(page));
    assert.ok(!page.includes("05:12 UTC") && !page.includes("The same 77 of 87") && !page.includes("Need live producers"));
    assert.ok(page.includes("Engineering evidence · 20 Dec 2026, 06:35 UTC") && page.includes("Joined run at B · 19 Dec 2026"));
    assert.ok(["Not a completion, not a total and not a validation", "so the 81 is no result of the released code",
      "looks up values computed beforehand and evaluates nothing when called", "this page shows none of them", "reconstructions checked against their recorded checksums",
      "No outside observer witnessed the runs with five suppliers"].every(v => page.split(v).length === 2));
    assert.ok(page.indexOf('id="progress-steps"') < page.indexOf('id="progress-limits"') &&
      page.indexOf('id="progress-limits"') < page.indexOf('id="progress-notes"'));
    // The conditional triangle pole check sits between the review limits and the notes, with its own date and conditions.
    assert.ok(page.indexOf('id="progress-limits"') < page.indexOf('id="triangle-poles"') &&
      page.indexOf('id="triangle-poles"') < page.indexOf('id="progress-notes"'));
    assert.ok(["All 16 comparisons agreed within the combined error allowance.", "The joined diagnostic stays at 81 of 87",
      "Only six of the 16 can distinguish a nonzero signal", "It is a conditional comparison of poles and verifies no amplitude.",
      "No finite term was tested.", "No complete triangle result exists at a real event."].every(v => page.split(v).length === 2));
    assert.ok(page.split("20 Dec 2026, 11:38 UTC").length === 3 && !page.includes("Neither has run yet") &&
      !page.includes("No triangle result exists at a real event") && !/\b87 (?:of|\/) 87\b|\d\s*%/.test(page));
    assert.ok(/\.pole-check \{[^}]*var\(--info\)/.test(css) && /@media \(forced-colors: active\)[^@]*\.pole-check/.test(css));
    // v97: the correction follows the counts, the failed changed-energy test follows the A and B check, and the summary
    // and linked details keep their scopes. The 81 is unchanged and the top links to the correction.
    assert.ok(page.indexOf('id="progress-steps"') < page.indexOf('id="grouping-correction"') &&
      page.indexOf('id="grouping-correction"') < page.indexOf('id="progress-limits"') &&
      page.indexOf('id="triangle-poles"') < page.indexOf('id="shifted-poles"') &&
      page.indexOf('id="shifted-poles"') < page.indexOf('id="engineering-summary"') &&
      page.indexOf('id="engineering-summary"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="progress-jump"') < page.indexOf('id="correction-link"') &&
      page.indexOf('id="correction-link"') < page.indexOf('id="failed-link"') &&
      page.indexOf('id="failed-link"') < page.indexOf('id="fresh-title"') && page.includes('id="failed-link" href="#shifted-poles"'));
    assert.ok(["An audit of the code found that 19 of the 81 were integrated separately.", "Count by graph, compute by family.",
      "All three sensitive comparisons failed, even at three times the combined error estimate.",
      "The other five were consistent with zero and gave no discrimination.", "The failed result stands.",
      "The lower-order prediction needs no global unit adjustment.", "All 18 of these 18 signed components agreed",
      "Signed one-loop Born projection at the changed energy, ε⁻² to ε⁰.", "these 18 comparisons do not test it.", "A warm repeat took 24.4 s.",
      "observed 24 integration accumulators", "Five deliberately inserted errors", "up to 28 threads were observed",
      "All 204 of 204 complex comparisons agreed using the same master values.", "178.69 s elapsed on one core",
      "3160 s wall and 38,577 CPU-s", "No complete timing exists for the whole channel.", "7,764 s wall and 171,160 CPU-s",
      "median of 1.683 s and the reference path 2.869 s"].every(v => page.split(v).length === 2));
    // v98: 13:46 stays only on the linked timing details. v99: the engineering summary moves to the fixed 16:34 cutoff, the
    // failed test keeps its 14:16 review list, the corrected test carries 14:27 and the grouped review 16:32.
    assert.ok(["20 Dec 2026, 13:11 UTC", "20 Dec 2026, 13:15 UTC", "20 Dec 2026, 14:27 UTC", "20 Dec 2026, 16:34 UTC"]
        .every(v => page.split(v).length === 4) &&
      page.split("20 Dec 2026, 14:16 UTC").length === 3 && page.split("20 Dec 2026, 16:32 UTC").length === 3 &&
      page.split("20 Dec 2026, 13:46 UTC").length === 2 &&
      page.split("20 Dec 2026, 17:07 UTC").length === 4 && page.split("20 Dec 2026, 17:23 UTC").length === 4 &&
      page.split("20 Dec 2026, 18:54 UTC").length === 4 && page.split("20 Dec 2026, 20:14 UTC").length === 5 && page.split("20 Dec 2026, 21:44 UTC").length === 5 &&
      !/20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|17:(?:0[0-68-9]|1\d|2[0-24-9]|[3-5]\d)|18:(?:[0-4]\d|5[0-35-9])|19:\d\d|20:(?:0\d|1[0-35-9]|[2-5]\d)|21:(?:[0-35]\d|4[0-35-9])|2[23]:\d\d)/.test(page) &&
      !/\b(?:q11|topline8|mm5\d|hh1\d|a49r1|a49d1|a49d5|pp2[58])\b/.test(page));
    assert.ok(!page.includes("One-loop square at the changed energy") && !page.includes("last board report") &&
      !page.includes("at 24 threads") && !page.includes("in progress") && !page.includes("Correction and failed pole test"));
    assert.ok(/\.correction-link \+ \.correction-link \{ display: flex; width: fit-content; margin: 0 0 8px; \}/.test(css));
    // v99: one separate conditional corrected test after the failure, a third top link, the grouped review details after the
    // older timing and no stale pending statement for the eleven. The failure, its review list and the 81 are unchanged.
    assert.ok(page.indexOf('id="shifted-poles"') < page.indexOf('id="corrected-poles"') &&
      page.indexOf('id="corrected-poles"') < page.indexOf('id="engineering-summary"') &&
      page.indexOf('id="failed-link"') < page.indexOf('id="corrected-link"') &&
      page.indexOf('id="corrected-link"') < page.indexOf('id="fresh-title"') &&
      page.includes('class="correction-link" id="corrected-link" href="#corrected-poles"') &&
      page.indexOf('id="family-timing"') < page.indexOf('id="grouped-timing"') &&
      page.indexOf('id="grouped-timing"') < page.indexOf('id="graphs"'));
    assert.ok(["All eight signed parts agreed within one combined allowance, and so also within three.",
      "Putting back the old single mass factor reproduces all three failures.", "The failed result stands.",
      "It was not blind and the earlier failure stands.", "The prediction and the triangle calculation depend on shared inputs.",
      "with empirical and incomplete error estimates", "An independent review completed on 20 Dec 2026, 16:32 UTC",
      "this near-roundoff uncertainty is no bound", "The structural zeros assume finite subtracted integrals.",
      "Its record labels 494.639 s as the coefficient stage.", "so it fixes no physical sign",
      "It refuses the unbound triangle role.", "These still block that version.", "Scope and count are unchanged.",
      "That share is no fraction of the signed contribution or of the whole channel.", "No finite result follows."]
      .every(v => page.split(v).length === 2));
    assert.ok(!page.includes("Independent checks are pending.") && !page.includes("Independent checks of the replacement for the eleven are pending") &&
      !page.includes("Engineering summary · to 20 Dec 2026, 14:16 UTC") && !/\barchive\b/i.test(page) &&
      !/\b(?:aa\d+|hh2\d|a49d\d+|a49r2|pp3\d|triangle6|penta4)\b/i.test(page));
    assert.ok(/\.pole-check\.pole-failed, \.pole-check\.pole-correction \{ border-left: 4px solid var\(--refusal\); \}/.test(css) &&
      /\.correction-link \{[^}]*min-height: 44px/.test(css));
    assert.ok(["149.9 s", "151.9 s", "141.7 s", "143.0 s", "37,438 s", "74,783 s"].every(v => page.split(v).length === 2));
    assert.ok(/\.nest-penta \{ flex: 4 1 0/.test(css) && /\.nest-gap \{ flex: 6 1 0/.test(css));
    // v100: corrected projection heading, a separate grouped offline check with its limits, a fourth top link and the
    // engineering update with the limits of real execution. No new count, the failure and the 81 stay.
    assert.ok(!page.includes("Finite one-loop input") && page.includes("Signed one-loop Born projection through ε¹.") &&
      page.indexOf('id="corrected-poles"') < page.indexOf('id="offline-check"') &&
      page.indexOf('id="offline-check"') < page.indexOf('id="engineering-summary"') &&
      page.indexOf('id="engineering-summary"') < page.indexOf('id="engineering-update"') &&
      page.indexOf('id="engineering-update"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="corrected-link"') < page.indexOf('id="offline-link"') &&
      page.indexOf('id="offline-link"') < page.indexOf('id="fresh-title"') &&
      page.includes('class="correction-link" id="offline-link" href="#offline-check"'));
    assert.ok(["This is no fresh run of 87 graphs and no increase over the earlier diagnostic coverage.",
      "The two triangle components at ε⁻⁴, real and imaginary, are zeros only under stated conditions.",
      "An independent reader reproduced all 75 values of the final assembly step.", "No one-loop library ran in this check.",
      "All 1,632 signed comparisons met their stated allowance.", "This is no general qualification of the lower side or of the square.",
      "All 150 slots were checked offline, and not all of them were computed afresh.",
      "Proper stopping, input identity and accounting need verification before a fresh complete run.",
      "supports the first 11 of its 111 starting rows only", "ran 208 paired mutation checks with deliberately altered inputs"]
      .every(v => page.split(v).length === 2) && !page.includes("104 mutation checks") && !/\b162\b|87 of 87/.test(page));
    assert.ok(["153.3 s", "157.4 s", "144,844 KiB", "about 109.99 s", "2.48 s", "2.53 s"].every(v => page.split(v).length === 2));
    assert.ok(!/156\.5|99\.1|4\.468|110\.0/.test(page));
    assert.ok(!/\.progress-steps li > span a \{ min-height: 40px/.test(css));
    // v101: implementation checks to 18:54 UTC after the engineering update, three labelled triangle comparisons, one short
    // link from the offline check and no fifth top link. The failure, the conditional tests and the 81 stay.
    assert.ok(page.indexOf('id="engineering-update"') < page.indexOf('id="implementation-checks"') &&
      page.indexOf('id="implementation-checks"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="offline-check"') < page.indexOf('id="offline-check-later"') &&
      page.indexOf('id="offline-check-later"') < page.indexOf('id="engineering-summary"') &&
      page.split('class="correction-link"').length === 5 &&
      page.includes('<a href="#triangle-comparisons-title">three triangle comparisons</a>') &&
      !page.includes("Only three of the eight components change when the triangles are left out"));
    assert.ok(["Revised normalization check · conditional pass.", "Grouped stored-record check · within the published allowance.",
      "Direct precision check · failed.", "On the other six the supplier reports the larger uncertainty.",
      "Two readers reproduced the verdicts of all four compared pairs from 32 component classifications.",
      "The supplier is not qualified.", "The failed test of 13:11 UTC stands.", "Real use of the combined caller stays on hold.",
      "That prediction failed on every nonzero entry.", "It does not verify the signs used in production across the Born and lower orders.",
      "It does not certify the numerical program at new inputs.", "These 81 labels count zero entries and no graphs.",
      "The earlier description of an exact cancellation inside each unit at that order was inaccurate, since the term is absent.",
      "These isolated engine checks give no single-core timing of a complete run.",
      "The first comparison rule wrongly included that timing hash and was amended, and that miss stays on record.",
      "One note in that earlier check counted 96 cells by including two further orders. This is a counting inconsistency in the earlier text and changes no value.",
      "The archived record in this comparison comes from the project’s own earlier calculation and is no experimental measurement.",
      "The one-loop Born projection itself came in as a shared input.", "one at each of the four events",
      "The count stays at 81 of 87 as a diagnostic with all its limits."].every(v => page.split(v).length === 2) &&
      page.split('<a href="#engineering-update">engineering update of 17:23 UTC</a>').length === 3 &&
      !/\b(?:rustred|binary64|faster|slower|ratio|speed-?up)\b|\b\d+(?:\.\d+)?\s*(?:×|x\b)/i.test(page.split('id="implementation-checks"')[1].split("</section>")[0]));
    // v102: error propagation and run decision to 20:14 UTC after the implementation checks, one short answer with one
    // internal link in the upper area, the marked direct failure and the clarified earlier statements.
    const v102 = page.split('id="error-propagation"')[1].split("</section>")[0];
    assert.ok(page.indexOf('id="implementation-checks"') < page.indexOf('id="error-propagation"') &&
      page.indexOf('id="error-propagation"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="progress-answer"') < page.indexOf('id="progress-figure"') &&
      page.split('class="correction-link"').length === 5 && page.split('class="progress-jump"').length === 2 &&
      page.split("20 Dec 2026, 20:14 UTC").length === 5 && page.split("20 Dec 2026, 21:44 UTC").length === 5 && page.split("20 Dec 2026, 18:54 UTC").length === 4 &&
      page.includes('<a href="#error-propagation-title">error propagation and run decision</a>') &&
      !/2[1-9] Dec 2026|20 Dec 2026, (?:20:(?:0\d|1[0-35-9]|[2-5]\d)|21:(?:[0-35]\d|4[0-35-9])|2[23]:\d\d)/.test(page.split("21 Dec 2026, 00:40 UTC").join("").split("21 Dec 2026, 01:58 UTC").join("").split("21 Dec 2026, 03:25 UTC").join("").split("21 Dec 2026, 06:09 UTC").join("")) &&
      !page.includes("One earlier note counted 96 cells, and that count is wrong.") &&
      !page.includes("numerical cancellation at that order") && !page.includes("The Born projection itself came in"));
    assert.ok(["Still missing before a complete quark calculation on one CPU.",
      "No fresh combined run was started in the trial window to 20 Dec 2026, 20:14 UTC.",
      "Implementation checks · to 20 Dec 2026, 18:54 UTC · direct check failed", "<b>Direct check · failed.</b>",
      "about 21 times its stated correlated uncertainty in the study of the direct terms alone",
      "With the reuse in the pentagon integrals included it became about 0.50 times.",
      "These uncertainties are estimates and no proven bounds.", "so the complete propagation needs an independent check",
      "The proof for ε⁻³ still assumes nineteen further zeros in the compiled starting orders.",
      "It does not transfer to the operational executable.", "Failed direct precision check.",
      "The six precision failures stay the result of the actual supplier.", "It is no fresh end-to-end run.",
      "Three of four transport benchmarks succeeded and the fourth was not established.",
      "This is a technical check only and approves nothing.", "does not show the reference to be wrong",
      "The diagnostic count of 81 and its limits are unchanged."].every(v => page.split(v).length === 2) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|validat\w*|approved|qualified)\b/i.test(v102.replace(/<[^>]+>/g, "")) &&
      !/\b(?:aa|hh|jj|pp|mm|kk)\d+\b|P500|E_delta_s|triangle6|penta4|master 12|\b91\b|\b172\b/i.test(v102));
    // v103: partial run on known inputs to 21:44 UTC after the run decision, its short answer above the date stamps with
    // one internal link, counts read and accepted inside the section only, no added or doubled count and no forecast.
    const v103 = page.split('id="partial-execution"')[1].split("</section>")[0];
    const v103text = (page.split('id="partial-answer"')[1].split("</p>")[0] + v103).replace(/<[^>]+>/g, "");
    assert.ok(page.indexOf('id="error-propagation"') < page.indexOf('id="partial-execution"') &&
      page.indexOf('id="partial-execution"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="partial-answer"') < page.indexOf('class="progress-dates"') &&
      page.split('class="correction-link"').length === 5 && page.split('class="progress-jump"').length === 2 &&
      page.includes('<a href="#partial-execution-title">partial run</a>') &&
      page.split(/\b83\b/).length === v103.split(/\b83\b/).length && v103.split(/\b83\b/).length === 6 &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:160|164|166|243|249)\b|8[13] \+|\+ 8[13]/.test(v103text));
    assert.ok(["This is no new checked count of 83.", "The caller then rejected it because two leading uncertainties were missing.",
      "so this parser success can not count as a strict pass",
      "One reported uncertainty differed from that record by one last binary digit, and that still fails strict equality.",
      "A two-file correction of the lower program did not remove this variation.",
      "CPU times are not added to the elapsed times.", "Child thread counts were not measured", "did not call RustRed",
      "None of this transfers to a physical event.", "This covers the tested path and inputs only and shows no determinism.",
      "This is no full independent one-loop precision.", "no physical phase is proved",
      "The fourth transport benchmark stays not established.", "The count of 81 stays a diagnostic with all its limits.",
      "The diagnostic count of 81 and its limits are unchanged."].every(v => page.split(v).length === 2) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|validat\w*|faster|speed-?up|imaginary|under ?way)\b/i.test(v103text) &&
      !/\b(?:aa|hh|jj|pp|mm|kk|oo)\d+\b|P500|E_delta_s|triangle6|penta4|master 12|symbolica|private/i.test(v103text));
    // v104: solver update and corrections to 21 Dec 2026, 00:40 UTC after the partial run, a short answer above the date
    // stamps with one internal link, one stamp, a coefficient-stage table, the corrected eleven-graph count and the
    // corrected cause for the lower master integral. No complete gain, no product of ratios, no new count.
    const v104 = page.split('id="solver-update"')[1].split("</section>")[0];
    const v104text = (page.split('id="solver-answer"')[1].split("</p>")[0] + v104).replace(/<[^>]+>/g, " ").replace(/\s+/g, " ");
    assert.ok(page.indexOf('id="partial-execution"') < page.indexOf('id="solver-update"') &&
      page.indexOf('id="solver-update"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="partial-answer"') < page.indexOf('id="solver-answer"') &&
      page.indexOf('id="solver-answer"') < page.indexOf('class="progress-dates"') &&
      page.split("21 Dec 2026, 00:40 UTC").length === 4 && page.split('<time datetime="2026-12-21T00:40Z">').length === 2 &&
      !/(?:2[1-9]|3[01]) Dec 2026/.test(page.split("21 Dec 2026, 00:40 UTC").join("").split("21 Dec 2026, 01:58 UTC").join("").split("21 Dec 2026, 03:25 UTC").join("").split("21 Dec 2026, 06:09 UTC").join("")) &&
      page.split('class="correction-link"').length === 5 && page.split('class="progress-jump"').length === 2 &&
      page.includes('<a href="#solver-update-title">solver update</a>') && page.split("15 of 18").length === 3 &&
      !page.includes("found 15 of 18 components for the double pole") &&
      !page.includes("The explanation through an unsplit corner is inferred from the source.") &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:83|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\d\s*%/.test(v104text));
    assert.ok(["There is no measured gain for the complete calculation and no new graph credit.",
      "The diagnostic count of 81 of 87 stays unchanged.", "It skips zero terms, batches inversions and reuses the fixed pivots.",
      "<td>about 207 s</td><td>about 131 s</td>", "<td>about 557 s</td><td>about 436 s</td>",
      "Across single pairs the gain ranged from about 1.07 to 1.69 times on a shared host.",
      "The two tests are separate and their ratios are never multiplied.", "The change is unreleased and not in production use.",
      "So 9 of 18 components agree at one times the uncertainty and all 18 at three times.", "The single pole stays at 18 of 18.",
      "A fixed minimum panel width stalled the refinement at one corner.", "Adding the split alone did not fix this.",
      "A review checked the printing procedure on synthetic data only.",
      "This is a separate benchmark and no rerun of the check missed in the output test.",
      "was stated here as 15 of 18 components for the double pole. That count was wrong.",
      "The original strict failure of the direct precision check stands."].every(v => page.split(v).length === 2) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|speed-?up|under ?way|private)\b/i.test(v104text) &&
      !/\b(?:aa|hh|jj|pp|mm|kk|oo)\d+\b|P500|E_delta_s|triangle6|penta4|tri6|track ?5|master 12|symbolica|rustred-laurent/i.test(v104text));
    // v105: direct timing and precision correction to 21 Dec 2026, 01:58 UTC after the solver update, a short answer above
    // the date stamps with one internal link, no new date-row stamp, the corrected cause of the 5 of 8 and its limits.
    const v105 = page.split('id="timing-update"')[1].split("</section>")[0];
    const v105text = (page.split('id="timing-answer"')[1].split("</p>")[0] + v105).replace(/<[^>]+>/g, " ").replace(/\s+/g, " ");
    const plainPage = page.replace(/<[^>]+>/g, " ").replace(/\s+/g, " ");
    assert.ok(page.indexOf('id="solver-update"') < page.indexOf('id="timing-update"') &&
      page.indexOf('id="timing-update"') < page.indexOf('id="progress-notes"') &&
      page.indexOf('id="solver-answer"') < page.indexOf('id="timing-answer"') &&
      page.indexOf('id="timing-answer"') < page.indexOf('class="progress-dates"') &&
      page.split("21 Dec 2026, 01:58 UTC").length === 3 && page.split('<time datetime="2026-12-21T01:58Z">').length === 2 &&
      !page.split('class="progress-dates"')[1].split("</p>")[0].includes("01:58") &&
      page.includes('<a href="#timing-update-title">direct timing</a>') &&
      !page.includes("A wider print of the triangle output raised") &&
      !plainPage.split(/(?<=[.!?])\s+/).some(x => x.includes("5 of 8") && /\bwid(?:er|en)/i.test(x)) &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:83|85|88|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\d\s*%|percent/.test(v105text) &&
      v105text.split("no proved error bound").length === 3);
    assert.ok(["Higher-precision master inputs raised the direct comparison from 2 of 8 to 5 of 8 components in the best tested setting, with the output print unchanged.",
      "Changed error bookkeeping brought it to 3 of 8 at the default input precision.",
      "Master inputs with 64 digits and that change brought it to 5 of 8, with the output still printed to 30 significant digits.",
      "Later separate tests with a wider output reached 8 of 8 at the shifted energy.",
      "This is a diagnostic result with no qualification, and agreement is no proved error bound.",
      "<td>about 2 min 33 s</td><td>about 8 min 45 s</td>", "<td>about 2 min 3 s</td><td>about 7 min 2 s</td>",
      "<td>about 1 min 28 s</td><td>about 4 min 54 s</td>", "The count of 81 of 87 stays a diagnostic and is unchanged.",
      "no ratios of separate tests are multiplied", "Some comparison fields were revised after the first differences were seen.",
      "A wrong sign can pass it, and the checker does not verify physics.",
      "The earlier refusal to launch a fresh complete trial stands.",
      "Their CPU affinity was recorded, and continuous isolation and thread counts were not verified.",
      "Twenty-four lower jobs took about three tenths."].every(v => page.split(v).length === 2) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|speed-?up|under ?way|private)\b/i.test(v105text) &&
      !/\b(?:aa|hh|jj|pp|mm|kk|oo)\d+\b|P500|E_delta_s|tri6|rustred-laurent|symbolica|rustflow|germ\b/i.test(v105text));
    // v108: the current answer adds the diagnostic 81 of 87 at each of the two inputs, outside every fold, with no aggregate.
    // The v107 checks below read the v107 page rebuilt exactly by restoring the earlier current answer.
    const v107Lead = '          <p class="progress-lead progress-current" id="sources-answer"><b>Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.</b> ' +
      "A separate calculation of the eleven-graph group disagrees with the recorded one after the double pole. " +
      "A diagnostic test points to how part of the external light-quark current is treated. " +
      "The physical convention is not settled, and the complete quark calculation still has no measured time. " +
      'See the <a href="#sources-update-title">eleven-graph discrepancy and source checks</a>.</p>\n';
    // v109: the qualified count links to the limits block, and the v108 checks read the v108 page rebuilt exactly.
    const v109Linked = '<a href="#progress-limits">Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain</a>.';
    const p108 = page.replace(" " + v109Linked + " ", " Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain. ");
    const v109lead = page.split('id="sources-answer">')[1].split("</p>")[0];
    assert.ok(p108 !== page && page.split(v109Linked).length === 2 && v109lead.split("<a ").length === 3 &&
      v109lead.includes(v109Linked) && v109lead.includes('<a href="#sources-update-title">eleven-graph discrepancy and source checks</a>') &&
      page.split('id="progress-limits"').length === 2 && css.split("#progress-limits { scroll-margin-top: 64px; }").length === 2);
    const v108Without = html => html.replace(/          <p class="progress-lead progress-current" id="sources-answer">[\s\S]*?<\/p>\n/, () => v107Lead);
    const p107 = v108Without(p108);
    const v108lead = p108.split('id="sources-answer">')[1].split("</p>")[0];
    const v108text = v108lead.replace(/<[^>]+>/g, " ").replace(/\s+/g, " ").trim();
    const beforeLead = p108.split('id="progress"')[1].split('id="sources-answer"')[0];
    assert.ok(p107 !== p108 && p107.split(v107Lead).length === 2 && p108.split(v107Lead).length === 1 &&
      (beforeLead.match(/<details\b/g) || []).length === beforeLead.split("</details>").length - 1 &&
      v108text.includes("Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain.") &&
      JSON.stringify(v108text.match(/\bdiagnostic 81 of 87 at [AB]\b/gi)) === JSON.stringify(["Diagnostic 81 of 87 at A", "diagnostic 81 of 87 at B"]) &&
      v108text.split("81").length === 3 && v108text.length < 420 && v108lead.split("<a ").length === 2 &&
      v108text.includes("no measured time") && v108text.startsWith("Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.") &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:85|88|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\b(?:together|both|total|in all|complete[ds]?|accepted|final|verified)\b|\d\s*%|percent|×/i.test(v108text) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|speed-?up|under ?way|private|history|prove[sd]?|proven|adopted|released)\b/i.test(v108text));
    // v107: the eleven-graph discrepancy and source checks to 21 Dec 2026, 06:09 UTC. One short current answer first with
    // one internal link, the four earlier answers in one closed fold, no new date-row stamp, and every new limit kept.
    // The older v106 checks below read the v106 page rebuilt exactly by removing these parts.
    const v107Without = html => {
      let old = html.replace(/          <p class="progress-lead progress-current" id="sources-answer">[\s\S]*?<\/p>\n/, "");
      old = old.replace('          <details class="progress-earlier-fold" id="earlier-fold">\n          <summary>Four earlier answers</summary>\n', "");
      old = old.replace('<p class="progress-lead" id="checks-answer">', '<p class="progress-lead progress-current" id="checks-answer">');
      old = old.replace('          </div>\n          </details>\n          <p class="progress-dates">', '          </div>\n          <p class="progress-dates">');
      return old.split('          <section class="pole-check" id="sources-update"')[0] + '          <details class="progress-more" id="progress-notes">' +
        old.split('          <details class="progress-more" id="progress-notes">')[1];
    };
    const p106 = v107Without(page);
    const v107 = page.split('id="sources-update"')[1].split("</section>")[0];
    const v107text = (p107.split('id="sources-answer"')[1].split("</p>")[0] + v107).replace(/<[^>]+>/g, " ").replace(/\s+/g, " ");
    const fold = page.split('<details class="progress-earlier-fold" id="earlier-fold">')[1].split("          </details>\n")[0];
    assert.ok(!p106.includes('id="sources-update"') && !p106.includes('id="earlier-fold"') &&
      p106.includes('<p class="progress-lead progress-current" id="checks-answer">') &&
      page.indexOf('id="progress-title"') < page.indexOf('id="sources-answer"') &&
      page.indexOf('id="sources-answer"') < page.indexOf('id="earlier-fold"') &&
      page.indexOf('id="earlier-fold"') < page.indexOf('id="checks-answer"') &&
      page.split('id="progress-title"')[1].split('<p class="progress-lead')[1].split(">")[0].includes('id="sources-answer"') &&
      page.split("progress-current").length === 2 &&
      fold.includes('<summary>Four earlier answers</summary>') && fold.includes('id="checks-answer"') && fold.includes('id="timing-answer"') &&
      !fold.includes("progress-dates") &&
      page.indexOf('id="checks-update"') < page.indexOf('id="sources-update"') &&
      page.indexOf('id="sources-update"') < page.indexOf('id="progress-notes"') &&
      page.split("21 Dec 2026, 06:09 UTC").length === 3 && page.split('<time datetime="2026-12-21T06:09Z">').length === 2 &&
      !page.split('class="progress-dates"')[1].split("</p>")[0].includes("06:09") &&
      p107.split('id="sources-answer"')[1].split("</p>")[0].split("<a ").length === 2 &&
      page.includes('<a href="#sources-update-title">eleven-graph discrepancy and source checks</a>') &&
      v107text.split("81").length === 2 &&
      v107text.includes("The diagnostic 81 of 87 is unchanged and stays a diagnostic count only, with its limits above.") &&
      ["through the double pole at the two earlier inputs", "even at three times the combined uncertainty",
       "finite and next orders of the underlying one-loop current", "nineteen scalar integrals against oneloopmaster",
       "in four dimensions and in the continued dimension, respectively", "This could leave the leading poles unchanged", "The default reproduced the disagreement.",
       "matched all six saved packets at three times the uncertainty", "only two distinct value sets",
       "only one passed at one times the uncertainty", "Two initial controls missed", "There is no repeat at 500 GeV",
       "Internal loop indices stay dimensionally continued.", "The extra term appears only in a diagnostic check.",
       "left the full generator prescription unverified", "do not settle the physical scheme",
       "No convention is chosen and neither calculation is blamed.", "has a different scope, and its counts",
       "Only the tested checked interfaces with admissible inputs are covered.", "Caller-supplied factors are still trusted",
       "There is no evidence that it happened.", "with incomplete build reproduction", "There is no production solver release.",
       "were for one historical input and stopped on a region limit", "The original timing-only check failed on memory fields.",
       "That executable did not rebuild byte for byte.", "The absolute loop sign remains open and no sum was produced.",
       "130 of 368 comparisons", "so it does not certify precision", "is still conditional",
       "Its transfer to the input of the proposed bound remains conditional.", "Solving and changing basis may lose orders.",
       "The failed dropped-tail controls and the unfinished fourth benchmark stand.", "Nothing is newly counted.",
       "The earlier refusal of a complete fresh trial still stands."].every(v => v107text.includes(v)) &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:85|88|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\d\s*%|percent|×/.test(v107text) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|speed-?up|under ?way|private|history|prove[sd]?|proven|adopted|released)\b/i.test(v107text) &&
      !/\b(?:aa|hh|jj|pp|mm|kk|oo|px|po)\d+\b|\bq11\b|\bHV\b|P500|E_delta_s|g_4|g_d|tri6|rustred-laurent|symbolica|rustflow|germ\b|\b(?:claude|opus|astra|gpt|openai|anthropic)\b/i.test(v107text) &&
      !/(?:2[2-9]|3[01]) Dec 2026|21 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|21 Dec 2026, 06:[1-5]\d/.test(page));
    // v106: independent checks and matched pentabubble cost to 21 Dec 2026, 03:25 UTC. One short current answer first with
    // one internal link, the earlier answers grouped after it, no new date-row stamp, and every new limit kept.
    const v106 = p106.split('id="checks-update"')[1].split("</section>")[0];
    const v106text = (p106.split('id="checks-answer"')[1].split("</p>")[0] + v106).replace(/<[^>]+>/g, " ").replace(/\s+/g, " ");
    assert.ok(p106.indexOf('id="progress-title"') < p106.indexOf('id="checks-answer"') &&
      p106.indexOf('id="checks-answer"') < p106.indexOf('id="earlier-answers"') &&
      p106.indexOf('id="earlier-answers"') < p106.indexOf('id="partial-answer"') &&
      p106.indexOf('id="timing-answer"') < p106.indexOf('class="progress-dates"') &&
      p106.split('id="progress-title"')[1].split('<p class="progress-lead')[1].split(">")[0].includes('id="checks-answer"') &&
      p106.indexOf('id="timing-update"') < p106.indexOf('id="checks-update"') &&
      p106.indexOf('id="checks-update"') < p106.indexOf('id="progress-notes"') &&
      p106.split("21 Dec 2026, 03:25 UTC").length === 3 && p106.split('<time datetime="2026-12-21T03:25Z">').length === 2 &&
      !p106.split('class="progress-dates"')[1].split("</p>")[0].includes("03:25") &&
      p106.split('id="checks-answer"')[1].split("</p>")[0].split("<a ").length === 2 &&
      p106.includes('<a href="#checks-update-title">independent checks and matched cost</a>') &&
      v106text.split("81").length === 2 &&
      v106text.includes("The diagnostic count of 81 of 87 stays unchanged and remains a diagnostic count only.") &&
      ["no solver release or production activation", "missed this case", "inconsistent wide system",
       "neither is proved immune", "It has no implication for the time of a complete event.",
       "from about 6.5 hours to about 3.5 hours, a factor of about 1.8.", "CPU time is kept separate from elapsed time.",
       "with the candidate first in eight pairs.", "so no time to convergence follows.",
       "not multiplied with or added to the triangle ratios", "still no measured complete one-CPU calculation",
       "This does not prove the 730 sample-based simplifications at general kinematics.", "This shows no wrong physical value.",
       "Root division was outside the test", "no proved error bound", "remain unavailable in that diagnostic",
       "It is not adopted.", "Its fourth validation segment is incomplete and its dropped-tail controls failed.",
       "A conjugation control was inconclusive", "The signed interference is distinct from the one-loop square.",
       "This is a new numerator-only test.", "still misses the required precision beyond the double pole",
       "the phase and normalization gaps are unchanged"].every(v => v106text.includes(v)) &&
      !/\b(?:8[2-7]|9\d) (?:of|\/) 87\b|\b(?:85|88|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\d\s*%|percent|1\.85|×/.test(v106text) &&
      !/;|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|speed-?up|under ?way|private|history)\b/i.test(v106text) &&
      !/\b(?:aa|hh|jj|pp|mm|kk|oo)\d+\b|P500|E_delta_s|tri6|rustred-laurent|symbolica|rustflow|germ\b|\b(?:claude|opus|astra|gpt|openai|anthropic)\b/i.test(v106text));
    assert.equal(Object.keys(data.priority).length, 2);
    // Exercise the real head script, DOM setup and selection handlers while data is still pending.
    assert.match(page, /<script src="\/dashboard\.js"><\/script>[\s\S]*<body/);
    assert.match(page, /id="theme" role="radiogroup" aria-label="Color theme"/);
    const choices = [...page.matchAll(/type="radio" name="theme" value="(\w+)"/g)].map(m => m[1]);
    assert.deepEqual(choices, ["light", "dark", "system"]);
    function load({saved = null, dark = false, media = "current", storage = "ok"} = {}) {
      const options = choices.map(value => ({value}));
      const group = {hidden: true, querySelectorAll: () => options};
      const reads = [], writes = [], requests = [];
      let boot, change;
      const document = {
        readyState: "loading", documentElement: {dataset: {}},
        addEventListener(name, fn) { if (name === "DOMContentLoaded") boot = fn; },
        getElementById: id => id === "theme" ? group : {}
      };
      const query = {matches: dark};
      if (media === "current") query.addEventListener = (name, fn) => { if (name === "change") change = fn; };
      if (media === "old") query.addListener = fn => { change = fn; };
      const window = media === "absent" ? {} : {
        matchMedia: value => value === "(prefers-color-scheme: dark)" ? query : null
      };
      runInNewContext(script, {
        document, window,
        fetch(path) { requests.push(path); return new Promise(() => {}); },
        get localStorage() {
          if (storage === "blocked") throw Error("blocked");
          return {
            getItem(key) { reads.push(key); return saved; },
            setItem(key, value) {
              if (storage === "full") throw Error("full");
              writes.push([key, value]);
            }
          };
        }
      });
      const theme = () => document.documentElement.dataset.theme;
      const early = theme();
      assert.deepEqual(requests, []);
      boot();
      assert.equal(group.hidden, false);
      assert.equal(theme(), early);
      assert.deepEqual(reads, storage === "blocked" ? [] : ["pp-tth.theme"]);
      assert.deepEqual(writes, []);
      return {
        writes,
        choose(value) {
          for (const input of options) input.checked = input.value === value;
          options.find(r => r.checked).onchange();
        },
        device(value) { query.matches = value; change?.(); },
        expect(selected, resolved) {
          assert.deepEqual(options.filter(r => r.checked).map(r => r.value), [selected]);
          assert.equal(theme(), resolved);
          assert.deepEqual(requests, ["/data.json"]);
        }
      };
    }

    const app = load({dark: true});
    app.expect("system", "dark");
    app.device(false);
    app.expect("system", "light");
    assert.deepEqual(app.writes, []);
    for (const choice of ["dark", "light", "system"]) {
      app.choose(choice);
      for (const dark of [true, false]) {
        app.device(dark);
        const expected = choice === "system" ? (dark ? "dark" : "light") : choice;
        app.expect(choice, expected);
        load({saved: app.writes.at(-1)[1], dark}).expect(choice, expected);
      }
    }
    assert.deepEqual(app.writes, ["dark", "light", "system"].map(value => ["pp-tth.theme", value]));
    for (const storage of ["blocked", "full"]) {
      const fallback = load({storage, saved: "invalid", media: "old"});
      fallback.expect("system", "light");
      fallback.device(true);
      fallback.expect("system", "dark");
      fallback.choose("light");
      fallback.expect("light", "light");
      assert.deepEqual(fallback.writes, []);
    }
    const offline = load({media: "absent", saved: "dark "});
    offline.expect("system", "light");
    offline.choose("dark");
    offline.expect("dark", "dark");
    // A scripted click can skip the microtask checkpoint that precedes a native
    // reset's default action. Run the installed handler with that ordering.
    const element = () => ({
      dataset: {}, append() {}, addEventListener() {}, querySelectorAll: () => [],
      setAttribute(name, value) { this[name] = value; },
      replaceChildren(...children) { this.children = children; }
    });
    const nodes = Object.fromEntries(ids.map(id => [id, element()]));
    const defaults = {kind: "graph", cell: "all", coverage: "all", query: ""};
    const fill = values => {
      for (const [id, value] of Object.entries(values)) nodes[id].value = value;
    };
    fill(defaults);
    const timers = [];
    runInNewContext(script, {
      window: {}, location: {hash: ""}, queueMicrotask, setTimeout: fn => timers.push(fn),
      document: {
        documentElement: element(), getElementById: id => nodes[id],
        createElement: element, querySelector: element, querySelectorAll: () => []
      },
      fetch: path => path === "/data.json" ?
        {ok: true, headers: {get: () => "application/json"}, json: () => data} : new Promise(() => {})
    });
    await new Promise(setImmediate);
    const results = () => [nodes["result-count"].children[0], nodes.page.children[0], nodes.gallery.children.length];
    const reset = async ({cancel = false, afterDefault} = {}) => {
      const event = {defaultPrevented: false};
      nodes.filters.onreset(event);
      await Promise.resolve();
      if (cancel) event.defaultPrevented = true;
      else {
        fill(defaults);
        afterDefault?.();
      }
      for (const run of timers.splice(0)) run();
    };
    const first = ["49 families", "1 / 9", 6];
    assert.deepEqual(results(), first);
    fill({kind: "all", query: "D0935"});
    nodes.filters.oninput();
    assert.deepEqual(results(), ["4 families", "1 / 1", 4]);
    await reset();
    assert.deepEqual(results(), first);
    await reset({afterDefault() {
      fill({kind: "integral"});
      nodes.filters.oninput();
      nodes.next.onclick();
    }});
    const second = ["99 families", "2 / 17", 6];
    assert.deepEqual(results(), second);
    await reset({cancel: true});
    assert.deepEqual(results(), second);
    await reset();
    assert.deepEqual(results(), first);
    // v112: the one engineering progress section to 21 Dec 2026, 16:50 UTC sits between the closed fold and the date stamps
    // of the current page with one stamp and one time element, no link, no count and the attribution by model name.
    const v112Section = v112Match[2];
    const v112Text = v112Section.replace(/<[^>]+>/g, " ").replace(/\s+/g, " ").trim();
    const idsV112 = [...pageV112.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    assert.equal(new Set(idsV112).size, idsV112.length);
    assert.ok(!/https?:\/\//.test(pageV112) && pageV112.length === page.length + v112Section.length);
    assert.ok(pageV112.indexOf('id="sources-answer"') < pageV112.indexOf('id="earlier-fold"') &&
      pageV112.indexOf('id="earlier-fold"') < pageV112.indexOf('id="engineering-progress"') &&
      pageV112.indexOf('id="engineering-progress"') < pageV112.indexOf('class="progress-dates"') &&
      pageV112.split("21 Dec 2026, 16:50 UTC").length === 2 && pageV112.split('<time datetime="2026-12-21T16:50Z">').length === 2 &&
      pageV112.split("Claude Opus 5.5").length === page.split("Claude Opus 5.5").length + 1 &&
      !/(?:2[2-9]|3[01]) Dec 2026|21 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|21 Dec 2026, 06:[1-5]\d/.test(pageV112.replace("21 Dec 2026, 16:50 UTC", "")));
    assert.ok(v112Text.startsWith("Engineering progress · to 21 Dec 2026, 16:50 UTC Unpublished tests on invented inputs · independent checks still needed") &&
      v112Text.endsWith("by GPT 6.3 Astra · a model name does not establish correctness") && v112Section.split("<li>").length === 7 &&
      !/<a |<img|<svg|<details|hidden|style=/.test(v112Section) &&
      !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|history|tasks?|legacy)\b/i.test(v112Text) &&
      !/\d/.test(v112Text.replace("21 Dec 2026, 16:50 UTC", "").replace("06:09 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")));
    // v113: the one engineering checks section to 21 Dec 2026, 20:27 UTC sits between the date stamps and the fixed-event lead
    // of the current page with one stamp and one time element, no link, no count and the attribution by model name.
    const v113Section = v113Match[2];
    const v113Text = v113Section.replace(/<[^>]+>/g, " ").replace(/\s+/g, " ").trim();
    const idsV113 = [...pageV113.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    assert.equal(new Set(idsV113).size, idsV113.length);
    assert.ok(!/https?:\/\//.test(pageV113) && pageV113.length === pageV112.length + v113Section.length);
    assert.ok(pageV113.indexOf('id="engineering-progress"') < pageV113.indexOf('class="progress-dates"') &&
      pageV113.indexOf('class="progress-dates"') < pageV113.indexOf('id="engineering-checks"') &&
      pageV113.indexOf('id="engineering-checks"') < pageV113.indexOf('id="progress-answer"') &&
      pageV113.split("21 Dec 2026, 20:27 UTC").length === 2 && pageV113.split('<time datetime="2026-12-21T20:27Z">').length === 2 &&
      pageV113.split("Claude Opus 5.5").length === pageV112.split("Claude Opus 5.5").length + 1 &&
      pageV113.split("GPT 6.3 Astra").length === pageV112.split("GPT 6.3 Astra").length + 1 &&
      !/(?:2[2-9]|3[01]) Dec 2026|21 Dec 2026, (?:2[1-3]:\d\d|20:(?:2[89]|[3-5]\d))/.test(pageV113));
    assert.ok(["They share one library for the scalar integrals, so agreement alone cannot settle the finite master values or higher orders.", "A missing transverse term can pass a test through the finite part and change the next term, which contributes when multiplied by a pole.", "The scalar test failed at its default settings and has no rigorous error bound.", "The original lower interface can silently drop a missing helicity or stop with a panic on an extra one.", "Its origin and any compensation further down are unresolved.", "leave precision near a rotated beam and checks of the inputs open.", "with some unnecessary refusals and extra checking cost.", "The grouped continuation to physical inputs is open.", "The proposed input checks for the lower interface are separate work, and independent reviews of the new parts are still needed.", "None of this gives a time for a full calculation.", "Local timings are not the run of one full point, and the earlier timed evidence on this page stands.", "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."].every(v => v113Text.split(v).length === 2));
    assert.ok(css.split("#engineering-checks, #engineering-checks * { line-height: 22px; }").length === 2 &&
      css.split("#engineering-checks").length === 3);
    // v114: one interface checks section after the fold with its scope, items, qualifications and whole-pixel lines.
    const v114Section = v114Match[2];
    assert.ok(pageV114.length === pageV113.length + v114Section.length && pageV114.split("21 Dec 2026, 23:45 UTC").length === 2 &&
      pageV114.split('<time datetime="2026-12-21T23:45Z">').length === 2 && !/(?:2[2-9]|3[01]) Dec 2026|21 Dec 2026, 23:(?:4[6-9]|5\d)/.test(pageV114) &&
      pageV114.split("Claude Opus 5.5").length === pageV113.split("Claude Opus 5.5").length + 1 &&
      pageV114.split('<p class="progress-dates">')[1].split("</p>")[0] === pageV113.split('<p class="progress-dates">')[1].split("</p>")[0] &&
      ["refuses numerical overflow, where an earlier guard could take inconsistent rows.", "A corrected copy of the lower package passed its own local checks.", "which stopped an earlier independent test from running unchanged.", "passed one series length silently and stopped with a panic on a shorter one.", "In exact text records a stated orientation could still be flipped through another path.", "The incoming massless spinors missed their precision targets at one invented point.", "printed a failed accuracy check near threshold and still returned values, as its independent review found.", "missed its resolution and controls and was refused.", "was inconclusive, and its first positive order stays unknown.", "withheld the product, since one finite term was unresolved.", "One generated coefficient table was checked at one synthetic geometry modulo one prime.", "It gives no reduction, overall normalization or checked physical sign.", "Fresh independent reviews of the new guards are still needed.", "Error spreads are estimates, not bounds.", "None of this gives a time for a full calculation.", "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."].every(v => v114Section.split(v).length === 2) &&
      !/<a |<img|<svg|<details|<summary|<button|<input|tabindex|hidden|style=/.test(v114Section));
    assert.ok(css.split("#engineering-interfaces, #engineering-interfaces * { line-height: 22px; }").length === 2 && css.split("#engineering-interfaces").length === 3);
    assert.ok(v113Text.startsWith("Engineering checks · to 21 Dec 2026, 20:27 UTC Engineering note · unpublished tests on invented inputs") &&
      v113Text.endsWith("by GPT 6.3 Astra · a model name does not establish correctness") && v113Section.split("<li>").length === 5 &&
      !/<a |<img|<svg|<details|<button|<input|tabindex|hidden|style=/.test(v113Section) &&
      !/;|:\s|\b(?:but|however|whereas|although|though|while|yet|despite|instead|rather|will|would|forecast|estimated|speed-?up|faster|validat\w*|accepted|released|proven|verified|private|complete[sd]?|completion|history|tasks?|legacy|steward|agent|account)\b/i.test(v113Text.replace("no graph credit", "")) &&
      !/\d/.test(v113Text.replace("21 Dec 2026, 20:27 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")));
    // v115: one precision and signs section after the fold and before the 23:45 section, with scope, items, qualifications and whole-pixel lines.
    const v115Section = v115Match[2];
    assert.ok(pageV115.length === pageV114.length + v115Section.length && pageV115.split("22 Dec 2026, 03:46 UTC").length === 2 &&
      pageV115.split("22 Dec 2026").length === 2 && pageV115.split('<time datetime="2026-12-22T03:46Z">').length === 2 &&
      !/(?:2[3-9]|3[01]) Dec 2026|22 Dec 2026, (?:0[4-9]|[12]\d):|22 Dec 2026, 03:(?:4[7-9]|5\d)/.test(pageV115) &&
      pageV115.split("Claude Opus 5.5").length === pageV114.split("Claude Opus 5.5").length + 1 &&
      pageV115.split("GPT 6.3 Astra").length === pageV114.split("GPT 6.3 Astra").length + 1 &&
      pageV115.split('<p class="progress-dates">')[1].split("</p>")[0] === pageV114.split('<p class="progress-dates">')[1].split("</p>")[0] &&
      pageV115.split("          </details>\n" + v115Section + '          <section class="pole-check" id="engineering-interfaces" ').length === 2 &&
      ["the number left once the divergent poles cancel", "was refused, since one finite term stayed unresolved.", "A refusal never stands in for a zero.", "That remaining integral still missed the requested precision at both tested geometries.", "because the poles can carry them into the finite answer.", "up to one overall phase at one invented point.", "The overall external sign is still undecided.", "even when it cancels in other products.", "so some returned terms exceeded it without a refusal.", "Still needed are one trusted signed handoff", "and a measured time for a full event.", "Error spreads are estimates, not bounds.", "None of this gives a time for a full calculation.", "The hold on physical output stays.", "The diagnostic count and all earlier results, dates and limits are unchanged."].every(v => v115Section.split(v).length === 2) &&
      !/<a |<img|<svg|<details|<summary|<button|<input|tabindex|hidden|style=/.test(v115Section));
    assert.ok(css.split("#engineering-precision, #engineering-precision * { line-height: 22px; }").length === 2 && css.split("#engineering-precision").length === 3 &&
      css.split("#engineering-interfaces, #engineering-interfaces * { line-height: 22px; }\n#engineering-precision, #engineering-precision * { line-height: 22px; }").length === 2);
    // v115a: each corrected label stands once, directly with its date, and the note keeps its whole scope line. Neither older label
    // nor another word for its age may return.
    assert.ok(pageV115.split('21 Dec 2026, 20:27 UTC</time></span></h3>\n            <p class="pole-scope">Engineering note · unpublished tests on invented inputs outside production · independent checks still open · no graph credit · no values shown</p>\n').length === 2 &&
      pageV115.split('<details class="progress-more" id="progress-notes">\n            <summary>Notes on the checks <span>· to 20 Dec 2026, 06:35 UTC</span></summary>\n').length === 2 &&
      datedLabels.every(([, label]) => pageV115.split(label).length === 2) && !/\b(?:newest|latest|most recent)\b/i.test(pageV115));
    for (const [stale, label] of datedLabels) assert.equal(publishedDigest(pageV115.replace(label, stale)), "");
    // v116: one note between the closed fold and the 03:46 UTC note, with the scope line of that note, its own date and nothing dated
    // later, the date row untouched, no link or fold inside and whole-pixel lines. Its two costs stand together directly before the
    // sentences that limit them to one component.
    const v116Section = v116Match[2];
    const v116Costs = "The reviewed F0 calculation took 4.7 to 5.7 CPU seconds for one test input and peaked at 18 MiB of memory. The separate export of exact inputs took 3 to 6 CPU seconds and is excluded, as is compilation. These are component costs only. They give no time for a full event and no basis to extrapolate to one.";
    const v116Faults = html => {
      const m = html.match(v116Re), faults = [];
      if (!html.includes('id="engineering-integrals"')) return ["missing"];
      if (!m) return ["chain"];
      const rest = m[2].replace("22 Dec 2026, 16:10 UTC</time>", "").replace('datetime="2026-12-22T16:10Z"', "").replace("Opus 5.5", "").replace("Opus 5.6", "").replace("GPT 6.3", "").replace(/<\/?h3[^>]*>/g, "");
      if (m[2].split("            <p class=\"pole-scope\">Unpublished engineering on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result</p>\n").length !== 2) faults.push("scope");
      if (m[2].split("</b> " + v116Costs + "</li>").length !== 2 || /\d/.test(rest.replace(v116Costs, "").replaceAll("F0", "")) || /\bevents?\b|\bspeed/i.test(rest.replace(v116Costs, ""))) faults.push("timing");
      return faults;
    };
    assert.deepEqual(v116Faults(pageV116), []);
    assert.ok(pageV116.length === pageV115.length + v116Section.length && pageV116.split("22 Dec 2026, 16:10 UTC").length === 2 && pageV116.split('<time datetime="2026-12-22T16:10Z">').length === 2 &&
      pageV116.split("22 Dec 2026").length === 3 && !/(?:2[3-9]|3[01]) Dec 2026|22 Dec 2026, (?:1[7-9]|2\d):|22 Dec 2026, 16:(?:1[1-9]|[2-5]\d)/.test(pageV116) &&
      pageV116.split("Claude Opus 5.6").length === pageV115.split("Claude Opus 5.6").length + 1 && !/\b(?:newest|latest|most recent)\b/i.test(pageV116) &&
      pageV116.split('<p class="progress-dates">')[1].split("</p>")[0] === pageV115.split('<p class="progress-dates">')[1].split("</p>")[0] &&
      new Set([...pageV116.matchAll(/ id="([^"]+)"/g)].map(m => m[1])).size === [...pageV116.matchAll(/ id="([^"]+)"/g)].length &&
      !/https?:\/\//.test(pageV116) && !/<a |<img|<svg|<details|<summary|<button|<input|tabindex|hidden|style=/.test(v116Section));
    assert.ok(css.split("#engineering-precision, #engineering-precision * { line-height: 22px; }\n#engineering-integrals, #engineering-integrals * { line-height: 22px; }").length === 2 && css.split("#engineering-integrals").length === 3);
    // Each fault is named by its own rule: no note, a stray sibling on either side, an older scope line, a cost told as the time of a full event.
    const stray = '          <p class="progress-lead">Stray.</p>\n';
    assert.deepEqual([pageV115, pageV116.replace(v116Section, stray + v116Section), pageV116.replace(v116Section, v116Section + stray),
      pageV116.replace("outside production · independent checks still open", "· independent checks still needed"),
      pageV116.replace("for one test input and", "for one full event and"), pageV116.replace("These are component costs only.", "This is the speed of a full event.")].map(v116Faults),
      [["missing"], ["chain"], ["chain"], ["scope"], ["timing"], ["timing"]]);
    console.log(JSON.stringify({offline: true, elements: ids.length, themes: choices, browser: "use --browser-script on a loaded page"}));
  }
}
