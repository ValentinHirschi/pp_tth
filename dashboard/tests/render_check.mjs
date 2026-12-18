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
  const check = (condition, name) => {
    if (!condition) throw new Error(name + " at " + innerWidth + "px");
    assertions.push(name);
  };
  const fits = name => {
    const elems = all(".wrap, .route, .step, .component, .sample-table, .matrix, .family-card, .gap, " +
      ".overview, .fresh, .fixed, .brief, #filters, #bars, .coverage-link, #detail, .detail-part, .dialog-main");
    const overflow = elems.filter(e => e.offsetWidth && e.scrollWidth > e.clientWidth + 2);
    check(document.documentElement.scrollWidth <= innerWidth + 1 && !overflow.length,
      name + " width " + overflow.slice(0, 3).map(e => (e.id || e.className) + " " + e.scrollWidth + "/" + e.clientWidth).join(", "));
  };
  await document.fonts.ready;
  check(!one("#content").hidden && one("#asset-error").hidden && one("#load-error").hidden, "Loaded");
  check(text("#held") === "77 / 87" && text("#fixed-count") === "530 / 530", "Distinct events");
  check(text("#quick-time") === "381.751 µs" && text("#quick-open") === "1,547 graphs open", "Summary");
  check(all("#gap-pair img").every(e => e.alt.includes("HEPKit")) && all("#gap-pair img").length === 2, "HEPKit");
  for (const mode of ["reference", "published", "fresh"]) {
    click('[data-event="' + mode + '"]');
    check(all("#matrix-rows tr").length === 6 && all("#matrix-rows td").length === 18, mode + " cells");
    check(text("#matrix-rows tr:first-child td:last-child") ===
      {fresh: "Refused", reference: "Qualified", published: "Open"}[mode], mode + " total");
    check(all("#matrix-rows .central").length === 2 && text("#event-note").includes("after subtraction"), mode + " hard caveat");
    fits(mode);
  }
  one("#limits").open = true;
  one("#diagnostics").open = true;
  check(text("#diagnostics").includes("6.47 MiB") && text("#diagnostics").includes("No data"), "Measurement limits");
  check(text("#times").includes("376.831 µs") && text("#limits").includes("μ² = 1 GeV²"), "Scope");
  fits("Measurements");
  one("#limits").open = false;
  one("#diagnostics").open = false;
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
  click("#filters [type=reset]");
  await Promise.resolve();
  check(text("#result-count") === "49 families", "Reset");
  click(".coverage-link");
  check(one("#cell").value === "qqbar-1", "Census shortcut");
  change("#query", "D111");
  check(text("#result-count") === "1 family" && text(".family-card").includes("D111"), "Graph filter");
  click(".family-card");
  check(text("#detail-content .match").includes("D111"), "Matched drawing");
  click("#close");
  click("#filters [type=reset]");
  await Promise.resolve();
  const images = all("img");
  await Promise.all(images.map(img => img.decode()));
  check(images.length >= 14 && images.every(img => img.naturalWidth && img.src.startsWith("data:image/svg+xml")), "Decoded images");
  fits("Gallery");
  window.scrollTo(0, 0);
  return {width: innerWidth, height: innerHeight, assertions: assertions.length, images: images.length,
    overflow: document.documentElement.scrollWidth - innerWidth, alerts: all('[role="alert"]:not([hidden])').length};
}

if (typeof document === "undefined") {
  if (process.argv.includes("--browser-script")) {
    process.stdout.write("(" + checkPage.toString() + ")()");
  } else {
    const {default: assert} = await import("node:assert/strict");
    const {readFileSync} = await import("node:fs");
    const {createHash} = await import("node:crypto");
    const read = path => readFileSync(new URL("../" + path, import.meta.url));
    const page = read("index.html").toString();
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
    assert.equal(Object.keys(data.priority).length, 2);
    console.log(JSON.stringify({offline: true, elements: ids.length, browser: "use --browser-script on a loaded page"}));
  }
}
