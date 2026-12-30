(() => {
  const root = document.documentElement;
  const preference = matchMedia("(prefers-color-scheme: dark)");
  let saved;
  try { saved = localStorage.getItem("report-theme"); } catch {}
  if (saved === "light" || saved === "dark") root.dataset.theme = saved;
  document.addEventListener("DOMContentLoaded", () => {
    const button = document.querySelector("#theme");
    const update = () => {
      const dark = root.dataset.theme ? root.dataset.theme === "dark" : preference.matches;
      button.setAttribute("aria-pressed", String(dark));
      button.title = dark ? "Use light mode" : "Use dark mode";
    };
    button.addEventListener("click", () => {
      root.dataset.theme = button.getAttribute("aria-pressed") === "true" ? "light" : "dark";
      try { localStorage.setItem("report-theme", root.dataset.theme); } catch {}
      update();
    });
    update();
    preference.addEventListener("change", update);
    button.hidden = false;

    // Links into the folded text open every fold around their target.
    const reveal = () => {
      const target = location.hash.length > 1 && document.getElementById(location.hash.slice(1));
      if (!target) return;
      for (let node = target; node; node = node.parentElement) if (node.tagName === "DETAILS") node.open = true;
      target.scrollIntoView();
    };
    addEventListener("hashchange", reveal);
    reveal();

    const stamp = Date.parse(document.querySelector("#as-of").dateTime);
    const age = () => {
      document.querySelector("#stale").hidden = Date.now() - stamp <= 36 * 3600 * 1000;
    };
    age();
    setInterval(age, 60000);
  });
})();
