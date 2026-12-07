#!/usr/bin/env python3
"""Reproduce the published comparisons for the first two-loop light-flavour benchmark."""
import json
from pathlib import Path

from matplotlib import pyplot as plt

root = Path(__file__).resolve().parent
mixed = json.loads((root / "two-loop-mixed-fermions.json").read_text())
poles = json.loads((root / "two-loop-light-poles.json").read_text())
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelcolor": "#253747", "text.color": "#172d3b",
                     "xtick.color": "#415563", "ytick.color": "#415563", "figure.facecolor": "white"})
fig, (a, b) = plt.subplots(2, 1, figsize=(8.6, 7.2), layout="constrained")
fig.suptitle("Two-loop light-flavour checks in top-pair + Higgs production",
             weight="bold", fontsize=16)

markers = [("o", "#007d78"), ("s", "#895629"), ("^", "#5068a1")]
signals = [("bare", -2), ("bare", -1), ("bare", 0), ("five_flavour_uv_ren", 0)]
points = [p for p in mixed["points"] if p["paper_C_lh"]]
a.axhspan(-1, 1, facecolor="#ebf2f1", zorder=0)
a.axhline(0, color="#a6b0b3", linewidth=1)
for i, (point, (mark, colour)) in enumerate(zip(points, markers)):
    observed = {(r["scheme"], r["power"]): r for r in point["paper_C_lh"]}
    residuals = [(observed[k]["calculated"] - observed[k]["published"]) /
                 observed[k]["published_absolute_uncertainty"] for k in signals]
    a.scatter([j + (i - 1) * .07 for j in range(4)], residuals, marker=mark, color=colour,
              s=52, zorder=3, label=f"Point {i+1}")
a.set_title(r"Quark channel, mixed light–top coefficient $C_{lh}$", loc="left", weight="bold", fontsize=13)
a.set_xticks(range(4), [r"Bare $\epsilon^{-2}$", r"Bare $\epsilon^{-1}$",
                        "Bare finite", "UV-renormalized finite"])
a.set_xlim(-.35, 3.35)
a.set_ylim(-1.35, 1.6)
a.set_ylabel("Difference / published uncertainty")
a.legend(loc="lower left", ncol=3, frameon=False, fontsize=9)
a.grid(axis="y", alpha=.2)
a.set_xlabel("Agarwal et al. · shaded band is one quoted uncertainty")

b.set_title(r"Both channels, full coefficient linear in $n_l$ in the two-loop poles",
            loc="left", weight="bold", fontsize=13)
for ch, offset, mark, colour, label in [("qqbar", -.07, "o", "#007d78", r"$q\bar q$"),
                                        ("gg", .07, "s", "#a4442f", r"$gg$")]:
    items = sorted((r for r in poles["channels"] if r["channel"] == ch), key=lambda r: r["point"])
    b.scatter([i + offset for i in range(len(items))],
              [max(r["difference_over_born"]) for r in items], marker=mark, color=colour, s=60, label=label)
b.set_yscale("log")
b.set_ylim(2e-11, 1e-7)
b.set_xticks(range(4), ["Point 1", "Point 2", "Point 3", "Point 4"])
b.set_ylabel("Largest pole difference / Born")
b.set_xlabel("Chen et al. · four Laurent poles per channel and point")
b.grid(axis="y", alpha=.25)
b.legend(frameon=False, ncol=2, loc="upper left")
fig.savefig(root / "two-loop-light-validation.png", dpi=150, bbox_inches="tight")
