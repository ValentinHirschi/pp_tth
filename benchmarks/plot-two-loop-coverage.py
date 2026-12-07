"""Plot the direct denominator embeddings from the signed graph inventories."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch


directory = Path(__file__).resolve().parent
measurements = json.loads((directory / "two-loop-planar-family-coverage.json").read_text())["measurements"]
selections = [
    ("native_qq_coupled", "qqbar_one_light", "Quark annihilation", "56 native coupled graphs"),
    ("native_gg_coupled", "gg_one_light", "Gluon fusion", "332 native coupled graphs"),
]
colours = ["#147168", "#cfd9db"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False})
figure, axes = plt.subplots(1, 2, figsize=(8.7, 4.4), sharey=True)
figure.subplots_adjust(left=.09, right=.97, bottom=.20, top=.72, wspace=.20)
figure.suptitle("Which light-quark graphs fit the published penta-box?",
                x=.09, y=.97, ha="left", fontsize=16, fontweight="bold", color="#24343b")
figure.legend(handles=[Patch(color=c, label=l) for c, l in zip(colours, [
    "Entire graph embeds in T₁", "Additional graph representatives"])],
    loc="upper left", bbox_to_anchor=(.08, .91), ncol=2, frameon=False)
for axis, (key, channel, title, subtitle) in zip(axes, selections):
    data = measurements[key]["coverage"][channel]
    totals = data["supplied_by_distinct_lines"]
    matched = data["with_embedding_by_distinct_lines"]
    for n in range(3, 9):
        count = totals.get(str(n), 0)
        bound = matched.get(str(n), 0)
        axis.barh(n, count, height=.64, color=colours[1])
        axis.barh(n, bound, height=.64, color=colours[0])
        if count:
            axis.text(count + max(totals.values()) * .025, n, f"{bound}/{count}",
                      ha="left", va="center", color="#24343b", fontsize=9)
    axis.set_xlim(0, max(totals.values())*1.30)
    axis.set_title(f"{title}\n{subtitle}", loc="left", fontsize=11, pad=9)
    axis.set_xlabel("Graph representatives")
    axis.grid(axis="x", alpha=.16)
    axis.set_axisbelow(True)
    axis.set_yticks(range(3, 9))
    axis.tick_params(axis="y", length=0)
axes[0].set_ylabel("Distinct loop denominators")
figure.text(.09, .045, "One closed light loop. External momenta are labelled. Each ratio is embedded / supplied.",
            fontsize=9, color="#43535a")
figure.savefig(directory / "two-loop-planar-family-coverage.png", dpi=180, facecolor="white")
