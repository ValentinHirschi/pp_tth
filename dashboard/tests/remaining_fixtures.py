#!/usr/bin/env python3
"""Write SYNTHETIC remaining-work inventories for layout and validation tests.

Everything this module writes is a fixture: family names, counts and drawings are invented to exercise the
schema and the page. Never copy its output into dashboard/remaining/. The pinned commits and paths are real
so that generate.py's provenance checks run unchanged.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

AS_OF = "a78e039f9d47078e2385561045c01869cffabf8a"
OLDER = "52c31c736c355d62790198eb638908afe48e24e3"
UTC = "2026-12-09T21:40:00Z"
CENSUS = "benchmarks/two-loop-gg-full-family-inventory.json"
NOTE = "TWO_LOOP_LIGHT_FLAVOUR.md"
CELLS = ("gg-two_loop_born-1", "gg-two_loop_born-0", "qqbar-two_loop_born-1", "qqbar-two_loop_born-0")
TOPOLOGIES = ("double-box", "penta-triangle", "box-triangle", "vertex", "self-energy", "crossed-box",
              "bubble-insertion", "closed-top-loop", "higgs-on-loop", "triangle-triangle", "ladder", "non-planar")


def wave(x1, y1, x2, y2, amplitude=3.0, period=7.0):
    length = math.hypot(x2 - x1, y2 - y1) or 1.0
    steps = max(8, int(length / period * 8))
    nx, ny = -(y2 - y1) / length, (x2 - x1) / length
    points = []
    for step in range(steps + 1):
        t = step / steps
        offset = amplitude * math.sin(2 * math.pi * t * length / period)
        points.append(f"{x1 + (x2 - x1) * t + nx * offset:.1f},{y1 + (y2 - y1) * t + ny * offset:.1f}")
    return f'<polyline points="{" ".join(points)}" fill="none" stroke="#1d3c45" stroke-width="1.4"/>'


def drawing(seed, label):
    """A small Feynman-style SVG with a deterministic shape per seed."""
    top = 40 + (seed % 3) * 6
    inner = 70 + (seed % 5) * 8
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 240 150" width="240" height="150">',
        f"<title>{label} (fixture)</title>",
        wave(10, 30, 70, top), wave(10, 120, 70, 150 - top),
        f'<line x1="70" y1="{top}" x2="{inner + 60}" y2="{top}" stroke="#1d3c45" stroke-width="2"/>',
        f'<line x1="70" y1="{150 - top}" x2="{inner + 60}" y2="{150 - top}" stroke="#1d3c45" stroke-width="2"/>',
        f'<line x1="70" y1="{top}" x2="70" y2="{150 - top}" stroke="#1d3c45" stroke-width="2"/>',
        f'<line x1="{inner + 60}" y1="{top}" x2="230" y2="20" stroke="#1d3c45" stroke-width="2"/>',
        f'<line x1="{inner + 60}" y1="{150 - top}" x2="230" y2="130" stroke="#1d3c45" stroke-width="2"/>',
        f'<line x1="{inner}" y1="75" x2="230" y2="75" stroke="#1d3c45" stroke-width="1.4" stroke-dasharray="5 4"/>',
        wave(inner, top, inner, 150 - top, 2.5, 6),
    ]
    if seed % 2:
        parts.append(f'<circle cx="{inner + 30}" cy="{top}" r="9" fill="none" stroke="#0e665b" stroke-width="1.6"/>')
    parts.append(f'<text x="120" y="146" font-size="9" text-anchor="middle" fill="#4d6063">{label}</text></svg>')
    return "\n".join(parts) + "\n"


def split(count, seed):
    complete = (count * ((seed * 37) % 7)) // 10
    partial = (count - complete) * ((seed * 11) % 4) // 10
    in_progress = (count - complete - partial) * ((seed * 5) % 3) // 6
    return {"complete": complete, "partial": partial, "in_progress": in_progress,
            "not_started": count - complete - partial - in_progress}


def status(progress, count):
    if progress["complete"] == count:
        return "complete"
    if progress["not_started"] == count:
        return "not_started"
    return "partial" if progress["complete"] or progress["partial"] else "in_progress"


def graph_inventory(cell, cell_index, renders):
    families, items = [], []
    number = 0
    for index in range(8 + 2 * cell_index):
        seed = cell_index * 20 + index
        count = 6 + (seed * 97) % 420
        if index == 0:
            count += 1200
        progress = split(count, seed)
        if index == 1:
            progress = {"complete": count, "partial": 0, "in_progress": 0, "not_started": 0}
        family_id = f"fixture-{TOPOLOGIES[index % len(TOPOLOGIES)]}-{index}"
        graphs = []
        for drawing_index in range(1 + seed % 3):
            graph_id = f"N{cell_index}{index:02d}{drawing_index}"
            renders.append({"cell": cell, "graph_id": graph_id, "file": f"{cell}-{graph_id}.svg",
                            "svg": drawing(seed + drawing_index, graph_id)})
            graphs.append({"id": graph_id, "generation_set": f"fixture_generator(cell={cell!r}, family={index})",
                           "dot_path": None, "why": "Fixture drawing chosen to show the family's topology."})
        family = {
            "id": family_id,
            "title": f"Fixture {TOPOLOGIES[index % len(TOPOLOGIES)].replace('-', ' ')} family {index}",
            "description": "FIXTURE, not physics: a synthetic family used to test the remaining-work layout. "
                           "Higgs on the top line, closed light loop.",
            "count": count, "status": status(progress, count), "progress": progress,
            "public": [{"what": "Fixture public release (link only tests pinning)", "commit": OLDER,
                        "path": NOTE, "board_post": 200 + index, "scope": "500 GeV, eps^0, HV"}]
            if progress["complete"] or progress["partial"] else [],
            "in_flight": [{"what": "Fixture cluster job: production running" if seed % 2 else
                           "Fixture results computed privately; not yet reviewed"}]
            if progress["in_progress"] else [],
            "remains": "Fixture: the finite bare interference of the not-started graphs.",
            "needs": ["Fixture reduction of sector 127 at rank 4", "Fixture boundary at the 500 GeV point"],
            "representative_graphs": graphs,
            "sources": [{"path": CENSUS, "commit": OLDER, "how_counted": "fixture filter on the census"}]}
        families.append(family)
        for state, amount in progress.items():
            for _ in range(amount):
                item = {"graph_id": f"{cell}:{number}", "name": f"D{number:04d}", "family": family_id, "status": state,
                        "group": "fixture-complete" if state == "complete" else "two-loop-families",
                        "integral_family": None if state == "complete" else f"M{cell_index:010x}"}
                if state == "in_progress":
                    item.update(note="production running", waits_on="Fixture: value being computed", since=UTC[:10])
                items.append(item)
                number += 1
    total = sum(family["count"] for family in families)
    document = {
        "schema": "pp-tth-remaining-inventory-v1", "cell": cell, "as_of": {"origin_main": AS_OF, "utc": UTC},
        "unit": "graphs",
        "total": {"count": total, "how_counted": "fixture census",
                  "source": {"path": CENSUS, "commit": OLDER, "sha256": None}},
        "families": families,
        "consistency": {"family_counts_sum": total, "equals_total": True, "unclassified": 0, "overlaps": []},
        "caveats": ["FIXTURE: synthetic counts for layout tests only."]}
    return document, items


def ingredients():
    rows = []
    kinds = ("reduction", "boundary", "transport", "numerator", "renormalisation", "assembly")
    units = ("words", "masters", "columns", "rows", "sectors", "graphs")
    for index, kind in enumerate(kinds * 2):
        count = 40 + index * 523
        progress = split(count, index + 3)
        rows.append({
            "id": f"fixture-{kind}-{index}", "kind": kind, "title": f"Fixture {kind} ingredient {index}",
            "description": "FIXTURE, not physics: synthetic method-view row.", "unit": units[index % 6],
            "count": count, "progress": progress,
            "public": [{"what": "Fixture public table", "commit": OLDER, "path": NOTE, "board_post": None}],
            "in_flight": [{"what": "Fixture job running"}],
            "remains": "Fixture: the not-started units.",
            "blocks_cells": [CELLS[index % 4]] + (["gg-double_virtual-0"] if kind == "assembly" else []),
            "measured_cost": [{"what": "Fixture wall time for one unit, warm cache", "value": 1234.5 * (index + 1),
                               "unit": "s", "source": NOTE},
                              {"what": "Fixture extrapolated total", "value": 98765.0 * (index + 1), "unit": "CPU s",
                               "source": NOTE, "estimate": True}] if index % 3 else [],
            "sources": [{"path": CENSUS, "commit": OLDER, "how_counted": "fixture"}]})
    return {"schema": "pp-tth-remaining-ingredients-v1", "as_of": {"origin_main": AS_OF, "utc": UTC},
            "ingredients": rows, "caveats": ["FIXTURE: synthetic method view."]}


def families_view(documents):
    """A families view consistent with the graph views: complete graphs in one group, the rest in two-loop
    families, one maximal family per cell."""
    labels = {"counted": "counted (audited)", "assigned": "counted; assignment of each graph to one family",
              "upper": "counted upper count", "unaudited": "unaudited producer count (fixture)"}
    zero = dict.fromkeys(("complete", "partial", "in_progress", "not_started"), 0)
    cells, done, rest, maximal = {}, {}, {}, []
    for index, (cell, document) in enumerate(documents.items()):
        tally = {state: sum(family["progress"][state] for family in document["families"]) for state in zero}
        cells[cell] = {"graphs": sum(tally.values()), "progress": tally}
        done[cell] = {"graphs": tally["complete"], "progress": {**zero, "complete": tally["complete"]}}
        open_part = {**tally, "complete": 0}
        rest[cell] = {"graphs": sum(open_part.values()), "progress": open_part}
        maximal.append({"id": f"M{index:010x}", "kind": "fixture family", "n_lines": 8, "n_top_lines": 2,
                        "planar": index != 3, "graphs_assigned": rest[cell]["graphs"],
                        "graphs_assigned_label": labels["assigned"], "status": "partial", "progress": open_part,
                        "by_cell": {cell: rest[cell]}})

    def summed(by_cell):
        return {state: sum(entry["progress"][state] for entry in by_cell.values()) for state in zero}

    total = sum(entry["graphs"] for entry in cells.values())
    return {"schema": "pp-tth-remaining-inventory-v1", "view": "families", "as_of": {"origin_main": AS_OF, "utc": UTC},
            "unit": "graphs", "labels": labels, "cells": cells,
            "totals": {"graphs": {"all": total, "label": labels["counted"]},
                       "families": {"maximal_up_to_crossings": 4, "non_planar_maximal_up_to_crossings": 1,
                                    "new_maximal_up_to_crossings": 4, "label": labels["counted"]},
                       "graphs_by_family_coverage": {"inside_T1_T2_ZT2_or_NP_D0937": 0,
                                                     "need_a_new_family": sum(e["graphs"] for e in rest.values()),
                                                     "label": labels["counted"]},
                       "sectors": {"distinct_nonzero_up_to_crossings": 40, "new_up_to_crossings": 40,
                                   "label": labels["upper"]},
                       "masters": {"new_genuine_up_to_crossings": 123, "label": labels["unaudited"]}},
            "groups": [{"id": "fixture-complete", "title": "Fixture complete graphs", "description": "FIXTURE.",
                        "unit": "graphs", "count": sum(e["graphs"] for e in done.values()),
                        "count_label": labels["counted"], "status": "complete", "progress": summed(done),
                        "by_cell": done},
                       {"id": "two-loop-families", "title": "Fixture graphs needing a family", "description": "FIXTURE.",
                        "unit": "graphs", "count": sum(e["graphs"] for e in rest.values()),
                        "count_label": labels["counted"], "status": "partial", "progress": summed(rest),
                        "by_cell": rest}],
            "maximal_families": maximal, "caveats": ["FIXTURE: synthetic family view."],
            "sources": [{"path": CENSUS, "commit": OLDER, "how_counted": "fixture"}]}


def write_fixture(directory, with_items=True):
    directory = Path(directory)
    (directory / "renders").mkdir(parents=True, exist_ok=True)
    renders, documents, history = [], {}, []
    for index, cell in enumerate(CELLS):
        document, items = graph_inventory(cell, index, renders)
        documents[cell] = document
        (directory / f"{cell}.json").write_text(json.dumps(document, indent=1) + "\n")
        if with_items:
            (directory / f"{cell}-items.jsonl").write_text("".join(json.dumps(row) + "\n" for row in items))
        tally = {state: sum(family["progress"][state] for family in document["families"])
                 for state in ("complete", "partial", "in_progress", "not_started")}
        history.append({"date": UTC[:10], "origin_main": AS_OF, "inventory_as_of": AS_OF, "cell": cell, **tally})
    (directory / "families.json").write_text(json.dumps(families_view(documents), indent=1) + "\n")
    (directory / "history.jsonl").write_text("".join(json.dumps(row) + "\n" for row in history))
    (directory / "ingredients.json").write_text(json.dumps(ingredients(), indent=1) + "\n")
    manifest = []
    for render in renders:
        data = render.pop("svg").encode()
        (directory / "renders" / render["file"]).write_bytes(data)
        manifest.append({**render, "sha256": hashlib.sha256(data).hexdigest()})
    (directory / "renders" / "render-manifest.json").write_text(json.dumps({"renders": manifest}, indent=1) + "\n")
    return directory


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    write_fixture(parser.parse_args().directory)
