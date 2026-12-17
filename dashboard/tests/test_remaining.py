#!/usr/bin/env python3
"""Schema tests for the remaining-work block: a synthetic fixture must pass, each broken copy must fail.

Run from the repository root:  python3 -B -m unittest dashboard/tests/test_remaining.py
The fixtures are synthetic (see remaining_fixtures.py) and are written to a temporary directory only.
"""

import hashlib
import importlib.util
import json
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import remaining_fixtures as fixtures  # noqa: E402

spec = importlib.util.spec_from_file_location("dashboard_generate", HERE.parent / "generate.py")
generate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(generate)
MILESTONES = json.loads((HERE.parent / "data.json").read_bytes())["milestones"]


class RemainingSchema(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = fixtures.write_fixture(Path(self.temporary.name) / "remaining")

    def tearDown(self):
        self.temporary.cleanup()

    def edit(self, name, change):
        path = self.directory / name
        document = json.loads(path.read_text())
        change(document)
        path.write_text(json.dumps(document))

    def build(self):
        return generate.build_remaining(self.directory, MILESTONES)

    def rejects(self, pattern):
        with self.assertRaisesRegex(ValueError, pattern):
            self.build()

    def test_fixture_is_valid(self):
        block = self.build()
        self.assertEqual([cell["cell"] for cell in block["cells"]], list(fixtures.CELLS))
        for cell in block["cells"]:
            self.assertEqual(sum(cell["tally"].values()), cell["total"]["count"])
            ratios = [generate.coverage_key(family) for family in cell["families"]]
            self.assertEqual(ratios, sorted(ratios), "families must be least complete first")
            for family in cell["families"]:
                self.assertTrue(all(graph["drawn"] and block["drawings"][graph["id"]].startswith("<svg")
                                    for graph in family["representative_graphs"]))
                self.assertEqual(len(family["graphs"]), family["count"])
                self.assertNotIn("ledger_key", json.dumps(family["in_flight"]))
        overview = {row["cell"]: row for row in block["overview"]}
        self.assertEqual(len(overview), 6)
        for row in MILESTONES:
            if row["observable"] != "two_loop_born":
                continue
            if row["status"] == "complete":
                self.assertIsNone(overview[row["id"]]["tally"], "complete cells carry no unpinned count")
            else:
                self.assertEqual(sum(overview[row["id"]]["tally"].values()), overview[row["id"]]["total"])
        self.assertEqual(len(block["one_loop_square"]), 6)
        self.assertEqual(len(block["history"]), 4)
        self.assertEqual(len(block["families"]["maximal_families"]), 4)
        self.assertEqual({wait["cell"] for wait in block["double_virtual"]},
                         {row["id"] for row in MILESTONES if row["observable"] == "double_virtual"
                          and row["status"] != "complete"})
        self.assertEqual(block["as_of"]["origin_main"], fixtures.AS_OF)

    def test_milestones_are_not_changed(self):
        before = json.dumps(MILESTONES, sort_keys=True)
        self.build()
        self.assertEqual(json.dumps(MILESTONES, sort_keys=True), before)

    # Overlapping families
    def test_recorded_overlap(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["consistency"]["overlaps"].append(["a", "b"]))
        self.rejects("no overlaps")

    def test_graph_in_two_families_items(self):
        path = self.directory / "gg-two_loop_born-0-items.jsonl"
        lines = path.read_text().splitlines()
        first, last = json.loads(lines[0]), json.loads(lines[-1])
        last["graph_id"] = first["graph_id"]
        path.write_text("\n".join(lines[:-1] + [json.dumps(last)]) + "\n")
        self.rejects("listed twice")

    def test_representative_graph_in_two_families(self):
        def change(document):
            document["families"][1]["representative_graphs"][0]["id"] = \
                document["families"][0]["representative_graphs"][0]["id"]
        self.edit("qqbar-two_loop_born-1.json", change)
        self.rejects("families overlap")

    def test_duplicate_family_id(self):
        self.edit("qqbar-two_loop_born-0.json", lambda d: d["families"][1].update(id=d["families"][0]["id"]))
        self.rejects("duplicate family id")

    # Counts that do not sum
    def test_family_counts_do_not_partition_total(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["total"].update(count=d["total"]["count"] + 1))
        self.rejects("family counts sum to")

    def test_progress_does_not_sum_to_count(self):
        def change(document):
            document["families"][0]["progress"]["not_started"] += 1
        self.edit("gg-two_loop_born-0.json", change)
        self.rejects("progress sums to")

    def test_items_disagree_with_progress(self):
        def change(document):
            progress = document["families"][2]["progress"]
            progress["complete"], progress["not_started"] = progress["complete"] + 1, progress["not_started"] - 1
        self.edit("qqbar-two_loop_born-1.json", lambda d: (change(d), d["families"][2].update(status="partial")))
        self.rejects("items table disagrees")

    def test_ingredient_progress(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][0].update(count=d["ingredients"][0]["count"] + 5))
        self.rejects("progress sums to")

    # Missing or unpinned sources
    def test_family_without_source(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][3].update(sources=[]))
        self.rejects("at least one pinned source")

    def test_total_without_source(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["total"].pop("source"))
        self.rejects("expected a source object")

    def test_untracked_source_path(self):
        self.edit("qqbar-two_loop_born-0.json",
                  lambda d: d["families"][0]["sources"][0].update(path="checks/private/items.jsonl"))
        self.rejects("is not tracked")

    def test_short_commit(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][1]["sources"][0].update(commit="52c31c7"))
        self.rejects("full 40-hex commit")

    def test_source_newer_than_inventory(self):
        def change(document):
            document["as_of"]["origin_main"] = fixtures.OLDER
            document["total"]["source"]["commit"] = fixtures.AS_OF
        self.edit("gg-two_loop_born-1.json", change)
        self.rejects("not an ancestor")

    def test_wrong_sha256(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["total"]["source"].update(sha256="0" * 64))
        self.rejects("sha256 does not match")

    def test_private_source_alone_is_not_enough(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0].update(sources=[
            {"path": "checks/private/items.jsonl", "commit": None, "how_counted": "private recount"}]))
        self.rejects("at least one pinned source")

    def test_private_source_is_counted_not_linked(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0]["sources"].append(
            {"path": "checks/private/items.jsonl", "commit": None, "how_counted": "private recount"}))
        cell = next(cell for cell in self.build()["cells"] if cell["cell"] == "gg-two_loop_born-1")
        family = next(family for family in cell["families"] if family["private_sources"])
        self.assertNotIn("checks/private/items.jsonl", json.dumps(family))

    def test_path_shorthand(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][0]["public"][0].update(
            path="{TWO_LOOP_LIGHT_FLAVOUR,README}.md; benchmarks/"))
        row = self.build()["ingredients"]["rows"][0]
        self.assertEqual([item["path"] for item in row["public"][0]["paths"]],
                         ["TWO_LOOP_LIGHT_FLAVOUR.md", "README.md", "benchmarks"])

    def test_unbalanced_brace(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][0]["public"][0].update(path="{README.md"))
        self.rejects("unbalanced braces")

    def test_glob_is_not_a_path(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][0]["public"][0].update(path="benchmarks/*.json"))
        self.rejects("is not tracked")

    def test_ingredient_cost_without_source(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][1]["measured_cost"][0].pop("source"))
        self.rejects("missing text 'source'")

    # Vocabulary and structure
    def test_unknown_status(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0].update(status="done"))
        self.rejects("unknown status")

    def test_status_contradicts_progress(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0].update(status="complete"))
        self.rejects("contradicts its progress")

    def test_unknown_blocked_cell(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][0]["blocks_cells"].append("gg-everything-9"))
        self.rejects("blocks unknown cells")

    def test_cost_unit(self):
        self.edit("ingredients.json", lambda d: d["ingredients"][1]["measured_cost"][0].update(unit="hours"))
        self.rejects("expected a finite value")

    def test_inventory_for_complete_cell(self):
        (self.directory / "gg-two_loop_born-2.json").write_text("{}")
        self.rejects("unexpected inventory files")

    def test_missing_cell(self):
        (self.directory / "qqbar-two_loop_born-0.json").unlink()
        self.rejects("missing graph view")

    # Tags, notes and labels
    def test_flight_tags(self):
        cells = self.build()["cells"]
        tags = {tag for cell in cells for family in cell["families"] for tag in family["tags"]}
        self.assertEqual(tags, {"in_review", "in_production"})

    def test_item_note_only_in_progress(self):
        path = self.directory / "qqbar-two_loop_born-1-items.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        row = next(row for row in rows if row["status"] == "not_started")
        row["note"] = "production running"
        path.write_text("".join(json.dumps(item) + "\n" for item in rows))
        self.rejects("in-progress graph carries")

    def test_item_private_note(self):
        path = self.directory / "qqbar-two_loop_born-1-items.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        row = next(row for row in rows if row["status"] == "in_progress")
        row["note"] = "see the private handoff"
        path.write_text("".join(json.dumps(item) + "\n" for item in rows))
        self.rejects("in-progress graph carries")

    def rewrite_items(self, cell, change):
        path = self.directory / f"{cell}-items.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        change(rows)
        path.write_text("".join(json.dumps(item) + "\n" for item in rows))

    def test_items_carry_group_family_and_wait(self):
        graphs = [graph for cell in self.build()["cells"] for family in cell["families"] for graph in family["graphs"]]
        self.assertTrue(all("group" in graph and "integral_family" in graph for graph in graphs))
        waiting = [graph for graph in graphs if graph["status"] == "in_progress"]
        self.assertTrue(waiting and all(graph["waits_on"] and graph["since"] for graph in waiting))
        self.assertFalse(any("waits_on" in graph for graph in graphs if graph["status"] in ("complete", "not_started")))

    def test_in_progress_graph_needs_wait(self):
        def change(rows):
            row = next(row for row in rows if row["status"] == "in_progress")
            del row["waits_on"], row["since"]
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("says what it waits on")

    def test_wait_needs_date(self):
        def change(rows):
            next(row for row in rows if row["status"] == "in_progress")["since"] = "10 Dec"
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("waits_on and since")

    def test_complete_graph_does_not_wait(self):
        def change(rows):
            next(row for row in rows if row["status"] == "complete").update(waits_on="Fixture review", since="2026-12-10")
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("complete and not-started graphs do not")

    def test_wait_without_task_keys(self):
        def change(rows):
            next(row for row in rows if row["status"] == "in_progress")["waits_on"] = "review TASK-1234 in the ledger"
        self.rewrite_items("qqbar-two_loop_born-1", change)
        with self.assertRaises(ValueError):
            self.build()

    def test_integral_family_only_for_two_loop_families(self):
        def change(rows):
            next(row for row in rows if row["status"] == "complete")["integral_family"] = "M0000000003"
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("integral family is given exactly")

    def test_group_must_match_families_view(self):
        def change(rows):
            row = next(row for row in rows if row["status"] == "not_started")
            row["integral_family"] = "M0000000000"
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("disagree with families.json")

    def test_group_all_or_none(self):
        def change(rows):
            del rows[0]["group"], rows[0]["integral_family"]
        self.rewrite_items("qqbar-two_loop_born-1", change)
        self.rejects("every graph or none")

    def test_exact_zero_group_needs_public_record_to_complete(self):
        def change(document):
            group = document["groups"][0]
            group["exact_zero"] = True
        self.edit("families.json", change)
        self.rejects("exact zeros without a public record stay not started")

    def detail_families(self, change=None):
        """Give every fixture maximal family its title, states, order of attack and inventory families."""
        members = {}
        for cell in fixtures.CELLS:
            for line in (self.directory / f"{cell}-items.jsonl").read_text().splitlines():
                row = json.loads(line)
                if row.get("integral_family"):
                    members.setdefault(row["integral_family"], {}).setdefault(cell, {}).setdefault(row["family"], 0)
                    members[row["integral_family"]][cell][row["family"]] += 1

        def details(document):
            unaudited = document["labels"]["unaudited"]
            for step, row in enumerate(document["maximal_families"], 1):
                cell = next(iter(row["by_cell"]))
                items = [json.loads(line) for line in (self.directory / f"{cell}-items.jsonl").read_text().splitlines()]
                sample = next(item for item in items if item.get("integral_family") == row["id"])
                row.update(title=f"Fixture family {step}", reduction={"state": "pilot" if step == 1 else "not started", "detail": "Fixture."},
                           masters={"state": "plan", "detail": "Fixture.", "label": unaudited,
                                    "counts": {"masters_one_per_function_class": 3, "new_genuine_masters": 1,
                                               "sector_classes_nonzero": 2, "shared_with_published_T1_T2_ZT2": 2}},
                           in_flight=[{"what": "Fixture audit of the master counts", "since": "2026-12-10"}], completed=[],
                           unlocks={"order_step": step, "graphs_newly_unlocked": 5, "label": unaudited},
                           representative_graph={"id": sample["graph_id"], "name": sample["name"], "cell": cell},
                           inventory_families=members[row["id"]])
            if change:
                change(document)
        self.edit("families.json", details)

    def test_integral_family_details(self):
        self.detail_families()
        view = self.build()["families"]
        self.assertTrue(all(family["title"] and family["reduction"]["state"] for family in view["maximal_families"]))
        self.assertEqual(view["maximal_families"][0]["reduction"]["state"], "pilot")

    def test_integral_family_state_vocabulary(self):
        self.detail_families(lambda d: d["maximal_families"][0]["reduction"].update(state="nearly done"))
        self.rejects("reduction.state must be one of")

    def test_integral_family_masters_stay_unaudited(self):
        self.detail_families(lambda d: d["maximal_families"][0]["masters"].update(label="counted"))
        self.rejects("unaudited label until an audit")

    def test_integral_family_flight_is_plain(self):
        self.detail_families(lambda d: d["maximal_families"][0]["in_flight"].append({"what": "job 1234567 on the cluster", "since": "2026-12-10"}))
        self.rejects("plain prose with a since date")

    def test_integral_family_inventory_must_match_items(self):
        def change(document):
            row = document["maximal_families"][0]
            cell = next(iter(row["inventory_families"]))
            family = next(iter(row["inventory_families"][cell]))
            row["inventory_families"][cell][family] += 1
        self.detail_families(change)
        with self.assertRaisesRegex(ValueError, "do not add up|disagree with the per-graph table"):
            self.build()

    def test_integral_family_details_all_or_none(self):
        self.detail_families(lambda d: d["maximal_families"][1].pop("title"))
        self.rejects("every maximal family or none")

    PIPELINE_LABEL = "States come only from public commits; a stage is \"not started\" unless a public record says otherwise."

    def test_family_pipeline_defaults_to_not_started(self):
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": []}))
        view = self.build()["families"]
        steps = [family["unlocks"]["order_step"] for family in view["maximal_families"]]
        self.assertEqual(steps, sorted(steps))
        self.assertEqual({stage["state"] for family in view["maximal_families"] for stage in family["pipeline"]["stages"].values()},
                         {"not started"})
        self.assertEqual(len(view["pipeline_file"]["rows"]), len(view["maximal_families"]))

    def test_family_pipeline_state_needs_public_commit(self):
        def change(document):
            family = document["maximal_families"][0]["id"]
            document["pipeline"] = {"label": self.PIPELINE_LABEL, "records": [
                {"family": family, "stage": "reduction", "state": "partial", "what": "Fixture reduction", "commit": None, "path": None}]}
        self.detail_families(change)
        self.rejects("every state needs a public commit")

    def test_family_pipeline_state_vocabulary(self):
        def change(document):
            family = document["maximal_families"][0]["id"]
            document["pipeline"] = {"label": self.PIPELINE_LABEL, "records": [
                {"family": family, "stage": "reduction", "state": "pilot", "what": "Fixture reduction"}]}
        self.detail_families(change)
        self.rejects("sets the state partial or public")

    def test_family_pipeline_order_numbers_each_family_once(self):
        def change(document):
            document["maximal_families"][1]["unlocks"]["order_step"] = 1
            document["pipeline"] = {"label": self.PIPELINE_LABEL, "records": []}
        self.detail_families(change)
        self.rejects("number the families 1 to")

    def test_family_pipeline_stage_ids_and_titles(self):
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": []}))
        stages = self.build()["families"]["pipeline_file"]["stages"]
        self.assertEqual([stage["id"] for stage in stages], ["numerators", "reduction", "differential_equations", "boundary"])
        self.assertEqual(stages[1]["title"], "Combined reduction")
        self.assertIn("numerator-coupled", stages[1]["meaning"])

    def strategy(self, *items):
        return {"title": "Combined reduction", "summary": "Fixture strategy summary.", "items": list(items)}

    PUBLIC_ITEM = {"id": "select-once", "title": "Select once", "text": "Fixture public item.", "basis": "public",
                   "public": [{"what": "Fixture public note", "commit": fixtures.OLDER, "path": fixtures.NOTE, "board_post": None}]}
    FLIGHT_ITEM = {"id": "coupled", "title": "Coupled", "text": "Fixture item in flight.", "basis": "not yet public"}

    def test_family_pipeline_strategy_is_published(self):
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [],
                                                          "strategy": self.strategy(self.PUBLIC_ITEM, self.FLIGHT_ITEM)}))
        view = self.build()["families"]
        strategy = view["pipeline_file"]["strategy"]
        self.assertEqual(view["pipeline"]["strategy"], strategy)
        self.assertEqual([item["basis"] for item in strategy["items"]], ["public", "not yet public"])
        self.assertEqual(strategy["items"][0]["public"][0]["commit"], fixtures.OLDER)
        self.assertNotIn("public", strategy["items"][1])
        self.assertEqual({stage["state"] for family in view["maximal_families"] for stage in family["pipeline"]["stages"].values()},
                         {"not started"})

    def test_family_pipeline_strategy_public_item_needs_commit(self):
        item = dict(self.PUBLIC_ITEM, public=[])
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
        self.rejects("cites at least one public commit")

    def test_family_pipeline_strategy_flight_item_cites_nothing(self):
        item = dict(self.FLIGHT_ITEM, public=self.PUBLIC_ITEM["public"])
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
        self.rejects("not yet public cites no public record")

    def test_family_pipeline_strategy_basis_vocabulary(self):
        item = dict(self.FLIGHT_ITEM, basis="private")
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
        self.rejects("basis must be one of")

    def test_family_pipeline_strategy_is_plain(self):
        # Rejected inputs are assembled so that this file itself carries no label or address literal.
        for text in ("Measured in job 4242 on the cluster.", "Ask " + "M" * 2 + " for the table.", "Write to someone" + chr(64) + "example.org."):
            with self.subTest(text=text):
                item = dict(self.FLIGHT_ITEM, text=text)
                self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
                self.rejects("plain prose, no account labels")

    def test_family_pipeline_strategy_allows_cell_names(self):
        item = dict(self.FLIGHT_ITEM, text="gg nₗ¹ has 362 of 443 graphs complete; q q̄ nₗ¹ 87 of 87.")
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
        self.assertEqual(self.build()["families"]["pipeline"]["strategy"]["items"][0]["text"], item["text"])

    def test_family_pipeline_strategy_summary_line_is_published(self):
        # Optional track and headline feed the summary card at the top of the page; items without them stay valid.
        item = dict(self.FLIGHT_ITEM, track="LiveRed vs PreRed", headline="MPFR at 256 bits passes 24 of 24 random points.")
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [],
                                                          "strategy": self.strategy(self.PUBLIC_ITEM, item)}))
        view = self.build()["families"]
        items = view["pipeline"]["strategy"]["items"]
        self.assertNotIn("headline", items[0])
        self.assertEqual((items[1]["track"], items[1]["headline"]), (item["track"], item["headline"]))
        self.assertEqual(view["pipeline_file"]["strategy"]["items"][1]["headline"], item["headline"])

    def test_family_pipeline_strategy_summary_line_is_short(self):
        for key, text in (("track", "t" * 25), ("headline", "h" * 201)):
            with self.subTest(key=key):
                item = dict(self.FLIGHT_ITEM, **{key: text})
                self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
                self.rejects(f"{key} must be at most")

    def test_family_pipeline_strategy_summary_line_is_plain(self):
        # Assembled at run time, like the inputs above, so this file carries no scheduler word or label literal.
        for key, text in (("headline", "Measured in " + "jo" + "b 4242 on the " + "clus" + "ter."), ("track", "M" * 2 + " track"),
                          ("headline", "Write to someone" + chr(64) + "example.org.")):
            with self.subTest(key=key, text=text):
                item = dict(self.FLIGHT_ITEM, **{key: text})
                self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
                self.rejects("plain prose, no account labels")

    def test_family_pipeline_strategy_summary_line_is_text(self):
        item = dict(self.FLIGHT_ITEM, headline=42)
        self.detail_families(lambda d: d.update(pipeline={"label": self.PIPELINE_LABEL, "records": [], "strategy": self.strategy(item)}))
        with self.assertRaises(ValueError):
            self.build()

    def test_ledger_key_not_published(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][2]["in_flight"].append(
            {"what": "Fixture job running", "ledger_key": "secret-ledger-key"}))
        self.assertNotIn("secret-ledger-key", json.dumps(self.build()))

    # History
    def test_history_must_match_counts(self):
        path = self.directory / "history.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        rows[-1]["complete"] += 1
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        self.rejects("newest line")

    def test_history_appends(self):
        path = self.directory / "history.jsonl"
        older = [dict(json.loads(line), date="2026-12-01", complete=0) for line in path.read_text().splitlines()]
        path.write_text("".join(json.dumps(row) + "\n" for row in older) + path.read_text())
        self.assertEqual(len(self.build()["history"]), 8)
        changes = self.build()["history_changes"]
        self.assertEqual(len(changes), 8)
        first, second = changes[0], changes[4]
        self.assertIsNone(first["change"])
        self.assertEqual(second["change"]["complete"], second["complete"])
        self.assertEqual(second["cell"], first["cell"])

    def test_history_repeat_is_rejected(self):
        path = self.directory / "history.jsonl"
        lines = path.read_text().splitlines()
        repeat = dict(json.loads(lines[0]), date="2026-12-11")
        path.write_text(path.read_text() + json.dumps(repeat) + "\n")
        self.rejects("append only when its counts or its inventory change")

    def test_history_legacy_repeats_collapse(self):
        path = self.directory / "history.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        legacy = [dict(row, origin_main=next(iter(generate.LEGACY_REPEATS))) for row in rows]
        path.write_text("".join(json.dumps(row) + "\n" for row in rows + legacy))
        block = self.build()
        self.assertEqual(len(block["history"]), 2 * len(rows))
        self.assertEqual(len(block["history_changes"]), len(rows))
        self.assertTrue(all(entry["lines"] == 2 for entry in block["history_changes"]))

    def test_history_required(self):
        (self.directory / "history.jsonl").unlink()
        self.rejects("missing history")

    # Families view
    def test_families_cell_mismatch(self):
        self.edit("families.json", lambda d: d["cells"]["gg-two_loop_born-1"]["progress"].update(
            complete=d["cells"]["gg-two_loop_born-1"]["progress"]["complete"] + 1,
            not_started=d["cells"]["gg-two_loop_born-1"]["progress"]["not_started"] - 1))
        self.rejects("disagrees with its graph view")

    def test_families_masters_need_unaudited_label(self):
        self.edit("families.json", lambda d: d["totals"]["masters"].update(label=d["labels"]["counted"]))
        self.rejects("unaudited producer-count label")

    def audited(self, d, **changes):
        d["labels"]["audited_upper"] = "upper count (independent audit of the producer count: confirmed with corrections)"
        d["totals"]["masters"].update(label=d["labels"]["audited_upper"], audit=dict({
            "record": "audit.json", "sha256": "a" * 64, "verdict": "confirmed with corrections", "statement": "At most 120.",
            "estimate": "about 110-118", "new_genuine_upper": 120, "factorised_upper": 5, "in_published_families": 20,
            "not_in_published_upper": 100, "first_families_for_half": 3, "first_families_masters_upper": 40,
            "elliptic_flag_classes": 2, "not_checked": ["Late families were not sampled."]}, **changes))

    def test_families_master_audit_accepted(self):
        self.edit("families.json", lambda d: self.audited(d))
        data = self.build()
        audit = data["families"]["totals"]["masters"]["audit"]
        self.assertEqual((audit["new_genuine_upper"], audit["not_checked"]), (120, ["Late families were not sampled."]))

    def test_families_master_audit_needs_its_label(self):
        def change(d):
            self.audited(d)
            d["totals"]["masters"]["label"] = d["labels"]["unaudited"]
        self.edit("families.json", change)
        self.rejects("audited_upper")

    def test_families_master_audit_cannot_exceed_producer(self):
        self.edit("families.json", lambda d: self.audited(d, new_genuine_upper=124))
        self.rejects("exceeds the producer")

    def test_families_master_audit_says_what_it_did_not_check(self):
        self.edit("families.json", lambda d: self.audited(d, not_checked=[]))
        self.rejects("did not check")

    def test_families_assigned_label(self):
        self.edit("families.json", lambda d: d["maximal_families"][0].update(graphs_assigned_label="counted"))
        self.rejects("assigned")

    def test_families_groups_partition(self):
        self.edit("families.json", lambda d: d["groups"][0].update(count=d["groups"][0]["count"] + 1))
        self.rejects("progress sums to|counts sum to")

    def test_maximal_families_partition(self):
        def change(document):
            family = document["maximal_families"][0]
            family["graphs_assigned"] += 1
            family["progress"]["not_started"] += 1
            next(iter(family["by_cell"].values()))["graphs"] += 1
            next(iter(family["by_cell"].values()))["progress"]["not_started"] += 1
        self.edit("families.json", change)
        self.rejects("counts sum to")

    # Drawings
    def test_listed_missing_drawing(self):
        manifest = json.loads((self.directory / "renders/render-manifest.json").read_text())
        document = json.loads((self.directory / "gg-two_loop_born-1.json").read_text())
        family = document["families"][0]
        gone = {graph["id"] for graph in family["representative_graphs"]}
        manifest["renders"] = [entry for entry in manifest["renders"] if entry["graph_id"] not in gone]
        (self.directory / "renders/render-manifest.json").write_text(json.dumps(manifest))
        (self.directory / "renders/missing.json").write_text(json.dumps({"reason": "fixture", "graphs": sorted(gone)}))
        block = self.build()
        self.assertEqual(block["missing_drawings"]["graphs"], sorted(gone))
        shown = next(item for cell in block["cells"] for item in cell["families"] if item["id"] == family["id"])
        self.assertFalse(any(graph["drawn"] for graph in shown["representative_graphs"]))

    def test_missing_list_with_render(self):
        manifest = json.loads((self.directory / "renders/render-manifest.json").read_text())
        graph = manifest["renders"][0]["graph_id"]
        (self.directory / "renders/missing.json").write_text(json.dumps({"reason": "fixture", "graphs": [graph]}))
        self.rejects("has a render but is listed")

    def test_unused_render(self):
        manifest = json.loads((self.directory / "renders/render-manifest.json").read_text())
        extra = dict(manifest["renders"][0], graph_id="N-unused", cell=None)
        manifest["renders"].append(extra)
        (self.directory / "renders/render-manifest.json").write_text(json.dumps(manifest))
        self.rejects("belong to no representative")

    def test_missing_render(self):
        self.edit("renders/render-manifest.json", lambda d: d["renders"].pop(0))
        self.rejects("no unique HEPKit render")

    def unsafe(self, svg, pattern):
        manifest = json.loads((self.directory / "renders/render-manifest.json").read_text())
        entry = manifest["renders"][0]
        (self.directory / "renders" / entry["file"]).write_text(svg)
        entry["sha256"] = None
        (self.directory / "renders/render-manifest.json").write_text(json.dumps(manifest))
        self.rejects(pattern)

    def test_svg_script(self):
        self.unsafe('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1 1"><script>alert(1)</script></svg>',
                    "<script> is not allowed")

    def test_svg_external_reference(self):
        self.unsafe('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
                    'viewBox="0 0 1 1"><use xlink:href="https://example.org/a.svg#g"/></svg>', "not allowed")

    def test_svg_event_handler(self):
        self.unsafe('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1 1" onload="x()"/>', "not allowed")

    def test_svg_external_style(self):
        self.unsafe('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1 1"><style>@import url(x.css);</style>'
                    '</svg>', "external or active")

    def test_svg_needs_viewbox(self):
        self.unsafe('<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"/>', "viewBox")

    # Graph names are per cell (board review finding 1): a name in a cell's text must be that cell's graph.
    def graph_in(self, cell, family_index, which=0):
        names = [json.loads(line) for line in (self.directory / f"{cell}-items.jsonl").read_text().splitlines()]
        family = json.loads((self.directory / f"{cell}.json").read_text())["families"][family_index]["id"]
        rows = [row for row in names if row["family"] == family]
        return rows[which]

    def test_name_not_in_cell_list(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0].update(remains="Graph D9999 needs a reduction."))
        self.rejects("D9999 is not in the list of gg-two_loop_born-1")

    def test_name_of_other_family_needs_declaration(self):
        other = self.graph_in("gg-two_loop_born-1", 1)
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0].update(remains=f"Shares a basis with {other['name']}."))
        self.rejects("declare the graph it means")
        self.edit("gg-two_loop_born-1.json", lambda d: d.update(graph_references=[
            {"name": other["name"], "cell": "gg-two_loop_born-1", "graph_id": other["graph_id"], "why": "test"}]))
        self.build()

    def test_qualified_name_resolves_in_named_cell(self):
        other = self.graph_in("gg-two_loop_born-1", 0)
        self.edit("qqbar-two_loop_born-0.json", lambda d: d["families"][0].update(
            remains=f"Analogue of gg nₗ¹ graph {other['name']}."))
        self.rejects("declare the graph it means")
        wrong = self.graph_in("gg-two_loop_born-1", 0, 1)
        self.edit("qqbar-two_loop_born-0.json", lambda d: d.update(graph_references=[
            {"name": other["name"], "cell": "gg-two_loop_born-1", "graph_id": wrong["graph_id"], "why": "test"}]))
        self.rejects("is not graph")
        self.edit("qqbar-two_loop_born-0.json", lambda d: d.update(graph_references=[
            {"name": other["name"], "cell": "gg-two_loop_born-1", "graph_id": other["graph_id"], "why": "test"}]))
        self.build()

    def test_unused_declaration(self):
        other = self.graph_in("gg-two_loop_born-1", 1)
        self.edit("gg-two_loop_born-1.json", lambda d: d.update(graph_references=[
            {"name": other["name"], "cell": "gg-two_loop_born-1", "graph_id": other["graph_id"], "why": "test"}]))
        self.rejects("unused names")

    def test_names_inside_file_names_are_not_references(self):
        self.edit("gg-two_loop_born-1.json", lambda d: d["families"][0]["needs"].append(
            "see benchmarks/two-loop-D9999-planar-daughters.json"))
        self.build()

    def test_families_view_names_must_be_qualified(self):
        self.edit("families.json", lambda d: d["groups"][0].update(description="Contains D0001."))
        self.rejects("must be qualified")


class Drawings(unittest.TestCase):
    def test_compact_svg_rounds_and_strips(self):
        svg = '<svg viewBox="0 0 10.04 5.96">\n  <!-- note -->\n  <path d="M1.2345 -0.04L3.96 4.0"/>\n</svg>'
        self.assertEqual(generate.compact_svg(svg), '<svg viewBox="0 0 10 6"><path d="M1.2 0L4 4"/></svg>')

    def test_split_drawings(self):
        data = {"snapshot": {"revision": "a" * 40}, "remaining": {"drawings": {"b": "<svg/>", "a": "<svg/>"}}}
        data, drawings = generate.split_drawings(data)
        self.assertEqual(data["remaining"], {"drawing_ids": ["a", "b"]})
        self.assertEqual(drawings["revision"], "a" * 40)


class LiveRedSchema(unittest.TestCase):
    """Schema, plain-prose, terminology and HEPKit drawing_id validation for dashboard/livered.json."""

    def setUp(self):
        self.raw = json.loads((HERE.parent / "livered.json").read_bytes())
        self.drawings = set(json.loads((HERE.parent / "drawings.json").read_bytes())["drawings"])

    def test_committed_livered_is_valid(self):
        out = generate.build_livered(self.raw, self.drawings)
        self.assertEqual(out["schema"], "pp-tth-livered-v1")
        self.assertEqual(len(out["pipeline_stages"]), 6)
        self.assertGreaterEqual(len(out["tracks"]), 7)
        self.assertGreaterEqual(len(out["topologies"]), 2)

    def test_rejects_forbidden_camel_livered(self):
        bad = json.loads(json.dumps(self.raw))
        bad["subtitle"] = "Comparison with live" + "Red timing."
        with self.assertRaisesRegex(ValueError, "forbidden terminology"):
            generate.build_livered(bad, self.drawings)

    def test_rejects_127_bit_misnomer(self):
        bad = json.loads(json.dumps(self.raw))
        bad["topologies"][1]["title"] = "Non-planar 127" + "-bit benchmark"
        with self.assertRaisesRegex(ValueError, "forbidden terminology"):
            generate.build_livered(bad, self.drawings)

    def test_rejects_scheduler_or_account_words(self):
        for text in ("Measured in " + "jo" + "b 9999.", "Contact someone" + chr(64) + "example.org", "Ask " + "M" * 2 + " now"):
            with self.subTest(text=text):
                bad = json.loads(json.dumps(self.raw))
                bad["pipeline_footnote"] = text
                with self.assertRaisesRegex(ValueError, "plain prose required"):
                    generate.build_livered(bad, self.drawings)

    def test_rejects_unknown_drawing_id(self):
        bad = json.loads(json.dumps(self.raw))
        bad["topologies"][0]["drawing_id"] = "0" * 32
        with self.assertRaisesRegex(ValueError, "not in remaining drawings"):
            generate.build_livered(bad, self.drawings)

    def test_rejects_invalid_track_status(self):
        bad = json.loads(json.dumps(self.raw))
        bad["tracks"][0]["status"] = "archived"
        with self.assertRaisesRegex(ValueError, "status must be one of"):
            generate.build_livered(bad, self.drawings)

    def test_committed_programme_progress_and_milestones(self):
        out = generate.build_livered(self.raw, self.drawings)
        prog = out["programme_progress"]
        self.assertEqual(len(prog["pillars"]), 4)
        self.assertLessEqual({p["status"] for p in prog["pillars"]}, set(generate.PROGRAMME_STATUSES))
        self.assertIn("public", {p["status"] for p in prog["pillars"]})
        data = json.loads((HERE.parent / "data.json").read_bytes())
        complete = sum(c["tally"]["complete"] for c in data["remaining"]["cells"])
        total = sum(c["total"]["count"] for c in data["remaining"]["cells"])
        self.assertEqual(prog["pillars"][0]["metric"], f"{complete:,} / {total:,}")
        ms = out["recent_milestones"]
        self.assertGreaterEqual(len(ms["items"]), 6)
        self.assertLessEqual(len(ms["items"]), 12)
        self.assertEqual({item["status"] for item in ms["items"]}, {"public", "certified", "active"})
        self.assertEqual(sum(1 for item in ms["items"] if item["status"] in ("active", "review")), 2)

    def test_committed_livered_headline_is_certified_track_1pd(self):
        out = generate.build_livered(self.raw, self.drawings)
        kpi = {k["id"]: k for k in out["kpis"]}
        self.assertEqual(kpi["livered-t1"]["value"], "47.025 s/pt")
        self.assertIn("60.406 s/pt mean", kpi["livered-t1"]["secondary"])
        self.assertIn("251.69 core-h", kpi["livered-t1"]["cost_15k"])
        self.assertEqual(kpi["livered-s127"]["value"], "41.64 s/pt")
        tracks = {t["id"]: t for t in out["tracks"]}
        self.assertIn("PROMOTED", tracks["track-1p-d"]["review"])
        self.assertIn("PROMOTE_TRACK_1PD", out["accuracy_strip"][0]["detail"])
        self.assertEqual(tracks["track-1p-d"]["status"], "done")
        text = json.dumps(out, ensure_ascii=False)
        for unpromoted in ("53.615", "79.102", "329.59", "0.6592", "51.131", "63.734"):
            self.assertNotIn(unpromoted, text)
        card = next(c for c in out["closing_path"]["cards"] if c["id"] == "d0937-card")
        labels = [m["label"] for m in card["metrics"]]
        self.assertIn("Stage 4B: exact Pm(255) = 142", labels)

    def test_programme_progress_rejects_bad_status(self):
        bad = json.loads(json.dumps(self.raw))
        bad["programme_progress"]["pillars"][0]["status"] = "draft"
        with self.assertRaisesRegex(ValueError, "status must be one of"):
            generate.build_livered(bad, self.drawings)

    def test_programme_progress_rejects_out_of_range_pct(self):
        bad = json.loads(json.dumps(self.raw))
        bad["programme_progress"]["pillars"][0]["progress_pct"] = 105.0
        with self.assertRaisesRegex(ValueError, "progress_pct must be between 0 and 100"):
            generate.build_livered(bad, self.drawings)

    def test_programme_progress_rejects_non_https_external_link(self):
        bad = json.loads(json.dumps(self.raw))
        bad["programme_progress"]["pillars"][3]["external_links"][0]["url"] = "http://example.org/pr"
        with self.assertRaisesRegex(ValueError, "expected public HTTPS URL"):
            generate.build_livered(bad, self.drawings)

    def test_programme_progress_rejects_forbidden_prose(self):
        bad = json.loads(json.dumps(self.raw))
        bad["programme_progress"]["pillars"][3]["delta"] = "127" + "-bit speedup on live" + "Red"
        with self.assertRaisesRegex(ValueError, "forbidden terminology"):
            generate.build_livered(bad, self.drawings)

    def test_recent_milestones_rejects_bad_status(self):
        bad = json.loads(json.dumps(self.raw))
        bad["recent_milestones"]["items"][0]["status"] = "pending"
        with self.assertRaisesRegex(ValueError, "status must be one of"):
            generate.build_livered(bad, self.drawings)

    def test_recent_milestones_rejects_bad_utc(self):
        bad = json.loads(json.dumps(self.raw))
        bad["recent_milestones"]["items"][0]["utc"] = "2026-12-13 10:00:00"
        with self.assertRaisesRegex(ValueError, "UTC offset"):
            generate.build_livered(bad, self.drawings)

    def test_recent_milestones_rejects_non_https_link(self):
        bad = json.loads(json.dumps(self.raw))
        linked = next(item for item in bad["recent_milestones"]["items"] if item.get("links"))
        linked["links"][0]["url"] = "javascript:alert(1)"
        with self.assertRaisesRegex(ValueError, "expected public HTTPS URL"):
            generate.build_livered(bad, self.drawings)


class DashboardV77(unittest.TestCase):
    """Dashboard v77 (17 Dec 2026): snapshot at the v76 record 6affd531, latest science change a41bf4eb still named beside it.
    The live review's two timing corrections: no blanket "first, with setup" column, each cost row names its own setup, its
    first call in a fresh process, its later or shared-process calls and what its time covers (table and phone labels), the
    earlier 77-term setup 0.093 s shown apart from A 140.237 s and B 140.600 s, the 0.137 s rebuild a component, the triangle
    coefficient times extensions only, and the six direct contour refusals split into two cold processes and four calls in one
    changed-event process. The latest resident 77-term run leads the card (A 191.036 s with internal setup, B 192.568 s, A again
    185.230 s, F refused, whole command and child CPU discrepancy), with dated review limits, a qualified crossline8 core, drawing
    id validation and a larger drawing view. No status, count or drawing moves.

    v76 (17 Dec 2026): snapshot at the v75 record 2a84bcfa, latest science change a41bf4eb named beside it; one
    changing-momenta q q̄ nₗ¹ card (what works and what does not, three kinds of timing, measured first and warm costs with their
    process and outcome, never added, why no full cost, dated progress by topic, kept constraints); four dated rows added to the
    timing history; a gallery jump index with back links and a drawing status line with retry; larger gallery captions on phones.
    No status, count or drawing moves.

    v75 (17 Dec 2026): every family slot drawn at first view (49 cell families and 99 maximal integral families,
    215 representative positions, 214 distinct graphs, 117 drawings added with their HEPKit validation), the science snapshot at
    a41bf4eb (q11, q44, lower orders and finalizer 0.5.2 public and diagnostic), the measured 81 / 87 q q̄ run on one core with the
    failed 1 TeV event kept, a dated timing history, and no status or count moves. The oldest method-only timeline row (503a5c3b)
    gives way.

    v74: the public crossline8 (c707613) and its Taylor-series engine 4d1f13b4 beside the published core; one
    dated 66 / 87 q q̄ driver run on two changed events at the fixed masses (older kernels, five groups), the reusable parts timed
    one by one on one core and never added up, the kept misses, generic gg open, the 58 / 87 timing kept as history, and no
    status or count moves. The oldest method-only timeline row (df713e48) gives way.

    v73: the published fixed-mass q q̄ nₗ¹ core 7a9d2cea (mₜ = 173.3 GeV, m_H = 125 GeV, exact intake of
    changing kinematics, signed 87-term input and assembly, no amplitude) beside one dated direct diagnostic run of 58 / 87 bare
    terms on two changed events, timed inside the driver; the 36-graph run stays separate and no status or count moves.

    v72: record of the method-only source 9f9503bd (bare 2⟨B|M_G⟩ of 36 of the 87 q q̄ nₗ¹ graphs, the light
    s-channel subset, evaluated as grouped units at momenta read from a raw event file; one piece, no channel total, no graph
    credit), shown beside the fresh-point card with one measured shared-host run of that exact source and its scope; and the
    v71 live review item D1-O1 (the two visible 530 / 530 strategy headlines and the summary row name archived 500 GeV).

    v71: record of the method-only benchmark 083de07e (bare, reference-dependent single-graph values of a 72-graph
    gg light-loop subset at the stored 1 TeV event; no channel total, no graph credit) and the owner's clarity question: why
    530 / 530 nₗ¹ graphs at the archived 500 GeV event give no time at a new point (nₗ¹ by-event block, every 530 / 530
    qualified as archived 500 GeV only, no generic arbitrary-point wording).

    v70: record of the method-only benchmark a82b18c7 (equal-mass one- and two-loop vacuum seeds at the single
    fixed point ε = 1/10, D = 19/5, unit mass; no graph, bank, event, transport or Laurent credit), the v69 live review items
    D1-O1 (hard cross named on its 1 TeV rows), D1-O2 (legend items wrap below 380 px) and D1-O3 (introducing revision on the
    six sector215_upstream sources); the counts and their as_of stamps stay at the v66 recount of 78b22701.

    v69: record of two method releases, 503a5c3b (nₗ¹ one-loop × one-loop hard cross at the stored 1 TeV
    event, per light flavour, μ = mₜ evaluated and μ² = 1 GeV² by analytic transport) and a38d966f (conditional gg FamId
    D3009 regression: replay of a stored reduction, D3009 exact against a historical shared-input reference, D1314
    modular), neither moving a graph; the counts, inventories, their as_of stamps and history stay at the v66 recount of
    78b22701.

    v68: record of the method-only benchmark df713e48 (four analytic one-mass two-loop masters at one fixed
    spacelike point; no graph, bank, event or transport credit).

    v66: recount of 78b22701 (+7 n_l^0 graphs in one release since 8603879a, all not started -> complete:
    2,935 / 4,482 = 65.5%, open 1,547; the bank9 graphs q q-bar D608, D618 (M57ae364f57) and D611, D619 (M1419379e1b) and gg D2694
    (M57ae364f57) and D2687, D2695 (M1419379e1b)), the q q-bar leading N_c^2 figure 196 / 214 unchanged by stable-id join (none of the
    four q q-bar graphs is in the set), the release disclosures (fit agreement is not physical precision, no independent IBP
    extraction, no physical sums), as_of stamps not ahead of the commit, the v65 n_l^1 combined double virtual at 500 GeV preserved,
    and every certified headline unchanged."""

    REVISION = "cd731f8d2f23c3e7d84a01282865d0edee833b9c"  # snapshot revision (v84: the dashboard-only v83 record)
    LATEST_SCIENCE = "e2930e396b1d469234ac588443145b99c392e3b4"  # latest science change (v78, q11 update), the published evaluator
    TAYLOR = "4d1f13b4c73a4d4a6d9aa9acdd90da062c70a900"  # crossline8 Taylor engine (v74)
    PACKAGES = {"q11": "8e1c17005faec2f2791c150f82e3f596b96d0bd5", "q44": "2e69d54be8e02a0a99f2808facb3a92534363568",
                "lower": "84482b78a10a46ba3ba49d813f04de9b97a8824c", "finalize": "a41bf4ebf5297ff64d41cb3cdf29c41241d8809a"}
    CROSSLINE8 = "c707613892b355b59c8734080a817de73fe93b88"  # crossline8 source (v74)
    CROSSLINE8_PACKAGE = "benchmarks/qqbar-nl1-livered/crossline8"
    CORE = "7a9d2cea5020a38352794b6fb760fda1fe0d24e5"  # q q̄ nₗ¹ fixed-mass core (v73)
    CORE_PACKAGE = "benchmarks/qqbar-nl1-livered/core"
    Q36 = "9f9503bd3add8f23d9d91291155e619c545b65e2"  # q q̄ 36-graph s-channel subset (v72, method only)
    GG72 = "083de07e1ad5da12541dfa69f8230fea396b097a"  # gg 72-graph light-loop subset at 1 TeV (v71, method only)
    Q36_PACKAGE = "benchmarks/qqbar-light-s-channel36"
    VACUUM = "a82b18c7bf96bd68aedd49892ba2b6fdecf67290"  # equal-mass vacuum seeds (v70, method only)
    GG72_PACKAGE = "benchmarks/gg-light-massless72-1tev"
    FAMID = "a38d966febd12d065500c2386fbd244a2adc7217"  # conditional gg FamId D3009 regression (v69)
    UPSTREAM = "23dafc0d3593a32896de8660479a5f4883549fe0"  # introducing revision of reduction/sector215_upstream (v70 D1-O3)
    VACUUM_PACKAGE = "benchmarks/equal-mass-vacuum-seeds"
    HARD_CROSS_ROW = "One-loop × one-loop hard cross · 1 TeV · "  # v70 D1-O1 row prefix
    CROSS = "503a5c3bd3480669aef17515ed349cea353e9dd1"  # nₗ¹ one-loop × one-loop hard cross at 1 TeV (v69)
    ANALYTIC = "df713e482119cd9cef4ef01ea2789f56aa46e6f0"  # four analytic masters (v68, method only)
    COUNT = "78b22701685f146ab3b0193ca6c8c2a45b0f1474"  # last commit that moved a graph count (v66)
    METHOD_PACKAGE = "benchmarks/analytic-four-masters"
    CROSS_PACKAGE = "benchmarks/nl1-1tev-hard-one-loop-cross"
    FAMID_PACKAGE = "benchmarks/gg-famid-d3009-regression"
    V65_SCIENCE = "8603879a5959237a2a2ed0b19e977650368f10c6"
    V64_COUNT = "bfee8d2e4cdb336afbb43ccd86118f0d82980b38"
    DV_PACKAGE = "benchmarks/nl1-archived500-double-virtual"
    RELEASES = [  # package, release commit, {integral family: (gg, q q-bar)}, negative controls
        ("benchmarks/bank9-m57ae-m14193-7graphs", "78b22701", {"M57ae364f57": (1, 2), "M1419379e1b": (2, 2)}, 60),
    ]
    CELLS = {"gg-two_loop_born-1": [443, 0, 0, 0], "gg-two_loop_born-0": [1954, 1, 0, 1358],
             "qqbar-two_loop_born-1": [87, 0, 0, 0], "qqbar-two_loop_born-0": [451, 0, 0, 188]}
    FAMILIES = {"M57ae364f57": (93, 144), "M1419379e1b": (12, 32)}
    COMMIT = "https://github.com/ValentinHirschi/pp_tth/commit/"

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.livered = json.loads((self.root / "livered.json").read_bytes())
        self.families = json.loads((self.root / "remaining" / "families.json").read_bytes())
        self.items = {item["id"]: item for item in self.livered["recent_milestones"]["items"]}
        self.pillars = {p["id"]: p for p in self.livered["programme_progress"]["pillars"]}
        self.moves = [json.loads((HERE.parents[1] / pkg / "catalogue_entries.json").read_bytes())["dashboard_moves"]
                      for pkg, *_ in self.RELEASES]

    def test_revision_sources_and_timestamps(self):
        catalogue = json.loads((self.root / "catalogue.json").read_bytes())
        pipeline = json.loads((self.root / "family-pipeline.json").read_bytes())
        for doc in (catalogue, self.data["snapshot"], pipeline, json.loads((self.root / "drawings.json").read_bytes())):
            self.assertEqual(doc["revision"], self.REVISION)
        self.assertEqual(self.pillars["public-graphs"]["status_label"], "Public · 78b22701")
        sources = {s.get("path"): s.get("revision") for s in catalogue["sources"]}
        for f in ("README.md", "expected/outputs.sha256"):
            self.assertEqual(sources[f"{self.METHOD_PACKAGE}/{f}"], self.ANALYTIC)
        for f in ("README.md", "targets.json", "results/authors_1tev.json", "results/archived500.json"):
            self.assertEqual(sources[f"{self.CROSS_PACKAGE}/{f}"], self.CROSS)
        for f in ("README.md", "00_criteria_freeze.json"):
            self.assertEqual(sources[f"{self.FAMID_PACKAGE}/{f}"], self.FAMID)
        for f in ("README.md", "expected/outputs.sha256"):
            self.assertEqual(sources[f"{self.VACUUM_PACKAGE}/{f}"], self.VACUUM)
        for f in ("README.md", "ADDENDUM.md", "results/checks-1tev.json", "results/tampers.json", "REPRODUCTION.json"):
            self.assertEqual(sources[f"{self.GG72_PACKAGE}/{f}"], self.GG72)
        for f in ("README.md", "scripts/reproduce.sh", "fixtures/E683-raw.json", "fixtures/D683x-raw.json"):
            self.assertEqual(sources[f"{self.Q36_PACKAGE}/{f}"], self.Q36)
        for f in ("README.md", "docs/vector-input.md", "docs/group-callbacks.md", "docs/conventions.md"):
            self.assertEqual(sources[f"{self.CORE_PACKAGE}/{f}"], self.CORE)
        self.assertEqual(sources[f"{self.CROSSLINE8_PACKAGE}/README.md"], self.TAYLOR)
        for name, commit in self.PACKAGES.items():
            self.assertEqual(sources[f"benchmarks/qqbar-nl1-livered/{name}/README.md"], commit)
        for pkg, commit, *_ in self.RELEASES:
            self.assertTrue(sources[f"{pkg}/README.md"].startswith(commit))
        for f in ("README.md", "results.json"):
            self.assertEqual(sources[f"{self.DV_PACKAGE}/{f}"], self.V65_SCIENCE)
        stamps = [self.families["as_of"], pipeline["as_of"]] + [
            json.loads((self.root / "remaining" / f"{c}.json").read_bytes())["as_of"] for c in ("gg-two_loop_born-0", "qqbar-two_loop_born-0")]
        self.assertTrue(all(s["origin_main"] == self.COUNT for s in stamps))  # v68 to v71 move no graph: stamps stay at v66
        self.assertEqual(len({s["utc"] for s in stamps}), 1)
        self.assertGreater(self.livered["updated_utc"], stamps[0]["utc"])
        science = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.REVISION], capture_output=True, text=True)
        if science.returncode == 0:
            self.assertGreaterEqual(self.livered["updated_utc"], science.stdout.strip().replace("+00:00", "Z"))
            self.assertEqual(self.data["snapshot"]["timestamp"], science.stdout.strip().replace("+00:00", "Z"))
        head = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%H %cI", "--", "dashboard/livered.json"],
                              capture_output=True, text=True)
        if head.returncode == 0 and head.stdout.strip():
            sha, when = head.stdout.split()
            if subprocess.run(["git", "-C", str(self.root), "diff", "--quiet", sha, "--", "dashboard/livered.json"]).returncode == 0:
                self.assertLessEqual(self.livered["updated_utc"], when.replace("+00:00", "Z"))

    def test_count_2935_and_leading_colour(self):
        cells = {c["cell"]: [c["tally"][k] for k in ("complete", "partial", "in_progress", "not_started")]
                 for c in self.data["remaining"]["cells"]}
        self.assertEqual(cells, self.CELLS)
        complete = sum(v[0] for v in cells.values())
        total = sum(c["total"]["count"] for c in self.data["remaining"]["cells"])
        self.assertEqual((complete, total, total - complete, f"{complete / total:.1%}"), (2935, 4482, 1547, "65.5%"))
        self.assertEqual(self.families["totals"]["graphs"]["open_now"], 1547)
        g = self.pillars["public-graphs"]
        self.assertEqual((g["metric"], g["percent_text"], g["progress_pct"]), ("2,935 / 4,482", "65.5%", 65.5))
        self.assertEqual(g["external_links"][0]["url"], self.COMMIT + self.COUNT)
        for value in ("1,951 → 1,954", "447 → 451", "530 / 530 (100.0%) COMPLETE"):
            self.assertIn(value, g["delta"])
        for value in ("60 / 60", "196 / 214 = 91.6%", "90 → 93 / 144", "8 → 12 / 32", "D608 (FamHeavy) and D618 (FamId)",
                      "D611 (FamId) and D619 (FamHeavy)", "none of the four q q̄ graphs is in the set", "not physical precision",
                      "no independent IBP extraction"):
            self.assertIn(value, g["details"][0])
        self.assertIn("196 / 214 = 91.6%", self.livered["programme_progress"]["subtitle"])
        self.assertIn("1,547 open nₗ⁰ graphs (gg 1,359 incl. 1 partial, q q̄ 188)", g["details"][3])
        self.assertTrue(g["details"][2].startswith("+4 at bfee8d2e"))
        history = [json.loads(line) for line in (self.root / "remaining" / "history.jsonl").read_text().splitlines()]
        self.assertEqual([(h["origin_main"], h["cell"], h["complete"], h["not_started"]) for h in history[-2:]],
                         [(self.COUNT, "gg-two_loop_born-0", 1954, 1358), (self.COUNT, "qqbar-two_loop_born-0", 451, 188)])
        self.assertEqual(history[-3]["origin_main"], self.V64_COUNT)
        self.assertEqual(sum(r[3] for r in self.RELEASES), 60)

    def test_recount_by_stable_id_in_release_order(self):
        before, applied, keys = 2928, [], {}
        rows = {cell: {r["graph_id"]: r for r in map(json.loads, (self.root / "remaining" / f"{cell}-items.jsonl").read_text().splitlines())}
                for cell in ("gg-two_loop_born-0", "qqbar-two_loop_born-0")}
        for (pkg, commit, fams, _), moves in zip(self.RELEASES, self.moves):
            self.assertEqual(set(moves["families"]), set(fams))
            self.assertEqual(moves["new_graph_count"], sum(sum(v) for v in fams.values()))
            self.assertEqual(moves["public_two_loop"]["complete_before"], before)
            self.assertEqual(set(moves.get("applies_after", [])), set(applied))
            before, applied = moves["public_two_loop"]["complete_after"], applied + [pkg]
            seen = {f: [0, 0] for f in fams}
            for g in moves["graphs"]:
                self.assertNotIn((g["cell"], g["stable_id"]), keys)
                r = rows[g["cell"]][g["stable_id"]]
                self.assertEqual((r["status"], r["name"]), ("complete", g["display_name"]))
                self.assertEqual(g["integral_family"], r["integral_family"])
                self.assertNotIn("waits_on", r)
                keys[(g["cell"], g["stable_id"])] = r["integral_family"]
                seen[r["integral_family"]][g["cell"].startswith("qqbar")] += 1
            self.assertEqual({f: tuple(v) for f, v in seen.items()}, fams)
        self.assertEqual((before, len(keys)), (2935, 7))
        self.assertEqual(sum(k[0] == "gg-two_loop_born-0" for k in keys), 3)
        mx = {f["id"]: f for f in self.families["maximal_families"]}
        for fid, (done, total) in self.FAMILIES.items():
            self.assertEqual(mx[fid]["progress"], {"complete": done, "partial": 0, "in_progress": 0, "not_started": total - done})
            self.assertEqual(mx[fid]["status"], "partial")
            self.assertEqual((mx[fid]["reduction"]["state"], mx[fid]["masters"]["state"]), ("pilot", "pilot"))
            self.assertIn(f"for the {done} public graphs", mx[fid]["reduction"]["detail"])
            self.assertIn(f"the other {total - done} graphs are not started", mx[fid]["reduction"]["detail"])
            self.assertEqual(mx[fid]["completed"][-1]["commit"][:8], "78b22701")
        self.assertEqual(mx["M57ae364f57"]["by_cell"]["qqbar-two_loop_born-0"]["progress"]["complete"], 10)
        pipeline = json.loads((self.root / "family-pipeline.json").read_bytes())
        self.assertEqual({r["family"]: r["graph_values"]["complete"] for r in pipeline["rows"] if r["family"] in self.FAMILIES},
                         {f: v[0] for f, v in self.FAMILIES.items()})
        gview = json.loads((self.root / "remaining" / "gg-two_loop_born-0.json").read_bytes())
        qview = json.loads((self.root / "remaining" / "qqbar-two_loop_born-0.json").read_bytes())
        for view in (gview, qview):
            b9 = [p for f in view["families"] for p in f.get("public", []) if "bank9-m57ae-m14193" in p["path"]]
            self.assertEqual(len(b9), 2)
            for p in b9:
                self.assertIn("zero repository overlap", p["scope"])
                self.assertIn("60 negative controls", p["what"])
                self.assertIn("order+4 overrun control not applicable", p["scope"])
                self.assertIn("not physical precision", p["scope"])
                self.assertIn("no independent IBP extraction", p["scope"])

    def test_bank9_release_disclosures(self):
        pkg = HERE.parents[1] / self.RELEASES[0][0]
        if not (pkg / "results.json").is_file():
            self.skipTest("benchmark package not checked out")
        r = json.loads((pkg / "results.json").read_bytes())
        d = r["disclosures"]
        self.assertEqual(r["verdict"].split(":")[0], "7/7 certified")
        self.assertEqual((r["producer_model"], r["reviewer_models"]), ("Claude Opus 5.5", ["Gemini 4 Neon"]))
        self.assertIn("not a physical precision", d["precision_meaning"])
        self.assertTrue(d["physical_sums"].startswith("none"))
        self.assertTrue(d["independent_ibp_extraction"].startswith("none"))
        self.assertEqual((d["fresh_masters"]["count"], d["fresh_masters"]["kind"]), (10, "non-factorizable"))
        self.assertEqual(d["master_coverage_58_keys"]["unique_canonical_uf_keys"], 58)
        self.assertEqual(d["qqbar_leading_nc2"]["leading_colour_advancement"], "none")
        self.assertEqual((d["cost"]["logged_total_cpu_s"], d["cost"]["aux_unlogged_allowance_cpu_s"]), (42358.523, 600.0))
        self.assertTrue(d["order_plus_4_overrun_control"].startswith("not applicable"))
        self.assertEqual(sum(len(g["values"][c]) for g in r["graphs"] for c in g["values"]), 280)

    def test_timeline_and_critical_path(self):
        items = self.livered["recent_milestones"]["items"]
        self.assertEqual(len(items), 12)
        self.assertEqual([i["utc"] for i in items], sorted((i["utc"] for i in items), reverse=True))
        self.assertEqual([i["id"] for i in items if i["status"] == "active"],
                         ["active-m0d83a1568c-remaining-38", "active-m8fe7e9b8b1-remaining-54-and-block-223"])
        linked = {link["label"] for i in items if i["status"] == "public" for link in i.get("links", [])}
        self.assertEqual(({c for _, c, *_ in self.RELEASES} | {"8603879a", "503a5c3b", "a38d966f", "a82b18c7", "083de07e",
                                                               "9f9503bd", "7a9d2cea", "c707613", "4d1f13b4", "a41bf4eb", "84482b78",
                                                               "2e69d54b", "8e1c1700", "e2930e39"}) - {"503a5c3b", "a38d966f"} - linked, set())
        self.assertEqual([i["id"] for i in items[:4]], ["public-e2930e39-qqbar-q11-stricter-checks", "public-a41bf4eb-qqbar-nl1-diagnostic-packages",
                                                        "public-4d1f13b4-qqbar-crossline8-taylor", "public-7a9d2cea-qqbar-nl1-fixed-mass-core"])
        self.assertNotIn("public-a38d966f-famid-d3009-regression", self.items)  # v78: the oldest method-only row gives way
        self.assertNotIn("public-503a5c3b-hard-cross-1tev", self.items)  # v75: the oldest method-only row gives way
        self.assertNotIn("public-df713e48-analytic-four-masters", self.items)  # v74: the oldest method-only row gives way
        self.assertNotIn("public-ebfed050-gg-nl1-443-finite-remainder", self.items)  # v73: the oldest public row gives way (pillar keeps ebfed050)
        self.assertNotIn("public-bfee8d2e-bank8-ma664-4", self.items)  # v72: the oldest nₗ⁰ row gives way
        self.assertNotIn("public-aaf497a1-frontd-m91e9-4", self.items)  # v71: the oldest nₗ⁰ row gives way
        self.assertNotIn("public-7001575f-m9ffb-fambeam-10", self.items)  # v70: the oldest nₗ⁰ row gives way
        self.assertNotIn("public-e1832241-frontf-waves3-4-part3-34", self.items)
        self.assertNotIn("public-9638c682-m8fe7-m5a08-3", self.items)  # v69: the two oldest nₗ⁰ rows give way
        self.assertNotIn("public-2080230e-symanzik-wave6-mdb2f-2", self.items)
        self.assertNotIn("public-d8bb35ae-symanzik-wave5-shared-pole-15", self.items)
        d = self.items["public-78b22701-bank9-m57ae-m14193-7"]
        for value in ("60 / 60 negative", "2,928 → 2,935 / 4,482 = 65.5%", "196 / 214 unchanged", "not physical precision",
                      "no independent IBP extraction", "M57ae364f57 90 → 93 / 144, M1419379e1b 8 → 12 / 32"):
            self.assertIn(value, d["summary"])
        self.assertTrue(d["models"].startswith("Claude Opus 5.5") and "Gemini 4 Neon" in d["models"])
        cp =self.data["livered"]["critical_path"]
        comps = {c["id"]: c for c in cp["components"]}
        self.assertEqual(cp["tiers_title"], "Why 65.5% of graphs is not 65.5% of the remaining compute")
        for value in ("M57ae364f57: all 10 of its q q̄ graphs public (10 / 10", "M1419379e1b 6 (2 open; bank9 D611 and D619)",
                      "Ma66432b2d7 all 6 of its q q̄ graphs public (6 / 6)"):
            self.assertIn(value, comps["double-virtual-qqbar-nl0"]["note"])
        for value in ("M57ae364f57 83 gg graphs public (51 open)", "M1419379e1b 6 (18 open)", "Ma66432b2d7 6 (24 open)"):
            self.assertIn(value, comps["double-virtual-gg-nl0"]["note"])
        strategy = {i["id"]: i for i in self.families["pipeline"]["strategy"]["items"]}["priorities-and-hold"]["text"]
        self.assertIn("2,935 of 4,482 (65.5%) since 78b22701", strategy)
        self.assertIn("93 of M57ae364f57 (with its 3 bank9 graphs)", strategy)
        self.assertIn("M1419379e1b (with its 4 bank9 graphs)", strategy)
        stale = json.dumps([self.livered["programme_progress"], self.livered["critical_path"], self.livered["recent_milestones"]["subtitle"],
                            [i for i in items if i["status"] == "active"], strategy], ensure_ascii=False)
        for old in ("2,928 / 4,482 =", "Why 65.3%", "1,554", "Public · bfee8d2e", "65.3% at bfee8d2e", "M57ae364f57 82 gg", "M1419379e1b 4 ("):
            self.assertNotIn(old, stale)

    def test_analytic_four_method_entry(self):
        """v68: one dated, source-linked method entry in the timeline, the timing archive and the validation archive;
        separate costs as published, shared components and limits stated, and no credit of any kind."""
        stages = {s["id"]: s for s in self.data["stages"]}
        checks = {c["id"]: c for c in self.data["checks"]}
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid, path in (("analytic-four-readme", "README.md"), ("analytic-four-outputs", "expected/outputs.sha256")):
            self.assertEqual(sources[sid]["revision"], self.ANALYTIC)
            self.assertTrue(sources[sid]["url"].endswith(f"/blob/{self.ANALYTIC}/{self.METHOD_PACKAGE}/{path}"))
            self.assertEqual(sources[sid]["date"], "2026-12-16")
        cost = stages["analytic-four-cost"]
        self.assertEqual(cost["stage"], "Master integrals")
        got = {(m["label"].split(" ·")[0], m["kind"]): m["value"] for m in cost["measurements"]}
        self.assertEqual(got, {("build.sh", "cpu"): 185.0, ("build.sh", "wall"): 99.9, ("run.sh", "cpu"): 14.5,
                               ("run.sh", "wall"): 15.1, ("check-domain.sh", "cpu"): 0.1, ("check-domain.sh", "wall"): 0.2})
        self.assertTrue(all(m["unit"] == "s" for m in cost["measurements"]))
        self.assertIn("never added", cost["scope"])
        self.assertIn("dependencies already fetched (-j3)", cost["summary"])
        check = checks["analytic-four-controls"]
        self.assertEqual(check["kind"], "internal")
        for value in ("share the constants, the Gamma jets", "not extra error bars", "no independent closed form"):
            self.assertIn(value, check["scope"])
        for value in ("structural zeros", "the s = 0 limit", "S(1,2,1) = S(2,1,1)", "independent p256 control"):
            self.assertIn(value, check["summary"])
        floor = {m["label"]: m["value"] for m in check["measurements"] if m["kind"] == "accuracy"}
        self.assertEqual(sorted(floor.values()), [8.08e-45, 3.03e-44])
        for row in (cost, check):
            self.assertEqual(row["source_ids"], ["analytic-four-readme", "analytic-four-outputs"])
            self.assertIn("≈ −2.731", row["event"])
            for value in ("no new event", "no form-factor or IBP reduction", "no AMF transport or boundary",
                          "no full phase-space point", "no numerical master bank and no graph credit", "2,935 / 4,482 unchanged"):
                self.assertIn(value, row["scope"])
        self.assertNotIn("public-df713e48-analytic-four-masters", self.items)  # v74: row gave way; the archive rows above stay
        # No credit: no milestone, census, critical-path, pipeline or pillar text cites the method package.
        text = json.dumps([self.data["milestones"], self.data["remaining"], self.livered["programme_progress"],
                           self.livered["critical_path"], self.families], ensure_ascii=False)
        self.assertNotIn("analytic-four", text)
        self.assertNotIn("df713e48", text)

    def test_hard_cross_1tev_entry(self):
        """v69: 503a5c3b in the timing archive (two-event bundle as published), the validation archive and the nₗ¹ double
        virtual cells, channels separate, μ = mₜ evaluated and μ² = 1 GeV² by analytic transport only, mixed term inside
        once, no two-loop or double-virtual promotion."""
        stages = {s["id"]: s for s in self.data["stages"]}
        checks = {c["id"]: c for c in self.data["checks"]}
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid, path in (("hard-cross-readme", "README.md"), ("hard-cross-targets", "targets.json"),
                          ("hard-cross-1tev", "results/authors_1tev.json"), ("hard-cross-500", "results/archived500.json")):
            self.assertTrue(sources[sid]["url"].endswith(f"/blob/{self.CROSS}/{self.CROSS_PACKAGE}/{path}"))
            self.assertEqual(sources[sid]["date"], "2026-12-16")
        cost = stages["hard-cross-cost"]
        got = {(m["label"].split(" ·")[0], m["kind"]): m["value"] for m in cost["measurements"]}
        self.assertEqual(got, {("build.sh", "cpu"): 1026, ("build.sh", "wall"): 331, ("rebuild after a source edit", "cpu"): 17,
                               ("rebuild after a source edit", "wall"): 7, ("run.sh", "cpu"): 6.1, ("run.sh", "wall"): 3.4})
        for value in ("Two-event bundle", "never divided into a per-event, per-channel or per-point time", "never added",
                      "not throughput claims"):
            self.assertIn(value, cost["scope"])
        targets = {"qqbar": {"S1_native": -1.9998443660320712e-7, "S2_transport": -1.8782782664821395e-5},
                   "gg": {"S1_native": -1.2272131806014235e-8, "S2_transport": 1.0270335840519559e-6}}
        pkg = HERE.parents[1] / self.CROSS_PACKAGE
        if (pkg / "targets.json").is_file():
            frozen = json.loads((pkg / "targets.json").read_bytes())["events"]["authors_1tev"]
            self.assertEqual({ch: {k: v["central"] for k, v in s.items()} for ch, s in frozen.items()}, targets)
        check = checks["hard-cross-controls"]
        self.assertEqual(check["kind"], "internal")
        values = {m["label"]: m["value"] for m in check["measurements"]}
        for ch, name in (("qqbar", "q q̄"), ("gg", "gg")):
            self.assertEqual(values[f"1 TeV · {name} · μ = mₜ (fixture scale μ² = 30625 GeV²)"], targets[ch]["S1_native"])
            self.assertEqual(values[f"1 TeV · {name} · μ² = 1 GeV² (analytic (μ²)^ε transport only)"], targets[ch]["S2_transport"])
        self.assertEqual((values["1 TeV · q q̄ · μ = mₜ · quoted error (conditional linear envelope)"],
                          values["1 TeV · gg · μ² = 1 GeV² · quoted error (conditional linear envelope)"]), (3.44e-17, 1.29e-14))
        self.assertEqual(values["1 TeV · gg · published nₗnₕ mixed term already inside once, μ = mₜ (never add again)"], -5.70821702660174e-09)
        self.assertEqual((values["Gates enforced by verify.sh (both events)"], values["In-memory negative tests, each rejected"]), (88, 15))
        for value in ("not a second evaluation", "inside the result exactly once", "not standard deviations",
                      "calibrates the implementation and is not an independent 1 TeV", "share the stored finite colour vectors"):
            self.assertIn(value, check["scope"])
        for row in (cost, check):
            self.assertIn("30625 GeV²", row["event"])
            for value in ("Not a two-loop term", "not the full double virtual", "no IBP reduction", "no master integrals",
                          "no boundary values", "no numerical master transport", "no graph, master or event credit", "2,935 / 4,482 unchanged"):
                self.assertIn(value, row["scope"])
        for value in ("(16π²)⁻²", "16 helicities", "no initial-state average", "no factor nₗ = 5", "never added"):
            self.assertIn(value, check["convention"])
        ms = {m["id"]: m for m in self.data["milestones"]}
        for cell, ch, name in (("gg-double_virtual-1", "gg", "gg"), ("qqbar-double_virtual-1", "qqbar", "q q̄")):
            m = ms[cell]
            self.assertEqual(m["status"], "open")  # no double-virtual promotion
            self.assertIn("At the 1 TeV event only the one-loop × one-loop hard cross per light flavour is public (503a5c3b", m["summary"])
            self.assertIn("so the coefficient stays open at 1 TeV", m["summary"])
            self.assertIn("public at the archived 500 GeV event only (8603879a", m["summary"])
            own = [x for x in m["measurements"] if self.HARD_CROSS_ROW in x["label"]]
            self.assertTrue(len(own) == 4 and all(x["label"].startswith(f"{self.HARD_CROSS_ROW}{name} · ") for x in own))  # channels separate
            self.assertEqual([x["value"] for x in own if x["kind"] == "other"][:2], [targets[ch]["S1_native"], targets[ch]["S2_transport"]])
        # v75: its timeline row gave way; the hard cross stays in the archives above and in the nₗ¹ events block.
        self.assertNotIn("public-503a5c3b-hard-cross-1tev", self.items)
        authors = {e["id"]: e for e in self.data["livered"]["nl1_events"]["events"]}["authors-1tev"]
        self.assertIn("hard-cross-readme", authors["source_ids"])
        self.assertIn("(503a5c3b)", authors["note"])

    def test_famid_d3009_entry(self):
        """v69: a38d966f in the validation archive and the timeline as a conditional regression: replay, not solving,
        D3009 exact against a historical shared-input reference, D1314 modular, structural counts apart from graph counts."""
        check = {c["id"]: c for c in self.data["checks"]}["famid-d3009-controls"]
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid, path in (("famid-d3009-readme", "README.md"), ("famid-d3009-criteria", "00_criteria_freeze.json")):
            self.assertTrue(sources[sid]["url"].endswith(f"/blob/{self.FAMID}/{self.FAMID_PACKAGE}/{path}"))
        self.assertEqual(check["kind"], "internal")
        counts = {m["label"]: m["value"] for m in check["measurements"]}
        self.assertEqual(counts, {"Probe cells replayed (548 × 50 × 3 fresh primes)": 82200, "D3009 active masters, exact on every tier": 23,
                                  "D3009 structural zeros (27 present-zero, 44 absent)": 71, "D3009 signed words (exact projection)": 213,
                                  "D1314 signed words (modular projection at the probes only)": 548, "Tests (release, offline, locked)": 41})
        self.assertTrue(all(m["kind"] == "count" for m in check["measurements"]))  # no timing or value is claimed
        for value in ("Replay, not solving", "Conditional regression only", "historical, disclosed, non-blind", "procedural",
                      "structural master counts of one graph, not graph counts", "no published timing",
                      "no bank, master, event or graph credit", "2,935 / 4,482 unchanged, 1,547 open nₗ⁰", "No all-cell IBP proof"):
            self.assertIn(value, check["scope"])
        self.assertNotIn("famid-d3009", json.dumps([s["source_ids"] for s in self.data["stages"]]))  # no timing entry
        self.assertNotIn("public-a38d966f-famid-d3009-regression", self.items)  # v78: the timeline row gives way, the archive entry stays

    def test_v69_no_count_or_credit_moves(self):
        """Neither v69 release moves a count, a state or a headline: no census, critical-path, pillar or pipeline text cites
        them, the public total stays 2,935 / 4,482 with 1,547 open nₗ⁰, and the 500 GeV qualification is kept."""
        text = json.dumps([self.data["remaining"], self.livered["programme_progress"], self.livered["critical_path"], self.families],
                          ensure_ascii=False)
        for marker in ("503a5c3b", "a38d966f", "hard-cross", "famid-d3009"):
            self.assertNotIn(marker, text)
        status = {m["id"]: m["status"] for m in self.data["milestones"]}
        expected = {"complete": ["two_loop_born-2", "one_loop_square-2", "one_loop_square-1", "one_loop_square-0", "double_virtual-2"],
                    "partial": ["two_loop_born-1", "two_loop_born-0"], "open": ["double_virtual-1", "double_virtual-0"]}
        self.assertEqual(status, {f"{ch}-{cell}": state for state, cells in expected.items() for cell in cells for ch in ("gg", "qqbar")})
        nl1 = next(c for c in self.data["livered"]["critical_path"]["components"] if c["id"] == "double-virtual-nl1")
        self.assertIn("COMPLETE at the archived 500 GeV event only", nl1["scope"])
        s = self.data["livered"]["critical_path"]["summary"]
        self.assertEqual((s["complete"], s["graphs"], s["open"]), (2935, 4482, 1547))

    def test_vacuum_seeds_entry(self):
        """v70: a82b18c7 as one dated, source-linked method entry in the timeline, the timing archive and the validation
        archive; the five published costs kept separate with units; shared components, the auxiliary-mass boundary
        implication and its limits stated; no credit of any kind."""
        stages = {s["id"]: s for s in self.data["stages"]}
        checks = {c["id"]: c for c in self.data["checks"]}
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid, path in (("vacuum-seeds-readme", "README.md"), ("vacuum-seeds-outputs", "expected/outputs.sha256")):
            self.assertEqual(sources[sid]["revision"], self.VACUUM)
            self.assertTrue(sources[sid]["url"].endswith(f"/blob/{self.VACUUM}/{self.VACUUM_PACKAGE}/{path}"))
            self.assertEqual(sources[sid]["date"], "2026-12-16")
        cost = stages["vacuum-seeds-cost"]
        self.assertEqual(cost["stage"], "Master integrals")
        got = {(m["label"], m["kind"]): m["value"] for m in cost["measurements"]}
        self.assertEqual(got, {
            ("build.sh · cold build, 82 crates, dependencies prefetched, -j3", "cpu"): 251,
            ("build.sh · cold build, 82 crates, dependencies prefetched, -j3", "wall"): 113,
            ("build.sh · warm build, nothing to rebuild", "cpu"): 0.3, ("build.sh · warm build, nothing to rebuild", "wall"): 0.3,
            ("run.sh · both levels, all controls, write and strict read-back", "cpu"): 5.8,
            ("run.sh · both levels, all controls, write and strict read-back", "wall"): 5.4,
            ("verify.sh · recompute both levels, strict check", "cpu"): 5.3, ("verify.sh · recompute both levels, strict check", "wall"): 4.8,
            ("check-negative.sh · 28 cases, each verify recomputes", "cpu"): 125,
            ("check-negative.sh · 28 cases, each verify recomputes", "wall"): 105})
        self.assertTrue(all(m["unit"] == "s" for m in cost["measurements"]))
        pkg = HERE.parents[1] / self.VACUUM_PACKAGE / "README.md"
        if pkg.is_file():  # every published cost is the README table entry
            table = pkg.read_text(encoding="utf-8")
            for row in ("| 251 | 113 |", "| 0.3 | 0.3 |", "| 5.8 | 5.4 |", "| 5.3 | 4.8 |", "| 125 | 105 |"):
                self.assertIn(row, table)
        for value in ("never added", "not throughput claims", "fetching dependencies is not included"):
            self.assertIn(value, cost["scope"])
        check = checks["vacuum-seeds-controls"]
        self.assertEqual(check["kind"], "internal")
        counts = {m["label"]: m["value"] for m in check["measurements"]}
        self.assertEqual(counts, {"Integrals enclosed": 6, "Audit checks, all required true": 88, "Negative verifier cases": 28,
                                  "Precision levels whose enclosures must intersect": 2,
                                  "Reliable significant digits per reported value": 89})
        for value in ("share the Gamma, exp and series code", "not an independent error bar", "at D = 1 only",
                      "no machine-checked proof", "type of input an auxiliary-mass boundary at large auxiliary mass needs",
                      "no evidence of a flow, an endpoint value, a general Laurent expansion or a physical completion"):
            self.assertIn(value, check["scope"])
        for value in ("M(2,1,1) = M(1,2,1) = M(1,1,2)", "(4/15) M(1,1,1)", "E(1,1,1) = π/3", "L1 and L2 must intersect", "28 such cases"):
            self.assertIn(value, check["summary"])
        for row in (cost, check):
            self.assertEqual(row["source_ids"], ["vacuum-seeds-readme", "vacuum-seeds-outputs"])
            self.assertIn("ε = 1/10 (D = 4 − 2ε = 19/5) with unit mass m² = 1", row["event"])
            for value in ("raw values with no e^{γ_E ε}", "HEPKit exact-rational arithmetic", "no floating point", "(+,−,−,−)"):
                self.assertIn(value, row["convention"])
            for value in ("no Laurent expansion in ε", "no auxiliary-mass flow or differential-equation transport", "no endpoint value",
                          "no boundary matching", "no form-factor or IBP reduction", "no numerical master bank and no graph credit",
                          "2,935 / 4,482 unchanged, 1,547 open nₗ⁰", "not an amplitude"):
                self.assertIn(value, row["scope"])
        row = self.items["public-a82b18c7-equal-mass-vacuum-seeds"]
        self.assertEqual((row["status"], row["utc"]), ("public", "2026-12-16T06:08:14Z"))
        self.assertEqual(row["links"], [{"label": "a82b18c7", "url": self.COMMIT + self.VACUUM}])
        for value in ("Method only, no graph, bank, event, transport or Laurent credit", "ε = 1/10, D = 19/5, m² = 1",
                      "raw Minkowski", "HEPKit rationals", "251 CPU-s / 113 s wall", "0.3 / 0.3 s", "5.8 CPU-s / 5.4 s wall",
                      "5.3 CPU-s / 4.8 s wall", "125 CPU-s / 105 s wall", "kept separate",
                      "no flow, endpoint, Laurent expansion or physical completion", "2,935 / 4,482 unchanged, 1,547 open nₗ⁰"):
            self.assertIn(value, row["summary"])
        when = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.VACUUM], capture_output=True, text=True)
        if when.returncode == 0:
            self.assertEqual(row["utc"], when.stdout.strip().replace("+00:00", "Z"))
        # No credit: no milestone, census, critical-path, pillar or pipeline text cites the vacuum package.
        text = json.dumps([self.data["milestones"], self.data["remaining"], self.livered["programme_progress"],
                           self.livered["critical_path"], self.families], ensure_ascii=False)
        for marker in ("vacuum-seeds", "a82b18c7", "19/5"):
            self.assertNotIn(marker, text)

    def test_gg72_1tev_entry(self):
        """v71: 083de07e as one dated, source-linked method entry; historical package costs kept separate and labelled; 72
        counted graphs with zeros, 4 anchors outside, 3,648 headline cells, ε² isolated, 32 gates, 27 tampers, failed predictions
        preserved; no channel total and no graph credit."""
        stages = {s["id"]: s for s in self.data["stages"]}
        checks = {c["id"]: c for c in self.data["checks"]}
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid, path in (("gg72-1tev-readme", "README.md"), ("gg72-1tev-addendum", "ADDENDUM.md"),
                          ("gg72-1tev-checks", "results/checks-1tev.json"), ("gg72-1tev-tampers", "results/tampers.json"),
                          ("gg72-1tev-reproduction", "REPRODUCTION.json")):
            self.assertEqual(sources[sid]["revision"], self.GG72)
            self.assertTrue(sources[sid]["url"].endswith(f"/blob/{self.GG72}/{self.GG72_PACKAGE}/{path}"))
            self.assertEqual(sources[sid]["date"], "2026-12-16")
        cost = stages["gg72-1tev-cost"]
        got = {(m["label"].split(" ·")[0], m["kind"]): m["value"] for m in cost["measurements"]}
        self.assertEqual(got, {("cold build", "cpu"): 915.02, ("cold build", "wall"): 393,
                               ("incremental rebuild after a source edit", "cpu"): 43.68, ("incremental rebuild after a source edit", "wall"): 20,
                               ("run", "cpu"): 11.99, ("run", "wall"): 13, ("tampers", "cpu"): 300.44, ("tampers", "wall"): 305})
        self.assertTrue(all("historical package record" in m["label"] and m["unit"] == "s" for m in cost["measurements"]))
        for value in ("never added", "historical package records, not this dashboard's measurement", "not a fresh-point time",
                      "not throughput claims"):
            self.assertIn(value, cost["scope"])
        check = checks["gg72-1tev-gates"]
        self.assertEqual(check["kind"], "internal")
        counts = {m["label"]: m["value"] for m in check["measurements"]}
        self.assertEqual(counts["Counted gg graphs (46 + 18 + 2 + 6, zeros included)"], 72)
        self.assertEqual(counts["Calibration anchors outside the counts"], 4)
        self.assertEqual(counts["Headline cells (76 × 8 charts × 6 orders)"], 3648)
        self.assertEqual((counts["Gates, all required to pass"], counts["Tamper cases with exact frozen failed-gate lists"]), (32, 27))
        for value in ("N3", "N4", "X1", "X24", "preserved, not rescored", "never counted or added", "quarantine"):
            self.assertIn(value, check["summary"])
        for row in (cost, check):
            for value in ("reference dependent, not addable, no channel total", "No guaranteed digits",
                          "ε² computed but quarantined", "No graph credit: 2,935 / 4,482 unchanged, 1,547 open nₗ⁰"):
                self.assertIn(value, row["scope"])
            self.assertIn("μ² = 30625 GeV² exactly", row["event"])
        pkg = HERE.parents[1] / self.GG72_PACKAGE / "REPRODUCTION.json"
        if pkg.is_file():
            self.assertTrue(json.loads(pkg.read_bytes())["measured_costs_no_extrapolation"]["scope"].startswith("historical"))
        row = self.items["public-083de07e-gg72-light-subset-1tev"]
        self.assertEqual((row["status"], row["utc"]), ("public", "2026-12-16T09:16:38Z"))
        self.assertEqual(row["links"], [{"label": "083de07e", "url": self.COMMIT + self.GG72}])
        for value in ("Method only, no graph credit", "not addable and with no channel total", "4 calibration anchors outside the counts",
                      "3,648 headline cells", "ε² computed but quarantined", "32 gates and 27 tamper cases", "N3, N4, X1 and X24",
                      "Historical package steps", "kept separate", "2,935 / 4,482 unchanged"):
            self.assertIn(value, row["summary"])
        when = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.GG72], capture_output=True, text=True)
        if when.returncode == 0:
            self.assertEqual(row["utc"], when.stdout.strip().replace("+00:00", "Z"))
        ms = {m["id"]: m for m in self.data["milestones"]}
        self.assertEqual(ms["gg-two_loop_born-1"]["status"], "partial")
        self.assertIn("the 1 TeV finite Born × two-loop coefficient stays incomplete and no graph count changes", ms["gg-two_loop_born-1"]["scope"])
        cited = [m["id"] for m in self.data["milestones"] if "gg72-1tev-readme" in m["source_ids"]]
        self.assertEqual(cited, ["gg-two_loop_born-1"])
        text = json.dumps([self.data["remaining"], self.livered["programme_progress"], self.livered["critical_path"], self.families],
                          ensure_ascii=False)
        self.assertNotIn("083de07e", text)

    def test_nl1_events_block(self):
        """v71 owner question: the nₗ¹ by-event block states one qualified complete double virtual per channel at 500 GeV
        at two scales of that one event, graph contributions with reductions shared within a family, the incomplete 1 TeV
        Born × two-loop sector with the one-loop square and hard cross (GeV⁻², second scale by analytic transport only)
        separate and the full 1 TeV double virtual open, and a fresh point not measured that needs event weights and the
        remaining families; every 530 / 530 says archived 500 GeV."""
        block = self.data["livered"]["nl1_events"]
        self.assertEqual(block["pieces"], ["Born × two-loop", "One-loop square", "One-loop × one-loop hard cross"])
        for value in ("530 / 530 counts graph contributions at one event, the archived 500 GeV point",
                      "Graphs in the same integral family share reductions", "Each channel has a qualified complete",
                      "two scales (μ² = 1 GeV² and μ = mₜ) use the same momenta"):
            self.assertIn(value, block["answer"])
        self.assertNotIn("one evaluation per graph", json.dumps(block, ensure_ascii=False))
        ev = {e["id"]: e for e in block["events"]}
        self.assertEqual(list(ev), ["archived-500", "authors-1tev"])
        a, t = ev["archived-500"], ev["authors-1tev"]
        self.assertTrue(all(r[ch][0] == "complete" for r in a["rows"] for ch in ("qqbar", "gg")))
        self.assertEqual([[r[ch][0] for ch in ("qqbar", "gg")] for r in t["rows"]],
                         [["partial", "partial"], ["complete", "complete"], ["complete", "complete"]])
        self.assertIn("8603879a", a["note"])
        self.assertIn("no coherent channel sum", t["rows"][0]["qqbar"][1])
        self.assertIn("083de07e", t["rows"][0]["gg"][1])
        self.assertIn("The full double virtual at 1 TeV remains open in both channels", t["note"])
        self.assertIn("μ² = 1 GeV², by analytic transport only", t["note"])
        self.assertNotIn("no double virtual exists", t["note"])
        self.assertEqual([t["rows"][2][ch][1] for ch in ("qqbar", "gg")],
                         ["kept separate, −1.9998443660e−7 GeV⁻² at μ = mₜ", "kept separate, −1.2272131806e−8 GeV⁻² at μ = mₜ"])
        sources = {s["id"] for s in self.data["sources"]}
        self.assertTrue(all(sid in sources for e in block["events"] for sid in e["source_ids"]))
        fresh = block["fresh"]
        self.assertEqual(fresh["time"], "not measured")
        self.assertIn("not inferred from the component timings", fresh["time_note"])
        self.assertIn("No phase-space grid", fresh["grid_note"])
        self.assertEqual(len(fresh["missing"]), 5)
        self.assertIn("depend on the event", fresh["missing"][0])
        self.assertIn("moves the master integrals only", fresh["missing"][1])
        self.assertIn("remaining families", fresh["missing"][2])
        self.assertNotIn(";", json.dumps(block, ensure_ascii=False))  # plain sentences, no semicolons
        text = json.dumps(block, ensure_ascii=False)
        # No 1 TeV q q̄ graph tally. v75: 77 appears only for the measured 77 / 87 run (live81 history and the timing history), never as
        # a graph tally or a channel time.
        self.assertNotRegex(json.dumps({k: v for k, v in block.items() if k not in ("live81", "timing_history", "changing_momenta")},
                                       ensure_ascii=False),
                            r"(?<![\d.e−])77(?![\d])")
        live = json.dumps(block.get("live81", {}), ensure_ascii=False)
        self.assertEqual(len(re.findall(r"(?<![\d.e−])77(?![\d])", live)), 3)
        self.assertEqual(re.findall(r"77(?: measured terms| / 87 terms|-term run)", live), ["77 measured terms", "77 / 87 terms", "77-term run"])
        self.assertEqual({r["run"] for r in block["timing_history"]["rows"] if "77" in r["run"]}, {"77 / 87"})
        for banned in ("coherently assembled", "/ 87 at 1 TeV"):
            self.assertNotIn(banned, text)

    def test_q36_subset_beside_fresh_point(self):
        """v72: the bare 36 / 87 q q̄ s-channel subset at new momenta sits beside the fresh-point card: grouped evaluation from
        a raw event file (24 units with 2 empty, 4 charts, no event lookup or grid), the E683 example with units, one measured
        shared-host run of this exact source with sample counts and scope, the 624 shared-source block checks, and what it does
        not cover; the fresh point keeps its unmeasured end-to-end time and no status or count moves."""
        block = self.data["livered"]["nl1_events"]
        q = block["subset"]
        self.assertEqual(block["fresh"]["time"], "not measured")
        self.assertEqual((q["verdict"], q["verdict_label"]), ("partial", "One piece, 36 of 87 graphs, no channel total"))
        self.assertEqual(q["label"], "New momenta · bare 36 / 87 q q̄ graphs")
        self.assertIn("Born × two-loop only", q["detail"])
        self.assertIn("GeV⁻²", q["detail"])
        facts = " ".join(q["facts"])
        for value in ("grouped variable evaluation", "momenta read from a raw event file", "No event lookup and no kinematic grid",
                      "24 grouped units (2 of them empty", "4 charts", "E683 at μ = mₜ, raw measure",
                      "(2.18693 + 5.27507 i) × 10⁻⁶ GeV⁻²", "D683x"):
            self.assertIn(value, facts)
        self.assertIn("one shared-host run of this exact source (9f9503bd)", q["timing_title"])
        self.assertEqual(q["timing"], [
            "E683, fresh process, raw file to written result: median about 79 ms elapsed (n = 6)",
            "E683, warm, raw file to written result: 6.14 ms elapsed and 6.09 ms thread CPU (medians of n = 10) after about 60 ms one-time setup"])
        for value in ("1 math thread", "Build and diagnostics excluded", "No cold CPU figure and no portable bound",
                      "The package ships no timings", "not added to any other run", "not an end-to-end time",
                      "full two-channel time at a fresh point stays unmeasured"):
            self.assertIn(value, q["timing_note"])
        for value in ("624 block checks", "from the same source", "8 of them exact-zero blocks", "4 own-order differences",
                      "binary64 cancellation", "4 strict-zero residuals agree at working precision", "re-evaluation consistency",
                      "no independent accuracy at a new point"):
            self.assertIn(value, q["checks"])
        for value in ("other 51 q q̄ graphs", "gg", "UV and IR", "one-loop square", "hard cross", "No full channel",
                      "2,935 / 4,482 unchanged, 1,547 open nₗ⁰", "Symbolica licence"):
            self.assertIn(value, q["scope"])
        sources = {s["id"]: s for s in self.data["sources"]}
        self.assertEqual(q["source_ids"], ["q36-readme", "q36-reproduce", "q36-fixture-e683", "q36-fixture-d683x"])
        for sid in q["source_ids"]:
            self.assertTrue(sources[sid]["url"].startswith(f"{self.data['snapshot']['repository']}/blob/{self.Q36}/{self.Q36_PACKAGE}/"))
        text = json.dumps(q, ensure_ascii=False)
        for banned in ("portable", "speedup", "per second", "cold CPU of", "II41", "5.863", "90.66"):
            self.assertNotIn(banned, text.replace("no portable bound", ""))
        row = self.items["public-9f9503bd-qqbar-light-s-channel36"]
        self.assertEqual((row["status"], row["utc"]), ("public", "2026-12-16T12:37:19Z"))
        self.assertEqual(row["links"][0], {"label": "9f9503bd", "url": self.COMMIT + self.Q36})
        self.assertTrue(row["links"][1]["url"].endswith(f"/tree/{self.Q36}/{self.Q36_PACKAGE}"))
        for value in ("Method only, no graph credit", "36 of the 87", "no event lookup or kinematic grid", "24 grouped units (2 empty)",
                      "(2.18693 + 5.27507 i) × 10⁻⁶ GeV⁻²", "624 block checks", "no independent accuracy at a new point",
                      "about 79 ms per fresh process (n = 6)", "6.14 ms elapsed and 6.09 ms thread CPU", "(n = 10)", "about 60 ms setup",
                      "no cold CPU or portable bound", "other 51 q q̄ graphs", "Symbolica licence required", "2,935 / 4,482 unchanged"):
            self.assertIn(value, row["summary"])
        when = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.Q36], capture_output=True, text=True)
        if when.returncode == 0:
            self.assertEqual(row["utc"], when.stdout.strip().replace("+00:00", "Z"))
        ms = {m["id"]: m["status"] for m in self.data["milestones"]}
        self.assertEqual([ms[f"qqbar-{o}-1"] for o in ("two_loop_born", "one_loop_square", "double_virtual")], ["partial", "complete", "open"])
        self.assertFalse([m["id"] for m in self.data["milestones"] if any(s.startswith("q36-") for s in m["source_ids"])])
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn('card.dataset.event = "subset";', js)
        self.assertIn('element("details", "nl1-subset-more")', js)

    def test_v73_core_row_and_sources_kept(self):
        """v74 keeps the v73 timeline row of the published core 7a9d2cea and its four sources; the 58 / 87 card gives way to
        live66, which keeps the 58 / 87 timing as one line of history."""
        sources = {s["id"]: s for s in self.data["sources"]}
        for sid in ("core-readme", "core-vector-input", "core-group-callbacks", "core-conventions"):
            self.assertEqual(sources[sid]["revision"], self.CORE)
            self.assertTrue(sources[sid]["url"].startswith(f"{self.data['snapshot']['repository']}/blob/{self.CORE}/{self.CORE_PACKAGE}/"))
        self.assertNotIn("live58", self.data["livered"]["nl1_events"])
        row = self.items["public-7a9d2cea-qqbar-nl1-fixed-mass-core"]
        self.assertEqual((row["status"], row["utc"]), ("public", "2026-12-16T21:58:30Z"))
        self.assertEqual(row["links"], [{"label": "7a9d2cea", "url": self.COMMIT + self.CORE},
                                        {"label": "core", "url": f"{self.data['snapshot']['repository']}/tree/{self.CORE}/{self.CORE_PACKAGE}"}])
        for value in ("Published core, no graph credit", "58 of the 87 bare contributions (36 + 8 + 8 + 6)", "Setup 1.95 s separate",
                      "561.3 s wall and 551.5 s process CPU", "560.8 s and 553.7 s in the same process", "2,935 / 4,482 unchanged"):
            self.assertIn(value, row["summary"])
        when = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.CORE], capture_output=True, text=True)
        if when.returncode == 0:
            self.assertEqual(row["utc"], when.stdout.strip().replace("+00:00", "Z"))

    def test_live81_run_reusable_rows_and_kept_misses(self):
        """v75: q q̄ first. The public packages (core 7a9d2cea, crossline8 Taylor 4d1f13b4, q11 8e1c1700, q44 2e69d54b, lower orders
        84482b78, finalizer 0.5.2 a41bf4eb), all diagnostic, are kept apart from the numerical work: one measured 81 / 87 run on one
        pinned core (setup 0.096 s, projected 500 GeV 244.59 s wall and 238.42 s CPU, B after A 205.53 s wall, no 87-term sum), the
        exact 1 TeV event C failed (1,091.06 s, 194 contour sign violations, target missed, not eligible), the six triangles timed only
        in their separate replay, reusable parts never added up, kept misses including the failed archive hybrids, and the 66 / 87
        and 77 / 87 runs as dated history. No status or count moves."""
        block = self.data["livered"]["nl1_events"]
        self.assertEqual(list(block)[-3:], ["live81", "subset", "timing_history"])
        self.assertNotIn("live66", block)
        v = block["live81"]
        self.assertEqual((v["verdict"], v["verdict_label"]), ("partial", "Partial diagnostic, 81 of 87 terms, no channel sum"))
        for value in ("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", "q q̄ first, then gg"):
            self.assertIn(value, v["detail"])
        for value in ("7a9d2cea", "4d1f13b4", "8e1c1700", "2e69d54b", "84482b78", "a41bf4eb", "diagnostic", "refuses any set with fewer than 87"):
            self.assertIn(value, v["core"] + v["core_title"])
        facts = " ".join(v["facts"])
        for value in ("81 of the 87 bare q q̄ terms", "four pentabubbles", "six triangle terms were not in the run", "refused a channel sum",
                      "no 87-term sum", "not published", "194 contour sign violations", "C failed", "used for no number"):
            self.assertIn(value, facts)
        self.assertEqual(v["timing"][:5], [
            "Setup, once: 0.096 s wall",
            "Projected 500 GeV, first event: 244.59 s wall, 238.42 s process CPU (repeat 240.41 s wall, identical output)",
            "A, then B in a separate process: 185.15 s wall for A, 205.53 s wall and 203.67 s CPU for B",
            "Event D from four-vectors: 206.93 s wall",
            "Exact 1 TeV event C: 1,091.06 s wall, failed (time limit, target missed), not eligible"])
        self.assertIn("17 Dec 2026", v["timing_title"])
        for value in ("not a rate", "not a time for 87 terms", "188.78 s"):
            self.assertIn(value, v["timing_note"])
        rows = {r["name"]: r for r in v["bench"]}
        self.assertEqual([n for n, r in rows.items() if r["tag"].startswith("Public")],
                         ["q44 (36 + 8)", "q11, physical 11-term group", "Taylor crossline8", "Lower orders"])
        for row in rows.values():  # every benchmark row names its clock
            self.assertRegex(row["time"], r"\b(wall|CPU)\b")
        self.assertIn("Experimental", rows["Six triangles (separate replay)"]["tag"])
        for value in ("reusable reduction selection", "child processes", "unresolved", "conditioning", "no usable sum", "Not added to any run"):
            self.assertIn(value, rows["Six triangles (separate replay)"]["note"])
        for value in ("Rows are not added up", "no row is scaled to 87 terms", "No time for all 87 terms exists"):
            self.assertIn(value, v["bench_note"])
        misses = " ".join(v["misses"])
        for value in ("2 of 12 frozen hard gates", "77 measured terms", "with 81", "certify nothing", "mixed 8", "stays a miss",
                      "11.0 and 4.87 times", "Taylor top 14", "9 of 12 hard checks", "two soft ends", "Generic gg is still open"):
            self.assertIn(value, misses)
        for value in ("66 / 87", "745.5 s wall", "77 / 87 terms", "141.08 s wall (139.25 s CPU) at C", "561.3 s"):
            self.assertIn(value, v["history"])
        for value in ("authors' 1 TeV point (mₜ = 175 GeV)", "one-loop square, the Born × two-loop interference and their costs stay separate",
                      "gg is not covered", "No new validation and no graph credit", "2,935 / 4,482 unchanged, 1,547 open nₗ⁰",
                      "530 / 530 nₗ¹ (87 + 443) stays at the archived 500 GeV event only"):
            self.assertIn(value, v["scope"])
        sources = {s["id"]: s for s in self.data["sources"]}
        self.assertEqual(v["source_ids"], ["core-readme", "crossline8-readme", "q11-readme", "q44-readme", "lower-readme", "finalize-readme"])
        for name, commit in self.PACKAGES.items():
            self.assertTrue(sources[f"{name}-readme"]["url"].startswith(
                f"{self.data['snapshot']['repository']}/blob/{commit}/benchmarks/qqbar-nl1-livered/{name}/"))
        text = json.dumps(v, ensure_ascii=False)
        for banned in ("speedup", "per second", "validated", "certified", "sha256", "87 / 87 terms in", "87-term time"):
            self.assertNotIn(banned, text)
        self.assertIsNone(re.search(r"\b([A-Z])\1\d|\bOp\d|\b[AR]\d{1,3}\b|\bD\d{3}\b|(?:^|[\s\"(])/[a-z]+/|\d+/\d+ -\d+/\d+", text))
        row = self.items["public-4d1f13b4-qqbar-crossline8-taylor"]
        self.assertEqual(row["links"][0], {"label": "4d1f13b4", "url": self.COMMIT + self.TAYLOR})
        row = self.items["public-a41bf4eb-qqbar-nl1-diagnostic-packages"]
        self.assertEqual((row["status"], row["utc"]), ("public", "2026-12-17T02:19:35Z"))
        self.assertEqual([l["label"] for l in row["links"]][:4], ["a41bf4eb", "84482b78", "2e69d54b", "8e1c1700"])
        for value in ("no graph credit", "81 of the 87 bare terms", "244.59 s wall", "0.096 s setup", "failed", "No 87-term sum",
                      "2,935 / 4,482 unchanged"):
            self.assertIn(value, row["summary"])
        when = subprocess.run(["git", "-C", str(self.root), "log", "-1", "--format=%cI", self.PACKAGES["finalize"]], capture_output=True, text=True)
        if when.returncode == 0:
            self.assertEqual(row["utc"], when.stdout.strip().replace("+00:00", "Z"))
        for value in ("q q̄ first, then gg", "81 / 87 q q̄ terms", "no 87-term sum", "generic gg stays open"):
            self.assertIn(value, self.livered["programme_progress"]["subtitle"])
        ms = {m["id"]: m["status"] for m in self.data["milestones"]}
        self.assertEqual([ms[f"qqbar-{o}-1"] for o in ("two_loop_born", "one_loop_square", "double_virtual")], ["partial", "complete", "open"])
        self.assertFalse([m["id"] for m in self.data["milestones"]
                          if any(s.startswith(("core-", "crossline8-", "q11-", "q44-", "lower-", "finalize-")) for s in m["source_ids"])])
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn('const liveKey = spec.live81 ? "live81" : "live66";', js)
        self.assertNotIn("live58", js)
        self.assertLess(js.index("card.dataset.event = liveKey;"), js.index('card.dataset.event = "subset";'))
        self.assertIn('element("ul", "nl1-bench")', js)

    def test_timing_history(self):
        """v75 (live review optional item): a dated timing series grouped by run, event and clock; every row labels wall or CPU;
        failed or refused rows stay with their reason; no row is an 87 / 87 time and rows are never added."""
        th = self.data["livered"]["nl1_events"]["timing_history"]
        rows = th["rows"]
        self.assertEqual([r["date"] for r in rows], sorted(r["date"] for r in rows))
        self.assertTrue(all(re.fullmatch(r"\d{4}-\d{2}-\d{2}", r["date"]) for r in rows))
        self.assertTrue(all(r["clock"] in ("wall", "CPU", "wall / CPU") for r in rows))
        self.assertEqual({r["run"] for r in rows}, {"58 / 87", "66 / 87", "77 / 87", "81 / 87", "6 triangles", "4 pentabubbles", "D108 matrices",
                                                    "q11, 11 / 87", "Triangle reduction", "Reference target", "D107 leg",  # v79: three reduction rows
                                                "Triangle reduction, new method", "Triangle solves", "Five triangle targets",
                                                "D107 leg, strict check",  # v80: four more
                                                "Six triangle terms grouped", "Triangle numerators", "Triangle validator",
                                                "Three more triangle targets", "First triangle block poles",  # v81: five more
                                            "All scaled triangle blocks, local poles"})  # v82: one more, v83: scaled
        failed = [r for r in rows if r["outcome"].startswith(("Failed", "Refused"))]
        self.assertEqual([(r["run"], r["value"]) for r in failed], [("81 / 87", "1,091.06 s / 1,075.47 s"), ("6 triangles", "42.97 s first, 42.92 s changed"),
                                                                   ("77 / 87", "140.237 s and 140.600 s"), ("6 triangles", "37.44 s and 44.47 s"),
                                                                   ("4 pentabubbles", "48.2 s and 48.1 s until refusal"),
                                                                   ("4 pentabubbles", "47.9 s, 524.0 s, 47.9 s and 48.0 s until refusal"),
                                                                   ("77 / 87", "191.036 s, 192.568 s and 185.230 s"),
                                                                   ("77 / 87", "212.444 s, 186.641 s and 212.309 s"),
                                                                   ("77 / 87", "153.913 s"), ("77 / 87", "1,335.352 s / 1,321.365 s")])
        self.assertIn("not eligible", failed[0]["outcome"])
        row = {(r["run"], r["event"]): r for r in rows}
        self.assertEqual(row["81 / 87", "Projected 500 GeV"]["value"], "244.59 s / 238.42 s")
        self.assertEqual(row["77 / 87", "1 TeV C, negative orientation"]["value"], "141.08 s / 139.25 s")
        self.assertEqual(row["81 / 87", "Changed events A and B"]["value"], "185.15 s and 205.53 s")
        for value in ("no row is a time for all 87 terms", "never added up"):
            self.assertIn(value, th["note"])
        self.assertNotIn("87 / 87", json.dumps(th, ensure_ascii=False))
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn("function timingHistory(spec)", js)
        self.assertIn('td.dataset.label = label;', js)

    def test_v76_snapshot_and_latest_science(self):
        """v76: the snapshot names the latest science change a41bf4eb, an ancestor. v77: the snapshot is the v76 record 6affd531."""
        self.assertEqual(self.data["snapshot"]["revision"], self.REVISION)
        self.assertEqual(self.data["snapshot"].get("latest_science", self.data["snapshot"]["revision"]), self.LATEST_SCIENCE)
        self.assertEqual(json.loads((self.root / "catalogue.json").read_bytes())["latest_science"], self.LATEST_SCIENCE)
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn('"Latest science change"', js)
        self.assertIn("countRevisionNote(snapshot.snapshot.latest_science || snapshot.snapshot.revision", js)

    def test_v76_changing_momenta_card(self):
        """v76 owner question: what the changing-momenta q q̄ nₗ¹ calculation can and cannot do, first versus warm single-core costs,
        which rows are separate processes or refusals, the three kinds of timing, why no full cost, never added, counts unchanged."""
        block = self.data["livered"]["nl1_events"]
        self.assertEqual(list(block)[:3], ["title", "answer", "changing_momenta"])
        c = block["changing_momenta"]
        self.assertEqual((c["verdict"], c["as_of"]), ("partial", "2026-12-17"))
        self.assertEqual([k["name"] for k in c["kinds"]], ["Differential matrices", "Transport", "Real integrals"])
        self.assertIn("not in the matrix and transport timings", c["kinds"][2]["text"])
        costs = {r["what"]: r for r in c["costs"]}
        d108 = costs["D108 differential system, one crossing, 19 masters, six events"]
        self.assertEqual((d108["clock"], d108["first"], d108["setup"]), ("CPU", "A 0.57 s, including the 0.33 s setup", "0.33 s, counted inside A"))
        for value in ("B 0.28 s", "1 TeV 0.42 s", "projected 500 GeV 1.11 s", "fresh F1 0.27 s", "A again 0.24 s"):
            self.assertIn(value, d108["warm"])
        self.assertIn("2.93 s wall for all six, including repeated matrix tests", d108["covers"])
        self.assertIn("not pinned to one core", costs["Synthetic transport in double precision at two fixed ε values"]["process"])
        self.assertIn("synthetic data only", costs["Synthetic transport in double precision at two fixed ε values"]["outcome"])
        lower = costs["77 of 87 terms with a fresh lower-order call, earlier run (historical)"]
        tri = costs["Six triangle terms, earlier run (historical)"]
        self.assertEqual((lower["setup"], lower["first"], lower["warm"], tri["setup"], tri["first"], tri["warm"]),
                         ("0.093 s, separate and not included", "A 140.237 s", "B 140.600 s",
                          "6.51 s to become ready, separate and not included", "A 37.44 s", "B 44.47 s"))
        self.assertIn("Separate process on the same core", tri["process"])
        self.assertTrue(tri["outcome"].startswith("Refused") and "nine live checks failed" in tri["outcome"] and "Never added" in tri["outcome"])
        self.assertTrue(costs["Direct contour route, four pentabubbles"]["outcome"].startswith("Refused"))
        self.assertIn("1,616 candidate", costs["Triangle coefficients at 1 TeV"]["outcome"])
        self.assertIn("Conditional", costs["Triangle coefficients at 1 TeV"]["outcome"])
        self.assertIn("993 stable and 22 provisional", costs["Triangle coefficients at projected 500 GeV"]["outcome"])
        self.assertIn("601 are missing", costs["Triangle coefficients at projected 500 GeV"]["outcome"])
        self.assertIn("never added up", c["cost_note"])
        self.assertIn("no total, rate or extrapolation", c["why"])
        self.assertEqual([p["topic"].split(" · ")[0] for p in c["progress"]], ["Methods", "Reduction (IBP)", "Transport", "Boundaries",
                                                                               "Stability", "Timings", "Cost"])  # v79: Benchmarking is Timings
        self.assertIn("After tuning on the test set", c["progress"][4]["text"])
        kept = " ".join(c["kept"])
        for value in ("81-term run of 17 Dec 2026 is historical", "No held 83-term measurement", "The latest run holds 77 terms and refuses",
                      "nine live triangle check failures stand",
                      "retrospective matches, not passes", "Two logs grew after they were sealed", "not a validation",
                      "2,935 / 4,482", "2,405 / 3,952 with 1,547 open", "530 / 530 only at the archived fixed 500 GeV event",
                      "No new graph or bank credit", "Born × two-loop and the one-loop square stay separate", "Quark first, then gg"):
            self.assertIn(value, kept)
        text = json.dumps(c, ensure_ascii=False)
        self.assertNotIn(";", text)
        self.assertNotIn("87 / 87", text)
        self.assertEqual(set(re.findall(r"(?<![\d.e−])83(?!\d|\.\d)\S*", text)), {"83-term", "83-"})  # only "no 83- or 87-term" wording (v81: 83.408 s is a clock)
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn("function changingMomentaCard(spec)", js)
        self.assertIn("const changing = changingMomentaCard(spec.changing_momenta);", js)

    def test_v76_navigation_and_drawing_recovery(self):
        """v75 live review optional items: a jump index for the long galleries with a way back, drawing-load status and retry,
        and larger graph ids and captions on phones. Every family card stays visible at first view."""
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        for value in ('nav.id = "gallery-index";', 'back.href = "#gallery-index";', "intro.append(galleryIndex(remaining));",
                      'status.id = "drawing-status";', '"Try again"', "void loadDrawings();", "drawingsLoading = false;",
                      "gallery|changing"):
            self.assertIn(value, js)
        phone = css[css.rindex("@media (max-width: 40rem)"):]
        for value in (".fg-caption, .fg-cell, .fg-also { font-size: 0.8rem; }", ".fg-hash { font-size: 0.76rem; }"):
            self.assertIn(value, phone)
        remaining = self.data["remaining"]
        self.assertEqual(sum(len(c["families"]) for c in remaining["cells"]) + len(remaining["families"]["maximal_families"]), 148)

    def test_v77_cost_rows_name_their_own_boundaries(self):
        """v77 live review mandatory item 1: no blanket 'first, with setup' column or fresh-process definition. Every cost row names
        its setup, its first call in a fresh process, its later or shared-process calls and what its time covers. The earlier
        77-term setup 0.093 s stays apart from A 140.237 s and B 140.600 s, the 0.137 s rebuild is a component, the triangle
        coefficient times are extensions only, the 0.33 s D108 setup stays inside A and the triangle readiness stays separate."""
        c = self.data["livered"]["nl1_events"]["changing_momenta"]
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertNotIn("First, with setup", js)
        self.assertNotIn("including setup", c["cost_note"])
        self.assertIn("Each row states its own setup and what its time covers", c["cost_note"])
        for label in ('["setup", "Setup"]', '["first", "First, fresh process"]', '["warm", "Later or shared process"]',
                      '["covers", "What the time covers"]', "td.dataset.label = label;"):
            self.assertIn(label, js)  # the same labels head the table and the stacked phone rows
        self.assertEqual(generate.CHANGING_MOMENTA_COST_FIELDS,
                         ("what", "kind", "process", "clock", "setup", "first", "warm", "covers", "outcome"))
        costs = {r["what"]: r for r in c["costs"]}
        self.assertTrue(all(r.get(k) for r in c["costs"] for k in generate.CHANGING_MOMENTA_COST_FIELDS))
        five = costs["The five matrices, per modular evaluation, and their rebuild in ε"]
        self.assertEqual((five["first"], five["warm"]), ("Not an event time", "Not an event time"))
        for value in ("Components only", "Feynman-parameter route only", "0.137 s at A", "1.018 s", "0.30 ms", "not a later-event sample"):
            self.assertIn(value, five["covers"])
        for what, value in (("Triangle coefficients at 1 TeV", "about 221 s"), ("Triangle coefficients at projected 500 GeV", "about 443 s")):
            row = costs[what]
            self.assertEqual((row["first"], row["warm"]), ("Not an event time", "Not an event time"))
            self.assertIn("Incremental extension of an earlier run only, " + value, row["covers"])
        transport = costs["Synthetic transport in double precision at two fixed ε values"]
        self.assertEqual(transport["first"], "No first or later split measured")
        self.assertIn("0.39–0.41 s", transport["covers"])
        self.assertNotIn("0.30 ms", " ".join(r["warm"] for r in c["costs"]))
        self.assertIn("6.29 s internal setup", json.dumps(self.data["livered"]["nl1_events"]["timing_history"], ensure_ascii=False))

    def test_v77_direct_contour_refusals_split(self):
        """v77 live review mandatory item 2: two cold projected 500 GeV refusals (48.2 and 48.1 CPU s) apart from A 47.9, B 524.0,
        C 47.9 and F 48.0 in one changed-event process. Both range ends come from that process. The 900 s cap and the absence
        of a value stay, in the table and in the timing history."""
        c = self.data["livered"]["nl1_events"]["changing_momenta"]
        row = {r["what"]: r for r in c["costs"]}["Direct contour route, four pentabubbles"]
        self.assertEqual(row["first"], "48.2 s and 48.1 s, two separate cold processes at projected 500 GeV")
        self.assertEqual(row["warm"], "A 47.9 s · B 524.0 s · C 47.9 s · F 48.0 s, four calls in one changed-event process")
        self.assertIn("Both ends of the 47.9 to 524 s range come from the shared changed-event process", row["covers"])
        self.assertEqual(row["outcome"], "Refused. No value in six of six calls under the 900 s per event cap")
        self.assertNotIn("Not applicable", row["warm"])
        rows = [r for r in self.data["livered"]["nl1_events"]["timing_history"]["rows"] if r["run"] == "4 pentabubbles"]
        self.assertEqual([r["event"] for r in rows], ["Projected 500 GeV, two cold processes", "A, B, C and F in one changed-event process"])
        self.assertTrue(all(r["outcome"].startswith("Refused") and r["clock"] == "CPU" for r in rows))

    def test_v77_resident_lead(self):
        """v77: the latest resident run leads the card on the reviewed wording. One resident driver, a separate triangle worker and a
        launcher-witnessed fresh lower-order process per operation on one core. A 191.036 s including internal setup from inside the
        program to the report sync, B 192.568 s, A again 185.230 s, other events, F refused. Whole command and child CPU discrepancy,
        no inference from differing fingerprints, no 83- or 87-term value or sum, earlier 77 and 81 runs historical."""
        c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.assertEqual(list(c)[:10], ["id", "label", "as_of", "verdict", "verdict_label", "detail", "lead_title", "lead", "lead_rows",
                                        "lead_notes"])
        self.assertIn("173.3 GeV and m_H = 125 GeV, fixed exact rationals", c["detail"])
        self.assertEqual([(r["event"], r["wall"]) for r in c["lead_rows"]],
                         [("A", "191.036 s (A alone 184.747 s)"), ("B", "192.568 s"), ("A again", "185.230 s"),
                          ("Projected 500 GeV", "212.444 s"), ("C", "186.641 s"), ("A from four-vectors", "212.309 s"), ("F", "153.913 s")])
        self.assertTrue(all(r["outcome"].startswith("Refused") for r in c["lead_rows"]))
        self.assertIn("a refusal diagnostic only", c["lead_rows"][-1]["outcome"])
        for value in ("One resident driver", "separate triangle worker", "same core", "one fresh lower-order process per operation",
                      "no 83- or 87-term value and no sum"):
            self.assertIn(value, c["lead"])
        notes = " ".join(c["lead_notes"])
        for value in ("to the sync of its report file", "after process launch, loading and argument checks", "0.102 s", "6.185 s",
                      "Launch, final output and teardown are excluded", "parts of the operation time, not additions",
                      "1,335.352 s wall and 1,321.365 s CPU", "292.318 s", "291.303 s", "by 1.014 s", "no exact CPU time per operation",
                      "Nothing about determinism, accuracy or freshness is inferred", "witnessed by the launcher only",
                      "No complete result and no validated speed claim", "earlier 77-term and 81-term runs of 17 Dec 2026 stay historical"):
            self.assertIn(value, notes)
        text = json.dumps(c, ensure_ascii=False)
        for banned in ("83 / 87", "87 / 87", "guarantee", "speed-up of", "validated speed"):
            self.assertNotIn(banned, text.replace("no validated speed claim", ""))
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn("costTable(spec.lead_rows, spec.lead_title, LEAD_COLUMNS)", js)
        self.assertLess(js.index('leadTitle.id = "changing-momenta-lead";'), js.index('const lists = element("div", "nl1-cando");'))

    def test_v77_review_limits_and_qualified_core(self):
        """v77: concise dated limits from the independent reviews (local starting point only, 41 of 130 reversed intervals, the
        triangle matrix uncertainty, synthetic versus physical with the real cost unknown) and the crossline8 core qualified."""
        block = self.data["livered"]["nl1_events"]
        c = block["changing_momenta"]
        self.assertEqual(c["limits_title"], "Limits found by independent reviews · 17 Dec 2026")
        limits = {i["topic"]: i["text"] for i in c["limits"]}
        limits = {topic.split(" · ")[0]: text for topic, text in limits.items()}  # v78: topics carry updated, unchanged or new
        self.assertEqual(list(limits), ["Pentabubble starting point", "Pentabubble bounds", "Pentabubble lower block",
                                        "Pentabubble leg at fixed ε", "Triangle matrix", "Shared triangle reduction",
                                        "Synthetic versus physical", "One-loop and lower-order checks"])  # v79: two new topics
        self.assertIn("promising local candidate only", limits["Pentabubble starting point"])
        self.assertIn("Transfer to other events stays refused", limits["Pentabubble starting point"])
        self.assertIn("41 of 130 saved intervals", limits["Pentabubble bounds"])
        self.assertIn("empty as written", limits["Pentabubble bounds"])
        for value in ("27 entries", "493,156", "without an exact proof", "no certified error bound"):
            self.assertIn(value, limits["Triangle matrix"])
        self.assertIn("The real cost is unknown", limits["Synthetic versus physical"])
        self.assertIn("its real cost is unknown", c["kinds"][1]["text"])
        core = block["live81"]["core"]
        self.assertNotIn("at any exact physical point", core)
        self.assertIn("attempts a diagnostic evaluation of its 8 terms at an exact physical point and can fail its checks", core)
        self.assertIn("ε⁻², ε⁻¹ and ε⁰", core)
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn('limits.append(element("p", "nl1-live-kicker", spec.limits_title), list);', js)

    def test_v77_generator_refuses_blanket_or_internal(self):
        """v77: the generator refuses a cost row without its own setup or coverage, a lead without boundary notes and any internal
        run, review or candidate label in the card."""
        raw = json.loads((self.root / "livered.json").read_bytes())
        where = "livered.json nl1_events.changing_momenta"
        generate.changing_momenta_check(raw["nl1_events"]["changing_momenta"], where)
        for mutate, message in ((lambda c: c["costs"][0].pop("covers"), "covers"),
                                (lambda c: c["costs"][3].pop("setup"), "setup"),
                                (lambda c: c.pop("lead_notes"), "lead_notes"),
                                (lambda c: c["lead_rows"][0].pop("wall"), "wall"),
                                (lambda c: c["limits"][0].update(text=""), "text"),
                                (lambda c: c["lead_notes"].append("Measured in run ZZ1 under one clock."), "internal labels"),
                                (lambda c: c["kept"].append("Reviewed as A900."), "internal labels"),
                                (lambda c: c["limits"][0].update(text="Candidate A10 only."), "internal labels")):
            bad = json.loads(json.dumps(raw["nl1_events"]["changing_momenta"]))
            mutate(bad)
            with self.assertRaisesRegex(ValueError, message):
                generate.changing_momenta_check(bad, where)
        page = json.dumps(self.data["livered"]["nl1_events"], ensure_ascii=False)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(page))

    def test_v77_drawing_ids_checked_and_larger_view(self):
        """v77 live review optional item: the page checks every expected drawing id before announcing success and each gallery
        card offers a larger drawing view with a pressed state."""
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        for value in ("function missingDrawingIds(expected, drawings)", "const missing = missingDrawingIds(remaining.drawing_ids, file.drawings);",
                      "drawings are missing from the loaded file", "drawingsComplete = true;", '"Larger drawing"',
                      'card.classList.toggle("fg-card-large")', 'larger.setAttribute("aria-pressed"'):
            self.assertIn(value, js)
        self.assertLess(js.index("if (missing.length) {"), js.index('drawingStatus("loaded"'))
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        self.assertIn(".fg-card-large { grid-column: 1 / -1; }", css)
        drawings = json.loads((self.root / "drawings.json").read_bytes())["drawings"]
        self.assertTrue(all(drawings[i].lstrip().startswith("<svg") for i in self.data["remaining"]["drawing_ids"]))

    @unittest.skipUnless(shutil.which("node"), "Node is not installed")
    def test_gallery_logic(self):
        """v75: DOM-free check of the gallery helpers in dashboard.js on the committed data (gallery_logic.mjs)."""
        result = subprocess.run(["node", str(HERE / "gallery_logic.mjs"), str(self.root)], capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 0, result.stdout[-4000:] + result.stderr[-4000:])
        report = json.loads(result.stdout)
        self.assertEqual((report["slots"], report["positions"], report["distinct"], report["failures"]), (148, 215, 214, []))
        self.assertEqual(len(report["shared"]), 1)

    def test_render_validation_refuses_gaps(self):
        """v75: the generator refuses a validation record that misses a family slot, a slot whose targets differ from the family's
        representatives, or an added drawing whose SHA-256 differs from the manifest."""
        source = self.root / "remaining"
        for mutate, message in ((lambda d: d["slots"].pop(), "slots must cover every family"),
                                (lambda d: d["slots"][0]["targets"].reverse() if len(d["slots"][0]["targets"]) > 1
                                 else d["slots"][0]["targets"].append(dict(d["slots"][0]["targets"][0])), "representative graphs"),
                                (lambda d: d["added"][0].update(sha256="0" * 64), "same file, sha256 and cell")):
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp) / "remaining"
                shutil.copytree(source, target)
                path = target / "renders" / "validation.json"
                document = json.loads(path.read_bytes())
                mutate(document)
                path.write_text(json.dumps(document))
                with self.assertRaisesRegex(ValueError, message):
                    generate.build_remaining(target, self.data["milestones"])

    def test_family_drawings_cover_every_slot(self):
        """v75 (owner request and live review): all 148 family slots and 215 representative positions have a validated HEPKit drawing;
        117 added drawings are byte-identical to their manifest entries and appear in drawings.json exactly as the generator compacts
        them; the visible gallery shows them without a click, cell by cell and for the integral families."""
        remaining = self.data["remaining"]
        slots = remaining["drawing_slots"]
        self.assertEqual({k: v for k, v in slots.items() if k != "statement"},
                         {"slots": 148, "cell_slots": 49, "maximal_slots": 99, "representative_positions": 215, "distinct_graphs": 214, "added": 117})
        self.assertIsNone(remaining["missing_drawings"])
        drawn = set(remaining["drawing_ids"])
        reps = [(c["cell"], g["id"], g["name"]) for c in remaining["cells"] for f in c["families"] for g in f["representative_graphs"]]
        reps += [(f["representative_graph"]["cell"], f["representative_graph"]["id"], f["representative_graph"]["name"])
                 for f in remaining["families"]["maximal_families"]]
        self.assertEqual(len(reps), 215)
        self.assertTrue(all(g in drawn for _, g, _ in reps))
        self.assertTrue(all(f["representative_graph"]["drawn"] for f in remaining["families"]["maximal_families"]))
        self.assertEqual(len({g for _, g, _ in reps}), 214)
        # One stable id per (cell, name): the captions tell graphs with the same name in other cells apart by cell and id.
        by_name = {}
        for cell, graph, name in reps:
            by_name.setdefault((cell, name), set()).add(graph)
        self.assertTrue(all(len(ids) == 1 for ids in by_name.values()))
        drawings = json.loads((self.root / "drawings.json").read_bytes())["drawings"]
        self.assertEqual(set(drawings), drawn)
        validation = json.loads((self.root / "remaining" / "renders" / "validation.json").read_bytes())
        manifest = {e["graph_id"]: e for e in json.loads((self.root / "remaining" / "renders" / "render-manifest.json").read_bytes())["renders"]}
        self.assertEqual(len(validation["added"]), 117)
        for entry in validation["added"]:
            data = (self.root / "remaining" / "renders" / entry["file"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), entry["sha256"])
            self.assertEqual(manifest[entry["graph_id"]]["sha256"], entry["sha256"])
            self.assertEqual(drawings[entry["graph_id"]], generate.compact_svg(generate.clean_svg(data.decode("utf-8"), entry["file"])))
            self.assertTrue(entry["result"] == "passed" and all(entry["checks"].values()))
            self.assertNotRegex(data.decode("utf-8"), r"<script|\son[a-z]+=|href=\"(?!#)|<!DOCTYPE|javascript:")
        for entry in manifest.values():
            data = (self.root / "remaining" / "renders" / entry["file"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), entry["sha256"])
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        self.assertLess(js.index("card.append(familyGallery("), js.index('const more = element("details", "cell-more");'))
        self.assertLess(js.index('"gallery-integral-families"'), js.index("  block.append(maximal);"))
        self.assertIn('drawingImage(graph, {title: entry.title}, "fg-drawing")', js)
        self.assertIn('element("span", "fg-hash", "id " + graph.id.slice(0, 8))', js)
        self.assertIn("grid-template-columns: repeat(auto-fill, minmax(min(100%, 12.5rem), 1fr))", css)
        self.assertIn(".fg-card:has(.graph-wide) { grid-column: 1 / -1; }", css)
        self.assertNotRegex(css[css.index("/* v75: family drawings"):], r"span \d")

    def test_d1_o1_visible_headlines_name_archived_500(self):
        """v72 (v71 live review D1-O1): the two visible 530 / 530 strategy headlines and the summary row name archived 500 GeV."""
        strat = {i["id"]: i for i in self.data["remaining"]["families"]["pipeline"]["strategy"]["items"]}
        self.assertIn("all nₗ¹ 530 / 530 complete at archived 500 GeV", strat["d0937-closing-path"]["headline"])
        self.assertTrue(strat["priorities-and-hold"]["headline"].startswith("nₗ¹ is COMPLETE at archived 500 GeV as an exact ground truth: 530 of 530"))
        self.assertIn("nₗ¹ was completed first, at the archived 500 GeV event,", strat["priorities-and-hold"]["text"])
        for item in strat.values():
            if "530" in item.get("headline", ""):
                self.assertIn("archived 500 GeV", item["headline"])
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertIn('row("All nₗ¹ cells, archived 500 GeV",', js)
        self.assertNotIn('row("All nₗ¹ cells",', js)
        prose = json.dumps([self.livered["programme_progress"], self.livered["closing_path"]["subtitle"]], ensure_ascii=False)
        for found in re.finditer(r"530 (?:/|of) 530", prose):
            self.assertRegex(prose[found.start():found.start() + 160], r"500 GeV", prose[found.start():found.start() + 160])
        script = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertNotIn("arbitrary-point", script)
        self.assertNotIn("at an arbitrary point", script)
        page = (self.root / "index.html").read_text(encoding="utf-8")
        self.assertLess(page.index('id="coverage-controls"'), page.index('id="nl1-events"'))
        self.assertLess(page.index('id="nl1-events"'), page.index('id="matrices"'))
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        self.assertIn("minmax(min(100%, 17rem), 1fr)", css)

    def test_v70_review_items(self):
        """v69 live review: D1-O1 names the hard cross on exactly four 1 TeV rows per nₗ¹ double-virtual table, nothing else
        renamed; D1-O2 lets legend items wrap below 380 px only; D1-O3 pins the introducing revision of the six
        sector215_upstream sources, whose blobs are unchanged at the recorded revision."""
        ms = {m["id"]: m for m in self.data["milestones"]}
        for cell, name in (("gg-double_virtual-1", "gg"), ("qqbar-double_virtual-1", "q q̄")):
            labels = [x["label"] for x in ms[cell]["measurements"]]
            prefixed = [x for x in labels if x.startswith(self.HARD_CROSS_ROW)]
            self.assertEqual([x[len(self.HARD_CROSS_ROW):] for x in prefixed],
                             [f"{name} · μ = mₜ (fixture scale μ² = 30625 GeV²)", f"{name} · μ = mₜ · quoted error (conditional linear envelope)",
                              f"{name} · μ² = 1 GeV² (analytic (μ²)^ε transport only)",
                              f"{name} · μ² = 1 GeV² · quoted error (conditional linear envelope)"])
            self.assertFalse([x for x in labels if x.startswith(f"1 TeV · {name} · μ")])
            self.assertIn("500 GeV · combined nₗ¹ minimal hard, μ = mₜ", labels)  # neighbours unchanged
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        self.assertIn(".chart-legend-item { display: inline-flex; align-items: center; gap: 0.3rem; white-space: nowrap; }", css)
        narrow = re.findall(r"@media \(max-width: ([\d.]+)rem\) \{ \.chart-legend-item \{([^}]*)\} \}", css)
        self.assertEqual(len(narrow), 1)
        self.assertEqual(float(narrow[0][0]) * 16, 380)
        for value in ("white-space: normal", "max-width: 100%", "overflow-wrap: anywhere"):
            self.assertIn(value, narrow[0][1])
        catalogue = json.loads((self.root / "catalogue.json").read_bytes())
        up = [s for s in catalogue["sources"] if s.get("path", "").startswith("reduction/sector215_upstream/")]
        self.assertEqual((len(up), {s.get("revision") for s in up}), (6, {self.UPSTREAM}))
        urls = {s["id"]: s["url"] for s in self.data["sources"]}
        for s in up:
            self.assertTrue(urls[s["id"]].endswith(f"/blob/{self.UPSTREAM}/{s['path']}"))
            blobs = [subprocess.run(["git", "-C", str(self.root), "rev-parse", f"{rev}:{s['path']}"], capture_output=True, text=True)
                     for rev in (self.UPSTREAM, self.REVISION)]
            if all(b.returncode == 0 for b in blobs):
                self.assertEqual(blobs[0].stdout, blobs[1].stdout)

    def test_certified_headlines_untouched(self):
        d = self.pillars["d0937-closure"]
        self.assertEqual((d["status_label"], d["metric"]), ("COMPLETE · bdcc0db0", "443 / 443"))
        p = self.pillars["gg-nl1-precision"]
        self.assertEqual((p["status_label"], p["metric"]), ("Public · ebfed050", "< 0.50× gate_B"))
        l = self.pillars["livered-symbolica"]
        self.assertEqual((l["status_label"], l["metric"]), ("Certified · Track 1P-d", "47.0 s p50"))
        self.assertIn("RustFlow PR #3 (bank5 boundary cache, 10.07× faster, 32 / 32 non-vacuum parity PASS) deployed", l["details"][-1])
        self.assertIn("47.025 s p50 / 60.406 s mean", self.items["certified-livered-track1pd"]["summary"])
        nl1 = next(c for c in self.data["livered"]["critical_path"]["components"] if c["id"] == "double-virtual-nl1")
        self.assertEqual((nl1["complete"], nl1["graphs"], nl1["open"]), (530, 530, 0))
        # v65: the complete component is the archived 500 GeV event only (graphs, hard remainders, checked combination)
        self.assertEqual(nl1["title"], "nₗ¹ double virtual at the archived 500 GeV event")
        self.assertIn("COMPLETE at the archived 500 GeV event only", nl1["scope"])
        self.assertIn("The 1 TeV event and every other phase-space point are NOT released", nl1["scope"])
        self.assertIn("stay open because they cover both events", nl1["note"])
        status = {m["id"]: m["status"] for m in self.data["milestones"]}
        self.assertEqual((status["gg-double_virtual-1"], status["qqbar-double_virtual-1"]), ("open", "open"))

    def test_nl1_double_virtual_500gev_combination(self):
        comps = {c["id"]: c for c in self.livered["critical_path"]["components"]}
        nl1 = comps["double-virtual-nl1"]
        self.assertEqual((nl1["state"], nl1["eta"], nl1["cells"]), ("complete", "Done", ["qqbar-two_loop_born-1", "gg-two_loop_born-1"]))
        for value in ("8603879a", "52 / 52 entries", "q q̄ and gg separately", "μ² = 1 GeV² and μ = mₜ"):
            self.assertIn(value, nl1["scope"])
        for value in ("budget A 0.4816 / 0.4299× gate_B", "budget B 109.20× gate_B", "not a 1-sigma", "pole-target miss",
                      "linear-model exceedance", "unit Higgs–top vertex (y_t/√2 = 1)"):
            self.assertIn(value, nl1["note"])
        row = self.items["public-8603879a-nl1-archived500-double-virtual"]
        for value in ("archived 500 GeV event only", "52 / 52 entries", "2,928 / 4,482 unchanged", "the 1 TeV event stays open"):
            self.assertIn(value, row["summary"])
        self.assertTrue(row["models"].startswith("Claude Opus 5.5") and "Gemini 4 Neon" in row["models"])
        ms = {m["id"]: m for m in self.data["milestones"]}
        for cell, ch in (("gg-double_virtual-1", "gg"), ("qqbar-double_virtual-1", "qqbar")):
            m = ms[cell]
            self.assertEqual(m["status"], "open")
            self.assertIn("public at the archived 500 GeV event only (8603879a", m["summary"])
            self.assertIn("not released at the 1 TeV event", m["summary"])
            vals = [x["value"] for x in m["measurements"] if x["label"].startswith("500 GeV · combined nₗ¹ minimal hard")]
            self.assertEqual(len(vals), 2)
            res = json.loads((HERE.parents[1] / self.DV_PACKAGE / "results.json").read_bytes()) \
                if (HERE.parents[1] / self.DV_PACKAGE / "results.json").is_file() else None
            if res is not None:
                self.assertEqual(vals, [res["headline"][f"{ch}/mu2=1GeV2"]["hard_BN_nl1"], res["headline"][f"{ch}/mu=mt"]["hard_BN_nl1"]])

    def test_vocabulary(self):
        text = json.dumps([self.livered, self.families["pipeline"]["strategy"], self.data["livered"]["critical_path"]], ensure_ascii=False)
        self.assertNotIn("live" + "Red", text)
        self.assertNotIn(chr(64), json.dumps(self.livered, ensure_ascii=False))
        self.assertIsNone(re.search(r"\b(?:" + "pa" + "rent|" + "nat" + r"ive)\b|127[- ]bit|\bH" + r"V\b", text, re.I))
        self.assertIsNone(re.search(r"\bba" + r"tch\b", json.dumps(self.livered, ensure_ascii=False), re.I))
        models = set(re.findall(r"Claude [A-Z][a-z]+ [\d.]+|GPT [\d.]+ [A-Z][a-z]+|Gemini [\d.]+ [A-Z][a-z]+", text))
        self.assertEqual(models, {"Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon"})


class DashboardV78(unittest.TestCase):
    """Dashboard v78 (17 Dec 2026): the q11 update at e2930e39 in the changing-momenta card, its timed run apart from the release
    replay, updated review limits with unchanged topics marked, a pannable larger drawing on phones, counts and drawings unchanged."""

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]

    def test_snapshot_counts_and_drawings_unchanged(self):
        self.assertEqual(self.data["snapshot"]["revision"], DashboardV77.REVISION)  # v79: the dashboard-only v78 record
        self.assertEqual(self.data["snapshot"]["latest_science"], "e2930e396b1d469234ac588443145b99c392e3b4")
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], self.data["snapshot"]["revision"])
        cells = {c["cell"]: c for c in self.data["remaining"]["cells"]}
        self.assertEqual((sum(c["tally"]["complete"] for c in cells.values()), sum(c["total"]["count"] for c in cells.values())), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in self.data["remaining"]["cells"])
                         + len(self.data["remaining"]["families"]["maximal_families"]), 148)

    def test_public_q11_block(self):
        c = self.c
        keys = list(c)
        self.assertEqual(keys[6:10], ["lead_title", "lead", "lead_rows", "lead_notes"])  # the reviewed lead stays first
        at = keys.index("public_title")  # v79: after the new private progress block
        self.assertEqual(keys[at:at + 4], ["public_title", "public_lead", "public_items", "public_links"])
        self.assertIn("e2930e39", c["public_title"])
        self.assertIn("No number, threshold, schedule or count changed", c["public_lead"])
        items = {i["topic"]: i["text"] for i in c["public_items"]}
        self.assertEqual(list(items), ["Tests and refusals", "Independent rebuild of both versions", "Unchanged values",
                                       "Validation still missing", "Timing"])
        for value in ("30 automated tests pass", "13 for the checked comparison tools", "7 for failure handling", "4 controls",
                      "4 identity", "2 for the evaluator", "no result line", "exactly planar event are refused", "never pass"):
            self.assertIn(value, items["Tests and refusals"])
        self.assertIn("13 different events and A repeated", items["Independent rebuild of both versions"])
        self.assertIn("All 14 value series are bitwise identical", items["Unchanged values"])
        for value in ("matched 6 events", "no partner for the other 7", "6.00459 u", "No external one-loop cross-check", "No validation"):
            self.assertIn(value, items["Validation still missing"])
        for value in ("244.71 s wall and 242.35 s CPU", "about 17.3 s per event", "launch, setup and child processes included",
                      "238.62 s wall", "not a second speed measurement"):
            self.assertIn(value, items["Timing"])
        self.assertEqual([l["url"] for l in c["public_links"]],
                         ["https://github.com/ValentinHirschi/pp_tth/commit/e2930e396b1d469234ac588443145b99c392e3b4",
                          "https://github.com/ValentinHirschi/pp_tth/tree/e2930e396b1d469234ac588443145b99c392e3b4/benchmarks/qqbar-nl1-livered/q11"])
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertLess(js.index('leadTitle.id = "changing-momenta-lead";'), js.index('pubTitle.id = "changing-momenta-public";'))
        self.assertLess(js.index('pubTitle.id = "changing-momenta-public";'), js.index('const lists = element("div", "nl1-cando");'))

    def test_q11_timed_run_apart_from_release_replay(self):
        costs = {r["what"]: r for r in self.c["costs"]}
        run = costs["q11, 11 of 87 terms, 14 events, original timed run"]
        replay = costs["q11 release replay, the same 14 events after rebuilding both versions"]
        self.assertEqual((run["clock"], replay["clock"]), ("wall / CPU", "wall / CPU"))
        self.assertIn("All 14 events 244.71 s wall and 242.35 s CPU", run["warm"])
        self.assertIn("including launch, setup and child processes", run["covers"])
        self.assertIn("No independent validation", run["outcome"])
        self.assertEqual(replay["kind"], "Rebuild check, not a new speed measurement")
        self.assertIn("238.623 s wall and 236.412 s CPU", replay["warm"])
        self.assertIn("not a speed-up claim", replay["covers"])
        rows = [r for r in self.data["livered"]["nl1_events"]["timing_history"]["rows"] if r["run"] == "q11, 11 / 87"]
        self.assertEqual([r["value"] for r in rows], ["244.71 s / 242.35 s for all 14", "238.62 s / 236.41 s for all 14"])
        self.assertIn("not a new speed measurement", rows[1]["role"])
        history = self.data["livered"]["nl1_events"]["timing_history"]["rows"]
        self.assertEqual(history[-15:-13], rows)  # newest last, v79 adds three reduction rows after them, v80 four, v81 five, v82 one

    def test_v77_resident_run_kept(self):
        c = self.c
        self.assertTrue(c["lead_title"].startswith("Latest multi-term run · 17 Dec 2026"))
        self.assertIn("four pentabubbles and the six triangle terms", c["lead"])
        self.assertEqual(len(c["lead_rows"]), 7)
        self.assertIn("by 1.014 s", " ".join(c["lead_notes"]))
        self.assertEqual(c["costs"][0]["first"], "A 191.036 s, including that setup")

    def test_limits_and_progress_dated(self):
        limits = {i["topic"].split(" · ")[0]: i["text"] for i in self.c["limits"]}  # v79 re-marks the topics
        bounds = limits["Pentabubble bounds"]
        for value in ("41 of 130", "empty as written", "not repaired by sorting", "452 of 452", "24,971 checks", "72 comparisons",
                      "12 with the second, the 12 being a subset of the 72", "single exact points", "No transfer"):
            self.assertIn(value, bounds)
        lower = limits["Pentabubble lower block"]
        for value in ("one leg of one crossing", "up from 52", "conditional"):  # v79: 60 of 285
            self.assertIn(value, lower)
        tri = limits["Triangle matrix"]
        for value in ("27 entries", "event A only", "7 related pivots", "single implementation", "34", "493,156", "without an exact proof"):
            self.assertIn(value, tri)
        one = limits["One-loop and lower-order checks"]
        for value in ("none a validation", "12 pairs", "352 of 352", "withdrawn", "not blind", "quotient test failed at every event"):
            self.assertIn(value, one)
        topics = [p["topic"].split(" · ")[0] for p in self.c["progress"]]  # v79 adds Methods, Timings and Cost
        for topic in ("Reduction (IBP)", "Transport", "Boundaries", "Stability"):
            self.assertIn(topic, topics)
        self.assertIn("17 Dec 2026", self.c["progress_title"])
        kept = " ".join(self.c["kept"])
        for value in ("q11 update changes no value", "493,156 conditional drops", "530 / 530 only at the archived fixed 500 GeV event"):
            self.assertIn(value, kept)

    def test_milestone_row_and_plain_text(self):
        items = self.data["livered"]["recent_milestones"]["items"]
        self.assertEqual(len(items), 12)
        row = items[0]
        self.assertEqual((row["id"], row["status"], row["utc"]), ("public-e2930e39-qqbar-q11-stricter-checks", "public", "2026-12-17T08:42:38Z"))
        for value in ("no graph credit", "30 tests", "bitwise identical on all 14 events", "6 events matched and 7 without a partner",
                      "6.00459 u", "No validation", "2,935 / 4,482 unchanged"):
            self.assertIn(value, row["summary"])
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)  # v79: models line apart
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        for word in ("steward", "fail closed", "two-tree", "Opus", "Astra"):
            self.assertNotIn(word, text)

    def test_generator_refuses_incomplete_public_block(self):
        where = "livered.json nl1_events.changing_momenta"
        spec = self.raw["nl1_events"]["changing_momenta"]
        generate.changing_momenta_check(spec, where)
        for mutate, message in ((lambda c: c.pop("public_links"), "public links"),
                                (lambda c: c["public_links"][0].update(url="http://example.org/x"), "HTTPS"),
                                (lambda c: c.pop("public_lead"), "public_lead"),
                                (lambda c: c["public_items"][0].update(text=""), "text"),
                                (lambda c: c["public_items"].append({"topic": "Timing", "text": "Timed in run ZZ7."}), "internal labels")):
            bad = json.loads(json.dumps(spec))
            mutate(bad)
            with self.assertRaisesRegex(ValueError, message):
                generate.changing_momenta_check(bad, where)

    def test_phone_pan_view(self):
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        for value in ('const pan = element("div", "fg-pan");', "figure.append(pan, caption);", 'card.querySelectorAll(".fg-pan")',
                      "pan.tabIndex = 0;", 'pan.removeAttribute("tabindex");', "pan.scrollLeft = 0;"):
            self.assertIn(value, js)
        css = (self.root / "dashboard.css").read_text(encoding="utf-8")
        self.assertIn(".fg-card-large .fg-pan { overflow-x: auto;", css)
        phone = css[css.index("/* v78: newly public package block"):css.rindex("@media (max-width: 40rem)")]
        self.assertIn(".fg-card-large .fg-pan .fg-drawing { width: 250%; max-width: none; }", phone)
        self.assertIn(".fg-card-large .fg-pan .fg-drawing.graph-wide { width: 400%; }", phone)


class DashboardV79(unittest.TestCase):
    """Dashboard v79 (17 Dec 2026): new private reduction progress after the reviewed 77 of 87 lead, in plain words. The shared
    triangle factorization at event A in modular arithmetic for 657 requests with its limits and clocks, one target exact in the
    dimension at events A and B only, one D107 leg at two fixed epsilon values with 40 fault tests, D108 coverage 60 of 285. The
    snapshot is the dashboard-only record 421a915f and the published evaluator stays e2930e39. Counts and drawings unchanged."""

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}

    def test_snapshot_counts_and_drawings_unchanged(self):
        snap = self.data["snapshot"]
        self.assertEqual((snap["revision"], snap["latest_science"]),  # v80: the dashboard-only v79 record
                         (DashboardV77.REVISION, "e2930e396b1d469234ac588443145b99c392e3b4"))
        self.assertEqual(snap["timestamp"], "2026-12-17T18:01:12Z")  # v84: commit time of the dashboard-only v83 record
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in cells) + len(self.data["remaining"]["families"]["maximal_families"]), 148)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)

    def test_lead_first_then_news_then_public(self):
        keys = list(self.c)
        self.assertEqual(keys[6:10], ["lead_title", "lead", "lead_rows", "lead_notes"])
        self.assertEqual(keys[10:14], ["news_title", "news_lead", "news_items", "news_models"])
        self.assertEqual(keys[14], "public_title")
        self.assertIn("77 of the 87 terms", self.c["lead"])
        self.assertIn("four pentabubbles and the six triangle terms", self.c["lead"])
        self.assertTrue(all("Refused" in r["outcome"] for r in self.c["lead_rows"]))
        for value in ("small set of basic integrals, called masters", "called reduction", "no integral value", "77 of 87 terms and ten missing"):
            self.assertIn(value, self.c["news_lead"])
        self.assertEqual(self.c["news_models"], "Private producer runs → GPT 6.3 Astra independent reviews → Claude Opus 5.5 release commit. "
                                                "Private diagnostics only.")
        js = (self.root / "dashboard.js").read_text(encoding="utf-8")
        self.assertLess(js.index('leadTitle.id = "changing-momenta-lead";'), js.index('newsTitle.id = "changing-momenta-news";'))
        self.assertLess(js.index('newsTitle.id = "changing-momenta-news";'), js.index('pubTitle.id = "changing-momenta-public";'))
        self.assertIn(".nl1-news {", (self.root / "dashboard.css").read_text(encoding="utf-8"))

    def test_shared_triangle_solve(self):  # v80: kept as the original method in its cost row, stability and kept lines
        costs = {r["what"]: r for r in self.c["costs"]}
        tri = costs["Shared triangle reduction at event A, original method, one factorization and 657 solves"]
        for value in ("2⁶¹ − 1", "d = 211/17", "786 requests"):
            self.assertIn(value, tri["process"])
        self.assertEqual(tri["first"], "One factorization of the 114,312-row system, 0.270 s")
        self.assertIn("657 solves in batches of up to eight 40.245 s · checks 0.945 s", tri["warm"])
        for value in ("44.929 s wall and 43.528 s CPU", "repeats the same modular inversions", "Original method of the previous update"):
            self.assertIn(value, tri["covers"])
        self.assertIn("about 2.4 s", tri["setup"])
        stability = {p["topic"]: p["text"] for p in self.c["progress"]}["Stability · updated"]
        self.assertIn("At the original single sample 24,167 pivots came from fill-in", stability)
        self.assertIn("including all 86 empty ones", self.c["news_items"][0]["text"])  # v81: the grouped check names the empty requests
        five = costs["Triangle reduction at five modular samples, new method"]
        self.assertIn("All 657 residuals and 129 direct requests passed at every sample", five["outcome"])
        self.assertIn("three fault tests missing before had run", {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"])

    def test_target_and_pentabubble_legs(self):  # v80: the reference target and the D107 leg kept, news topics updated
        costs = {r["what"]: r for r in self.c["costs"]}
        target = costs["One reference target, exact in the dimension, events A and B"]
        self.assertIn("68 rows", target["covers"])
        self.assertIn("46 of 50 master coefficients zero", target["outcome"])
        self.assertIn("A 0.158 s", target["first"])
        local = self.news["Exact local results for all five targets · unchanged"]  # v81: all five, from two separate studies
        for value in ("on 68 and 3 rows", "at events A and B only"):
            self.assertIn(value, local)
        leg = " ".join((  # v81: the D107 leg lives in its limit, progress line and strict cost row
            {i["topic"]: i["text"] for i in self.c["limits"]}["Pentabubble leg at fixed ε · unchanged"],
            {p["topic"]: p["text"] for p in self.c["progress"]}["Reduction (IBP) · unchanged"],
            costs["D107 leg, stricter transcript check at two fixed ε values"]["outcome"]))
        for value in ("D107", "from 0 to 1/8", "ε = 1/7 and ε = −3/11, each checked separately", "2,319", "6,185",
                      "40 rejected fault tests, not the 44", "same conventions", "a rank drop at other ε, is not excluded"):
            self.assertIn(value, leg)
        original = costs["D107 leg, exact reduction at two fixed ε values, original run"]
        self.assertIn("8.006 s wall and 7.492 s CPU", original["first"])
        self.assertIn("exact checks took 6.0 s", original["covers"])
        self.assertIn("earlier repair of one pivot that vanished", {p["topic"]: p["text"] for p in self.c["progress"]}["Stability · updated"])
        lower = self.news["Pentabubble lower block coverage · unchanged"]
        for value in ("D108", "60 of 285", "up from 52", "35 newer local witnesses", "add no target beyond these 60", "225 stay missing"):
            self.assertIn(value, lower)

    def test_costs_limits_progress_and_history(self):  # v80: original rows renamed, new rows between them, limits re-marked
        costs = {r["what"]: r for r in self.c["costs"]}
        names = list(costs)
        self.assertEqual([names[6], names[9], names[13]], [  # v81: four rows added among them, v82 one after the first-block row
            "Shared triangle reduction at event A, original method, one factorization and 657 solves",
                                                          "One reference target, exact in the dimension, events A and B",
                                                          "D107 leg, exact reduction at two fixed ε values, original run"])
        self.assertEqual(names[0], "77 of 87 terms in one resident process, latest multi-term run")
        tri = costs[names[6]]
        self.assertEqual((tri["clock"], tri["first"]), ("wall / CPU", "One factorization of the 114,312-row system, 0.270 s"))
        self.assertIn("44.929 s wall and 43.528 s CPU", tri["covers"])
        self.assertIn("B 0.208 s and 0.198 s, a fresh exact solve", costs[names[9]]["warm"])
        self.assertIn("not a new solve", costs[names[9]]["first"])
        self.assertIn("exact checks took 6.0 s", costs[names[13]]["covers"])
        for row in costs.values():
            self.assertNotIn("A 191", row["outcome"])
        limits = {i["topic"]: i["text"] for i in self.c["limits"]}
        self.assertEqual(list(limits), ["Pentabubble starting point · updated", "Pentabubble bounds · unchanged",  # v84
                                        "Pentabubble lower block · unchanged", "Pentabubble leg at fixed ε · unchanged",  # v81 re-marks
                                        "Triangle matrix · unchanged", "Shared triangle reduction · updated",
                                        "Synthetic versus physical · unchanged", "One-loop and lower-order checks · unchanged"])
        self.assertIn("60 of 285", limits["Pentabubble lower block · unchanged"])
        self.assertIn("not blind", limits["Pentabubble lower block · unchanged"])
        self.assertIn("40 rejected fault tests, not the 44", limits["Pentabubble leg at fixed ε · unchanged"])
        self.assertIn("with a fresh solve for the changed event", self.c["can"][3])
        self.assertIn("493,156", limits["Triangle matrix · unchanged"])
        self.assertIn("41 of 130", limits["Pentabubble bounds · unchanged"])
        self.assertEqual([p["topic"] for p in self.c["progress"]],
                         ["Methods · unchanged", "Reduction (IBP) · unchanged", "Transport · unchanged", "Boundaries · updated",
                          "Stability · updated", "Timings · updated", "Cost · updated"])  # v82 re-marks, v84 boundaries and cost
        self.assertIn("No full cost, rate or forecast", self.c["progress"][-1]["text"])
        kept = " ".join(self.c["kept"])
        for value in ("corrected from 44 to 40", "77 of 87 refusal stays the lead", "q11 update changes no value",
                      "530 / 530 only at the archived fixed 500 GeV event"):
            self.assertIn(value, kept)
        rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]
        self.assertEqual(len(rows), 36)  # v80 four, v81 five and v82 one row newest last
        self.assertEqual([r["run"] for r in rows[-13:-10]], ["Triangle reduction", "Reference target", "D107 leg"])
        self.assertEqual(rows[-13]["value"], "44.929 s / 43.528 s")

    def test_plain_text_and_generator_refusals(self):
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        for word in ("steward", "fail closed", "Opus", "Astra", "forecast of", "credit for"):
            self.assertNotIn(word, text)
        where = "livered.json nl1_events.changing_momenta"
        spec = self.raw["nl1_events"]["changing_momenta"]
        generate.changing_momenta_check(spec, where)
        for mutate, message in ((lambda c: c.pop("news_models"), "news_models"),
                                (lambda c: c["news_items"][0].update(text=""), "text"),
                                (lambda c: c.update(news_items=[]), "at least one topic"),
                                (lambda c: c["news_items"].append({"topic": "Timing", "text": "Timed in run ZZ9."}), "internal labels"),
                                (lambda c: c["news_items"][0].update(text="Fast; exact."), "semicolons")):
            bad = json.loads(json.dumps(spec))
            mutate(bad)
            with self.assertRaisesRegex(ValueError, message):
                generate.changing_momenta_check(bad, where)
        bad = {}
        for k, v in spec.items():
            if k.startswith("news_"):
                continue
            bad[k] = v
            if k == "verdict_label":
                bad.update({k2: spec[k2] for k2 in spec if k2.startswith("news_")})
        with self.assertRaisesRegex(ValueError, "follows the lead"):
            generate.changing_momenta_check(bad, where)


class DashboardV80(unittest.TestCase):
    """Dashboard v80 (17 Dec 2026): the triangle reduction with one factorization rebuilt per modular sample, its structure, ordering
    and diagonal inverses reused, at five samples (A, B, changed d, changed prime, A repeated) with all 657 signed residuals, 129
    direct requests and factor witnesses, its real limits and one-core clocks beside the original method. Two of five exact local
    targets at A and B, the stricter D107 transcript with 106 rejected controls and separate clocks. The q11 evaluator is qualified
    to supported exact events at the fixed masses. Snapshot 060eb277 (dashboard-only), published evaluator e2930e39. Counts and
    drawings unchanged."""

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}
        self.costs = {r["what"]: r for r in self.c["costs"]}

    def test_snapshot_evaluator_counts_and_drawings(self):
        snap = self.data["snapshot"]
        self.assertEqual(snap["revision"], DashboardV77.REVISION)  # v81: the dashboard-only v80 record
        self.assertEqual(snap["latest_science"], "e2930e396b1d469234ac588443145b99c392e3b4")
        self.assertNotEqual(snap["revision"], snap["latest_science"])  # snapshot and published evaluator never conflated
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in cells) + len(self.data["remaining"]["families"]["maximal_families"]), 148)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)  # no new graph or science row
        self.assertIn("nₗ¹ 530 / 530 only at the archived fixed 500 GeV event", " ".join(self.c["kept"]))

    def test_refusal_lead_first_then_news(self):
        keys = list(self.c)
        self.assertEqual(keys[6:14], ["lead_title", "lead", "lead_rows", "lead_notes", "news_title", "news_lead", "news_items", "news_models"])
        self.assertEqual(keys[14], "public_title")
        for value in ("77 of the 87 terms", "four pentabubbles and the six triangle terms", "no 83- or 87-term value and no sum"):
            self.assertIn(value, self.c["lead"])
        self.assertIn("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", self.c["detail"])
        self.assertTrue(all("Refused" in r["outcome"] for r in self.c["lead_rows"]))
        self.assertIn("still no new value", self.c["news_title"])  # v81 retitles the news block
        self.assertIn("whether it is new, updated or unchanged", self.c["news_lead"])
        self.assertEqual([t.rsplit(" · ", 1)[1] for t in self.news],
                         ["unchanged", "unchanged", "new", "unchanged", "unchanged", "updated", "new", "new", "updated",
                          "unchanged", "new"])  # v84
        self.assertEqual(self.c["news_models"], "Private producer runs → GPT 6.3 Astra independent reviews → Claude Opus 5.5 release commit. "
                                                "Private diagnostics only.")

    def test_five_samples_and_reuse(self):  # v81: kept in its cost row, the shared reduction limit and the methods line
        new = self.costs["Triangle reduction at five modular samples, new method"]
        for value in ("five samples in a row", "A with changed d", "A with a changed prime", "A repeated"):
            self.assertIn(value, new["process"])
        self.assertIn("The repeat was bit-identical", new["covers"])
        self.assertIn("All 657 residuals and 129 direct requests passed at every sample", new["outcome"])
        self.assertIn("reuses its structure, ordering and diagonal inverses",
                      {p["topic"]: p["text"] for p in self.c["progress"]}["Methods · unchanged"])
        limits = {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"]
        for value in ("250 million visit cap", "was amended", "29 of 30 controls as planned", "the one miss being a wrong expectation",
                      "three fault tests missing before had run", "two input header hashes unverified", "No master value"):
            self.assertIn(value, limits)

    def test_new_clocks_beside_original(self):  # v81: the v80 clocks stay in their cost rows, history and timings line
        names = list(self.costs)
        self.assertEqual([names[i] for i in (5, 6, 7, 9, 12, 13)], ["Triangle reduction at five modular samples, new method",
                                                                     "Shared triangle reduction at event A, original method, one factorization and 657 solves",
                                                                     "Five triangle targets, exact in the dimension, events A and B",
                                                                     "One reference target, exact in the dimension, events A and B",
                                                                     "D107 leg, stricter transcript check at two fixed ε values",
                                                                     "D107 leg, exact reduction at two fixed ε values, original run"])
        new = self.costs[names[5]]
        self.assertEqual(new["first"], "A 3.615 s wall, with factorization 0.606 s and the 657 solves 0.725 s")
        self.assertIn("B 3.139 s with factorization 0.539 s and solves 0.620 s", new["warm"])
        self.assertIn("about 0.99 s", new["setup"])
        self.assertIn("20.474 s wall and 20.067 s CPU", new["covers"])
        self.assertIn("Not an end-to-end speed-up", new["covers"])
        self.assertIn("29 of 30 controls", new["outcome"])
        self.assertIn("Original method of the previous update, kept as measured", self.costs[names[6]]["covers"])
        rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]
        self.assertEqual([r["run"] for r in rows[-10:-6]], ["Triangle reduction, new method", "Triangle solves", "Five triangle targets",
                                                            "D107 leg, strict check"])  # v82: one more row after them
        self.assertEqual(rows[-9]["value"], "40.245 s original, 0.725 s and 0.698 s new")
        self.assertIn("not an end-to-end speed-up", rows[-9]["outcome"])
        self.assertTrue(all(r["date"] == "2026-12-17" for r in rows[-10:-6]))
        self.assertIn("3.1 to 3.6 s wall per sample", {p["topic"]: p["text"] for p in self.c["progress"]}["Timings · updated"])

    def test_exact_targets_and_d107(self):  # v81: the earlier record kept beside all five targets, D107 in its rows and limit
        local = self.news["Exact local results for all five targets · unchanged"]
        for value in ("events A and B only", "68 and 3 rows", "reverse order", "all 50 master coefficients compared",
                      "stayed inconclusive", "missed stale-event control of the 3-row target", "no general reduction"):
            self.assertIn(value, local)
        self.assertIn("which was no disproof", " ".join(self.c["kept"]))
        five = self.costs["Five triangle targets, exact in the dimension, events A and B"]
        self.assertIn("three inconclusive", five["outcome"])
        self.assertIn("7.362 s and 7.200 s wall", five["covers"])
        strict = self.costs["D107 leg, stricter transcript check at two fixed ε values"]
        for value in ("full ranks 2,319 and 6,185", "106 of 106 faults rejected", "88 transcript edits, 14 system and 4 assembly faults"):
            self.assertIn(value, strict["outcome"])
        self.assertIn("never added", strict["covers"])
        clocks = strict["first"] + " " + strict["warm"]
        for value in ("8.381 s", "8.382 s", "71.994 s", "87.829 s", "20.936 s and 23.227 s", "234.547 s and 254.898 s"):
            self.assertIn(value, clocks)
        leg = {i["topic"]: i["text"] for i in self.c["limits"]}["Pentabubble leg at fixed ε · unchanged"]
        for value in ("40 rejected fault tests, not the 44", "second implementation of the same conventions", "vanishes at both values"):
            self.assertIn(value, leg)
        self.assertIn("8.006 s wall", self.costs["D107 leg, exact reduction at two fixed ε values, original run"]["first"])

    def test_q11_qualified_and_kept(self):
        self.assertIn("at any supported exact event at the fixed masses", self.c["public_lead"])
        self.assertIn("exactly planar events are refused", self.c["public_lead"])
        self.assertNotIn("at any exact event", json.dumps(self.c, ensure_ascii=False))
        self.assertIn("supported exact event at the fixed masses in about 17 s", self.c["can"][1])
        kept = " ".join(self.c["kept"])
        for value in ("original triangle method of the previous update stays as measured", "not an end-to-end speed-up",
                      "250 million visit cap", "29 of 30 control count", "two unverified header hashes", "three inconclusive targets",
                      "corrected from 44 to 40", "The 81-term run of 17 Dec 2026 is historical", "nine live triangle check failures stand"):
            self.assertIn(value, kept)
        self.assertTrue(self.c["kept"][-1].startswith("Counts unchanged"))
        self.assertEqual(self.c["progress"][-1]["topic"], "Cost · updated")  # v84
        self.assertIn("faster method", self.data["livered"]["programme_progress"]["subtitle"])

    def test_plain_text(self):
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        for word in ("steward", "Opus", "Astra", "forecast of", "credit for", "speed-up of", "times faster", "completed the"):
            self.assertNotIn(word, text)
        generate.changing_momenta_check(self.raw["nl1_events"]["changing_momenta"], "livered.json nl1_events.changing_momenta")


class DashboardV81(unittest.TestCase):
    """Dashboard v81 (17 Dec 2026): the six triangle terms (public graphs D111, D112, D117, D118, D123, D124), each projected on
    the Born amplitude, grouped before one shared transpose solve, with the same signed 50 master coefficients as the member sum
    and the contraction of all routes at eight modular settings and four returns, in this sample only, and its limits. The
    independent validator of the five samples (41 of 42, 42 of 43 amended), all five exact local targets at A and B from two
    separate studies, the pole order of the first singular block near d = 4 and 6 at sampled fields only, separate one-core
    clocks never added. Snapshot 4335c658 (dashboard-only), published evaluator e2930e39. Counts and drawings unchanged."""

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}
        self.costs = {r["what"]: r for r in self.c["costs"]}

    def test_snapshot_evaluator_counts_and_drawings(self):
        snap = self.data["snapshot"]
        self.assertEqual((snap["revision"], snap["latest_science"], snap["timestamp"]),  # v82: the dashboard-only v81 record
                         (DashboardV77.REVISION, "e2930e396b1d469234ac588443145b99c392e3b4", "2026-12-17T18:01:12Z"))  # v84
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in cells) + len(self.data["remaining"]["families"]["maximal_families"]), 148)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)  # no new graph or science row
        self.assertTrue(self.c["kept"][-1].startswith("Counts unchanged: 2,935 / 4,482 graphs"))
        self.assertIn("nₗ¹ 530 / 530 only at the archived fixed 500 GeV event", self.c["kept"][-1])

    def test_refusal_lead_first_then_news(self):
        keys = list(self.c)
        self.assertEqual(keys[6:15], ["lead_title", "lead", "lead_rows", "lead_notes", "news_title", "news_lead", "news_items",
                                      "news_models", "public_title"])
        for value in ("77 of the 87 terms", "four pentabubbles and the six triangle terms", "no 83- or 87-term value and no sum"):
            self.assertIn(value, self.c["lead"])
        self.assertIn("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", self.c["detail"])
        self.assertTrue(all("Refused" in r["outcome"] for r in self.c["lead_rows"]))
        self.assertIn("still no new value", self.c["news_title"])  # v82 retitles the news block
        for value in ("same answer as solving them one by one, in a small modular sample", "no integral value",
                      "77 of 87 terms and ten missing", "whether it is new, updated or unchanged"):
            self.assertIn(value, self.c["news_lead"])
        self.assertEqual(list(self.news), ["Six triangle terms grouped before one solve · unchanged", "What the grouped check does not show · unchanged",
                          "A later triangle replay applied the phase and scale twice · new",  # v84: four new topics
                          "Independent validator of the triangle reduction · unchanged", "Exact local results for all five targets · unchanged",
                          "Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated",
                          "Finer triangle blocks from matching rows to pivot columns · new",
                          "Why the 86 empty routes vanish, and the proposed basis · new",
                          "Time of these checks · updated", "Pentabubble lower block coverage · unchanged",
                          "Starting values of the four lower pentabubble equations · new"])  # v84
        self.assertEqual(self.c["news_models"], "Private producer runs → GPT 6.3 Astra independent reviews → Claude Opus 5.5 release commit. "
                                                "Private diagnostics only.")

    def test_grouped_triangle_terms_in_sample_only(self):
        text = self.news["Six triangle terms grouped before one solve · unchanged"]
        for value in ("public graphs D111, D112, D117, D118, D123 and D124", "projected on the Born amplitude", "'t Hooft–Veltman",
                      "added before one shared solve of the transposed triangle system", "two fixed rational events, A and B",
                      "away from the poles, d = 211/17 and d = 307/19", "two primes", "All eight distinct settings passed",
                      "plus four return checks", "same signed coefficients for all 50 masters", "the grouped solve",
                      "the sum of the six terms solved one by one", "the contraction of all 786 separately routed requests",
                      "750 carry numerator support, including all 86 empty ones", "scaleless integrals vanish",
                      "in this sample only"):
            self.assertIn(value, text)
        gaps = self.news["What the grouped check does not show · unchanged"]
        for value in ("No integral is evaluated", "no Laurent coefficient is tested or proved", "no full timing and no graph credit",
                      "automatic success summary", "inspected separately", "share the route assembly, the factors and the residual code",
                      "two of the twelve provider primes and at the two primes of the solve", "29 of 30", "41 of 42"):  # v82
            self.assertIn(value, gaps)
        row = self.costs["Six triangle terms grouped before one shared solve, eight modular settings"]
        self.assertEqual(list(self.costs).index(row["what"]), 3)
        self.assertEqual(row["first"], "Numerator run at A 13.918 s CPU, preparation included")
        for value in ("13.520 s", "13.034 s CPU", "2.928 to 3.292 s wall each", "0.543 to 0.610 s", "0.697 to 0.805 s"):
            self.assertIn(value, row["warm"])
        for value in ("gave 38.675 s, first-setting controls included", "38.755 s wall and 38.427 s CPU", "never added",
                      "Not a speed-up and not an event time"):  # v82: internal timer and whole process apart
            self.assertIn(value, row["covers"])
        self.assertIn("2.74 s, 2.64 s and 2.59 s CPU", row["setup"])
        self.assertIn("four returns", row["outcome"])

    def test_validator_targets_and_first_block(self):
        val = self.news["Independent validator of the triangle reduction · unchanged"]
        for value in ("separately written validator", "full rank 114,312", "39,300 signed master slots", "41 of 42", "42 of 43",
                      "declared after the second run, before any new code", "shares the process, the input bytes and the claim format",
                      "not exact proofs"):
            self.assertIn(value, val)
        local = self.news["Exact local results for all five targets · unchanged"]
        for value in ("All five chosen triangle targets", "at events A and B only", "two separate studies", "68 and 3 rows",
                      "254, 239 and 242 rows", "narrower degree bound these three stayed inconclusive", "record is kept",
                      "missed stale-event control of the 3-row target stands", "62 solution controls",
                      "added after its results were locked", "no combined solve and no general reduction"):
            self.assertIn(value, local)
        pole = " ".join((self.costs["First singular block of the triangle system, near d = 4 and d = 6"]["outcome"],  # v82: kept rows
                         self.news["Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated"], " ".join(self.c["kept"])))
        for value in ("Deepest inverse pole of order two at all eight settings", "first block has no shift and keeps order two at both",  # v83
                      "first-block pole analysis and its clocks stay as recorded", "no pole bound for the whole system"):
            self.assertIn(value, pole)
        names = list(self.costs)
        self.assertEqual([names[i] for i in (4, 8, 10)], ["Independent validator of the triangle reduction, five modular samples",
                                                         "Three more triangle targets, exact in the dimension, events A and B",
                                                         "First singular block of the triangle system, near d = 4 and d = 6"])
        self.assertIn("41 of 42 controls, 42 of 43", self.costs[names[4]]["outcome"])
        self.assertIn("Common setup about 2.0 s", self.costs[names[8]]["setup"])
        self.assertIn("for this block only", self.costs[names[10]]["outcome"])
        self.assertIn("No bound for the whole system", self.costs[names[10]]["outcome"])

    def test_separate_clocks_never_added(self):
        clock = self.news["Time of these checks · updated"]
        for value in ("Separate diagnostics, never added together", "13.918 s, 13.520 s and 13.034 s CPU",  # v83
                      "2.74 s, 2.64 s and 2.59 s CPU of preparation and compilation", "Apart from them",
                      "38.755 s wall and 38.427 s CPU", "16.39 s wall", "86.26 s wall", "0.544 s, 0.622 s and 0.519 s",
                      "about 2.0 s of common setup", "58.105 s, 83.408 s and 60.040 s", "neither a speed-up nor a full cost"):
            self.assertIn(value, clock)
        rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]
        self.assertEqual([(r["run"], r["clock"]) for r in rows[-6:-1]],  # v82: one more row after them
                         [("Six triangle terms grouped", "wall"), ("Triangle numerators", "CPU"), ("Triangle validator", "wall"),
                          ("Three more triangle targets", "wall"), ("First triangle block poles", "wall")])
        self.assertTrue(all(r["date"] == "2026-12-17" for r in rows[-6:-1]))
        self.assertEqual(len(self.c["costs"]), 22)  # v82: one census row
        self.assertIn("Rows are never added up", self.c["cost_note"])

    def test_progress_limits_kept_and_can(self):
        self.assertEqual([p["topic"] for p in self.c["progress"]],
                         ["Methods · unchanged", "Reduction (IBP) · unchanged", "Transport · unchanged", "Boundaries · updated",
                          "Stability · updated", "Timings · updated", "Cost · updated"])  # v82 re-marks, v84 boundaries and cost
        prog = {p["topic"]: p["text"] for p in self.c["progress"]}
        self.assertIn("summed before one shared solve", prog["Methods · unchanged"])
        self.assertIn("all five chosen targets have exact local results at events A and B", prog["Reduction (IBP) · unchanged"])
        self.assertIn("The first block, 4,138 equations, has no shift and keeps order two", prog["Stability · updated"])  # v83
        self.assertIn("None is added to another", prog["Timings · updated"])
        limits = {i["topic"]: i["text"] for i in self.c["limits"]}
        shared = limits["Shared triangle reduction · updated"]
        for value in ("conditional zero of the 86 empty requests", "at two of the twelve provider primes and the two solve primes",
                      "automatic success summary is incomplete", "41 of 42, and 42 of 43",
                      "Every one of the 14,420 diagonal blocks, after a fixed scaling of its rows and columns, now has a local pole order",  # v83
                      "No master value, Laurent coefficient, global pole bound"):
            self.assertIn(value, shared)
        kept = " ".join(self.c["kept"])
        for value in ("41 of 42 in the original runs and 42 of 43 after the amendment", "29 of 30", "62 solution controls came after",
                      "missed stale-event control of the 3-row target", "corrected from 44 to 40", "77 of 87 refusal stays the lead",
                      "q11 update changes no value", "The 81-term run of 17 Dec 2026 is historical"):
            self.assertIn(value, kept)
        self.assertIn("same signed master coefficients as solving them one by one", self.c["can"][2])
        self.assertIn("all five chosen triangle targets", self.c["can"][3])
        self.assertIn("the 86 empty requests rest on a conditional zero", self.c["cannot"][1])
        self.assertIn("at any supported exact event at the fixed masses", self.c["public_lead"])
        self.assertIn("summed the six triangle terms before one shared solve", self.data["livered"]["programme_progress"]["subtitle"])

    def test_plain_text_without_internal_target_numbers(self):
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        for word in ("steward", "Opus", "Astra", "forecast of", "credit for", "speed-up of", "times faster", "completed the"):
            self.assertNotIn(word, text)
        news = json.dumps(self.c["news_items"], ensure_ascii=False)
        for word in ("187", "484", "target 236", "target 238", "target 29"):
            self.assertNotIn(word, news)
        generate.changing_momenta_check(self.raw["nl1_events"]["changing_momenta"], "livered.json nl1_events.changing_momenta")


class DashboardV82(unittest.TestCase):
    """Dashboard v82 (17 Dec 2026): the independent fits of the grouped triangle check are described correctly in both passages
    (four fits per event, at two of the twelve provider primes and the two solve primes, the other ten provider primes only
    through the reconstruction and its held-out checks), internal timers are told apart from whole and supervised process clocks,
    and the local pole census of all 14,420 diagonal triangle blocks near d = 4 and 6 is shown as sampled local modular evidence
    only. Snapshot 384cd337 (dashboard-only), published evaluator e2930e39. Counts and drawings unchanged."""

    OLD_FITS = re.compile(r"four of (?:the )?twelve(?: provider)? primes")

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}
        self.costs = {r["what"]: r for r in self.c["costs"]}
        self.rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]

    def test_snapshot_evaluator_counts_and_drawings(self):
        snap = self.data["snapshot"]
        self.assertEqual((snap["revision"], snap["latest_science"], snap["timestamp"]),
                         ("cd731f8d2f23c3e7d84a01282865d0edee833b9c", "e2930e396b1d469234ac588443145b99c392e3b4", "2026-12-17T18:01:12Z"))  # v84
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in cells) + len(self.data["remaining"]["families"]["maximal_families"]), 148)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)  # no new graph or science row
        self.assertIn("nₗ¹ 530 / 530 only at the archived fixed 500 GeV event", self.c["kept"][-1])

    def test_refusal_lead_still_first(self):
        keys = list(self.c)
        self.assertEqual(keys[6:15], ["lead_title", "lead", "lead_rows", "lead_notes", "news_title", "news_lead", "news_items",
                                      "news_models", "public_title"])
        for value in ("77 of the 87 terms", "four pentabubbles and the six triangle terms", "no 83- or 87-term value and no sum"):
            self.assertIn(value, self.c["lead"])
        self.assertIn("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", self.c["detail"])
        self.assertTrue(all("Refused" in r["outcome"] for r in self.c["lead_rows"]))
        self.assertIn("still no new value", self.c["news_title"])  # v83 retitles the news block
        for value in ("the 14,420 diagonal blocks", "after a fixed scaling of their rows and columns",  # v84 lead
                      "named the run behind each clock of the independent validator", "77 of 87 terms and ten missing"):
            self.assertIn(value, self.c["news_lead"])
        self.assertEqual(self.c["news_models"], "Private producer runs → GPT 6.3 Astra independent reviews → Claude Opus 5.5 release commit. "
                                                "Private diagnostics only.")

    def test_fit_coverage_corrected_in_both_passages(self):
        right = "two of the twelve provider primes"
        gaps = self.news["What the grouped check does not show · unchanged"]
        for value in ("Each of the events A and B has four independent numerator fits", right + " and at the two primes of the solve",
                      "other ten provider primes are checked only through the reconstruction and its held-out checks"):
            self.assertIn(value, gaps)
        shared = {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"]
        for value in ("four independent numerator fits per event, at " + right + " and the two solve primes",
                      "other ten provider primes checked only through the reconstruction and its held-out checks"):
            self.assertIn(value, shared)
        kept = [line for line in self.c["kept"] if "overstated" in line]
        self.assertEqual(len(kept), 1)
        self.assertIn(right + " and the two solve primes", kept[0])

    def test_old_fit_overstatement_never_returns(self):
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            for text in generate._walk_strings(doc):
                for sentence in re.split(r"(?<=[.!?])\s+", text):
                    if self.OLD_FITS.search(sentence):
                        self.assertIn("overstated", sentence, f"{name}: {sentence[:80]!r}")
                self.assertNotIn("only four of the twelve", text)
                self.assertNotIn("fits of the numerators ran at only four", text)
        self.assertIsNone(self.OLD_FITS.search(self.news["What the grouped check does not show · unchanged"].split("previous update")[0]))

    def test_timing_scopes_named(self):
        clock = self.news["Time of these checks · updated"]
        for value in ("internal timer of the lift and shared solve for all twelve settings gave 38.675 s",
                      "that whole process took 38.755 s wall and 38.427 s CPU",
                      "3.691 s by the program's internal timer and 4.293 s for the supervised process including launch and decompression",
                      "160.247 s wall at d = 4 and 118.348 s at d = 6, one core each, run at the same time",
                      "never added together", "neither a speed-up nor a full cost"):
            self.assertIn(value, clock)
        grouped = self.costs["Six triangle terms grouped before one shared solve, eight modular settings"]["covers"]
        self.assertIn("internal timer of the lift and solve for all twelve settings gave 38.675 s", grouped)
        self.assertIn("The whole process took 38.755 s wall and 38.427 s CPU", grouped)
        three = self.costs["Three more triangle targets, exact in the dimension, events A and B"]["covers"]
        self.assertIn("internal timer gave 3.691 s wall and 3.53 s CPU, decompression excluded", three)
        self.assertIn("including launch and decompression of the input, took 4.293 s wall and 3.778 s CPU", three)
        text = json.dumps(self.raw, ensure_ascii=False)
        for old in ("38.675 s wall", "The whole process took 3.691 s", "38.675 s in all"):
            self.assertNotIn(old, text)
        grouped_row = [r for r in self.rows if r["run"] == "Six triangle terms grouped"]
        self.assertEqual(grouped_row[0]["value"], "2.928 to 3.292 s per setting, 38.675 s internal, 38.755 s whole process")
        timings = {p["topic"]: p["text"] for p in self.c["progress"]}["Timings · updated"]
        for value in ("38.675 s is the internal timer", "38.755 s wall and 38.427 s CPU", "3.691 s is the internal timer",
                      "4.293 s including launch and decompression", "None is added to another"):
            self.assertIn(value, timings)

    def test_block_census_sampled_local_only(self):
        census = self.news["Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated"]
        for value in ("14,420 diagonal blocks", "events A and B, two primes each and repeated runs",  # v83: scaled
                      "Near d = 4, 324 scaled blocks are singular",
                      "order one in 311, two in 10 and three in 3", "Near d = 6, 165 scaled blocks are singular",
                      "order one in 158 and two in 7", "same result for every block", "sampled local modular evidence only",
                      "Each order belongs to one scaled block alone", "no pole bound for the whole system",
                      "over the rational numbers or for any request", "no grouped Laurent series carried through the solve",
                      "no master value"):
            self.assertIn(value, census)
        names = list(self.costs)
        self.assertEqual(names[10:12], ["First singular block of the triangle system, near d = 4 and d = 6",
                                        "All 14,420 diagonal blocks of the triangle system after row and column scaling, local poles near d = 4 and d = 6"])  # v83
        row = self.costs[names[11]]
        self.assertEqual(row["clock"], "wall / CPU")
        self.assertEqual(row["first"], "d = 4: 160.247 s wall and 153.452 s CPU, controls included")
        for value in ("118.348 s wall and 116.378 s CPU", "152.091 s wall and 149.877 s CPU"):
            self.assertIn(value, row["warm"])
        self.assertIn("each on its own pinned core, d = 4 and d = 6 run at the same time", row["process"])
        for value in ("never added", "not a speed-up", "includes decompression"):
            self.assertIn(value, row["covers"])
        for value in ("324 singular near d = 4", "311, 10 and 3", "165 near d = 6", "158 and 7", "Sampled fields only",
                      "No bound for the whole system"):
            self.assertIn(value, row["outcome"])
        self.assertEqual(self.rows[-1], {"date": "2026-12-17", "run": "All scaled triangle blocks, local poles",  # v83
                                         "event": "d = 4 and d = 6, A, B and A again at two primes",
                                         "role": "One process per centre on its own core, run at the same time, controls and decompression inside",
                                         "clock": "wall", "value": "160.247 s and 118.348 s",
                                         "outcome": "324 and 165 singular scaled blocks, local orders at most three and two, sampled fields, no global bound"})
        stab = {p["topic"]: p["text"] for p in self.c["progress"]}["Stability · updated"]
        self.assertIn("324 singular near d = 4 with orders one to three and 165 near d = 6 with orders one and two", stab)
        self.assertIn("not a bound for the whole system", stab)
        shared = {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"]
        self.assertIn("coupling between blocks can deepen or cancel poles", shared)
        self.assertIn("No master value, Laurent coefficient, global pole bound", shared)
        self.assertIn("local pole order of every one of the 14,420 diagonal blocks", self.data["livered"]["programme_progress"]["subtitle"])

    def test_no_new_overclaim_and_kept_caveats(self):
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        for word in ("pole bound for the whole system follows", "rational pole", "global pole order", "Laurent coefficient is proved",
                     "master evaluation", "whole-event", "speed-up of", "times faster", "proves the pole"):
            self.assertNotIn(word, text)
        kept = " ".join(self.c["kept"])
        for value in ("41 of 42 in the original runs and 42 of 43 after the amendment", "29 of 30", "missed stale-event control",
                      "77 of 87 refusal stays the lead", "first-block pole analysis and its clocks stay as recorded"):
            self.assertIn(value, kept)
        self.assertIn("scaleless integrals vanish", self.news["Six triangle terms grouped before one solve · unchanged"])
        self.assertIn("conditional zero of the 86 empty requests",
                      {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"])
        self.assertEqual([p["topic"] for p in self.c["progress"]],
                         ["Methods · unchanged", "Reduction (IBP) · unchanged", "Transport · unchanged", "Boundaries · updated",
                          "Stability · updated", "Timings · updated", "Cost · updated"])  # v84
        self.assertIn("Since v82 a cost row separates a program's internal timer", (self.root / "DATA.md").read_text(encoding="utf-8"))

    def test_plain_text_without_internal_labels(self):
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        for word in ("steward", "Opus", "Astra"):
            self.assertNotIn(word, text)
        self.assertIsNone(re.search(r"\bk\d{3}\b", text))  # no internal prime indices
        generate.changing_momenta_check(self.raw["nl1_events"]["changing_momenta"], "livered.json nl1_events.changing_momenta")


class DashboardV83(unittest.TestCase):
    """Dashboard v83 (17 Dec 2026): every passage on the census of the 14,420 diagonal triangle blocks says that it applies to
    the blocks after the fixed row and column scaling (one column shifted near d = 4, two near d = 6, the first block unshifted
    with order two), with agreement across events, primes and repeats as reported by the producer; the validator's
    samples-only total and its per-sample range name their separate runs; one core for the three exact targets is the main
    program. Snapshot 62775983 (dashboard-only), published evaluator e2930e39. Counts and drawings unchanged."""

    RANGE = "2.298 to 2.367 s"

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}
        self.costs = {r["what"]: r for r in self.c["costs"]}
        self.rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]

    @staticmethod
    def sentences(doc):
        for text in generate._walk_strings(doc):
            yield from re.split(r"(?<=[.!?])\s+", text)

    def test_snapshot_evaluator_counts_and_drawings(self):
        snap = self.data["snapshot"]
        self.assertEqual((snap["revision"], snap["latest_science"], snap["timestamp"]),
                         ("cd731f8d2f23c3e7d84a01282865d0edee833b9c", "e2930e396b1d469234ac588443145b99c392e3b4", "2026-12-17T18:01:12Z"))  # v84
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(sum(len(c["families"]) for c in cells) + len(self.data["remaining"]["families"]["maximal_families"]), 148)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)
        self.assertIn("nₗ¹ 530 / 530 only at the archived fixed 500 GeV event", self.c["kept"][-1])
        self.assertIn("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", self.c["detail"])
        self.assertIn("77 of 87 terms and ten missing", self.c["news_lead"])

    def test_census_scaled_in_every_passage(self):
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            for text in generate._walk_strings(doc):
                if "14,420" in text or re.search(r"\b(?:324|165) (?:scaled )?(?:singular|blocks)", text):
                    self.assertRegex(text, r"[Ss]caled|scaling", f"{name}: {text[:80]!r}")
            for sentence in self.sentences(doc):
                self.assertNotIn("324 blocks are singular", sentence)
                self.assertNotIn("block's own inverse", sentence)
                self.assertNotIn("orders of single blocks,", sentence)
        census = self.news["Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated"]
        for value in ("14,420 diagonal blocks", "after a fixed scaling of its rows and columns", "Near d = 4, 324 scaled blocks are singular",
                      "order one in 311, two in 10 and three in 3", "Near d = 6, 165 scaled blocks are singular", "order one in 158 and two in 7",
                      "shifts one column near d = 4 and two near d = 6", "do not carry over to the unscaled blocks",
                      "The first block has no shift and keeps order two at both centres", "sampled local modular evidence only",
                      "no pole bound for the whole system, over the rational numbers or for any request", "no master value"):
            self.assertIn(value, census)
        self.assertIn("after a fixed scaling of their rows and columns", self.c["news_lead"])
        self.assertIn("still no new value", self.c["news_title"])  # v84 retitles the news block
        self.assertIn("after a fixed scaling of their rows and columns, at sampled modular fields only, not for the unscaled blocks in general",
                      self.data["livered"]["programme_progress"]["subtitle"])
        names = list(self.costs)
        self.assertEqual(names[11], "All 14,420 diagonal blocks of the triangle system after row and column scaling, local poles near d = 4 and d = 6")
        self.assertIn("Local pole order of every scaled block", self.costs[names[11]]["outcome"])
        self.assertIn("not for the unscaled blocks in general", self.costs[names[11]]["outcome"])
        shared = {i["topic"]: i["text"] for i in self.c["limits"]}["Shared triangle reduction · updated"]
        self.assertIn("each belongs to one scaled block alone and does not carry over to the unscaled blocks", shared)
        stab = {p["topic"]: p["text"] for p in self.c["progress"]}["Stability · updated"]
        for value in ("after a fixed scaling of their rows and columns", "has no shift and keeps order two",
                      "orders of single scaled blocks, not of the unscaled blocks in general"):
            self.assertIn(value, stab)
        self.assertEqual((self.rows[-1]["run"], self.rows[-1]["outcome"]),
                         ("All scaled triangle blocks, local poles",
                          "324 and 165 singular scaled blocks, local orders at most three and two, sampled fields, no global bound"))
        self.assertIn("census of all scaled blocks agrees with it for that block, which has no shift", " ".join(self.c["kept"]))

    def test_census_agreement_as_reported(self):
        census = self.news["Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated"]
        self.assertIn("The producer reports the same result for every block across events, primes and repeats", census)
        self.assertIn("full block list of the first run but only selected records and summaries of the later runs", census)
        self.assertIn("did not replay every certificate", census)
        for sentence in self.sentences(self.raw):
            self.assertNotIn("Events, primes and repeats gave the same result", sentence)

    def test_validator_clocks_name_their_runs(self):
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            for sentence in self.sentences(doc):
                if self.RANGE in sentence:
                    self.assertIn("setup excluded", sentence, f"{name}: {sentence[:80]!r}")
                    self.assertIn("86.26 s", sentence, f"{name}: {sentence[:80]!r}")
                if "16.39 s" in sentence:
                    self.assertRegex(sentence, r"alone|samples-only", f"{name}: {sentence[:80]!r}")
        clock = self.news["Time of these checks · updated"]
        for value in ("A run of its five samples alone took 16.39 s wall in all",
                      "A separate run with its controls took 86.26 s wall, and in that run each sample took 2.298 to 2.367 s, setup excluded"):
            self.assertIn(value, clock)
        row = self.costs["Independent validator of the triangle reduction, five modular samples"]
        self.assertTrue(row["covers"].startswith("Setup, first and later times come from the process with the 42 controls, which took 86.26 s"))
        self.assertIn("A separate process with the five samples alone took 16.39 s wall and 16.09 s CPU in all", row["covers"])
        self.assertEqual(row["first"], "A 3.463 s wall including that setup")
        hist = [r for r in self.rows if r["run"] == "Triangle validator"]
        self.assertEqual((len(hist), hist[0]["role"], hist[0]["value"]),
                         (1, "Independent validator, two separate runs",
                          "16.39 s in all for the samples alone, 2.298 to 2.367 s per sample, setup excluded, in the 86.26 s run with controls"))
        timings = {p["topic"]: p["text"] for p in self.c["progress"]}["Timings · updated"]
        self.assertIn("16.39 s is the run of its five samples alone, and its 2.298 to 2.367 s per sample, setup excluded, come from "
                      "the separate 86.26 s run with controls", timings)

    def test_three_targets_core_is_main_program(self):
        three = self.costs["Three more triangle targets, exact in the dimension, events A and B"]
        self.assertEqual(three["process"], "One process, its main program on one core and the decompressor of the input allowed three "
                                           "cores, A, B and A in reverse order")
        clock = self.news["Time of these checks · updated"]
        self.assertIn("main program was pinned to one core, while the decompressor of the input was allowed three cores", clock)
        self.assertTrue(clock.startswith("Separate diagnostics, never added together, each with its main program on one core."))
        self.assertNotIn("Separate one-core diagnostics", clock)
        row = [r for r in self.rows if r["run"] == "Three more triangle targets"]
        self.assertEqual(row[0]["role"], "Exact in the dimension, one process, main program on one core, setup about 2.0 s separate")
        self.assertIn("with the main program on one core and the decompressor allowed three",
                      {p["topic"]: p["text"] for p in self.c["progress"]}["Timings · updated"])

    def test_marks_kept_line_and_no_new_claims(self):
        self.assertEqual([i["topic"] for i in self.c["news_items"]],
                         ["Six triangle terms grouped before one solve · unchanged", "What the grouped check does not show · unchanged",
                          "A later triangle replay applied the phase and scale twice · new",  # v84: four new topics
                          "Independent validator of the triangle reduction · unchanged", "Exact local results for all five targets · unchanged",
                          "Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated",
                          "Finer triangle blocks from matching rows to pivot columns · new",
                          "Why the 86 empty routes vanish, and the proposed basis · new",
                          "Time of these checks · updated", "Pentabubble lower block coverage · unchanged",
                          "Starting values of the four lower pentabubble equations · new"])
        kept = [line for line in self.c["kept"] if line.startswith("The previous update gave the census")]
        self.assertEqual(len(kept), 1)
        self.assertEqual(self.c["kept"].index(kept[0]), len(self.c["kept"]) - 4)  # v84: two kept lines follow
        self.assertEqual(len(self.c["kept"]), 21)
        self.assertEqual(len(self.c["costs"]), 22)
        self.assertEqual(len(self.rows), 36)
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        for word in ("raw blocks", "unscaled blocks have", "rational pole", "global pole order", "over Q", "proves the pole",
                     "speed-up of", "times faster"):
            self.assertNotIn(word, text)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        self.assertIn("Since v83 a census of block poles names the scaling", (self.root / "DATA.md").read_text(encoding="utf-8"))


class DashboardV84(unittest.TestCase):
    """Dashboard v84 (17 Dec 2026), a methods update mirroring the reviewed #350 statement: 20,848 support-matched triangle
    blocks group into the 14,420 positional blocks, and the scaled pole census keeps its coarse meaning only. One request splits
    70 into 78 blocks, the fine plan stopped before a solve. A later replay that applied the phase and scale twice is rejected,
    apart from the earlier grouped check. The 86 empty routes vanish by explicit changes of loop variables, and the 29 / 21
    basis split is conditional. Two methods with shared conventions overlap at one Euclidean start without independence or
    propagation. Snapshot cd731f8d (dashboard-only v83 record), published evaluator e2930e39. Counts and drawings unchanged."""

    FINE = "Finer triangle blocks from matching rows to pivot columns · new"
    REPLAY = "A later triangle replay applied the phase and scale twice · new"
    EMPTY = "Why the 86 empty routes vanish, and the proposed basis · new"
    START = "Starting values of the four lower pentabubble equations · new"

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.raw = json.loads((self.root / "livered.json").read_bytes())
        self.c = self.data["livered"]["nl1_events"]["changing_momenta"]
        self.news = {i["topic"]: i["text"] for i in self.c["news_items"]}
        self.limits = {i["topic"]: i["text"] for i in self.c["limits"]}
        self.prog = {p["topic"]: p["text"] for p in self.c["progress"]}
        self.rows = self.data["livered"]["nl1_events"]["timing_history"]["rows"]

    @staticmethod
    def sentences(doc):
        for text in generate._walk_strings(doc):
            yield from re.split(r"(?<=[.!?])\s+", text)

    def test_snapshot_evaluator_counts_and_drawings(self):
        snap = self.data["snapshot"]
        self.assertEqual((snap["revision"], snap["latest_science"], snap["timestamp"]),
                         ("cd731f8d2f23c3e7d84a01282865d0edee833b9c", "e2930e396b1d469234ac588443145b99c392e3b4", "2026-12-17T18:01:12Z"))
        self.assertNotEqual(snap["revision"], snap["latest_science"])
        self.assertGreater(self.data["livered"]["updated_utc"], snap["timestamp"])
        for name in ("drawings.json", "family-pipeline.json"):
            self.assertEqual(json.loads((self.root / name).read_bytes())["revision"], snap["revision"])
        cells = self.data["remaining"]["cells"]
        self.assertEqual((sum(c["tally"]["complete"] for c in cells), sum(c["total"]["count"] for c in cells)), (2935, 4482))
        self.assertEqual(len(self.data["remaining"]["drawing_ids"]), 214)
        self.assertEqual(len(self.data["livered"]["recent_milestones"]["items"]), 12)
        self.assertIn("nₗ¹ 530 / 530 only at the archived fixed 500 GeV event", self.c["kept"][-1])
        self.assertIn("mₜ = 173.3 GeV and m_H = 125 GeV, fixed", self.c["detail"])
        self.assertIn("77 of 87 terms and ten missing", self.c["news_lead"])
        self.assertEqual(self.c["news_models"], "Private producer runs → GPT 6.3 Astra independent reviews → Claude Opus 5.5 "
                                                "release commit. Private diagnostics only.")

    def test_fine_blocks_keep_the_coarse_census(self):
        fine = self.news[self.FINE]
        for value in ("distinct pivot column at one of its stored entries", "20,848 blocks",
                      "Each of the 14,420 positional blocks above is a union of whole fine blocks",
                      "the same 224 rows and 224 pivot columns form 78 fine blocks instead of 70", "eight two-row blocks split",
                      "keeps its meaning only for the coarser positional blocks after their fixed scaling",
                      "gives no census of the fine blocks", "stopped at its first counting check, before any solve",
                      "114,312 in the whole system", "461 of the 685, leaving out 224", "only one of its two encodings",
                      "reproduced both", "sign and reversal controls are still pending",
                      "No precision loss is carried from one organization to the other and no global bound follows"):
            self.assertIn(value, fine)
        census = self.news["Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated"]
        self.assertIn("follow the positions of the stored equations", census)
        self.assertIn("keeps this meaning for the scaled positional blocks only and says nothing about the finer blocks", census)
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            for text in generate._walk_strings(doc):
                if "20,848" in text:
                    self.assertIn("14,420", text, f"{name}: {text[:80]!r}")
                    self.assertRegex(text, r"no census|does not cover|scaled census kept|gives no census", f"{name}: {text[:80]!r}")
            for sentence in self.sentences(doc):
                for word in ("fine-block census", "census of the 20,848", "fine blocks are singular", "global pole bound holds"):
                    self.assertNotIn(word, sentence, f"{name}: {sentence[:80]!r}")
        self.assertIn("A finer organization into 20,848 blocks has no census", self.limits["Shared triangle reduction · updated"])
        self.assertIn("20,848 finer blocks, which the scaled census does not cover", self.prog["Stability · updated"])

    def test_replay_rejected_and_grouped_check_distinct(self):
        replay = self.news[self.REPLAY]
        for value in ("already include their phase and scale", "in its original and its amended version",
                      "applied that factor a second time", "signed projections are wrong and are rejected",
                      "repaired controls do not restore them", "separate, earlier result on shared inputs",
                      "a modular agreement in its sample only", "corrected count of independent fits",
                      "two provider primes held out of a ten-prime reconstruction", "with the factor applied once",
                      "no provider values captured there", "pinned samples only",
                      "does not enforce the size bounds", "negative controls stay limited"):
            self.assertIn(value, replay)
        grouped = self.news["Six triangle terms grouped before one solve · unchanged"]
        self.assertTrue(grouped.startswith("The six triangle terms, public graphs D111, D112, D117, D118, D123 and D124"))
        self.assertIn("This is agreement in modular arithmetic in this sample only.", grouped)
        self.assertNotIn("replay", grouped)
        self.assertIn("at two of the twelve provider primes", self.news["What the grouped check does not show · unchanged"])
        for sentence in self.sentences(self.raw):
            if "replay" in sentence and "projection" in sentence:
                self.assertIn("rejected", sentence, sentence[:80])
        self.assertIn("are rejected in both its versions", " ".join(self.c["kept"]))

    def test_empty_routes_and_conditional_basis(self):
        empty = self.news[self.EMPTY]
        for value in ("Changes of loop variables make all 86 integrals with empty routes scaleless",
                      "zero in translation-invariant dimensional regularization", "not on the empty route entries alone",
                      "no separate assignment of UV and IR poles", "Earlier checker and record issues of these routes stay as recorded",
                      "three integral keys were corrected", "29 coordinates given directly and 21 left unresolved",
                      "conditional on those corrections and on a separately corrected printed coefficient",
                      "the only row carrying that entry has zero weight",
                      "Full rank, the cancellation of discarded columns and the signed Laurent expansion remain open"):
            self.assertIn(value, empty)
        text = json.dumps(self.raw, ensure_ascii=False)
        for word in ("full rank holds", "discarded columns cancel", "Laurent expansion is", "29 direct coordinates are proved"):
            self.assertNotIn(word, text)

    def test_shared_start_without_independence_or_propagation(self):
        start = self.news[self.START]
        for value in ("u = 2, z = −1/2 and s = −1", "two methods with shared conventions", "a Gauss series and a subtracted Euler integral",
                      "all 78 real and imaginary components of 39 shared starting quantities", "at 128 and at 256 bits",
                      "same bubble convention", "not independent of those shared conventions",
                      "Only the Gauss files include intervals for the nine equation residuals",
                      "Earlier control misses of the generators stay recorded separately",
                      "Only the four lower equations in their canceled form have bounded diagnostic support",
                      "does not affect the 608 matrix entries", "failed its hostile controls",
                      "direct diagnostic checkpoints at t = 0, 1/2 and 1 on both lips", "Direct samples cannot certify a path",
                      "label exact zeros differently", "lack an independent residual check",
                      "records reserved for hash comparison", "independence is unproven and independent certification is withheld",
                      "weighted norm based on complex magnitudes and a stronger verifier", "No starting point is validated"):
            self.assertIn(value, start)
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            text = json.dumps(doc, ensure_ascii=False)
            for word in ("684", "1368", "1,368", "1596", "1,596", "114/114", "228/228", "validated starting point",
                         "certified start", "propagated start", "independent start"):
                self.assertNotIn(word, text, name)
        self.assertIn("no validated start or propagation", self.limits["Pentabubble starting point · updated"])
        self.assertIn("a diagnostic and not a validated boundary value", self.prog["Boundaries · updated"])

    def test_file_comparison_clock_scope(self):
        for name, doc in (("livered.json", self.raw), ("data.json", self.data["livered"])):
            hits = [s for s in self.sentences(doc) if "7.6 ms" in s]
            self.assertEqual(len(hits), 3, name)
            for sentence in hits:
                if "covers" not in sentence:
                    self.assertIn("one core", sentence, f"{name}: {sentence[:80]!r}")
                self.assertRegex(sentence, r"reading", f"{name}: {sentence[:80]!r}")
                self.assertRegex(sentence, r"exclud|no cost", f"{name}: {sentence[:80]!r}")
        self.assertIn("excluding their generation, the build and any continuation", self.news["Time of these checks · updated"])
        self.assertIn("is no cost of generating or moving a starting point", self.prog["Cost · updated"])
        self.assertEqual(len(self.rows), 36)
        self.assertFalse(any("7.6" in json.dumps(r) for r in self.rows))

    def test_marks_kept_lines_and_no_new_claims(self):
        self.assertEqual([i["topic"] for i in self.c["news_items"]],
                         ["Six triangle terms grouped before one solve · unchanged", "What the grouped check does not show · unchanged",
                          self.REPLAY, "Independent validator of the triangle reduction · unchanged",
                          "Exact local results for all five targets · unchanged",
                          "Local poles of all 14,420 scaled triangle blocks near d = 4 and d = 6 · updated", self.FINE, self.EMPTY,
                          "Time of these checks · updated", "Pentabubble lower block coverage · unchanged", self.START])
        self.assertIn("finer triangle blocks, a rejected replay and a shared pentabubble start, still no new value", self.c["news_title"])
        self.assertEqual([p["topic"] for p in self.c["progress"]],
                         ["Methods · unchanged", "Reduction (IBP) · unchanged", "Transport · unchanged", "Boundaries · updated",
                          "Stability · updated", "Timings · updated", "Cost · updated"])
        self.assertEqual(list(self.limits)[0], "Pentabubble starting point · updated")
        self.assertEqual(len(self.c["kept"]), 21)
        self.assertTrue(self.c["kept"][-3].startswith("The signed projections of the later triangle replay"))
        self.assertTrue(self.c["kept"][-2].startswith("The failed structural plans for the finer triangle blocks"))
        self.assertEqual(len(self.c["costs"]), 22)
        self.assertIn("20,848 finer blocks, with the scaled census kept for the 14,420 coarser ones",
                      self.data["livered"]["programme_progress"]["subtitle"])
        text = json.dumps({k: v for k, v in self.c.items() if k != "news_models"}, ensure_ascii=False)
        self.assertIsNone(re.search(r"\b(?:request|unit) \d", text))
        for word in ("independently certified start", "transport of the start", "speed-up of",
                     "times faster", "graph credit for", "new value of"):
            self.assertNotIn(word, text)
        self.assertNotIn(";", text)
        self.assertIsNone(generate.CHANGING_MOMENTA_INTERNAL.search(text))
        self.assertIn("Since v84 a statement about a finer or coarser organization", (self.root / "DATA.md").read_text(encoding="utf-8"))


class CriticalPathV50(unittest.TestCase):
    """The v50 critical-path panel: every count is derived from the inventories and stays in sync with them."""

    def setUp(self):
        self.root = HERE.parents[0]
        self.data = json.loads((self.root / "data.json").read_bytes())
        self.cp = self.data["livered"]["critical_path"]
        self.spec = json.loads((self.root / "livered.json").read_bytes())["critical_path"]
        self.families = json.loads((self.root / "remaining" / "families.json").read_bytes())

    def test_count_invariance(self):
        s = self.cp["summary"]
        self.assertEqual((s["complete"], s["graphs"], s["open"], s["percent"]), (2935, 4482, 1547, 65.5))
        cells = [c["tally"]["complete"] for c in self.data["remaining"]["cells"]]
        self.assertEqual((sum(cells), sum(c["total"]["count"] for c in self.data["remaining"]["cells"])), (2935, 4482))
        pillar = next(p for p in self.data["livered"]["programme_progress"]["pillars"] if p["id"] == "public-graphs")
        self.assertEqual((pillar["metric"], pillar["percent_text"]), ("2,935 / 4,482", "65.5%"))
        self.assertEqual(self.data["snapshot"]["revision"], DashboardV77.REVISION)

    def test_six_components(self):
        comps = {c["id"]: c for c in self.cp["components"]}
        self.assertEqual(list(comps), ["one-loop-squared", "double-virtual-nl2", "double-virtual-nl1",
                                       "double-virtual-qqbar-nl0", "double-virtual-gg-nl0", "uv-ir"])
        self.assertEqual([comps[k]["state"] for k in comps], ["complete", "complete", "complete", "open", "bottleneck", "ready"])
        self.assertTrue(all(m["status"] == "complete" for m in comps["one-loop-squared"]["milestones"]))
        self.assertEqual(len(comps["one-loop-squared"]["milestones"]), 6)
        nl1 = comps["double-virtual-nl1"]
        self.assertEqual((nl1["complete"], nl1["graphs"], nl1["open"]), (530, 530, 0))
        self.assertEqual(nl1["cells"][1]["partial_names"], [])
        self.assertEqual((nl1["eta"], nl1["cost"]), ("Done", "—"))
        q = comps["double-virtual-qqbar-nl0"]
        self.assertEqual((q["complete"], q["graphs"], q["open"], q["nonplanar_open"]), (451, 639, 188, 35))
        self.assertEqual((q["eta"], q["cost"]), ("~2–4 days", "~150–400 CHF pay-as-you-go"))
        g = comps["double-virtual-gg-nl0"]
        self.assertEqual((g["complete"], g["graphs"], g["open"]), (1954, 3313, 1359))
        self.assertIn("~2.5–4 weeks", g["eta"])
        self.assertIn("10–14 days", g["eta"])
        self.assertIn("~1,500–3,000 CHF", g["cost"])
        self.assertIn("~800–1,500 CHF", g["cost"])
        self.assertIn("COMPLETE", nl1["scope"])

    def test_tiers_are_dynamic_and_cover_96_open_families(self):
        s = self.cp["summary"]
        self.assertEqual((s["maximal_families"], s["maximal_closed"], s["maximal_open"]), (99, 3, 96))
        tiers = {t["id"]: (t["families"], t["graphs_open"]) for t in self.cp["tiers"]}
        self.assertEqual(tiers, {"planar-3-4": (17, 461), "planar-5-6": (44, 735), "nonplanar-2-3": (4, 61),
                                 "nonplanar-4": (7, 64), "nonplanar-5-6": (24, 226)})
        split = {t["id"]: [(b["top_lines"], b["families"]) for b in t["by_top_lines"]] for t in self.cp["tiers"]}
        self.assertEqual(split["planar-3-4"], [(3, 3), (4, 14)])
        self.assertEqual(split["planar-5-6"], [(5, 22), (6, 22)])
        self.assertEqual(split["nonplanar-2-3"], [(2, 1), (3, 3)])
        self.assertEqual(split["nonplanar-5-6"], [(5, 10), (6, 14)])
        self.assertEqual(sum(t["families"] for t in self.cp["tiers"]), 96)
        nf = self.cp["non_family"]
        self.assertEqual((nf["open"], nf["not_started"], nf["partial"], nf["partial_names"]), (0, 0, 0, []))
        self.assertEqual([(b["id"], b["count"], b["complete"], b["open"]) for b in nf["by_group"]],
                         [("one-loop-products", 426, 426, 0), ("massless-bubble-insertions", 548, 548, 0)])
        self.assertEqual(self.cp["tiers_title"], "Why 65.5% of graphs is not 65.5% of the remaining compute")
        self.assertEqual(nf["open"] + sum(t["graphs_open"] for t in self.cp["tiers"]), s["open"])
        self.assertEqual((s["masters_estimate"], s["masters_new_upper"], s["masters_not_in_published_upper"],
                          s["elliptic_flag_classes"], s["gg_closed_top_loop_open"]), ("about 3,106–3,189", 3228, 2648, 343, 470))
        self.assertEqual((s["hardest_families"], s["hardest_graphs_open"]), (24, 226))

    def test_tiers_follow_a_recount(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary) / "remaining"
            shutil.copytree(self.root / "remaining", directory)
            path = directory / "families.json"
            doc = json.loads(path.read_bytes())
            fam = next(f for f in doc["maximal_families"] if f["planar"] is False and f["n_top_lines"] == 4)
            fam["progress"] = {"complete": fam["graphs_assigned"], "partial": 0, "in_progress": 0, "not_started": 0}
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "tier graphs do not add up"):
                generate.critical_path_view(self.spec, directory, self.data["milestones"])

    def test_rejects_uncovered_family_and_bad_complete(self):
        spec = json.loads(json.dumps(self.spec))
        spec["tiers"] = [t for t in spec["tiers"] if t["id"] != "nonplanar-4"]
        with self.assertRaisesRegex(ValueError, "cover every open maximal family"):
            generate.critical_path_view(spec, self.root / "remaining", self.data["milestones"])
        spec = json.loads(json.dumps(self.spec))
        spec["components"][1]["milestones"].append("gg-double_virtual-0")
        with self.assertRaisesRegex(ValueError, "state complete needs every listed milestone complete"):
            generate.critical_path_view(spec, self.root / "remaining", self.data["milestones"])
        spec = json.loads(json.dumps(self.spec))
        qqbar = next(c for c in spec["components"] if c["id"] == "double-virtual-qqbar-nl0")
        qqbar["state"] = "complete"
        with self.assertRaisesRegex(ValueError, "state complete with open graphs"):
            generate.critical_path_view(spec, self.root / "remaining", self.data["milestones"])
        spec = json.loads(json.dumps(self.spec))
        spec["components"][2]["cells"] = []
        with self.assertRaisesRegex(ValueError, "state complete needs every listed milestone complete"):
            generate.critical_path_view(spec, self.root / "remaining", self.data["milestones"])

    def test_calibration_and_risk_note(self):
        text = json.dumps(self.cp["calibration"], ensure_ascii=False)
        for value in ("empirical estimates", "5.45 CHF IBP", "28.77 CHF", "≈ 34 CHF / ~1 day", "~2–8 CHF", "not guarantees",
                      "5–6 massive top lines", "full rank", "AMFlow", "without polylogarithms", "first complete benchmark point (500 GeV)",
                      "15k-point", "LiveRed"):
            self.assertIn(value, text + self.cp["subtitle"])

    def test_no_bare_scheme_or_private_words(self):
        text = json.dumps(self.data["livered"], ensure_ascii=False)
        self.assertIsNone(re.search(r"\bH" + r"V\b", text))
        self.assertIsNone(re.search(r"trycloudflare|token=|/home/|/shared/|" + "sl" + "urm|\\bjob\\b", text, re.I))
        self.assertNotIn("live" + "Red", text)


class GeneratorCommand(unittest.TestCase):
    """generate.py --check must exit non-zero when a committed inventory is broken."""

    def test_check_fails_on_violation(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = fixtures.write_fixture(Path(temporary) / "remaining")
            output = Path(temporary) / "data.json"
            command = [sys.executable, "-B", str(HERE.parent / "generate.py"), "--remaining", str(directory),
                       "--output", str(output)]
            subprocess.run(command, check=True)
            self.assertIn('"remaining"', output.read_text())
            self.assertEqual(subprocess.run([*command, "--check"]).returncode, 0)
            path = directory / "gg-two_loop_born-1.json"
            document = json.loads(path.read_text())
            document["families"][0]["sources"] = []
            path.write_text(json.dumps(document))
            failed = subprocess.run([*command, "--check"], capture_output=True, text=True)
            self.assertEqual(failed.returncode, 1)
            self.assertIn("at least one pinned source", failed.stderr)


if __name__ == "__main__":
    unittest.main()
