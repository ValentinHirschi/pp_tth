#!/usr/bin/env python3
"""Schema tests for the remaining-work block: a synthetic fixture must pass, each broken copy must fail.

Run from the repository root:  python3 -B -m unittest dashboard/tests/test_remaining.py
The fixtures are synthetic (see remaining_fixtures.py) and are written to a temporary directory only.
"""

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
        self.assertEqual({item["status"] for item in ms["items"]}, {"public", "certified", "review", "active"})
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


class DashboardV52(unittest.TestCase):
    """Dashboard v52: recount of 6574fa2e + 818e6458 (2,322 / 4,482 = 51.8%), one-loop-products and massless-bubble-insertions closed,
    D0937 = D0939 all three mathematical links certified with the 1 / binary64(173.3) erratum and the 443-graph blind Catani closure
    (pair open, not counted), 83494de0 precision and LiveRed Track 1P-d kept."""

    REVISION = "818e64585f0e8fd0d21a44348e886d6600144aac"
    OLP_REV = "6574fa2ea2d386b058b398ec4f55100567c79eba"
    PREVIOUS_COUNT = "daedaf455e531539b9faac57096de3740dd95978"
    PRECISION = "83494de01b59466a011052199c40a21ab39ed4ac"
    OLP = "benchmarks/one-loop-products-final17-gg9-qqbar8"
    MBI = "benchmarks/massless-bubble-insertions-final12-gg8-qqbar4"
    CELLS = {"gg-two_loop_born-1": [441, 2, 0, 0], "gg-two_loop_born-0": [1454, 1, 0, 1858],
             "qqbar-two_loop_born-1": [87, 0, 0, 0], "qqbar-two_loop_born-0": [340, 0, 0, 299]}

    def setUp(self):
        ROOT = HERE.parents[0]
        self.root = ROOT
        self.data = json.loads((ROOT / "data.json").read_bytes())
        self.livered = json.loads((ROOT / "livered.json").read_bytes())
        self.families = json.loads((ROOT / "remaining" / "families.json").read_bytes())
        self.strategy = {item["id"]: item for item in self.families["pipeline"]["strategy"]["items"]}
        self.items = {item["id"]: item for item in self.livered["recent_milestones"]["items"]}
        self.pillars = {p["id"]: p for p in self.livered["programme_progress"]["pillars"]}

    def test_science_revision_818e6458(self):
        catalogue = json.loads((self.root / "catalogue.json").read_bytes())
        self.assertEqual(catalogue["revision"], self.REVISION)
        self.assertEqual(self.data["snapshot"]["revision"], self.REVISION)
        self.assertEqual(json.loads((self.root / "family-pipeline.json").read_bytes())["revision"], self.REVISION)
        self.assertEqual(json.loads((self.root / "drawings.json").read_bytes())["revision"], self.REVISION)
        self.assertEqual(self.families["as_of"]["origin_main"], self.REVISION)
        self.assertEqual(self.pillars["public-graphs"]["status_label"], "Public · 818e6458")
        sources = {s.get("path"): s.get("revision") for s in catalogue["sources"]}
        for name in ("README.md", "results.json", "verify.py", "MANIFEST.sha256"):
            self.assertEqual(sources[f"{self.OLP}/{name}"], self.OLP_REV)
            self.assertEqual(sources[f"{self.MBI}/{name}"], self.REVISION)
            self.assertTrue((HERE.parents[1] / self.OLP / name).is_file() and (HERE.parents[1] / self.MBI / name).is_file())
        self.assertEqual(sources["benchmarks/gg-nl0-two-loop-self-energy-42/README.md"], self.PREVIOUS_COUNT)
        for cell in ("gg-two_loop_born-0", "qqbar-two_loop_born-0"):
            view = json.loads((self.root / "remaining" / f"{cell}.json").read_bytes())
            self.assertEqual(view["as_of"]["origin_main"], self.REVISION)

    def test_count_2322_and_groups_closed(self):
        cells = {c["cell"]: [c["tally"][k] for k in ("complete", "partial", "in_progress", "not_started")]
                 for c in self.data["remaining"]["cells"]}
        self.assertEqual(cells, self.CELLS)
        complete = sum(v[0] for v in cells.values())
        total = sum(c["total"]["count"] for c in self.data["remaining"]["cells"])
        self.assertEqual((complete, total, total - complete), (2322, 4482, 2160))
        self.assertEqual(f"{complete / total:.1%}", "51.8%")
        self.assertEqual((cells["gg-two_loop_born-1"][0] + cells["qqbar-two_loop_born-1"][0],
                          sum(cells["gg-two_loop_born-1"]) + sum(cells["qqbar-two_loop_born-1"])), (528, 530))
        self.assertEqual((cells["gg-two_loop_born-0"][0], sum(cells["gg-two_loop_born-0"])), (1454, 3313))
        self.assertEqual((cells["qqbar-two_loop_born-0"][0], sum(cells["qqbar-two_loop_born-0"])), (340, 639))
        self.assertEqual(self.families["totals"]["graphs"]["open_now"], 2160)
        groups = {g["id"]: g for g in self.families["groups"]}
        for gid, by in {"one-loop-products": {"gg-two_loop_born-0": 297, "qqbar-two_loop_born-0": 129},
                        "massless-bubble-insertions": {"gg-two_loop_born-0": 296, "qqbar-two_loop_born-0": 84}}.items():
            self.assertEqual(groups[gid]["status"], "complete")
            self.assertEqual(groups[gid]["progress"]["complete"], groups[gid]["count"])
            for cell, n in by.items():
                p = groups[gid]["by_cell"][cell]
                self.assertEqual((p["graphs"], p["progress"]["complete"]), (n, n))
        g = self.pillars["public-graphs"]
        self.assertEqual((g["metric"], g["percent_text"], g["progress_pct"], g["bar_value"]),
                         ("2,322 / 4,482", "51.8%", 51.8, "2,322 / 4,482"))
        self.assertIn("528 / 530 (99.6%)", g["delta"])
        for value in ("+29 at 6574fa2e + 818e6458", "1,437 → 1,454", "328 → 340", "297 / 297", "129 / 129", "296 / 296", "84 / 84",
                      "0 open graphs remain outside the 96 open audited maximal 8-propagator families"):
            self.assertIn(value, g["details"][1])
        self.assertIn("2,158 open nₗ⁰", g["details"][3])
        self.assertIn("q q̄ 299", g["details"][3])
        history = [json.loads(line) for line in (self.root / "remaining" / "history.jsonl").read_text().splitlines()]
        self.assertEqual([(h["origin_main"], h["cell"], h["complete"], h["partial"], h["not_started"]) for h in history[-2:]],
                         [(self.REVISION, "gg-two_loop_born-0", 1454, 1, 1858), (self.REVISION, "qqbar-two_loop_born-0", 340, 0, 299)])
        self.assertEqual((history[-3]["origin_main"], history[-3]["complete"]), (self.PREVIOUS_COUNT, 1437))

    def test_recount_by_stable_id(self):
        prev = json.loads((HERE.parents[1] / self.OLP / "results.json").read_bytes())["release"]["dispositions"]
        mine = json.loads((HERE.parents[1] / self.MBI / "results.json").read_bytes())["release"]["dispositions"]
        keys = {(d["cell"], d["stable_id"]) for d in list(prev.values()) + list(mine.values())}
        self.assertEqual((len(prev), len(mine), len(keys)), (17, 12, 29))
        moved = []
        for cell in ("gg-two_loop_born-0", "qqbar-two_loop_born-0"):
            rows = [json.loads(line) for line in (self.root / "remaining" / f"{cell}-items.jsonl").read_text().splitlines()]
            moved += [r for r in rows if (cell, r["graph_id"]) in keys]
            for gid in ("one-loop-products", "massless-bubble-insertions"):
                self.assertTrue(all(r["status"] == "complete" for r in rows if r["group"] == gid))
        self.assertEqual(len(moved), 29)
        self.assertTrue(all(r["status"] == "complete" and r["integral_family"] is None for r in moved))
        self.assertIn("D3310", {r["name"] for r in moved})
        nl1 = [json.loads(line) for line in (self.root / "remaining" / "gg-two_loop_born-1-items.jsonl").read_text().splitlines()]
        self.assertEqual(sorted(r["name"] for r in nl1 if r["status"] == "partial"), ["D0937", "D0939"])
        gg = json.loads((self.root / "remaining" / "gg-two_loop_born-0.json").read_bytes())
        olp = next(f for f in gg["families"] if f["id"] == "one-loop-products")
        self.assertEqual((olp["status"], olp["progress"]["complete"], olp["in_flight"]), ("complete", 297, []))
        self.assertEqual((olp["public"][-1]["commit"], olp["public"][-1]["path"]), (self.OLP_REV, f"{self.OLP}/README.md"))
        qq = json.loads((self.root / "remaining" / "qqbar-two_loop_born-0.json").read_bytes())
        top = next(f for f in qq["families"] if f["id"] == "gauge-top-line")
        self.assertEqual((top["public"][-1]["commit"], top["progress"]["not_started"]), (self.REVISION, 87))
        self.assertIn("other 87.", top["remains"])

    def test_d0937_three_links_certified_and_erratum(self):
        d = self.pillars["d0937-closure"]
        self.assertEqual((d["status"], d["status_label"], d["metric"], d["bar_value"]),
                         ("active", "3 / 3 links certified · final review", "3 / 3 links certified", "3 / 3"))
        for value in ("ALL THREE MATHEMATICAL LINKS", "Stage 3 exact reduction (Claude Opus 5.5)", "Phase 4C 126 masters (Gemini 4 Neon)",
                      "all 57 rows fresh-prime IBP", "all-orders D0937 == D0939", "1 / binary64(173.3)", "(GPT 6.3 Astra)",
                      "−1.42e-4× / +1.78e-5× gate_B", "RGE 1.12e-12", "Gemini 4 Neon clean-room certification", "pair OPEN, not counted"):
            self.assertIn(value, d["delta"])
        self.assertTrue(d["details"][0].startswith("Stage 4A 100% CERTIFIED-READY (L3)"))
        self.assertIn("Phase 4C CERTIFIED-READY", d["details"][2])
        self.assertIn("4,775 / 4,775", d["details"][3])
        for value in ("CERTIFIED-READY (GPT 6.3 Astra", "57 reduced rows", "fresh-prime IBP", "0 mismatches", "all orders in ε",
                      "1 / binary64(173.3)", "6.78e-32", "2.67e-22"):
            self.assertIn(value, d["details"][4])
        for value in ("Public erratum", "D0943 / D0945", "D0949 / D0951", "1/m_t instead of 1/m_t²", "2 / ((16π²)² m_t²)",
                      "≤ 1.42e-4× gate_B", "−1.42e-4× at μ² = 1", "+1.78e-5× at μ = m_t", "1.017e5×", "+9.434%", "1.12e-12",
                      "0.42770× / 0.42760×", "stay unchanged until the corrected v2 errata are published"):
            self.assertIn(value, d["details"][5])
        for value in ("final clean-room Gemini 4 Neon certification", "stay OPEN in the public totals (gg nₗ¹ 441 / 443", "528 / 530",
                      "≥ 28", "2.836e-9", "108.77× gate_B (99.6%)", "109.2×", "≈ 0.43× gate_B"):
            self.assertIn(value, d["details"][6])
        text = json.dumps([self.livered, self.families["pipeline"]["strategy"]], ensure_ascii=False)
        for stale in ("pending independent certification", "Phase 4C active", "In review · 4C complete", "443 / 443 complete",
                      "UNREVIEWED_CANDIDATE", "forensic isolation is active", "ε⁻¹ forensics", "2,293 / 4,482 = 51.2% (unchanged",
                      "Why 51.2%", "In production now"):
            self.assertNotIn(stale, text)
        card = next(c for c in self.livered["closing_path"]["cards"] if c["id"] == "d0937-card")
        self.assertEqual(card["badge"], "3 / 3 links certified · final review")
        labels = {m["label"]: m["value"] for m in card["metrics"]}
        for label in ("Stage 3: exact reduction 8/8 (independently certified)", "Phase 4C: CERTIFIED-READY (Gemini 4 Neon)",
                      "T(ε) bridge + D0937 == D0939 + unit erratum: CERTIFIED-READY (GPT 6.3 Astra)",
                      "443-graph blind Catani closure (public erratum)", "Now: final certification + one-loop ε¹ upgrade",
                      "Stage 4A: 100% CERTIFIED-READY (L3)", "Stage 4B: exact Pm(255) = 142"):
            self.assertIn(label, labels)
        self.assertIn("ALL THREE mathematical links", self.livered["closing_path"]["subtitle"])
        strategy = self.strategy["d0937-closing-path"]
        for value in ("all three links independently CERTIFIED", "1 / binary64(173.3)", "pair open"):
            self.assertIn(value, strategy["headline"])
        for value in ("4,775 of 4,775", "Phase 4C is CERTIFIED-READY", "57 reduced rows", "Public erratum", "binary64(173.3)", "stay OPEN"):
            self.assertIn(value, strategy["text"])
        hold = self.strategy["priorities-and-hold"]["text"]
        for value in ("2,322 of 4,482 (51.8%)", "6574fa2e and 818e6458", "bridge T(ε) now independently certified"):
            self.assertIn(value, hold)
        self.assertNotIn("Active and not counted: the final 17", hold)
        prec = self.pillars["gg-nl1-precision"]
        self.assertIn("Pending erratum", prec["details"][-1])

    def test_figures_match_source_milestones(self):
        source = os.environ.get("PP_TTH_V52_MILESTONES", "-")
        cert, cand = (Path(source) / "md5b063bf99-bridge-t-and-1overmt2-fix-independent.json",
                      Path(source) / "md5b063bf99-6graphs-1overmt2-and-443-h2-candidate.json")
        if not (cert.is_file() and cand.is_file()):
            self.skipTest("set PP_TTH_V52_MILESTONES to the milestone directory to cross-check the D0937 figures")
        c = json.loads(cert.read_bytes())
        self.assertTrue(all(v.startswith(("CERTIFIED-READY", "PASS")) for v in c["verdicts"].values()))
        self.assertEqual((c["R1"]["reduced_rows_per_case"], c["R1"]["mismatches"]), (57, 0))
        ba = c["R3"]["before_after_over_gate_B"]
        self.assertEqual((f"{ba['exp|mu2=1'][1]:.5e}", f"{ba['exp|mu=mt'][1]:.5e}"), ("-1.42191e-04", "1.78241e-05"))
        self.assertEqual(c["R3"]["relative_errors"]["D0937_D0939_complex"], "6.78e-32")
        k = json.loads(cand.read_bytes())
        f = k["G4_M1_eps1_audit"]["finding"]
        self.assertEqual(f"{float(f['b_one_loop_I1M1_contribution']['exp|mu2=1']['over_gate_B']):.2f}", "108.77")
        self.assertEqual(f"{float(f['a_two_loop_443_contribution']['exp|mu2=1']['u_lin_over_gate_B']):.5f}", "0.42770")
        self.assertEqual(f"{float(f['a_two_loop_443_contribution']['exp|mu=mt']['u_lin_over_gate_B']):.5f}", "0.42760")

    def test_timeline_twelve_rows_v52(self):
        items = self.livered["recent_milestones"]["items"]
        self.assertEqual(len(items), 12)
        self.assertEqual([i["utc"] for i in items], sorted((i["utc"] for i in items), reverse=True))
        self.assertEqual([i["id"] for i in items if i["status"] == "active"], ["active-gg-1loop-m1-eps1-hp"])
        self.assertEqual([i["id"] for i in items if i["status"] == "review"], ["review-d0937-443-final-certification"])
        for key, rev, values in (("public-6574fa2e-one-loop-products-final17", self.OLP_REV, ("297 / 297", "129 / 129", "D3310", "2,293 → 2,310")),
                                 ("public-818e6458-massless-bubble-final12", self.REVISION, ("296 / 296", "84 / 84", "2,310 → 2,322 / 4,482 = 51.8%"))):
            row = self.items[key]
            self.assertEqual((row["status"], row["links"][0]["url"]), ("public", "https://github.com/ValentinHirschi/pp_tth/commit/" + rev))
            for value in values:
                self.assertIn(value, row["summary"])
        t = self.items["certified-d0937-tbridge-erratum"]
        self.assertEqual((t["status"], t["models"]), ("certified", "Claude Opus 5.5 → GPT 6.3 Astra (CERTIFIED-READY)"))
        for value in ("57 reduced rows", "D0937 == D0939", "binary64(173.3)", "−1.42191e-4× / +1.78241e-5× gate_B", "1.12e-12",
                      "three models", "not counted in public totals"):
            self.assertIn(value, t["summary"])
        r = self.items["review-d0937-443-final-certification"]
        for value in ("Gemini 4 Neon clean-room certification", "stay OPEN (441 / 443, 528 / 530)", "not counted in public totals"):
            self.assertIn(value, r["summary"])
        a = self.items["active-gg-1loop-m1-eps1-hp"]
        for value in ("≥ 28 digits", "108.77× gate_B", "109.2×", "not counted in public totals"):
            self.assertIn(value, a["summary"])
        for key in ("certified-d0937-phase4c-a255", "public-daedaf45-gg-nl0-self-energy-42", "certified-d0937-stage3",
                    "public-83494de0-bubble-boxes-stage1", "certified-d0937-stage4a-l3", "certified-livered-track1pd",
                    "public-symbolica-prs-and-early-upgrades"):
            self.assertIn(key, self.items)
        for gone in ("active-d0937-contraction-forensics", "review-massless-bubble-final12", "review-one-loop-products-final17",
                     "public-30278e50-wp5-top6-next7", "public-ef490969-m292c53ee32-final23"):
            self.assertNotIn(gone, self.items)
        self.assertIn("2,322 / 4,482", self.livered["recent_milestones"]["subtitle"])

    def test_83494de0_precision_kept(self):
        p = self.pillars["gg-nl1-precision"]
        self.assertEqual((p["status_label"], p["metric"], p["percent_text"]), ("Public · 83494de0", "0.4277× gate_B", "3 / 3 orders < 0.43×"))
        self.assertEqual(p["external_links"][0]["url"], "https://github.com/ValentinHirschi/pp_tth/commit/" + self.PRECISION)
        for value in ("0.4277×", "0.4276×", "7.869e-5×", "1.089e-5×", "6.097e-5×", "1.195e-6×"):
            self.assertIn(value, p["delta"])

    def test_livered_track_1pd_unchanged(self):
        l = self.pillars["livered-symbolica"]
        self.assertEqual(l["status_label"], "Certified · Track 1P-d")
        self.assertEqual((l["metric"], l["percent_text"]), ("47.0 s p50", "-55.2% mean"))
        self.assertIn("47.025 s p50 / 60.406 s mean", l["details"][0])
        self.assertIn("251.69 core-h / 0.50 CHF per 15k pts", l["details"][0])
        self.assertIn("40.94 s", l["details"][2])
        t = self.items["certified-livered-track1pd"]
        self.assertIn("47.025 s p50 / 60.406 s mean", t["summary"])
        self.assertIn("sector 127 = 40.94 s", t["summary"])

    def test_vocabulary(self):
        text = json.dumps([self.livered, self.families["pipeline"]["strategy"], self.data["livered"]["critical_path"]], ensure_ascii=False)
        self.assertIn("LiveRed", json.dumps(self.livered["critical_path"], ensure_ascii=False))
        self.assertNotIn("live" + "Red", text)
        self.assertIsNone(re.search(r"\b(?:" + "pa" + "rent|" + "nat" + "ive" + r")\b|127[- ]bit|\bH" + r"V\b", text, re.I))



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
        self.assertEqual((s["complete"], s["graphs"], s["open"], s["percent"]), (2322, 4482, 2160, 51.8))
        cells = [c["tally"]["complete"] for c in self.data["remaining"]["cells"]]
        self.assertEqual((sum(cells), sum(c["total"]["count"] for c in self.data["remaining"]["cells"])), (2322, 4482))
        pillar = next(p for p in self.data["livered"]["programme_progress"]["pillars"] if p["id"] == "public-graphs")
        self.assertEqual((pillar["metric"], pillar["percent_text"]), ("2,322 / 4,482", "51.8%"))
        self.assertEqual(self.data["snapshot"]["revision"], DashboardV52.REVISION)

    def test_six_components(self):
        comps = {c["id"]: c for c in self.cp["components"]}
        self.assertEqual(list(comps), ["one-loop-squared", "double-virtual-nl2", "double-virtual-nl1",
                                       "double-virtual-qqbar-nl0", "double-virtual-gg-nl0", "uv-ir"])
        self.assertEqual([comps[k]["state"] for k in comps], ["complete", "complete", "final", "open", "bottleneck", "ready"])
        self.assertTrue(all(m["status"] == "complete" for m in comps["one-loop-squared"]["milestones"]))
        self.assertEqual(len(comps["one-loop-squared"]["milestones"]), 6)
        nl1 = comps["double-virtual-nl1"]
        self.assertEqual((nl1["complete"], nl1["graphs"], nl1["open"]), (528, 530, 2))
        self.assertEqual(nl1["cells"][1]["partial_names"], ["D0937", "D0939"])
        self.assertEqual((nl1["eta"], nl1["cost"]), ("~3–8 hours", "~0 CHF"))
        q = comps["double-virtual-qqbar-nl0"]
        self.assertEqual((q["complete"], q["graphs"], q["open"], q["nonplanar_open"]), (340, 639, 299, 37))
        self.assertEqual((q["eta"], q["cost"]), ("~2–4 days", "~150–400 CHF pay-as-you-go"))
        g = comps["double-virtual-gg-nl0"]
        self.assertEqual((g["complete"], g["graphs"], g["open"]), (1454, 3313, 1859))
        self.assertIn("~2.5–4 weeks", g["eta"])
        self.assertIn("10–14 days", g["eta"])
        self.assertIn("~1,500–3,000 CHF", g["cost"])
        self.assertIn("~800–1,500 CHF", g["cost"])
        self.assertIn("Gemini 4 Neon", nl1["scope"])

    def test_tiers_are_dynamic_and_cover_96_open_families(self):
        s = self.cp["summary"]
        self.assertEqual((s["maximal_families"], s["maximal_closed"], s["maximal_open"]), (99, 3, 96))
        tiers = {t["id"]: (t["families"], t["graphs_open"]) for t in self.cp["tiers"]}
        self.assertEqual(tiers, {"planar-3-4": (17, 787), "planar-5-6": (44, 1018), "nonplanar-2-3": (4, 65),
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
        self.assertEqual(self.cp["tiers_title"], "Why 51.8% of graphs is not 51.8% of the remaining compute")
        self.assertEqual(nf["open"] + sum(t["graphs_open"] for t in self.cp["tiers"]), s["open"])
        self.assertEqual((s["masters_estimate"], s["masters_new_upper"], s["masters_not_in_published_upper"],
                          s["elliptic_flag_classes"], s["gg_closed_top_loop_open"]), ("about 3,106–3,189", 3228, 2648, 343, 744))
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
