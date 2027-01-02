"""The scripts of the four ways, and the limit of the paid one, with a batch system that only writes."""
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SUBMIT = os.path.join(os.path.dirname(HERE), "submit.py")


class Submit(unittest.TestCase):
    def setUp(self):
        self.place = tempfile.TemporaryDirectory()
        here = self.place.name
        os.makedirs(os.path.join(here, "package", "lists", "one"))
        os.mkdir(os.path.join(here, "bin"))
        fake = os.path.join(here, "bin", "sbatch")
        with open(fake, "w", encoding="utf-8") as f:
            f.write(f'#!/bin/sh\necho "$2" >> {here}/submitted\n[ -e {here}/broken ] && exit 1\necho 4711\n')
        os.chmod(fake, 0o755)
        self.settings = {
            "ways": {
                "free": {"words": ["--account=A1"]},
                "killable": {"words": ["--account=A1", "--qos=Q1"]},
                "paid": {"words": ["--account=A2"], "paid": True},
                "reserved": {"words": ["--account=A3", "--nodelist=N1"]},
            },
            "price_core_hour_chf": 0.01,
            "gb_per_core": 8,
            "limit_chf": 10,
            "count_from": "2000-01-01",
            "book": os.path.join(here, "costs.jsonl"),
        }

    def tearDown(self):
        self.place.cleanup()

    def submit(self, *words):
        private = os.path.join(self.place.name, "private.json")
        with open(private, "w", encoding="utf-8") as f:
            json.dump(self.settings, f)
        path = os.path.join(self.place.name, "bin") + ":" + os.environ["PATH"]
        return subprocess.run(
            [sys.executable, "-B", SUBMIT, "--private", private, *words],
            env=dict(os.environ, PATH=path), capture_output=True, text=True,
        )  # fmt: skip

    def way(self, way, cores=8, memory=64, hours=10, *more):
        package = os.path.join(self.place.name, "package")
        words = ["--cores", cores, "--memory-gb", memory, "--hours", hours, *more]
        return self.submit("--way", way, package, "one", *map(str, words))

    def submitted(self):
        try:
            with open(os.path.join(self.place.name, "submitted"), encoding="utf-8") as f:
                return f.read().splitlines()
        except FileNotFoundError:
            return []

    def test_every_way_gives_a_complete_script(self):
        for way in self.settings["ways"]:
            done = self.way(way)
            self.assertEqual(done.returncode, 0, done.stderr)
            with open(done.stdout.splitlines()[-2], encoding="utf-8") as f:
                text = f.read()
            self.assertNotRegex(text, "@[A-Z_]+@")
            self.assertIn("#SBATCH " + self.settings["ways"][way]["words"][-1], text)
            self.assertEqual("#SBATCH --no-requeue" in text, way == "paid")
            self.assertEqual("scontrol requeue" in text, way != "paid")
            subprocess.run(["bash", "-n"], input=text, text=True, check=True)
        self.assertEqual(self.submitted(), [])

    def test_the_paid_way_stops_at_the_limit(self):
        # 8 cores, 10 hours, 0.01: 0.80 CHF; with 128 GB it is billed as 16 cores.
        self.assertEqual(self.way("paid", 8, 64, 10, "--really").returncode, 0)
        self.assertEqual(self.way("paid", 8, 128, 50, "--really").returncode, 0)
        self.assertIn("sum 8.80 CHF", self.submit("--costs").stdout)
        refused = self.way("paid", 8, 64, 20, "--really")
        self.assertNotEqual(refused.returncode, 0)
        self.assertIn("REFUSED", refused.stderr)
        self.assertEqual(len(self.submitted()), 2)
        # After the large one was billed for 100 core hours there is room again.
        large = [line.split()[0] for line in self.submit("--costs").stdout.splitlines() if "8.00" in line]
        self.assertEqual(self.submit("--settle", large[0] + "=100").returncode, 0)
        self.assertEqual(self.way("paid", 8, 64, 20, "--really").returncode, 0)
        # Several jobs of one submission count together.
        self.assertNotEqual(self.way("paid", 8, 64, 10, "--really", "--jobs", "9").returncode, 0)

    def test_a_paid_job_that_is_not_booked_does_not_start(self):
        done = self.way("paid", 8, 64, 1, "--really")
        booking = os.path.basename(done.stdout.splitlines()[-2])[len("paid-") : -len(".sbatch")]
        self.assertEqual(self.submit("--booked", booking).returncode, 0)
        self.assertNotEqual(self.submit("--booked", "another").returncode, 0)

    def test_without_price_or_when_the_system_refuses_nothing_counts(self):
        with open(os.path.join(self.place.name, "broken"), "w", encoding="utf-8"):
            pass
        self.assertNotEqual(self.way("paid", 8, 64, 1, "--really").returncode, 0)
        self.assertIn("sum 0.00 CHF", self.submit("--costs").stdout)
        self.settings["price_core_hour_chf"] = None
        self.assertNotEqual(self.way("paid", 8, 64, 1, "--really").returncode, 0)
        self.assertEqual(len(self.submitted()), 1)


if __name__ == "__main__":
    unittest.main()
