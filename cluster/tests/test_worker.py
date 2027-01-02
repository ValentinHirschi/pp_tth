"""Workers that are killed at random moments, two on one list: every piece is finished once,
with the result of an undisturbed run. The pieces are a small shell program."""
import json
import os
import random
import signal
import subprocess
import sys
import tempfile
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import common  # noqa: E402
import pack  # noqa: E402

WORKER = os.path.join(os.path.dirname(HERE), "worker.py")
# Reads its number, works for a moment, writes the result in two halves.
PROGRAM = """#!/bin/sh
read line < "$1"
sleep 0.$(( $2 % 4 + 1 ))
[ "$2" = 99 ] && exit 7
printf '{"value": "%s' "$line" > "$3"
sleep 0.1
printf ' %s", "cpu_s": %s}' "$2" "$$" >> "$3"
"""

# Twelve steps; each leaves a file, as a flow or a whole call does, and is not made twice.
STEPS = """#!/bin/sh
i=0
while [ $i -lt 12 ]; do
  [ -e kept/$i ] || { sleep 0.2; echo "$$" > kept/$i.part; mv kept/$i.part kept/$i; }
  i=$((i + 1))
done
printf '{"steps": "%s", "cost": "%s"}' "$(ls kept | wc -l)" "$(cat kept/* | sort | uniq -c | tr -s ' \\n' ' ')" > "$1"
exit 4
"""

# Only two may run at the same time, and at first none: as a licence that is refused.
LICENSED = """#!/bin/sh
late() { echo 'toy: no licence of Symbolica now'; exit 101; }
[ -e "$1/open" ] || { touch "$1/open"; late; }
mkdir "$1/a" 2>/dev/null && mine=a || { mkdir "$1/b" 2>/dev/null && mine=b || late; }
sleep 0.5
rmdir "$1/$mine"
echo '{"value": 1}' > "$2"
"""


class Workers(unittest.TestCase):
    def setUp(self):
        self.place = tempfile.TemporaryDirectory()
        self.root = os.path.join(self.place.name, "root")
        self.package = os.path.join(self.place.name, "package")
        self.scratch = os.path.join(self.place.name, "scratch")
        for folder in (self.root, self.scratch):
            os.makedirs(folder)
        with open(os.path.join(self.root, "start"), "w", encoding="utf-8") as f:
            f.write("seven\n")
        program = os.path.join(self.place.name, "program")
        with open(program, "w", encoding="utf-8") as f:
            f.write(PROGRAM)
        os.chmod(program, 0o755)
        self.made = pack.Package(self.package, self.root)
        self.made.program(
            "toy", ["start", "{number}", "{out}"], builds={"any": program}, loader=False
        )

    def tearDown(self):
        self.place.cleanup()

    def pieces(self, name, numbers, program="toy", **more):
        for n in numbers:
            self.made.piece(
                name, {"n": n}, ["start"], id=f"p{n}", kind="chart", system="toy", placement="",
                start="", event="", eps="", digits=0, program=program, cpu_s=0.1 + n / 100, mb=10,
                places={"number": n}, **more,
            )  # fmt: skip
        self.made.close()

    def worker(self, name, *more, job=None, cores=2):
        environment = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        environment.pop("SLURM_JOB_ID", None)
        if job:
            environment["SLURM_JOB_ID"] = job
        cores = min(cores, len(os.sched_getaffinity(0)))
        words = [sys.executable, WORKER, self.package, name, "--cores", str(cores), "--memory", "1000"]
        words += ["--scratch", self.scratch, "--stale", "3", "--wait", "8", *more]
        return subprocess.Popen(
            words, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
        )

    def values(self, name):
        folder = os.path.join(self.package, "lists", name)
        out = {}
        for piece, ok in common.finished(folder).items():
            result = os.path.join(folder, "done", piece, "result.json")
            self.assertEqual(common.sha256(result), ok["sha256"])
            out[piece] = (common.load(result)["value"], ok["values_sha256"])
        return out

    def test_killed_workers_lose_nothing(self):
        self.pieces("calm", range(12))
        self.pieces("killed", range(12))
        calm = self.worker("calm")
        text = calm.communicate(timeout=60)[0]
        self.assertEqual(calm.returncode, 0, text)
        chance = random.Random(5)
        for _ in range(3):
            pair = [self.worker("killed"), self.worker("killed")]
            time.sleep(chance.uniform(0.3, 1.2))
            for worker in pair:
                os.kill(worker.pid, signal.SIGKILL)
                worker.communicate()
        pair = [self.worker("killed"), self.worker("killed")]
        texts = [worker.communicate(timeout=90)[0] for worker in pair]
        self.assertEqual([w.returncode for w in pair], [0, 0], "\n".join(texts))
        self.assertEqual(len(self.values("calm")), 12)
        self.assertEqual(self.values("killed"), self.values("calm"))

    def test_two_workers_never_take_the_same_piece(self):
        self.pieces("two", range(12))
        pair = [self.worker("two"), self.worker("two")]
        texts = [worker.communicate(timeout=60)[0] for worker in pair]
        finished = [line.split()[1] for text in texts for line in text.splitlines() if "finished," in line]
        self.assertEqual(sorted(finished), sorted(f"p{n}:" for n in range(12)))
        claims = os.listdir(os.path.join(self.package, "lists", "two", "claims"))
        self.assertEqual(sorted(claims), sorted(f"p{n}~0" for n in range(12)))

    def test_told_to_stop_it_gives_back_at_once(self):
        self.pieces("told", range(12))
        worker = self.worker("told", "--wait", "0")
        worker.stdout.readline()
        time.sleep(0.7)
        began = time.monotonic()
        worker.terminate()
        text = worker.communicate(timeout=10)[0]
        self.assertEqual(worker.returncode, 3, text)
        self.assertLess(time.monotonic() - began, 9)
        # The next one does not have to wait until the first counts as dead.
        again = self.worker("told", "--wait", "0")
        text = again.communicate(timeout=60)[0]
        self.assertEqual(again.returncode, 0, text)
        self.assertEqual(len(self.values("told")), 12)

    def test_the_same_job_started_again_goes_on_at_once(self):
        self.pieces("again", range(8))
        first = self.worker("again", job="17")
        time.sleep(0.6)
        first.kill()
        first.communicate()
        second = self.worker("again", "--wait", "0", "--stale", "900", job="17")
        text = second.communicate(timeout=60)[0]
        self.assertEqual(second.returncode, 0, text)
        self.assertEqual(len(self.values("again")), 8)

    def test_ends_before_the_time_of_the_job(self):
        self.pieces("short", range(4), needs=[])
        text = self.worker("short", "--hours", "0.0001").communicate(timeout=20)[0]
        self.assertIn("4 pieces left", text)
        self.assertEqual(self.values("short"), {})

    def test_damage_and_failures_are_seen(self):
        self.pieces("bad", [1, 99])
        worker = self.worker("bad")
        text = worker.communicate(timeout=60)[0]
        self.assertEqual(worker.returncode, 4, text)
        self.assertEqual(text.count("p99: FAILED, exit status 7"), 3)
        # A result that lost its end does not count, and is made again.
        result = os.path.join(self.package, "lists", "bad", "done", "p1", "result.json")
        with open(result, "r+", encoding="utf-8") as f:
            f.truncate(5)
        self.assertEqual(self.values("bad"), {})
        text = self.worker("bad").communicate(timeout=60)[0]
        self.assertEqual(set(self.values("bad")), {"p1"}, text)
        # A start file with another content is refused.
        self.pieces("other", [2])
        with open(os.path.join(self.package, "in", "start"), "w", encoding="utf-8") as f:
            f.write("eight\n")
        text = self.worker("other").communicate(timeout=60)[0]
        self.assertIn("wrong or missing in the package: in/start", text)
        self.assertEqual(self.values("other"), {})

    def test_a_piece_goes_on_from_the_files_that_it_kept(self):
        program = os.path.join(self.place.name, "steps")
        with open(program, "w", encoding="utf-8") as f:
            f.write(STEPS)
        self.made.program("steps", ["{out}"], builds={"any": program}, loader=False, keeps="kept", good=[0, 4])
        self.made.piece(
            "long", {}, ["start"], id="long", kind="own flow", system="toy", placement="", start="",
            event="", eps="", digits=0, program="steps", cpu_s=1e6, mb=10,
        )  # fmt: skip
        self.made.close()
        state = os.path.join(self.package, "lists", "long", "state")
        for seen in (3, 7):
            worker = self.worker("long", "--hours", "1")
            until = time.monotonic() + 30
            while not os.path.isdir(state) or max([0] + [len(os.listdir(os.path.join(state, x))) for x in os.listdir(state)]) < seen:
                self.assertLess(time.monotonic(), until)
                time.sleep(0.05)
            worker.kill()
            worker.communicate()
        text = self.worker("long", "--hours", "1").communicate(timeout=60)[0]
        folder = os.path.join(self.package, "lists", "long")
        result = common.load(os.path.join(folder, "done", "long", "result.json"))
        self.assertEqual(result["steps"], "12", text)
        made = [int(n) for n in result["cost"].split()[::2]]
        self.assertEqual((len(made), sum(made)), (3, 12), result["cost"])
        self.assertEqual(common.finished(folder)["long"]["exit_status"], 4)
        self.assertEqual(os.listdir(state), [])

    def test_a_refused_licence_is_no_failure(self):
        program, wrapper = (os.path.join(self.place.name, name) for name in ("licensed", "wrapper"))
        for path, text in ((program, LICENSED), (wrapper, '#!/bin/sh\nSYMBOLICA_LICENSE=test exec "$@"\n')):
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            os.chmod(path, 0o755)
        seats = os.path.join(self.place.name, "seats")
        os.makedirs(seats)
        self.made.programs["licence_wrapper"] = wrapper
        self.made.program("licensed", [seats, "{out}"], builds={"any": program}, loader=False, licence=True)
        for name in ("seats", "never"):
            for n in range(6):
                self.made.piece(
                    name, {}, ["start"], id=f"p{n}", kind="transport", system="toy", placement="", start="",
                    event="", eps="", digits=0, program="licensed", cpu_s=0.5, mb=10,
                )  # fmt: skip
        self.made.close()
        # Python code of the worker with a short first pause.
        text = self.worker("seats", "--licence-pause", "0.5").communicate(timeout=90)[0]
        self.assertEqual(len(self.values("seats")), 6, text)
        self.assertNotIn("FAILED", text)
        self.assertIn("no licence, given back", text)
        # None at all: it ends after the time that it may wait, and the pieces stay free.
        for seat in ("a", "b"):
            os.makedirs(os.path.join(seats, seat), exist_ok=True)
        worker = self.worker("never", "--licence-pause", "0.5", "--licence-wait", "2", "--wait", "0")
        text = worker.communicate(timeout=60)[0]
        self.assertEqual(worker.returncode, 3, text)
        self.assertIn("6 pieces left, 0 failed", text)

    def test_without_the_wrapper_the_other_pieces_run(self):
        wrapper = os.path.join(self.place.name, "wrapper")
        self.made.programs["licence_wrapper"] = wrapper
        program = os.path.join(self.place.name, "program")
        self.made.program("locked", ["start", "{number}", "{out}"], builds={"any": program}, loader=False, licence=True)
        self.pieces("mixed", [1, 2])
        self.pieces("mixed", [3], program="locked")
        self.made.close()
        worker = self.worker("mixed")
        text = worker.communicate(timeout=60)[0]
        self.assertEqual((worker.returncode, len(self.values("mixed"))), (3, 2), text)
        with open(wrapper, "w", encoding="utf-8") as f:
            f.write('#!/bin/sh\nSYMBOLICA_LICENSE=test exec "$@"\n')
        os.chmod(wrapper, 0o755)
        worker = self.worker("mixed")
        worker.communicate(timeout=60)
        self.assertEqual((worker.returncode, len(self.values("mixed"))), (0, 3))

    def test_the_number_of_licences_is_a_setting(self):
        self.made.programs["toy"]["licence"] = True
        self.made.programs["licence_wrapper"] = "/usr/bin/env"
        self.pieces("one", range(4))
        environment = os.environ.get("SYMBOLICA_LICENSE")
        os.environ["SYMBOLICA_LICENSE"] = "test"
        try:
            worker = self.worker("one", "--licences", "1")
        finally:
            if environment is None:
                del os.environ["SYMBOLICA_LICENSE"]
            else:
                os.environ["SYMBOLICA_LICENSE"] = environment
        most = 0
        claims = os.path.join(self.package, "lists", "one", "claims")
        while worker.poll() is None:
            done = common.finished(os.path.dirname(claims))
            started = {name.split("~")[0] for name in common.names(claims)}
            most = max(most, len(started - set(done)))
            time.sleep(0.02)
        self.assertEqual(worker.returncode, 0, worker.stdout.read())
        worker.stdout.close()
        self.assertEqual(most, 1)


if __name__ == "__main__":
    unittest.main()
