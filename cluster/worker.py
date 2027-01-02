#!/usr/bin/env python3
"""One worker for a whole node or for a few cores.

    worker.py PACKAGE LIST --cores N --memory MB [--hours H] [--scratch FOLDER]

Takes the free pieces of PACKAGE/lists/LIST, the dearest first, as many at once as
cores and memory allow, one core each unless the piece says more. A result goes from the local scratch folder to
a folder with a temporary name next to its place, is read back, and is then renamed:
whatever is killed when, no damaged result is ever called finished.

Ends by itself before the time of the job is over. SIGUSR1: take nothing new.
SIGTERM: stop the running pieces, give them back, end. Exit status 0: the list is
finished; 3: pieces are left; 4: what is left failed too often.
"""
import argparse
import ctypes
import json
import math
import os
import re
import resource
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

# A piece that needs a licence and ends badly with this word in its last lines is taken for one that
# got no licence: it is tried again, not counted as failed, but at most so many times.
REFUSED = re.compile("symbolica", re.IGNORECASE)
REFUSALS = 30
LICENCE_PAUSE = 30.0  # seconds after the first refused licence, then twice as long each time
TRIES = 3
# What the programs see of the environment; the licence comes from the wrapper.
PASSED = ("PATH", "HOME", "LANG", "SYMBOLICA_LICENSE")
# Seconds before the end of the job at which running pieces are given back.
MARGIN = 60
# A piece is started if this many times its estimate is left.
SLACK = 1.6
WORTH = 900.0  # a piece that keeps files is started if this many seconds are left


def kernels():
    """Which build of the programs this processor can run."""
    flags = set()
    with open("/proc/cpuinfo", encoding="utf-8") as f:
        for line in f:
            if line.startswith("flags"):
                flags = set(line.split(":", 1)[1].split())
                break
    if {"avx512f", "avx512dq", "avx512cd", "avx512ifma"} <= flags:
        return "avx512"
    if {"avx2", "fma", "bmi2", "abm"} <= flags:
        return "avx2"
    raise SystemExit("this processor has neither AVX-512 IFMA nor AVX2 with FMA")


def time_left(hours):
    """Seconds until the job ends: the option or what the batch system says, else for ever."""
    left = float("inf") if hours is None else hours * 3600.0
    end = os.environ.get("SLURM_JOB_END_TIME", "")
    return min(left, float(end) - time.time()) if end.isdigit() else left


def job_name():
    """The same for every start of one job, and for no other job."""
    e = os.environ
    if "SLURM_ARRAY_JOB_ID" in e:
        return f"{e['SLURM_ARRAY_JOB_ID']}_{e.get('SLURM_ARRAY_TASK_ID', '')}"
    return e.get("SLURM_JOB_ID", "")


def child_setup(cores):
    def setup():
        os.setsid()
        # If the worker dies its programs die too.
        ctypes.CDLL(None, use_errno=True).prctl(1, signal.SIGKILL)
        os.sched_setaffinity(0, cores)
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    return setup


def resident(pid):
    """Megabytes of the program and its largest so far; the licence wrapper replaces itself."""
    try:
        with open(f"/proc/{pid}/status", encoding="utf-8") as f:
            values = dict(line.split(":", 1) for line in f if line.startswith("Vm"))
        return int(values["VmRSS"].split()[0]) / 1024, int(values["VmHWM"].split()[0]) / 1024
    except (OSError, KeyError, ValueError):
        return 0.0, 0.0


class Running:
    def __init__(self, piece, number, cores, memory, folder, process, settings):
        self.piece, self.number, self.cores, self.memory = piece, number, cores, memory
        self.folder, self.process, self.settings = folder, process, settings
        self.began = time.monotonic()
        self.peak = 0.0
        self.why = None

    def kill(self, why):
        self.why = self.why or why
        try:
            os.killpg(self.process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


class Worker:
    def __init__(self, options):
        self.draining = self.stopping = False
        signal.signal(signal.SIGTERM, self.stop)
        signal.signal(signal.SIGINT, self.stop)
        signal.signal(signal.SIGUSR1, self.drain)
        self.package = os.path.abspath(options.package)
        self.list = os.path.join(self.package, "lists", options.list)
        self.read_list()
        self.programs = common.load(os.path.join(self.package, "programs.json"))
        self.kernels = options.kernels or kernels()
        cores = sorted(os.sched_getaffinity(0))
        if options.cores > len(cores):
            raise SystemExit(f"{options.cores} cores asked, {len(cores)} are allowed here")
        self.cores = cores[: options.cores]
        self.memory = options.memory
        self.end = time.monotonic() + time_left(options.hours) - MARGIN
        self.scratch = tempfile.mkdtemp(prefix="pieces-", dir=options.scratch)
        self.me = f"{socket.gethostname()}-{os.getpid()}-{os.urandom(4).hex()}"
        self.claims = common.Claims(self.list, self.me, job_name(), options.stale)
        self.beats = min(60.0, options.stale / 5)
        self.pause = min(20.0, options.stale / 5)
        self.running = []
        self.digests = self.read_digests()
        self.checked = {}
        self.more_memory = {}
        self.done = {}
        self.copied = set()
        self.wait = options.wait
        self.licence = self.has_licence()
        # Pieces with a licence at the same time: in the whole list, and what this worker found possible.
        self.licences = options.licences or math.inf
        self.room = math.inf
        self.licence_wait = options.licence_wait
        self.refused_since = None
        self.first_pause = self.licence_pause = options.licence_pause
        self.licence_after = 0.0
        os.makedirs(os.path.join(self.list, "done"), exist_ok=True)

    def say(self, text):
        print(time.strftime("%H:%M:%S", time.gmtime()), text, flush=True)

    def read_list(self):
        """The list may grow while the worker runs: it is read again when its size changes."""
        size = os.path.getsize(os.path.join(self.list, "list.jsonl"))
        if size != getattr(self, "size", None):
            self.pieces, self.size = common.pieces(self.list), size
            return True
        return False

    def read_digests(self):
        with open(os.path.join(self.package, "SHA256SUMS"), encoding="utf-8") as f:
            return {line[66:].rstrip("\n"): line[:64] for line in f}

    def wrapper(self):
        return os.path.expanduser(self.programs.get("licence_wrapper", ""))

    def has_licence(self):
        """Whether the wrapper outside of the package sets the licence; its value is not looked at."""
        if not any(self.programs[p["program"]].get("licence") for p in self.pieces.values()):
            return True
        test = [self.wrapper(), "/bin/sh", "-c", 'test -n "$SYMBOLICA_LICENSE"']
        try:
            return subprocess.run(test, stdin=subprocess.DEVNULL).returncode == 0
        except OSError:
            return False

    def check(self, path):
        """Compare a file of the package with its digest, once in this worker."""
        if path not in self.checked:
            try:
                good = common.sha256(os.path.join(self.package, path)) == self.digests.get(path)
            except OSError:
                good = False
            self.checked[path] = good
        return self.checked[path]

    def local(self, path):
        """A program or library on the local disk: compared with its digest, and executable.

        The shared disk may hold no such rights, and many cores would read there."""
        target = os.path.join(self.scratch, "programs", path)
        if path not in self.copied:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            common.copy(os.path.join(self.package, path), target)
            os.chmod(target, 0o700)
            if common.sha256(target) != self.digests.get(path):
                raise ValueError(f"wrong in the package: {path}")
            self.copied.add(path)
        return target

    # Starting

    def command(self, piece, number, folder):
        program = self.programs[piece["program"]]
        binary = program[self.kernels] if self.kernels in program else program["any"]
        wrong = [p for p in piece["reads"] if not self.check(p)]
        if wrong:
            raise ValueError(f"wrong or missing in the package: {', '.join(wrong[:3])}")
        # Folders that a program reads as a whole are copied too: thousands of small files.
        folders = program.get("folders", [])
        wanted = ("lib/", *(f"in/{name}/" for name in folders))
        uses = [name.format(kernels=self.kernels) for name in program.get("uses", [])]
        for path in self.digests:
            if path.startswith(wanted) or path in uses:
                self.local(path)
        place = self.local(binary)
        programs = os.path.join(self.scratch, "programs")
        loader = os.path.join(programs, "lib", "ld-linux-x86-64.so.2")
        words = [self.wrapper()] if program.get("licence") else []
        if program.get("python"):
            words += [sys.executable, "-I", "-B"]
        elif program.get("loader", True):
            words += [loader, "--library-path", os.path.dirname(loader)]
        places = {"settings": "settings.json", "out": "out.json", "programs": programs}
        places["kernels"] = self.kernels
        places.update(piece.get("places", {}))
        words += [place]
        words += [word.format(**places) for word in program["arguments"]]
        # The settings name files under in/ by relative paths.
        top = os.path.join(self.package, "in")
        for entry in os.listdir(top):
            place_of = os.path.join(programs, "in") if entry in folders else top
            os.symlink(os.path.join(place_of, entry), os.path.join(folder, entry))
        # The results of earlier pieces that this one starts from.
        for need in piece.get("needs", []):
            result = os.path.join(self.list, "done", need, "result.json")
            if common.sha256(result) != self.done[need]["sha256"]:
                raise ValueError(f"the result of {need} was changed after it was made")
            os.makedirs(os.path.join(folder, "from"), exist_ok=True)
            os.symlink(result, os.path.join(folder, "from", need + ".json"))
        # What the program prepares from the data serves all pieces of this worker.
        for name in program.get("shares", []):
            shared = os.path.join(self.scratch, "shared", name)
            os.makedirs(shared, exist_ok=True)
            os.symlink(shared, os.path.join(folder, name))
        kept = program.get("keeps")
        if kept:
            os.symlink(self.state_folder(piece["id"], number), os.path.join(folder, kept))
        return words, binary

    def state_folder(self, name, number):
        """The folder for what a program keeps: one for each claim, begun with a copy of the last one.

        So a worker that was taken for dead and is not never writes into the files of its
        successor. The program replaces its files by renames, so every copy is a whole file."""
        top = os.path.join(self.list, "state")
        target = os.path.join(top, f"{name}~{number}")
        os.makedirs(top, exist_ok=True)
        os.mkdir(target)
        for before in range(number - 1, -1, -1):
            source = os.path.join(top, f"{name}~{before}")
            if os.path.isdir(source):
                for entry in common.names(source):
                    if not entry.endswith((".tmp", ".part")):
                        common.copy(os.path.join(source, entry), os.path.join(target, entry))
                break
        return target

    def start(self, piece, number, cores, memory):
        folder = os.path.join(self.scratch, f"{piece['id']}~{number}")
        os.mkdir(folder)
        settings = os.path.join(self.list, "settings", piece["id"] + ".json")
        if common.sha256(settings) != piece["settings_sha256"]:
            raise ValueError("the settings are not those of the list")
        common.copy(settings, os.path.join(folder, "settings.json"))
        words, binary = self.command(piece, number, folder)
        program = self.programs[piece["program"]]
        environment = {k: os.environ[k] for k in PASSED if k in os.environ}
        environment.update(SYMBOLICA_HIDE_BANNER="1", RAYON_NUM_THREADS=str(len(cores)), TMPDIR=folder)
        stdin = subprocess.DEVNULL
        if program.get("stdin"):
            stdin = open(os.path.join(folder, "settings.json"), "rb")
        log = open(os.path.join(folder, "log.txt"), "wb")
        errors = subprocess.STDOUT
        if program.get("stdout"):
            log, errors = open(os.path.join(folder, "out.json"), "wb"), log
        process = subprocess.Popen(
            words,
            cwd=folder,
            env=environment,
            stdin=stdin,
            stdout=log,
            stderr=errors,
            preexec_fn=child_setup(cores),
        )
        run = Running(piece, number, cores, memory, folder, process, binary)
        self.running.append(run)

    def needs_licence(self, piece):
        return bool(self.programs[piece["program"]].get("licence"))

    def licence_free(self):
        """Whether one more piece with a licence may be started now."""
        mine = sum(self.needs_licence(run.piece) for run in self.running)
        return time.monotonic() >= self.licence_after and self.licensed < self.licences and mine < self.room

    def licence_refused(self):
        """The piece waits like a free one. As many as run now are possible; if none runs, try later."""
        now = time.monotonic()
        mine = sum(self.needs_licence(run.piece) for run in self.running)
        self.room = max(1, mine)
        self.refused_since = self.refused_since or now
        if not mine and now >= self.licence_after:
            self.licence_after = now + self.licence_pause
            self.licence_pause = min(2 * self.licence_pause, 900.0)

    def licence_given(self):
        self.room += 1
        self.refused_since, self.licence_pause, self.licence_after = None, self.first_pause, 0.0

    def waits_for_licence(self):
        since = self.refused_since
        return since is not None and time.monotonic() - since < self.licence_wait

    def free_pieces(self):
        """What could be started now, by rank and then the dearest first, and how many are open."""
        done = common.finished(self.list, self.done)
        claimed = self.claims.state(done)
        free, open_, failed = [], 0, 0
        self.licensed = sum(
            self.needs_licence(self.pieces[name])
            for name, (_, state, _) in claimed.items()
            if state == "busy" and name in self.pieces
        )
        for name, piece in self.pieces.items():
            if name in done:
                continue
            number, state, failures = claimed.get(name, (-1, "free", 0))
            if failures >= TRIES:
                failed += 1
                continue
            open_ += 1
            if state == "free" and all(need in done for need in piece.get("needs", [])):
                free.append((piece.get("rank", 0), -piece["cpu_s"], name, number + 1))
        return [entry[2:] for entry in sorted(free)], open_, failed

    def fill(self):
        """Start what fits. True if something free is left that will fit later."""
        cores = [c for c in self.cores if all(c not in r.cores for r in self.running)]
        if not cores:
            return True
        if self.read_list():
            self.digests = self.read_digests()
            self.programs = common.load(os.path.join(self.package, "programs.json"))
        if not self.licence:
            self.licence = self.has_licence()  # it may have come
        free, self.open, self.failed = self.free_pieces()
        waiting = False
        for name, number in free:
            if not cores:
                return True
            piece = self.pieces[name]
            memory = max(piece["mb"], self.more_memory.get(name, 0))
            program = self.programs[piece["program"]]
            if memory > self.memory or not (self.kernels in program or "any" in program):
                continue
            factor = program.get(self.kernels + "_factor", 1.0)
            wanted = piece.get("cores", 1)
            if wanted > len(self.cores):
                continue
            factor /= 0.8 * wanted if wanted > 1 else 1.0
            seconds = piece["cpu_s"] * factor * SLACK
            if program.get("keeps"):
                # It goes on from its files, so a part of it is no loss.
                seconds = min(seconds, WORTH)
            if time.monotonic() + seconds > self.end:
                continue
            licence = self.needs_licence(piece)
            if licence and not self.licence:
                continue
            if licence and not self.licence_free():
                waiting = True
                continue
            if wanted > len(cores) or memory + sum(r.memory for r in self.running) > self.memory:
                waiting = True
                continue
            if not self.claims.take(name, number):
                continue
            mine, cores = cores[:wanted], cores[wanted:]
            try:
                self.start(piece, number, mine, memory)
                self.licensed += licence
            except (OSError, ValueError) as error:
                cores = mine + cores
                self.say(f"{name}: not started: {error}")
                self.claims.give_back(name, number, {"why": str(error), "worker": self.me})
                shutil.rmtree(os.path.join(self.scratch, f"{name}~{number}"), ignore_errors=True)
        return waiting

    # Ending

    def look(self):
        """Collect the programs that ended, and watch the memory."""
        for run in list(self.running):
            now, peak = resident(run.process.pid)
            run.peak = max(run.peak, peak)
            run.memory = max(run.memory, now)
            pid, status, used = os.wait4(run.process.pid, os.WNOHANG)
            if pid == 0:
                continue
            code = os.waitstatus_to_exitcode(status)
            run.process.returncode = code
            self.running.remove(run)
            self.finish(run, code, used)
        if sum(r.memory for r in self.running) > self.memory:
            # The youngest goes; it comes again with the room that it took.
            run = max(self.running, key=lambda r: r.began)
            self.more_memory[run.piece["id"]] = 1.2 * run.memory
            run.kill("memory")

    def finish(self, run, code, used):
        name = run.piece["id"]
        cpu = used.ru_utime + used.ru_stime
        peak = max(run.peak, used.ru_maxrss / 1024)
        if run.why:
            self.claims.give_back(name, run.number)
            self.say(f"{name}: given back ({run.why}) after {cpu:.0f} CPU s")
        elif (
            code not in self.programs[run.piece["program"]].get("good", [0])
            and run.number < REFUSALS
            and self.needs_licence(run.piece)
            and REFUSED.search(self.last_words(run))
        ):
            self.licence_refused()
            self.claims.give_back(name, run.number)
            self.say(f"{name}: no licence, given back; it is tried again")
        elif code not in self.programs[run.piece["program"]].get("good", [0]):
            self.failed_piece(run, f"exit status {code}", cpu, peak)
        else:
            try:
                self.publish(run, code, cpu, peak)
                if self.needs_licence(run.piece):
                    self.licence_given()
                for before in range(run.number + 1):
                    shutil.rmtree(os.path.join(self.list, "state", f"{name}~{before}"), ignore_errors=True)
                self.say(f"{name}: finished, {cpu:.1f} CPU s, {peak:.0f} MB")
            except (OSError, ValueError, KeyError) as error:
                self.failed_piece(run, f"{type(error).__name__}: {error}", cpu, peak)
        shutil.rmtree(run.folder, ignore_errors=True)

    def last_words(self, run):
        try:
            with open(os.path.join(run.folder, "log.txt"), "rb") as f:
                f.seek(0, 2)
                f.seek(max(0, f.tell() - 1500))
                return f.read().decode("utf-8", "replace")
        except OSError:
            return ""

    def failed_piece(self, run, why, cpu, peak):
        failure = {"why": why, "log": self.last_words(run), "cpu_s": cpu, "peak_mb": peak, "worker": self.me}
        self.claims.give_back(run.piece["id"], run.number, failure)
        self.say(f"{run.piece['id']}: FAILED, {why}")

    def publish(self, run, code, cpu, peak):
        name = run.piece["id"]
        result = os.path.join(run.folder, "out.json")
        values = common.values_digest(common.load(result))
        ok = {
            "id": name,
            "result": "result.json",
            "bytes": os.path.getsize(result),
            "sha256": common.sha256(result),
            "values_sha256": values,
            "settings_sha256": run.piece["settings_sha256"],
            "program": run.settings,
            "program_sha256": self.digests[run.settings],
            "kernels": self.kernels,
            "exit_status": code,
            "cpu_s": round(cpu, 2),
            "wall_s": round(time.monotonic() - run.began, 2),
            "peak_mb": round(peak),
            "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        }
        done = os.path.join(self.list, "done")
        temporary = os.path.join(done, f".{name}.{self.me}")
        os.mkdir(temporary)
        for source, target in (("out.json", "result.json"), ("log.txt", "log.txt")):
            with open(os.path.join(run.folder, source), "rb") as a:
                with open(os.path.join(temporary, target), "wb") as b:
                    shutil.copyfileobj(a, b, 1 << 20)
                    b.flush()
                    os.fsync(b.fileno())
        if common.sha256(os.path.join(temporary, "result.json")) != ok["sha256"]:
            raise OSError("the copy on the shared disk is not the result")
        common.write(os.path.join(temporary, "ok.json"), json.dumps(ok, indent=0))
        place = os.path.join(done, name)
        try:
            os.rename(temporary, place)
        except OSError:
            # Another worker was first, or what lies there is damaged.
            if name in common.finished(self.list, {}):
                shutil.rmtree(temporary, ignore_errors=True)
                return
            os.rename(place, os.path.join(done, f".damaged.{name}.{self.me}"))
            os.rename(temporary, place)

    # The loop

    def stop(self, *_):
        self.stopping = True

    def drain(self, *_):
        self.draining = True

    def run(self):
        self.say(
            f"worker {self.me}: {len(self.cores)} cores, {self.memory:.0f} MB, {self.kernels}, "
            f"{len(self.pieces)} pieces in the list"
        )
        if not self.licence:
            self.say("the licence wrapper is missing here or sets no licence: pieces that need one wait")
        self.open, self.failed = len(self.pieces), 0
        beat = next_fill = 0.0
        idle = time.monotonic()
        while True:
            now = time.monotonic()
            if now >= beat:
                self.claims.beat()
                beat = now + self.beats
            before = len(self.running)
            self.look()
            if self.stopping or now > self.end:
                for run in self.running:
                    run.kill("told to stop" if self.stopping else "time of the job")
                if not self.running:
                    break
            elif not self.draining and (len(self.running) < before or now >= next_fill):
                waiting = self.fill()
                # A full look at the list costs reads on the shared disk.
                next_fill = now + (2.0 if waiting and len(self.running) < 4 else self.pause)
                if self.running or not self.open or self.waits_for_licence():
                    idle = now
                if not self.open and not self.running or now - idle > self.wait:
                    break
            elif self.draining and not self.running:
                break
            time.sleep(0.2)
        _, self.open, self.failed = self.free_pieces()
        self.claims.end()
        shutil.rmtree(self.scratch, ignore_errors=True)
        self.say(f"end: {self.open} pieces left, {self.failed} failed {TRIES} times")
        return 3 if self.open else 4 if self.failed else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("package")
    parser.add_argument("list")
    parser.add_argument("--cores", type=int, default=len(os.sched_getaffinity(0)))
    parser.add_argument("--memory", type=float, required=True, help="megabytes for all pieces")
    parser.add_argument("--hours", type=float, help="until the worker has to end")
    parser.add_argument("--scratch", default=os.environ.get("TMPDIR", "/tmp"), help="local disk")
    parser.add_argument(
        "--wait", type=float, default=0.0, help="seconds to stay without work while others have some"
    )
    parser.add_argument(
        "--licences", type=int, default=0, help="pieces of the list with a licence at the same time, 0: no limit"
    )
    parser.add_argument(
        "--licence-wait", type=float, default=3600.0, help="seconds to go on trying when none is given"
    )
    parser.add_argument("--licence-pause", type=float, default=LICENCE_PAUSE, help=argparse.SUPPRESS)
    parser.add_argument("--kernels", choices=("avx512", "avx2"), help="instead of asking the processor")
    parser.add_argument("--stale", type=float, default=900.0, help=argparse.SUPPRESS)
    sys.exit(Worker(parser.parse_args()).run())


if __name__ == "__main__":
    main()
