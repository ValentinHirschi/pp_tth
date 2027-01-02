"""What worker, collector and packer share. Python 3.9 or later, standard library only.

A package is one folder:

    bin/ lib/ programs.json   programs, their loader and libraries
    in/                       all files the programs read, under the paths the settings name
    SHA256SUMS                digests of the files above
    lists/NAME/list.jsonl     the work list, one piece a line
    lists/NAME/settings/      settings of each piece
    lists/NAME/claims/        who works on what (see `Claims`)
    lists/NAME/workers/       sign of life of each worker
    lists/NAME/done/ID/       finished pieces: result, log and ok.json with the digest
"""
import hashlib
import json
import os
import shutil
import time


def copy(source, target):
    """Plain reading and writing. `shutil.copyfile` asks some file systems for a shared copy,
    which can wait half a second for every file."""
    with open(source, "rb") as a, open(target, "wb") as b:
        shutil.copyfileobj(a, b, 1 << 20)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def write(path, text):
    """Write a file and bring it to the disk."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())


# What differs from run to run.
TIMES = ("cpu_s", "wall_s", "cost", "seconds", "load_seconds")


def without_times(value):
    if isinstance(value, dict):
        return {k: without_times(v) for k, v in value.items() if k not in TIMES}
    if isinstance(value, list):
        return [without_times(v) for v in value]
    return value


def values_digest(result):
    """Digest of a result without the times."""
    text = json.dumps(without_times(result), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def pieces(folder):
    """The pieces of a list; stops if a line is damaged or a name is used twice."""
    out = {}
    with open(os.path.join(folder, "list.jsonl"), encoding="utf-8") as f:
        for number, line in enumerate(f, 1):
            if not line.strip():
                continue
            piece = json.loads(line)
            name = piece["id"]
            if name in out or "/" in name or name.startswith(".") or "~" in name:
                raise SystemExit(f"list.jsonl line {number}: name {name!r} twice or not allowed")
            out[name] = piece
    return out


def finished(folder, known=None):
    """Names of the finished pieces whose ok.json fits the size of the result.

    The worker moves a folder to this place by one rename, after the files were
    written, brought to the disk and read back. So a folder is complete or absent.
    The digests are checked by the collector. What is in `known` is not read again.
    """
    out = {} if known is None else known
    done = os.path.join(folder, "done")
    for name in names(done):
        if name in out:
            continue
        try:
            ok = load(os.path.join(done, name, "ok.json"))
            if os.path.getsize(os.path.join(done, name, ok["result"])) == ok["bytes"]:
                out[name] = ok
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return out


def names(folder):
    try:
        return [name for name in os.listdir(folder) if not name.startswith(".")]
    except FileNotFoundError:
        return []


class Claims:
    """Who works on what, without locks: safe on a network disk.

    The claim on a piece is the folder `claims/ID~G` with G = 0, 1, 2, ..; making a
    folder is atomic, so one worker only gets each number. A claim with the mark
    `free` (given back) or `failed`, or whose worker is dead, is followed by G + 1.
    A worker is dead if it wrote that it ended, if its job was started again, or if
    its counter did not change for `stale` seconds on the clock of the reader; no
    clocks of two machines are compared.

    Results do not rest on the claims: if two workers ever do the same piece, the
    first rename counts and both have the same content.
    """

    def __init__(self, folder, me, job, stale=900.0, clock=time.monotonic):
        self.claims = os.path.join(folder, "claims")
        self.workers = os.path.join(folder, "workers")
        self.me, self.job, self.stale, self.clock = me, job, stale, clock
        self.count = 0
        self.seen = {}
        self.owners = {}
        os.makedirs(self.claims, exist_ok=True)
        os.makedirs(self.workers, exist_ok=True)
        # Earlier starts of the same job are dead: a job runs once at a time.
        if job:
            for name in names(self.workers):
                if name.endswith(".json"):
                    other = name[: -len(".json")]
                    try:
                        same = load(os.path.join(self.workers, name)).get("job") == job
                    except (OSError, ValueError):
                        same = False
                    if same and other != me:
                        self.end(other)
        write(os.path.join(self.workers, me + ".json"), json.dumps({"job": job}))
        self.beat()

    def beat(self):
        self.count += 1
        with open(os.path.join(self.workers, self.me + ".beat"), "w", encoding="utf-8") as f:
            f.write(str(self.count))

    def end(self, worker=None):
        with open(os.path.join(self.workers, (worker or self.me) + ".end"), "w", encoding="utf-8"):
            pass

    def _alive(self, worker):
        """Whether its counter moved within the time `stale` of this clock."""
        if os.path.exists(os.path.join(self.workers, worker + ".end")):
            return False
        try:
            with open(os.path.join(self.workers, worker + ".beat"), encoding="utf-8") as f:
                count = f.read()
        except OSError:
            count = None
        return self._moved(worker, count)

    def _moved(self, key, value):
        now = self.clock()
        before = self.seen.get(key)
        if before is None or before[0] != value:
            self.seen[key] = (value, now)
            return True
        return now - before[1] < self.stale

    def state(self, skip=()):
        """For every claimed piece: (number of the last claim, 'busy' or 'free', failures)."""
        last, failures = {}, {}
        for entry in names(self.claims):
            name, _, number = entry.rpartition("~")
            if name and name not in skip and number.isdigit():
                last[name] = max(last.get(name, -1), int(number))
                if os.path.exists(os.path.join(self.claims, entry, "failed")):
                    failures[name] = failures.get(name, 0) + 1
        out, alive = {}, {}
        for name, number in last.items():
            claim = os.path.join(self.claims, f"{name}~{number}")
            marks = names(claim)
            if "free" in marks or "failed" in marks:
                out[name] = (number, "free", failures.get(name, 0))
                continue
            owner = self.owners.get((name, number))
            if owner is None:
                try:
                    with open(os.path.join(claim, "owner"), encoding="utf-8") as f:
                        owner = f.read().strip()
                except OSError:
                    owner = ""
                if owner:
                    self.owners[name, number] = owner
            if owner:
                if owner not in alive:
                    alive[owner] = owner == self.me or self._alive(owner)
                busy = alive[owner]
            else:
                # Made a moment ago, or its worker died before it wrote its name.
                busy = self._moved(f"{name}~{number}", "no owner")
            out[name] = (number, "busy" if busy else "free", failures.get(name, 0))
        return out

    def take(self, name, number):
        """Take the claim with this number. False if another worker was faster."""
        claim = os.path.join(self.claims, f"{name}~{number}")
        try:
            os.mkdir(claim)
        except FileExistsError:
            return False
        write(os.path.join(claim, "owner"), self.me)
        self.owners[name, number] = self.me
        return True

    def give_back(self, name, number, failure=None):
        mark = "free" if failure is None else "failed"
        write(os.path.join(self.claims, f"{name}~{number}", mark), json.dumps(failure))
