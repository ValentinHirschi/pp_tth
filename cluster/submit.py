#!/usr/bin/env python3
"""Fill in a job script and submit it; count the costs of the paid queue.

    submit.py --private FILE --way free|killable|paid|reserved PACKAGE LIST
              --cores N --memory-gb G --hours H [--jobs N] [--licences N] [--really]
    submit.py --private FILE --settle ID=CPU_HOURS     what a finished paid job was billed
    submit.py --private FILE --costs                   the sum so far

Without --really the script is written and shown and nothing is submitted. Accounts,
queues, nodes, the price and the limit stand in FILE only, which stays private (see
private.example.json). A paid job is billed for the larger of its cores and its memory
over `gb_per_core`, for the whole time that it asks for, until it is settled. It is
booked before it is submitted, and refused if the sum would go above `limit_chf`.
"""
import argparse
import datetime
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def private(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


class Book:
    """One line a booking; changes only with the lock folder next to it."""

    def __init__(self, settings):
        self.path = os.path.expanduser(settings["book"])
        self.settings = settings

    def __enter__(self):
        for _ in range(100):
            try:
                os.mkdir(self.path + ".lock")
                return self
            except FileExistsError:
                time.sleep(0.1)
        raise SystemExit(f"{self.path}.lock exists: another submission is running or was stopped; look")

    def __exit__(self, *_):
        os.rmdir(self.path + ".lock")

    def lines(self):
        if not os.path.exists(self.path):
            return []
        with open(self.path, encoding="utf-8") as f:
            return [json.loads(line) for line in f if line.strip()]

    def add(self, line):
        with open(self.path, "a", encoding="utf-8") as f:
            f.write(json.dumps(line) + "\n")
            f.flush()
            os.fsync(f.fileno())

    def jobs(self):
        """The last word on every booking."""
        out = {}
        for line in self.lines():
            out.setdefault(line["id"], {}).update(line)
        return out

    def total(self):
        since = self.settings["count_from"]
        datetime.date.fromisoformat(since)
        return sum(job["chf"] for job in self.jobs().values() if job["date"] >= since)


def price(settings, cores, memory_gb, hours):
    """In CHF; stops if a number is missing in the private file."""
    values = [settings.get(k) for k in ("price_core_hour_chf", "gb_per_core", "limit_chf")]
    if not all(isinstance(v, (int, float)) and v > 0 for v in values):
        raise SystemExit("price, gb_per_core or limit is missing in the private file: nothing paid is submitted")
    return max(cores, memory_gb / values[1]) * hours * values[0]


def fill(way, settings, options, booking):
    with open(os.path.join(HERE, "jobs", way + ".sbatch"), encoding="utf-8") as f:
        text = f.read()
    package = os.path.abspath(options.package)
    words = list(settings["ways"][way]["words"])
    array = way != "reserved" and options.jobs > 1
    if array:
        words.append(f"--array=1-{options.jobs}")
    drain = min(900, int(options.hours * 3600 / 10))
    values = {
        "NAME": f"pieces-{options.list}",
        "WORDS": "\n".join("#SBATCH " + word for word in words),
        "CORES": str(options.cores),
        "MEMORY_MB": str(int(options.memory_gb * 1024)),
        # The worker itself and the files that the system keeps in memory need some.
        "WORK_MB": str(int(options.memory_gb * 1024 * 0.95)),
        "HOURS": str(options.hours),
        "MINUTES": str(int(options.hours * 60)),
        "DRAIN_S": str(drain),
        "LOG": os.path.join(package, "lists", options.list, "jobs", "%A_%a.log" if array else "%j.log"),
        "PACKAGE": package,
        "LIST": options.list,
        "PRIVATE": os.path.abspath(options.private),
        "BOOKING": booking,
        "LICENCES": str(options.licences),
    }
    for key, value in values.items():
        text = text.replace(f"@{key}@", value)
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("package", nargs="?")
    parser.add_argument("list", nargs="?")
    parser.add_argument("--private", required=True)
    parser.add_argument("--way", choices=("free", "killable", "paid", "reserved"))
    parser.add_argument("--cores", type=int)
    parser.add_argument("--memory-gb", type=float)
    parser.add_argument("--hours", type=float)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--licences", type=int, default=0, help="pieces with a licence at a time in the list")
    parser.add_argument("--really", action="store_true")
    parser.add_argument("--settle")
    parser.add_argument("--costs", action="store_true")
    parser.add_argument("--booked", help=argparse.SUPPRESS)
    options = parser.parse_args()
    settings = private(options.private)
    book = Book(settings) if options.settle or options.costs or options.booked or options.way == "paid" else None
    if options.booked:
        job = book.jobs().get(options.booked)
        if not job or job["state"] != "submitted":
            raise SystemExit("this paid job is not in the book of costs: it does not start")
        return
    if options.costs:
        for name, job in book.jobs().items():
            print(name, job["date"], job["state"], f"{job['chf']:.2f} CHF")
        print(f"sum {book.total():.2f} CHF of {settings['limit_chf']} CHF")
        return
    if options.settle:
        name, hours = options.settle.split("=")
        with book:
            if name not in book.jobs():
                raise SystemExit(f"{name} is not in the book")
            chf = float(hours) * settings["price_core_hour_chf"]
            book.add({"id": name, "state": "settled", "chf": chf})
        return
    if None in (options.way, options.package, options.list, options.cores, options.memory_gb, options.hours):
        parser.error("way, package, list, cores, memory and hours are needed")
    longest = settings["ways"][options.way].get("max_hours")
    if longest and options.hours > longest:
        raise SystemExit(f"{options.way}: at most {longest} hours")
    is_paid = options.way == "paid" or bool(settings["ways"][options.way].get("paid"))
    if is_paid and options.way != "paid":
        raise SystemExit("this way is marked as paid in the private file: use --way paid")
    booking = f"{options.list}-{time.strftime('%Y%m%dT%H%M%S', time.gmtime())}-{os.getpid()}"
    text = fill(options.way, settings, options, booking)
    folder = os.path.join(os.path.abspath(options.package), "lists", options.list, "jobs")
    os.makedirs(folder, exist_ok=True)
    script = os.path.join(folder, f"{options.way}-{booking}.sbatch")
    with open(script, "w", encoding="utf-8") as f:
        f.write(text)
    if options.way != "paid":
        return submit(script, options.really)
    chf = price(settings, options.cores, options.memory_gb, options.hours) * options.jobs
    with book:
        before = book.total()
        print(f"so far {before:.2f} CHF, this one {chf:.2f} CHF, limit {settings['limit_chf']} CHF")
        if before + chf > settings["limit_chf"]:
            raise SystemExit("REFUSED: the sum would go above the limit; nothing submitted")
        if options.really:
            today = time.strftime("%Y-%m-%d", time.gmtime())
            book.add({"id": booking, "date": today, "state": "submitted", "chf": chf})
    number = submit(script, options.really)
    if options.really:
        with book:
            if number is None:
                book.add({"id": booking, "state": "not submitted", "chf": 0.0})
            else:
                book.add({"id": booking, "job": number})
        if number is None:
            sys.exit(1)


def submit(script, really):
    """The number of the job, or None."""
    print(script)
    if not really:
        print("nothing submitted (--really is missing)")
        return None
    done = subprocess.run(["sbatch", "--parsable", script], capture_output=True, text=True)
    print(done.stdout.strip() or done.stderr.strip())
    return done.stdout.strip() if done.returncode == 0 else None


if __name__ == "__main__":
    main()
