"""Make a package and its work lists (see common.py for the folder).

Used from a script that knows the files:

    package = Package("/where/it/goes", root="/where/the/paths/begin", refuse=["pattern"])
    package.program("carry", avx512="carry-512", avx2="carry-2", arguments=["run", "{settings}", "{record}"],
                    licence=True)
    package.piece("list", id=.., kind="transport", program="carry", settings={..}, ..)
    package.close()
"""
import fnmatch
import json
import os
import shutil

import common

KINDS = ("transport", "chart", "whole call", "own flow", "second way")
WORDS = ("id", "kind", "system", "placement", "start", "event", "eps", "digits", "program", "cpu_s", "mb")


class Package:
    def __init__(self, folder, root, refuse=()):
        self.folder, self.root, self.refuse = os.path.abspath(folder), os.path.abspath(root), refuse
        self.digests = {}
        self.lists = {}
        for name in ("bin", "lib", "in", "lists"):
            os.makedirs(os.path.join(self.folder, name), exist_ok=True)
        sums = os.path.join(self.folder, "SHA256SUMS")
        if os.path.exists(sums):
            with open(sums, encoding="utf-8") as f:
                self.digests = {line[66:].rstrip("\n"): line[:64] for line in f}
        programs = os.path.join(self.folder, "programs.json")
        self.programs = common.load(programs) if os.path.exists(programs) else {}

    def _copy(self, source, path):
        """Copy a file unless the same one is there. A name has one content for ever."""
        digest = common.sha256(source)
        if self.digests.get(path, digest) != digest:
            raise SystemExit(f"{path}: the package has another file of this name")
        target = os.path.join(self.folder, path)
        if not os.path.exists(target) or common.sha256(target) != digest:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            common.copy(source, target + ".part")
            if common.sha256(target + ".part") != digest:
                raise SystemExit(f"{path}: the copy differs")
            os.replace(target + ".part", target)
            shutil.copymode(source, target)
        self.digests[path] = digest

    def _code(self):
        """Worker, collector and job scripts go into the package; new versions replace old ones."""
        here = os.path.dirname(os.path.abspath(__file__))
        for folder in ("", "jobs"):
            for name in sorted(os.listdir(os.path.join(here, folder))):
                if name.endswith((".py", ".sbatch", ".json", ".md")):
                    path = os.path.join("code", folder, name)
                    source = os.path.join(here, folder, name)
                    if self.digests.get(path) != common.sha256(source):
                        self.digests.pop(path, None)
                        self._copy(source, path)

    def library(self, source):
        self._copy(source, "lib/" + os.path.basename(source))

    def program(self, name, arguments, licence=False, builds=None, **more):
        """`builds`: {"avx512": file, "avx2": file} or {"any": file}."""
        entry = dict(arguments=arguments, licence=licence, **more)
        for kind, source in builds.items():
            path = f"bin/{name}" + ("" if kind == "any" else "-" + kind)
            self._copy(source, path)
            entry[kind] = path
        self.programs[name] = entry

    def file(self, path):
        """Take a file that settings name by a path below the root. Returns the path in the package."""
        path = os.path.relpath(os.path.join(self.root, path), self.root)
        if path.startswith(".."):
            raise SystemExit(f"{path} is not below the root")
        if any(fnmatch.fnmatch(path, pattern) for pattern in self.refuse):
            raise SystemExit("a file whose name is on the list of refused names")
        if "in/" + path not in self.digests:
            self._copy(os.path.join(self.root, path), "in/" + path)
        return "in/" + path

    def piece(self, name, settings, files, **words):
        """One line of the list `name`. `files`: all paths that the program reads."""
        missing = [w for w in WORDS if w not in words]
        if missing or words["kind"] not in KINDS:
            raise SystemExit(f"{words.get('id')}: missing {missing} or unknown kind")
        folder = os.path.join(self.folder, "lists", name)
        os.makedirs(os.path.join(folder, "settings"), exist_ok=True)
        target = os.path.join(folder, "settings", words["id"] + ".json")
        text = json.dumps(settings, indent=0)
        if os.path.exists(target):
            with open(target, encoding="utf-8") as f:
                if f.read() != text:
                    raise SystemExit(f"{words['id']}: the list has other settings under this name")
        else:
            common.write(target, text)
        reads = [self.file(path) for path in dict.fromkeys(files)]
        line = dict(words, reads=reads, settings_sha256=common.sha256(target))
        self.lists.setdefault(name, {})[words["id"]] = line

    def close(self):
        """Write the lists, the programs and the digests, each by a rename."""
        self._code()
        for name, lines in self.lists.items():
            path = os.path.join(self.folder, "lists", name, "list.jsonl")
            old = common.pieces(os.path.dirname(path)) if os.path.exists(path) else {}
            old.update(lines)
            text = "".join(json.dumps(line) + "\n" for line in old.values())
            common.write(path + ".part", text)
            os.replace(path + ".part", path)
        for name, text in (
            ("programs.json", json.dumps(self.programs, indent=1)),
            ("SHA256SUMS", "".join(f"{d}  {p}\n" for p, d in sorted(self.digests.items()))),
        ):
            path = os.path.join(self.folder, name)
            common.write(path + ".part", text)
            os.replace(path + ".part", path)
