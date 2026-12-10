"""Verify the release from a clean `git archive` of a commit (no Git metadata, no campaign tree, no network).

Extract the archive into an empty directory of your choice and run this script from that copy with the interpreter to
be tested; it runs the replay and the tests of the extracted tree as child processes of the same interpreter, checks
that the extracted tree is byte-for-byte unchanged afterwards (no bytecode, no temporary or output files inside it) and
prints (or writes, with --output, to a path OUTSIDE the extracted tree) a JSON receipt.  The children get TMPDIR, TEMP
and TMP pointing at a new empty directory outside the tree (--tmp-guard, created here) that must still be empty when they
finish; it is then removed.  The imports of release.py and test_release.py are also checked statically.

    rev=HEAD; work=<an empty directory>
    git archive "$rev" | tar -x -C "$work"
    python3 -B -I "$work/reduction/sector247_common_native148/verify_archive.py" --revision "$(git rev-parse "$rev")" \
        --tmp-guard <a path outside "$work" that does not exist yet>
"""
import argparse
import ast
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def snapshot(root):
    out = {}
    for d, dirs, files in os.walk(root):
        for name in dirs + files:
            p = Path(d) / name
            rel = str(p.relative_to(root))
            out[rel] = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() and not p.is_symlink() else "dir"
    return out


BANNED_IMPORTS = {"tempfile", "socket", "urllib", "http", "requests", "subprocess", "ctypes", "multiprocessing", "ssl",
                  "ftplib", "smtplib", "asyncio", "shutil"}


def static_imports(path):
    """Top-level module names imported anywhere in a file (parsed, not executed)."""
    names = set()
    for node in ast.walk(ast.parse(path.read_text(), str(path))):
        if isinstance(node, ast.Import):
            names |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            names.add(node.module.split(".")[0])
    return names


def run(args, tmp):
    env = {k: v for k, v in os.environ.items() if k in ("PATH", "LANG", "LC_ALL", "HOME", "TZ")}
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["TMPDIR"] = env["TEMP"] = env["TMP"] = str(tmp)
    t = time.perf_counter()
    p = subprocess.run([sys.executable, "-B", "-I", *args], cwd=ROOT, env=env, capture_output=True, text=True)
    return p, round(time.perf_counter() - t, 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--revision", required=True, help="the commit the archive was made from (the archive has no .git)")
    ap.add_argument("--output", type=Path, help="write the receipt here (must be outside the extracted tree)")
    ap.add_argument("--tmp-guard", type=Path, required=True,
                    help="a path outside the tree that does not exist yet: created empty, given to the children as "
                         "TMPDIR/TEMP/TMP, required to be empty afterwards, then removed")
    a = ap.parse_args()
    checks = {"no_git_metadata": not (ROOT / ".git").exists(), "no_campaign_tree": not (ROOT / "checks").exists()}
    assert all(checks.values()), f"not a clean archive: {checks}"
    if a.output:
        assert ROOT not in a.output.resolve().parents, "the receipt must be written outside the extracted tree"
    tmp = a.tmp_guard.resolve()
    assert ROOT != tmp and ROOT not in tmp.parents, "the temporary-directory guard must be outside the extracted tree"
    imports = {n: sorted(static_imports(HERE / n) & BANNED_IMPORTS) for n in ("release.py", "test_release.py")}
    checks["static_imports_clean"] = not any(imports.values())
    assert checks["static_imports_clean"], f"banned imports: {imports}"
    tmp.mkdir()                                   # fails if it exists: it must be new
    try:
        import mpmath
        mpv = mpmath.__version__
    except ImportError:
        mpv = None
    before = snapshot(ROOT)
    t0 = time.perf_counter()
    rp, rt = run([str(HERE / "release.py"), "--timings"], tmp)
    tp, tt = run([str(HERE / "test_release.py")], tmp)
    after = snapshot(ROOT)
    left = sorted(os.listdir(tmp))
    if not left:
        tmp.rmdir()
    changed = sorted(set(before) ^ set(after)) + sorted(k for k in before if k in after and before[k] != after[k])
    replay = json.loads(rp.stdout.strip().splitlines()[-1]) if rp.returncode == 0 else rp.stderr[-500:]
    tests = json.loads(tp.stdout.strip().splitlines()[-1]) if tp.stdout.strip() else tp.stderr[-500:]
    receipt = {
        "schema": "ttH-common247-native148-clean-replay-v1",
        "revision": a.revision,
        "archive_checks": checks | {"tree_unchanged_after_replay_and_tests": not changed, "files_in_archive": len(before),
                                     "tmpdir_guard_empty_after": not left, "tmpdir_guard_entries": left[:10]},
        "python": platform.python_version(), "implementation": platform.python_implementation(), "mpmath": mpv,
        "replay": {"exit": rp.returncode, "wall_seconds": rt, "result": replay,
                   "stage_seconds": json.loads(rp.stderr.strip().splitlines()[-1]) if rp.returncode == 0 else None},
        "tests": {"exit": tp.returncode, "wall_seconds": tt, "result": tests},
        "total_wall_seconds": round(time.perf_counter() - t0, 2),
        "statement": ("run from a clean git archive with repository inputs only (no private path, no network, no native "
                      "binary: the replay and tests are pure Python and import no network, subprocess or native-binding "
                      "module, checked statically); they write nothing and create no temporary directory (TMPDIR, TEMP and "
                      "TMP pointed at a new empty directory outside the tree that was still empty afterwards); the "
                      "extracted tree was snapshotted before and after"),
    }
    text = json.dumps(receipt, indent=1, sort_keys=True) + "\n"
    if a.output:
        a.output.write_text(text)
    print(text)
    ok = rp.returncode == 0 and tp.returncode == 0 and not changed and not left
    if left:
        print(f"temporary files left in {tmp}: {left[:10]}", file=sys.stderr)
    if changed:
        print(f"tree changed: {changed[:10]}", file=sys.stderr)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
