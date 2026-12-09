"""Verify, restore or losslessly repack the five original 500 GeV Cartesian fits and their native reports."""
import argparse
import ctypes
import errno
import hashlib
import json
import os
import shutil
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "sources.json"
ARCHIVE = HERE / "cartesian-sources.tar.xz"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def members():
    return json.loads(MANIFEST.read_bytes())["members"]


def pack(source_root, out):
    entries = members()
    require(not out.exists(), "Use a fresh archive output path")
    with tarfile.open(out, "x:xz", format=tarfile.USTAR_FORMAT, preset=6) as archive:
        for name, record in entries.items():
            path = source_root / record["source_path"]
            require(path.stat().st_size == record["raw_bytes"] and sha(path) == record["raw_sha256"],
                    "Original input differs from its published raw byte identity: " + name)
            header = tarfile.TarInfo(name)
            header.size = record["raw_bytes"]
            header.mode = 0o644
            with path.open("rb") as source:
                archive.addfile(header, source)
    return {"archive_bytes": out.stat().st_size, "archive_sha256": sha(out)}


def publish_directory(staging, destination):
    """Atomically make a complete directory visible without replacing another caller's path."""
    if os.name == "nt":
        staging.rename(destination)  # Windows rejects any existing destination.
        return
    # Linux offers an atomic, non-overwriting directory rename. On other POSIX
    # filesystems an atomic symlink to the complete sibling has the same no-overwrite guarantee.
    libc = ctypes.CDLL(None, use_errno=True)
    rename_noreplace = getattr(libc, "renameat2", None)
    if rename_noreplace is not None:
        status = rename_noreplace(-100, os.fsencode(staging), -100, os.fsencode(destination), 1)
        if status == 0:
            return
        error = ctypes.get_errno()
        if error not in (errno.ENOSYS, errno.EINVAL, errno.ENOTSUP):
            raise OSError(error, os.strerror(error), destination)
    destination.symlink_to(staging.name, target_is_directory=True)


def read_archive(restored=None, archive_path=ARCHIVE, metadata=None):
    entries = members()
    seal = json.loads(MANIFEST.read_bytes())["packed_archive"]
    staging = None
    if restored is not None:
        if os.path.lexists(restored):
            raise FileExistsError(errno.EEXIST, "Use a fresh restoration directory", restored)
        restored.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix="." + restored.name + ".staging-", dir=restored.parent))
    seen = set()
    with tarfile.open(archive_path, "r|xz") as archive:
        for entry in archive:
            name = entry.name
            require(entry.isfile() and name in entries and name not in seen and Path(name).name == name,
                    "Unexpected, duplicate or unsafe archive member: " + name)
            expected = entries[name]
            require(entry.size == expected["raw_bytes"], "Wrong input length: " + name)
            source = archive.extractfile(entry)
            if metadata is not None and expected["kind"] != "raw":
                data = source.read()
                metadata[name] = data
                digest = hashlib.sha256(data).hexdigest()
                if staging is not None:
                    with (staging / name).open("xb") as out:
                        out.write(data)
            elif staging is not None:
                path = staging / name
                with path.open("xb") as out:
                    shutil.copyfileobj(source, out)
                digest = sha(path)
            else:
                digest = hashlib.file_digest(source, "sha256").hexdigest()
            require(digest == expected["raw_sha256"], "Raw input digest does not match: " + name)
            seen.add(name)
    require(seen == set(entries), "Missing native input, graph report or DOT")
    size, digest = archive_path.stat().st_size, sha(archive_path)
    require(size == seal["bytes"] and digest == seal["sha256"], "Compressed archive seal differs")
    if staging is not None:
        publish_directory(staging, restored)
    return {"members": len(seen), "source_bytes": sum(r["raw_bytes"] for r in entries.values()),
            "raw_fit_bytes": sum(r["raw_bytes"] for r in entries.values() if r["kind"] == "raw"),
            "archive_bytes": size, "archive_sha256": digest}


def test_publication(work):
    """Exercise failure after the first valid member, a pre-existing destination, and complete publication."""
    import io

    work.mkdir(parents=True, exist_ok=False)
    dots = {}
    wanted = {"D0937.dot", "D0939.dot"}
    with tarfile.open(ARCHIVE, "r|xz") as archive:
        for member in archive:
            if member.name in wanted:
                dots[member.name] = archive.extractfile(member).read()
    damaged = work / "damaged-second-member.tar.xz"
    with tarfile.open(damaged, "x:xz") as archive:
        for name in ("D0937.dot", "D0939.dot"):
            data = dots[name]
            if name == "D0939.dot":
                data = bytes([data[0] ^ 1]) + data[1:]
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))
    destination = work / "failed-restoration"
    try:
        read_archive(destination, damaged)
    except ValueError as exc:
        require("Raw input digest does not match: D0939.dot" in str(exc), "Failure did not reach the damaged second member")
    else:
        raise ValueError("Corrupted archive was published")
    require(not os.path.lexists(destination), "A failed restoration published a partial destination")
    existing = work / "existing-empty-directory"
    existing.mkdir()
    staged = work / "concurrent-complete-directory"
    staged.mkdir()
    (staged / "sentinel").write_bytes(b"original staged data")
    try:
        publish_directory(staged, existing)
    except FileExistsError:
        pass
    else:
        raise ValueError("A competing publication replaced a pre-existing empty directory")
    require(not any(existing.iterdir()) and (staged / "sentinel").read_bytes() == b"original staged data",
            "Competing publication changed an existing directory or incidental data")
    complete = work / "complete-restoration"
    result = read_archive(complete)
    require({p.name for p in complete.iterdir()} == set(members()), "Published restoration is incomplete")
    try:
        read_archive(complete)
    except FileExistsError:
        pass
    else:
        raise ValueError("Repeated extraction replaced an existing destination")
    return {"damaged_second_member_rejected_with_destination_absent": True,
            "competing_existing_empty_directory_preserved": True, "repeated_extraction_rejected": True,
            "published_verified_members": result["members"], "archive_sha256": result["archive_sha256"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--extract", type=Path, help="Restore all source bytes to a fresh directory")
    group.add_argument("--repack", type=Path, metavar="CAMPAIGN_ROOT",
                       help="Reproduce the archive from original paths in sources.json")
    group.add_argument("--test-publication", type=Path, metavar="FRESH_DIRECTORY",
                       help="Check complete publication, second-member corruption and destination collisions")
    parser.add_argument("--output", type=Path, help="Fresh archive output for --repack")
    args = parser.parse_args()
    if args.repack is not None:
        if args.output is None:
            parser.error("--repack needs --output")
        report = pack(args.repack, args.output)
    else:
        if args.output is not None:
            parser.error("--output requires --repack")
        report = test_publication(args.test_publication) if args.test_publication is not None else read_archive(args.extract)
    print(json.dumps(report, indent=2))
