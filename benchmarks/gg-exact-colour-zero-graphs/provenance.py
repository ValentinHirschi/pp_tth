"""Write provenance.json: the sources, and the SHA-256 of every package file (except provenance.json itself).

    python3 -B provenance.py
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

SOURCES = {
    "repository": "pp_tth (public)",
    "route_records": {
        "file": "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
        "commit": "72122649694f18539e6bfa98b0ceae8dffd02b49",
        "gunzipped_sha256": "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994",
        "content": "all 5678 fixed-label two-loop graphs of g g -> t tbar H with five active light flavours, "
                   "generate_full_gg(model, 5, FullGrouping::Labelled); the 65 records used here are copied verbatim "
                   "into fixtures/routes.json.gz",
        "regenerated": "the file was regenerated with the unchanged generator (examples/two_loop_family_inventory.rs, "
                       "`two_loop_family_inventory gg 5 OUT.json full-labelled`, feynkit revision "
                       "cd79757a5285b44dbe29feed37040a731ace795e) and the output is byte-identical (same SHA-256); "
                       "the generator sources (src, examples/two_loop_family_inventory*, Cargo.toml, Cargo.lock) are "
                       "unchanged between 7212264 and the origin/main commit below"},
    "inventory_cells": {
        "files": "dashboard/remaining/gg-two_loop_born-0-items.jsonl (3313 graphs, n_l^0) and "
                 "dashboard/remaining/gg-two_loop_born-1-items.jsonl (443 graphs, n_l^1)",
        "commit": "440318c38fd63daf732620331b32eb8a0b27a344 (origin/main when the package was prepared for release)",
        "use": "inventory_family, cell_display_name and inventory_status_as_of_commit in selection.json are read from "
               "these files at the commit above (ids, names and families are the same at faabd72, where the package "
               "was built). The statuses are a snapshot of that commit only: they change as the campaign proceeds, "
               "and verify.py checks no status"},
    "cross_reference": {
        "package": "benchmarks/gg-light-massless72",
        "commit": "e53bf43de56272379ec5d097100784e9826ae771 (an ancestor of origin/main)",
        "use": "its routes fixture contains the six n_l^1 graphs of this package (cell names D0374, D0377, D0380, "
               "D0383, D0387, D0390) as its six non-planar zero-colour graphs"},
}


def main():
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name != "provenance.json"
                   and "__pycache__" not in p.parts and p.suffix != ".pyc")
    doc = {"schema": "gg-exact-colour-zero-graphs/provenance/1", "sources": SOURCES,
           "package_files_sha256": {str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in files}}
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("hashed %d files" % len(files))


if __name__ == "__main__":
    main()
