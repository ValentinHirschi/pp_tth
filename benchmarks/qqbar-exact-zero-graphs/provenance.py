"""Write provenance.json: SHA-256 of every package file (except provenance.json itself) and the sources.

    python3 -B provenance.py
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

SOURCES = {
    "repository": "pp_tth",
    "origin_main": "476cbe70fd4dad537707445d69b3e6acc0a1cd08",
    "origin_main_note": "the origin/main this package is released on (its parent commit); the producer prepared it at "
                        "ee0e42e and the independent review ran at 62cc74d",
    "generator_revision_of_census": "a78e039f9d47078e2385561045c01869cffabf8a",
    "generator_unchanged": "git diff a78e039 ee0e42e, ee0e42e 62cc74d and 62cc74d 476cbe7 -- src examples Cargo.toml "
                           "Cargo.lock are all empty, so the census call is the same at the release base; "
                           "generator/inventory-full-qqbar.patch applies cleanly there",
    "symbolica_licence": "the generator binary links Symbolica; regenerating the route records needs a Symbolica "
                         "licence. Nothing else in this package does (verify.py is Python; numpy optional)",
    "regeneration": "done by the independent review (review/independent-review.json, failed_or_unmet[0]): the existing "
                    "release build of the example, from a source tree identical in code to origin/main 62cc74d with "
                    "the patch (src, Cargo.toml, Cargo.lock identical; the patched inventory.rs and the example differ "
                    "in comment lines only), run once: '728 generated', the same trace counts, extract_routes.py "
                    "'compared 32 routes: identical', all 728 records identical in order to the census. Not a fresh "
                    "cargo build",
    "hepkit_feynkit_revision": "cd79757a5285b44dbe29feed37040a731ace795e (Cargo.toml)",
    "generator_call": "generate_full_qqbar(tt_h_model(), 1) = generate_qcd(Channel::Qqbar, 2, model, &[1], "
                      "GenerationOptions::default()) (generator/inventory-full-qqbar.patch), run as "
                      "`qqbar_full_inventory 1 OUT.json` (generator/qqbar_full_inventory.rs)",
    "census_output": {"routes": 728, "sha256": "736d5905e9259a6612b83196b8df1cdb42de4fe84766707fab911009b8becab6",
                      "public_pin": "the same SHA-256 and trace counts are quoted by the public file "
                                    "benchmarks/qqbar-heavy-bubble-chains/fixtures/routes-single-heavy.json.gz "
                                    "(commit 0f5fafb), which ships 156 other routes of the same census verbatim",
                      "status": "the census file itself is not public; the 34 route records used here (24 graphs, "
                                "8 producer controls, the reviewer's controls D387 and D378) are shipped verbatim in "
                                "fixtures/routes.json.gz (written by generator/extract_routes.py --write; the 32 "
                                "earlier records are unchanged)"},
    "patch_note": "generator/inventory-full-qqbar.patch and generator/qqbar_full_inventory.rs are the census patch "
                  "and example with their header comments reworded; the code lines are unchanged",
    "related_public_records": {
        "gluon channel scaleless ids": "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz "
                                       "(commit 7212264), key singular_sectors",
        "gluon channel family inventory": "benchmarks/two-loop-gg-full-family-inventory.json (commit 5babdb1)"},
}


def main():
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name != "provenance.json"
                   and "__pycache__" not in p.parts and p.suffix != ".pyc")
    doc = {"schema": "qqbar-exact-zero-graphs/provenance/1", "sources": SOURCES,
           "package_files_sha256": {str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in files}}
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("hashed %d files" % len(files))


if __name__ == "__main__":
    main()
