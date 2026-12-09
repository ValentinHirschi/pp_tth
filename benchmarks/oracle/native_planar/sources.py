"""Extract pinned native inputs and the three row diagnostics from the two public arXiv archives."""

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "two_loop"))
from extract_references import ARCHIVES, archive

ROWS = (98, 108, 110)
VARIABLES = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")


def provide(root, path, content):
    dest = root / path
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.read_bytes() != content:
        raise ValueError(f"Existing file differs from the pinned source: {dest}")
    if not dest.exists():
        dest.write_bytes(content)


def uncomment(content):
    return re.sub(r"\(\*.*?\*\)", "", content, flags=re.S).strip()


def dense_rows(content):
    s = uncomment(content)
    if not (s.startswith("{{") and s.endswith("}}")):
        raise ValueError("Invalid ancillary dense matrix")
    rows = [row.split(",") for row in re.split(r"\}\s*,\s*\{", s[2:-2])]
    if len(rows) != 111 or any(len(r) != 111 for r in rows):
        raise ValueError("Invalid T1 matrix dimension")
    return {i: {j: x.strip() for j, x in enumerate(rows[i - 1], 1) if x.strip() != "0"} for i in ROWS}


def log_terms(form, letters):
    """Compress repeated Log arguments without changing their expression or branch."""
    terms = []
    while (pos := form.find("Log[")) >= 0:
        terms.append(form[:pos])
        depth = 1
        j = pos + 4
        while j < len(form) and depth:
            depth += (form[j] == "[") - (form[j] == "]")
            j += 1
        if depth:
            raise ValueError("Unclosed logarithm")
        arg = " ".join(form[pos + 4 : j - 1].split())
        if arg not in letters:
            letters[arg] = "L" + str(len(letters) + 1)
        terms.append(letters[arg])
        form = form[j:]
    return " ".join(("".join(terms) + form).split())


def canonical_rows(content):
    sparse = "".join(uncomment(content).split())
    arrays = re.findall(
        r"SparseArray\[Automatic,\{111,111\},0,\{1,\{\{([^}]*)\},\{(.*?)\}\},\{([^}]*)\}\}\]",
        sparse,
    )
    if len(arrays) != 152 or len(arrays) != sparse.count("SparseArray["):
        raise ValueError("Incomplete canonical one-form matrices")
    out = {i: [] for i in ROWS}
    for k, (offsets, columns, values) in enumerate(arrays, 1):
        ptr = [int(s) for s in offsets.split(",")]
        col = [int(s) for s in re.findall(r"\{(\d+)\}", columns)]
        vals = values.split(",") if values else []
        if len(ptr) != 112 or ptr[-1] != len(col) or len(col) != len(vals):
            raise ValueError(f"Malformed sparse array {k}")
        for i in ROWS:
            for j in range(ptr[i - 1], ptr[i]):
                out[i].append([k, col[j], vals[j]])
    return out


def row_control(anc):
    t1 = anc / "T1"
    basis = uncomment((t1 / "basis.m").read_text())
    defs = re.findall(r"Topology\[.*?\]\](?=\s*[,}])", basis, re.S)
    if len(defs) != 111:
        raise ValueError("Invalid T1 basis")
    letters = {}
    one = dense_rows((t1 / "deq" / "d_1.m").read_text())
    differential = {i: {j: log_terms(s, letters) for j, s in cols.items()} for i, cols in one.items()}
    extra = {}
    for v in VARIABLES:
        for order in (0, 1):
            name = f"d{v}_{order}.m"
            rows = dense_rows((t1 / "deq" / name).read_text())
            if any(rows.values()):
                raise ValueError(f"Nonzero term outside the log form in {name}")
            extra[name] = hashlib.sha256((t1 / "deq" / name).read_bytes()).hexdigest()
    return {
        "basis": {i: " ".join(defs[i - 1].split()) for i in ROWS},
        "canonical_M_alpha_one_form_column_coefficient": canonical_rows((t1 / "M_alpha.m").read_text()),
        "auxiliary_log_matrix_rows": differential,
        "auxiliary_log_arguments": {v: k for k, v in letters.items()},
        "auxiliary_remainder_zero_rows_source_sha256": extra,
        "source_sha256": {f: hashlib.sha256((t1 / f).read_bytes()).hexdigest() for f in ["basis.m", "M_alpha.m", "deq/d_1.m"]},
    }


def extract(directory, destination, download):
    need = {"anc/roots.m", "anc/oneForms.m", "anc/points.m"}
    for fam in ("T1", "T2", "ZT2"):
        need.update(f"anc/{fam}/{p}" for p in ("M_alpha.m", "basis.m", "boundaries.m", "benchmarks/s1.m", "benchmarks/s4.m"))
    need.add("anc/T1/deq/d_1.m")
    need.update(f"anc/T1/deq/d{v}_{o}.m" for v in VARIABLES for o in (0, 1))
    with archive(directory, "2312.08131v2", download) as tar:
        for name in sorted(need):
            provide(destination, name, tar.extractfile(name).read())
    with archive(directory, "2611.12661v1", download) as tar:
        name = "ancillary/numeric/ZT2.m"
        provide(destination, name, tar.extractfile(name).read())
    return {"archives": {v: ARCHIVES[v] for v in ("2312.08131v2", "2611.12661v1")}, "native_input_files": len(need) + 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="retrieve missing hash-checked arXiv source archives")
    parser.add_argument("--verify-equations", action="store_true", help="re-extract the diagnostic and check against the released JSON")
    parser.add_argument("--write-equations", type=Path, help="write the extracted diagnostic to this gzip file")
    args = parser.parse_args()
    summary = extract(args.archives, args.output, args.download)
    if args.verify_equations or args.write_equations:
        evidence = row_control(args.output / "anc")
        plain = json.dumps(evidence, indent=1).encode() + b"\n"
        if args.write_equations:
            args.write_equations.write_bytes(gzip.compress(plain, compresslevel=9, mtime=0))
        if args.verify_equations and gzip.decompress((HERE / "weight-five-equations.json.gz").read_bytes()) != plain:
            raise ValueError("Extracted differential or basis does not match the release")
        summary["equations_uncompressed_sha256"] = hashlib.sha256(plain).hexdigest()
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
