"""Search the prior public benchmark and text-data corpus for the 55 bridge identities."""
import argparse
import gzip
import hashlib
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from map_graphs import read

EXTENSIONS = {'.json', '.jsonl', '.gz', '.md', '.tsv', '.csv', '.txt'}
PATTERN = re.compile(rb'(?<![0-9a-f])[a-f0-9]{32}(?![0-9a-f])')


def scan(root):
    reference = read(HERE / 'results.json')
    ids = {uid.encode() for orbit in reference['flavour_orbits'].values() for uid in orbit.values()}
    files = total = 0
    corpus = hashlib.sha256()
    hits = {}
    for path in sorted(root.rglob('*')):
        rel = path.relative_to(root)
        if not path.is_file() or path.suffix not in EXTENSIONS or path.name.endswith('.tar.gz'):
            continue
        if rel.parts[:2] == ('benchmarks', 'qqbar-bridge-top-current') or '.git' in rel.parts:
            continue
        data = path.read_bytes()
        if path.suffix == '.gz':
            data = gzip.decompress(data)
        corpus.update(f'{rel}\t{hashlib.sha256(data).hexdigest()}\n'.encode())
        total += len(data)
        files += 1
        found = {match.group() for match in PATTERN.finditer(data)} & ids
        if found:
            hits[str(rel)] = sorted(x.decode() for x in found)
    return {'files': files, 'uncompressed_bytes': total, 'path_and_uncompressed_sha256': corpus.hexdigest(), 'matches': hits}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='root of an extracted prior git archive')
    args = parser.parse_args()
    result = scan(args.archive.resolve())
    print(result)
    if result['matches']:
        raise SystemExit(1)
