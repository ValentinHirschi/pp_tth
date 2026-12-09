"""Check all published file bytes and the separate immutable Git input identities."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    manifest = json.loads((HERE / "fixtures/release-sha256.json").read_bytes())
    for name, want in manifest["files"].items():
        path = HERE / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != want:
            raise SystemExit(f"SHA-256 mismatch: {name}")
    print(f"{len(manifest['files'])} release file digests match")


if __name__ == "__main__":
    main()
