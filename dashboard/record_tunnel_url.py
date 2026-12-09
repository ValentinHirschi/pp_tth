"""Record the current authenticated Quick Tunnel URL for the dashboard owner."""

import argparse
import json
import os
import re
import tempfile
import time
import urllib.error
import urllib.request
from pathlib import Path

from serve import read_token


def connected_hostname(port):
    origin = f"http://127.0.0.1:{port}"
    client = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        try:
            with client.open(f"{origin}/ready", timeout=2):
                pass
            with client.open(f"{origin}/quicktunnel", timeout=2) as response:
                name = json.load(response).get("hostname", "")
            if re.fullmatch(r"[a-z0-9-]{1,63}\.trycloudflare\.com", name):
                return name
        except (OSError, ValueError, urllib.error.URLError):
            pass
        time.sleep(0.5)
    raise SystemExit("Cloudflare did not report a connected Quick Tunnel")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics-port", type=int, required=True)
    parser.add_argument("--token-file", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    options = parser.parse_args()

    info = options.output.parent.stat()
    if info.st_uid != os.getuid() or info.st_mode & 0o077:
        raise SystemExit("The URL directory must be private to the service account")
    token = read_token(options.token_file).decode("ascii")
    hostname = connected_hostname(options.metrics_port)
    with tempfile.NamedTemporaryFile(mode="w", dir=options.output.parent, delete=False) as output:
        output.write(f"https://{hostname}/?token={token}\n")
    os.replace(output.name, options.output)


if __name__ == "__main__":
    main()
