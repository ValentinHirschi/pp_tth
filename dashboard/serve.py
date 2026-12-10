"""Serve the dashboard's public files on loopback behind its HTTPS proxy."""

import argparse
import hashlib
import hmac
import json
import os
import re
import stat
import sys
import threading
import time
from http import HTTPStatus
from http.cookies import CookieError, SimpleCookie
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit


FILES = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/index.html": ("index.html", "text/html; charset=utf-8"),
    "/dashboard.css": ("dashboard.css", "text/css; charset=utf-8"),
    "/dashboard.js": ("dashboard.js", "text/javascript; charset=utf-8"),
    "/data.json": ("data.json", "application/json; charset=utf-8"),
    "/drawings.json": ("drawings.json", "application/json; charset=utf-8"),
    "/fonts/inter.woff2": ("fonts/inter.woff2", "font/woff2"),
    "/fonts/ibm-plex-mono.woff2": ("fonts/ibm-plex-mono.woff2", "font/woff2"),
}
COOKIE = "__Host-pp-tth-session"


def read_token(path):
    with path.open("rb") as stream:
        info = os.fstat(stream.fileno())
        if not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o077:
            raise ValueError("The token file must be private to the service account")
        token = stream.read(130).strip()
    if not re.fullmatch(rb"[a-zA-Z0-9_-]{43,128}", token):
        raise ValueError("Use a URL-safe random token of at least 32 bytes")
    return token


class DashboardHandler(BaseHTTPRequestHandler):
    # A request target can contain the entry token. Never write it to access logs.
    def log_message(self, format, *args):
        pass

    def do_GET(self):
        self.serve_file()

    def do_HEAD(self):
        self.serve_file()

    def reply(self, status, body=b"", content_type="text/plain; charset=utf-8", **headers):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "private, no-store")
        self.send_header("Vary", "Cookie")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Robots-Tag", "noindex, nofollow")
        for name, value in headers.items():
            self.send_header(name, value)
        self.end_headers()
        if body and self.command != "HEAD":
            self.wfile.write(body)

    def has_session(self):
        cookie = SimpleCookie()
        try:
            cookie.load(self.headers.get("Cookie", ""))
        except CookieError:
            return False
        session = cookie.get(COOKIE)
        return session is not None and hmac.compare_digest(session.value.encode(), self.server.session)

    def serve_file(self):
        try:
            url = urlsplit(self.path)
            tokens = parse_qs(url.query, keep_blank_values=True, max_num_fields=32).get("token")
        except ValueError:
            self.reply(HTTPStatus.BAD_REQUEST)
            return
        candidate = None
        if url.path.startswith("/access/"):
            candidate = url.path.removeprefix("/access/").removesuffix("/") if tokens is None else ""
        elif tokens is not None:
            candidate = tokens[0] if url.path == "/" and len(tokens) == 1 else ""
        if candidate is not None:
            if hmac.compare_digest(candidate.encode(), self.server.token):
                cookie = f"{COOKIE}={self.server.session.decode()}; Path=/; Secure; HttpOnly; SameSite=Lax"
                self.reply(HTTPStatus.SEE_OTHER, Location="/", **{"Set-Cookie": cookie})
            else:
                self.reply(HTTPStatus.FORBIDDEN)
            return
        if not self.has_session():
            self.reply(HTTPStatus.FORBIDDEN)
            return
        if url.path == "/campaigns.json":
            data = self.server.campaign_snapshot()
            if data is None:
                self.reply(HTTPStatus.SERVICE_UNAVAILABLE)
            else:
                self.reply(HTTPStatus.OK, data, "application/json; charset=utf-8")
            return
        resource = FILES.get(url.path)
        if resource is None:
            self.reply(HTTPStatus.NOT_FOUND)
            return
        name, content_type = resource
        path = self.server.root / name
        try:
            if path.resolve(strict=True) != path or not path.is_file():
                raise FileNotFoundError
            data = path.read_bytes()
        except (OSError, RuntimeError):
            self.reply(HTTPStatus.NOT_FOUND)
            return
        self.reply(HTTPStatus.OK, data, content_type)


class DashboardServer(ThreadingHTTPServer):
    def __init__(self, port, root, token):
        super().__init__(("127.0.0.1", port), DashboardHandler)
        self.root = root.resolve(strict=True)
        self.token = token
        self.session = hmac.new(token, b"pp_tth dashboard session v1", hashlib.sha256).hexdigest().encode()
        self.campaign_lock = threading.Lock()
        self.next_campaign_update = 0.0
        self.cached_campaigns = None

    def campaign_snapshot(self):
        with self.campaign_lock:
            if time.monotonic() >= self.next_campaign_update:
                try:
                    from observe_campaigns import observe

                    self.cached_campaigns = json.dumps(observe(), allow_nan=False).encode()
                except Exception as error:
                    # The page falls back to its pinned snapshot when the observer is unavailable.
                    print(f"Campaign observation unavailable ({type(error).__name__})", file=sys.stderr)
                    self.cached_campaigns = None
                self.next_campaign_update = time.monotonic() + 300
            return self.cached_campaigns


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).parent)
    parser.add_argument("--port", type=int, default=18463)
    parser.add_argument("--token-file", type=Path, required=True)
    options = parser.parse_args()
    with DashboardServer(options.port, options.root, read_token(options.token_file)) as server:
        server.serve_forever()


if __name__ == "__main__":
    main()
