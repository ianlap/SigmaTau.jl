#!/usr/bin/env python3
"""Local HTTP server for the SigmaTau web explorer (stdlib only; delegates analysis to `sigmatau`)."""

from __future__ import annotations

import argparse
import json
import os
import select
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
import webbrowser
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlparse

HERE = Path(__file__).resolve().parent
UI = HERE / "ui"
CLI_PROJECT = HERE.parent.parent / "cli"
MAX_BODY = 512 * 1024 * 1024 # max POST body [bytes]
TIMEOUT_S = 600              # max core run duration [s]
PLOTLY_URL = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"
COMMANDS = {
    "check", "analyze", "spectrum", "dynamic", "cross", "drift",
    "holdover", "steer", "timescale", "hat", "model", "phasenoise",
}
LOOPBACK = ("127.0.0.1", "::1", "localhost")
LIVE: dict[int, Live] = {}   # id -> Live (one active measurement at a time)
LIVE_IDS = iter(range(1, 1 << 62))


def cli_command() -> list[str] | None:
    """Resolve analysis core command: `$SIGMATAU_CLI` > `cli/build/bin/sigmatau` > `julia --project=cli`."""
    env = os.environ.get("SIGMATAU_CLI")
    if env:
        return [env]
    exe = "sigmatau.exe" if os.name == "nt" else "sigmatau"
    built = CLI_PROJECT / "build" / "bin" / exe
    if built.exists():
        return [str(built)]
    julia = shutil.which("julia")
    if julia:
        return [julia, f"--project={CLI_PROJECT}", "--startup-file=no", "-m", "SigmaTauCLI"]
    return None


def request_to_args(req: dict[str, Any], workdir: str | Path) -> list[str]:
    """Validate `{args, file}` JSON request, write uploaded file into `workdir`, and return CLI argv."""
    args = req.get("args")
    if not isinstance(args, list) or not args or not all(isinstance(a, str) for a in args):
        raise ValueError("args must be a non-empty list of strings")
    if args[0] not in COMMANDS:
        raise ValueError(f"unknown command {args[0]!r}")
    if any(a in ("--out", "-o") or a.startswith("--out=") for a in args):
        raise ValueError("--out is not allowed here")
    if any(a == "--with" or a.startswith("--with=") for a in args): # blocks reading arbitrary host files
        raise ValueError("--with is not allowed here")
    file_obj = req.get("file")
    if file_obj is None:
        count = args[2] if len(args) > 2 else ""
        if args[1:2] != ["--synth"] or not count.isdigit() or int(count) <= 0 or any(a.startswith("--synth") for a in args[3:]):
            raise ValueError("a request without a file must start with --synth N")
        return list(args)
    if not isinstance(file_obj, dict):
        raise ValueError("file must be {name, content} or null")
    name = Path(str(file_obj.get("name") or "record.txt")).name or "record.txt"
    if name == "..":
        raise ValueError("bad file name")
    path = Path(workdir) / name
    path.write_text(str(file_obj.get("content", "")), encoding="utf-8")
    return [args[0], str(path), *args[1:]]


def hung_up(sock: socket.socket) -> bool:
    """Return True once the client has closed its end of `sock`."""
    try:
        if not select.select([sock], [], [], 0)[0]:
            return False
        return sock.recv(1, socket.MSG_PEEK) == b""
    except BlockingIOError:
        return False
    except OSError:
        return True


def run_core(
    argv: list[str],
    env: dict[str, str],
    sock: socket.socket | None = None,
    timeout: float = TIMEOUT_S,
) -> tuple[int, bytes, bytes] | None:
    """Run core subprocess -> `(returncode, stdout, stderr)`, or `None` if `sock` closes first."""
    proc = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    done: dict[str, tuple[bytes, bytes]] = {}
    worker = threading.Thread(target=lambda: done.update(out=proc.communicate()), daemon=True)
    worker.start()
    deadline = time.monotonic() + timeout
    while worker.is_alive():
        worker.join(0.1)
        if sock is not None and worker.is_alive() and hung_up(sock):
            proc.kill()
            worker.join()
            return None
        if worker.is_alive() and time.monotonic() > deadline:
            proc.kill()
            worker.join()
            raise subprocess.TimeoutExpired(argv, timeout)
    out, err = done["out"]
    return proc.returncode, out, err


def core_error(stderr: bytes, code: int) -> str:
    """Extract primary `ERROR:` message (before stacktrace) or last stderr line from failed core."""
    lines = stderr.decode(errors="replace").strip().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("ERROR:"):
            msg = []
            for entry in lines[i:]:
                if entry.startswith("Stacktrace:") or (msg and entry.startswith("ERROR:")):
                    break
                msg.append(entry)
            return " ".join(msg).strip()[:600]
    return lines[-1] if lines else f"core exited with {code}"


class Live:
    """Background `sigmatau live` subprocess buffering JSON lines for indexed polling."""

    def __init__(self, cmd: list[str], args: Any) -> None:
        if not isinstance(args, list) or not args or args[0] != "live":
            raise ValueError("a live request starts with the live command")
        if not all(isinstance(a, str) for a in args) or any(a in ("--out", "-o") or a.startswith("--out=") for a in args):
            raise ValueError("args must be strings, without --out")
        self.lines: list[str] = []
        self.error: str | None = None
        self.lock = threading.Lock()
        self.proc = subprocess.Popen(cmd + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.reader = threading.Thread(target=self._read, daemon=True)
        self.reader.start()

    def _read(self) -> None:
        assert self.proc.stdout is not None and self.proc.stderr is not None
        with self.proc.stdout:
            for line in self.proc.stdout:
                with self.lock:
                    self.lines.append(line.decode(errors="replace").strip())
        with self.proc.stderr:
            stderr = self.proc.stderr.read()
        if self.proc.wait():
            self.error = core_error(stderr, self.proc.returncode)

    def poll(self, since: int) -> dict[str, Any]:
        running = self.reader.is_alive()
        with self.lock:
            lines = self.lines[since:]
        return {"lines": lines, "next": since + len(lines), "running": running, "error": self.error}

    def stop(self) -> None:
        if self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()


def stop_live() -> None:
    for live in LIVE.values():
        live.stop()
    LIVE.clear()


class Handler(SimpleHTTPRequestHandler):
    """Serves `app/web/ui/` static files and `/api/*` JSON endpoints."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, directory=str(UI), **kwargs)

    def log_message(self, fmt: str, *args: Any) -> None:
        if os.environ.get("SIGMATAU_WEB_LOG"):
            super().log_message(fmt, *args)

    def end_headers(self) -> None:
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def foreign(self) -> bool:
        """True for DNS-rebinding Host headers on loopback or non-JSON cross-site POSTs."""
        host = urlparse("//" + (self.headers.get("Host") or "")).hostname
        if self.server.server_address[0] in LOOPBACK and host not in LOOPBACK:
            return True
        content_type = self.headers.get("Content-Type", "").split(";")[0].strip().lower()
        return self.command == "POST" and content_type != "application/json"

    def send_json(self, status: int, payload: bytes | dict[str, Any]) -> None:
        body = payload if isinstance(payload, bytes) else json.dumps(payload).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:
        url = urlparse(self.path)
        if url.path.startswith("/api/") and self.foreign():
            return self.send_json(403, {"error": "only the explorer page on this computer may call the API"})
        if url.path == "/api/health":
            cmd = cli_command()
            return self.send_json(200, {"ok": cmd is not None, "core": cmd[0] if cmd else None})
        if url.path == "/api/live/poll":
            query = parse_qs(url.query)
            try:
                live = LIVE[int(query["id"][0])]
                since = int(query.get("since", ["0"])[0])
            except (KeyError, ValueError):
                return self.send_json(404, {"error": "no such live measurement"})
            return self.send_json(200, live.poll(since))
        return super().do_GET()

    def do_POST(self) -> None:
        if self.path not in ("/api/analyze", "/api/live/start", "/api/live/stop"):
            return self.send_json(404, {"error": "unknown endpoint"})
        if self.foreign():
            return self.send_json(403, {"error": "only the explorer page on this computer may call the API"})
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = 0
        if length <= 0 or length > MAX_BODY:
            return self.send_json(413, {"error": "request body missing or too large"})
        try:
            req = json.loads(self.rfile.read(length))
        except json.JSONDecodeError as exc:
            return self.send_json(400, {"error": f"bad JSON: {exc}"})
        if not isinstance(req, dict):
            return self.send_json(400, {"error": "the request must be a JSON object"})
        if self.path == "/api/live/stop":
            stop_live()
            return self.send_json(200, {"ok": True})
        cmd = cli_command()
        if cmd is None:
            return self.send_json(503, {"error": "no analysis core: build cli/ (see cli/README.md) or put julia on PATH"})
        if self.path == "/api/live/start":
            args = req.get("args")
            local = self.server.server_address[0] in LOOPBACK
            if not local and isinstance(args, list) and len(args) > 1 and args[1] != "sim" and not str(args[1]).startswith("tcp://"):
                return self.send_json(403, {"error": "device and file sources are only served on 127.0.0.1"})
            stop_live()
            try:
                live = Live(cmd, args)
            except (ValueError, TypeError) as exc:
                return self.send_json(400, {"error": str(exc)})
            live_id = next(LIVE_IDS)
            LIVE[live_id] = live
            return self.send_json(200, {"id": live_id})
        with tempfile.TemporaryDirectory(prefix="sigmatau-web-") as work:
            try:
                args = request_to_args(req, work)
            except (ValueError, TypeError) as exc:
                return self.send_json(400, {"error": str(exc)})
            try:
                env = dict(os.environ)
                env.setdefault("JULIA_NUM_THREADS", "auto") # compiled core defaults to 1 thread
                result = run_core(cmd + args, env, self.connection)
            except subprocess.TimeoutExpired:
                return self.send_json(504, {"error": "analysis timed out"})
        if result is None:
            return # client canceled and hung up
        code, stdout, stderr = result
        out = stdout.strip()
        if out.startswith(b"{"):
            return self.send_json(200 if code == 0 else 422, out)
        return self.send_json(500, {"error": core_error(stderr, code)})


def main() -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--port", type=int, default=9385)
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--open", action="store_true", help="open the page in the default browser")
    parser.add_argument("--fetch-plotly", action="store_true", help="download Plotly into ui/vendor and exit")
    opts = parser.parse_args()
    if opts.fetch_plotly:
        dest = UI / "vendor" / "plotly.min.js"
        dest.parent.mkdir(exist_ok=True)
        urllib.request.urlretrieve(PLOTLY_URL, dest)
        print(f"saved {dest} ({dest.stat().st_size // 1024} KiB)")
        return 0
    server = ThreadingHTTPServer((opts.host, opts.port), Handler)
    url = f"http://{opts.host}:{opts.port}/"
    core = cli_command()
    print(f"SigmaTau web explorer on {url}  (core: {' '.join(core) if core else 'none found'})", flush=True)
    if opts.open:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        stop_live()
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
