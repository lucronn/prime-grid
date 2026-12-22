#!/opt/homebrew/bin/python3
"""Open the Prime Grid dashboard with a loopback-only Astra endpoint."""

import json
import os
from pathlib import Path
import re
import select
import signal
import socket
import subprocess
import tempfile
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlsplit

VIEWER = Path(__file__).resolve().with_name("Explore Prime Grid.html")
ARCHIVE = VIEWER.parent / "Astra Scans"
SCAN_NAME = re.compile(r"scan-\d{4}-\d{2}-\d{2}T\d{2}-\d{2}-\d{2}\.\d{3}Z-[0-9a-f]{8}")
MAX_RECORD = 1024 * 1024
CLI = Path.home() / ".local/bin/codex-astra"
PAGES_PORT = 49367
MAX_NUMBER = 536838145
TIMEOUT = 180
BUSY = threading.Lock()
STOPPING = threading.Event()

SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["pick", "reason", "shapes"],
    "properties": {
        "pick": {"type": "integer"},
        "reason": {"type": "string"},
        "shapes": {
            "type": "array",
            "items": {
                "type": "array",
                "items": {"type": "array", "items": {"type": "integer"}},
            },
        },
    },
}
TASK = """Analyze the supplied Prime Grid numbers. Use only the data in this message.
Do not run tools, read files, browse, change anything or delegate.
Each row is {stride} cells wide. In sample triples [x,y,signed_prime], x increases
rightward, y increases downward. A negative sign denotes the lower half. On
that half moving (dx,dy) adds dx + {stride}*dy to the prime magnitude. On the
positive half the change is reversed. Never mix halves. The sample is a patch
around the pin or center, not the whole scan. A pin of 0 means no constraint.

Choose a repeatable rule from hits, indexed from zero. Each hit shows one copy
of a rule found in at least three disjoint prime sets with the same spacing.
Each hit is [family,dx,dy,primes]. Lines have constant prime difference. Twins list pairs
at each step. Squares traverse the four corners, with dx and dy the side lengths.
Set pick to that index and reason to one short sentence (under 160 characters)
explaining how the spacing locates the largest member from the smaller primes.
If hits is empty use -1 and "". The browser measures predictions separately.
Do not claim that the rule guarantees primality or is statistically significant.

Also search the sample for recurring non-collinear configurations, such as
translated V shapes, staggered pairs, or bent chains. Return up to five in
shapes, each a list of 3 to 8 distinct integer [dx,dy] offsets from [0,0],
including [0,0]. Each coordinate must be between -60 and 60. Trace each shape
in a visually clear order. Seek at least three copies with exactly the same
spacing and no shared prime numbers, beyond plain squares or twin ladders.
When pinned, one translation should contain the signed pin. Mirrored versions
of the same prime set count only once. The viewer checks every proposed shape.
Return just the requested JSON.
"""


def integer(value, low, high):
    return type(value) is int and low <= value <= high


def valid_scan(data):
    if not isinstance(data, dict) or set(data) - {"stride"} != {"size", "pin", "sample", "hits"}:
        return False
    if not integer(data.get("stride", 32767), 180, 1_000_000):
        return False
    size, sample, hits = data["size"], data["sample"], data["hits"]
    if not isinstance(size, list) or len(size) != 2:
        return False
    cols, rows = size
    if not integer(cols, 1, 180) or not integer(rows, 1, 120):
        return False
    if not integer(data["pin"], -MAX_NUMBER, MAX_NUMBER):
        return False
    if not isinstance(sample, list) or not 3 <= len(sample) <= 180:
        return False
    for point in sample:
        if not isinstance(point, list) or len(point) != 3:
            return False
        x, y, n = point
        if not integer(x, 0, cols - 1) or not integer(y, 0, rows - 1):
            return False
        if not integer(n, -MAX_NUMBER, MAX_NUMBER) or abs(n) < 2:
            return False
    if not isinstance(hits, list) or len(hits) > 12:
        return False
    for hit in hits:
        if not isinstance(hit, list) or len(hit) != 4:
            return False
        kind, dx, dy, values = hit
        if kind not in ("line", "twins", "square"):
            return False
        if not integer(dx, -180, 180) or not integer(dy, 0, 120):
            return False
        if not isinstance(values, list) or not 3 <= len(values) <= 240:
            return False
        if not all(integer(n, 2, MAX_NUMBER) for n in values):
            return False
    return True


def checked_result(result, count):
    if not isinstance(result, dict):
        raise ValueError
    pick, reason, shapes = result.get("pick"), result.get("reason"), result.get("shapes")
    if not integer(pick, 0 if count else -1, count - 1):
        raise ValueError
    if not isinstance(reason, str) or not isinstance(shapes, list):
        raise ValueError
    return {"pick": pick, "reason": " ".join(reason.split())[:320], "shapes": shapes[:5]}


def analyze(scan, connection):
    with tempfile.TemporaryDirectory(prefix="prime-grid-") as directory:
        schema = Path(directory, "result.schema.json")
        output = Path(directory, "result.json")
        schema.write_text(json.dumps(SCHEMA), encoding="utf-8")
        command = [
            str(CLI), "exec", "--ephemeral", "--skip-git-repo-check",
            "--sandbox", "read-only", "-m", "gpt-6.3-astra",
            "-c", 'model_reasoning_effort="max"', "-c", 'web_search="disabled"',
            "-c", "mcp_servers.node_repl.enabled=false",
            "--disable", "multi_agent", "--disable", "multi_agent_v2",
            "--disable", "shell_tool", "--disable", "unified_exec",
            "--disable", "apps", "--disable", "hooks",
            "--output-schema", str(schema), "--output-last-message", str(output), "-",
        ]
        task = TASK.format(stride=scan.get("stride", 32767))
        prompt = (task + json.dumps(scan, separators=(",", ":"))).encode()
        deadline = time.monotonic() + TIMEOUT
        with subprocess.Popen(
            command, cwd=directory, stdin=subprocess.PIPE,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True,
        ) as process:
            try:
                while True:
                    try:
                        process.communicate(prompt, timeout=0.4)
                        break
                    except subprocess.TimeoutExpired:
                        prompt = None
                    if STOPPING.is_set() or select.select([connection], [], [], 0)[0]:
                        if STOPPING.is_set() or not connection.recv(1, socket.MSG_PEEK):
                            raise ConnectionAbortedError
                    if time.monotonic() >= deadline:
                        raise TimeoutError
            finally:
                if process.poll() is None:
                    try:
                        os.killpg(process.pid, signal.SIGTERM)
                        process.wait(timeout=2)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
            if process.returncode:
                raise RuntimeError
        if not output.is_file() or output.stat().st_size > 16384:
            raise ValueError
        return checked_result(json.loads(output.read_bytes()), len(scan["hits"]))


def scan_summary(record):
    """Keep the history list small even when a scan has many copies."""
    if not isinstance(record, dict) or record.get("version") != 1:
        raise ValueError
    if not SCAN_NAME.fullmatch(record["id"]) or not integer(record["stride"], 180, 1_000_000):
        raise ValueError
    if record["direction"] not in ("both", "up", "down") or not isinstance(record["finished"], str):
        raise ValueError
    if not integer(record["cols"], 1, 180) or not integer(record["rows"], 1, 120):
        raise ValueError
    if not integer(record["pin"], -MAX_NUMBER, MAX_NUMBER):
        raise ValueError
    findings = record["findings"]
    if not isinstance(findings, list) or len(findings) > 11:
        raise ValueError
    for finding in findings:
        if not isinstance(finding["label"], str) or not isinstance(finding["copies"], list):
            raise ValueError
        if finding["kind"] not in ("line", "twins", "square", "motif") or len(finding["copies"]) < 3:
            raise ValueError
        for copy in finding["copies"]:
            if not isinstance(copy, list) or not 3 <= len(copy) <= 240:
                raise ValueError
            if not all(integer(n, -MAX_NUMBER, MAX_NUMBER) and abs(n) >= 2 for n in copy):
                raise ValueError
    return {
        "id": record["id"], "finished": record["finished"], "stride": record["stride"],
        "count": len(findings), "label": findings[0]["label"] if findings else "",
        "copies": len(findings[0]["copies"]) if findings else 0,
        "first": min(map(abs, findings[0]["copies"][0])) if findings else None,
    }


def save_scan(record):
    summary = scan_summary(record)
    ARCHIVE.mkdir(mode=0o700, exist_ok=True)
    destination = ARCHIVE / (summary["id"] + ".json")
    with tempfile.NamedTemporaryFile(dir=ARCHIVE, delete=False) as temp:
        try:
            temp.write(json.dumps(record, ensure_ascii=False, allow_nan=False).encode("utf-8"))
            temp.flush()
            os.fsync(temp.fileno())
            os.replace(temp.name, destination)
        finally:
            Path(temp.name).unlink(missing_ok=True)
    return summary


def load_scan(path):
    if not SCAN_NAME.fullmatch(path.stem) or path.is_symlink() or path.stat().st_size > MAX_RECORD:
        raise ValueError
    record = json.loads(path.read_bytes())
    if record["id"] != path.stem:
        raise ValueError
    return record


class Dashboard(BaseHTTPRequestHandler):
    timeout = 10

    def log_message(self, *args):
        pass

    def send_body(self, code, body, content_type):
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.end_headers()
        try:
            self.wfile.write(body)
        except ConnectionError:
            pass

    def reply(self, code, result):
        body = json.dumps(result, allow_nan=False).encode()
        self.send_body(code, body, "application/json")

    def history(self, path):
        if self.headers.get("Sec-Fetch-Site") not in (None, "same-origin"):
            return self.send_error(403)
        if path != "/scans":
            name = path[len("/scans/"):]
            if not SCAN_NAME.fullmatch(name):
                return self.send_error(404)
            try:
                record = load_scan(ARCHIVE / (name + ".json"))
                scan_summary(record)
                return self.reply(200, record)
            except (OSError, TypeError, KeyError, ValueError, RecursionError):
                return self.reply(404, {"error": "Could not read the saved scan."})
        records = []
        skipped = 0
        try:
            paths = sorted(ARCHIVE.glob("scan-*.json"), reverse=True)
        except OSError:
            return self.reply(503, {"error": "Could not open the Astra Scans folder."})
        for file in paths:
            try:
                records.append(scan_summary(load_scan(file)))
            except (OSError, TypeError, KeyError, ValueError, RecursionError):
                skipped += 1
        return self.reply(200, {"records": records, "skipped": skipped})

    def do_GET(self):
        if self.headers.get("Host") != self.server.host:
            return self.send_error(404)
        path = urlsplit(self.path).path
        if path == "/scans" or path.startswith("/scans/"):
            return self.history(path)
        if re.fullmatch(r"/digits/(?:index\.html|viewer\.js|style\.css|tiles/(?:1|2|4|8|16)-\d-(?:\d|10)\.js)", path):
            asset = VIEWER.parent / path[1:]
            types = {".html": "text/html", ".js": "text/javascript", ".css": "text/css"}
            try:
                body = asset.read_bytes()
            except OSError:
                return self.send_error(404)
            return self.send_body(200, body, types[asset.suffix] + "; charset=utf-8")
        if path != "/":
            return self.send_error(404)
        try:
            viewer = VIEWER.read_bytes()
        except OSError:
            return self.send_error(503, "Cannot read Explore Prime Grid.html")
        viewer = viewer.replace(
            b'name="prime-grid-astra" content="offline"', b'name="prime-grid-astra" content="local"', 1
        )
        self.send_body(200, viewer, "text/html; charset=utf-8")

    def do_POST(self):
        if (self.path not in ("/patterns", "/scans") or self.headers.get("Host") != self.server.host
                or self.headers.get("Origin") != "http://" + self.server.host):
            return self.send_error(403)
        try:
            size = int(self.headers.get("Content-Length", "0"))
            limit = MAX_RECORD if self.path == "/scans" else 24576
            if not 0 < size <= limit or self.headers.get_content_type() != "application/json":
                raise ValueError
            data = json.loads(self.rfile.read(size))
            if self.path == "/scans":
                return self.reply(200, save_scan(data))
            if not valid_scan(data):
                raise ValueError
        except (ValueError, TypeError, KeyError, RecursionError, TimeoutError):
            return self.reply(400, {"error": "Invalid scan. Scan this view again."})
        except OSError:
            return self.reply(503, {"error": "Could not save this scan on your Mac."})
        if not BUSY.acquire(blocking=False):
            return self.reply(429, {"error": "Astra is processing another scan. Try again shortly."})
        try:
            self.reply(200, analyze(data, self.connection))
        except ConnectionError:
            return
        except TimeoutError:
            self.reply(504, {"error": "Astra timed out after three minutes. Try again."})
        except (ValueError, RecursionError):
            self.reply(502, {"error": "Astra returned an incomplete result. Try again."})
        except (OSError, RuntimeError):
            self.reply(503, {"error": "Astra could not start or finish. Check codex-astra sign-in and connectivity."})
        finally:
            BUSY.release()


def make_server(port=0):
    server = ThreadingHTTPServer(("127.0.0.1", port), Dashboard)
    server.daemon_threads = False
    server.host = "127.0.0.1:" + str(server.server_port)
    return server


if __name__ == "__main__":
    port = int(os.environ.get("PRIME_GRID_PORT", "0"))
    try:
        dashboard = make_server(port or PAGES_PORT)
    except OSError:
        if port:
            raise
        # The on-demand helper may already own the Pages address.
        dashboard = make_server()
    with dashboard as server:
        url = "http://" + server.host + "/"
        print("Prime Grid with Astra 6.3 Max\n" + url)
        print("Keep this window open while using Astra. Press Control-C to stop.")
        if not port:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            STOPPING.set()
