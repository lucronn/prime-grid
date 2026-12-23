"""Look for public evidence that can retire a duplicate Mersenne test."""
from datetime import datetime, timedelta, timezone
import gzip
import hashlib
from http.client import HTTPException
from html.parser import HTMLParser
import re
from urllib.request import Request, urlopen

from prmers_handoff import read_json, write_json


class ReportRows(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.row = self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row = []
        elif tag in ("td", "th") and self.row is not None:
            self.cell = []

    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self.row is not None and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag == "tr" and self.row is not None:
            self.rows.append(self.row)
            self.row = self.cell = None


def evidence(raw, p):
    report = ReportRows()
    report.feed(raw.decode("utf-8"))
    rows = report.rows
    summaries = [r[1] for r in rows if len(r) == 2 and r[0] == str(p)]
    if len(summaries) != 1:
        raise ValueError("missing or ambiguous single-exponent status")
    summary = summaries[0]
    if summary.startswith("Composite:") and ["Factor", "Digits", "Bits", "Date"] in rows:
        start = rows.index(["Factor", "Digits", "Bits", "Date"]) + 1
        for row in rows[start:]:
            if len(row) != 4 or not re.fullmatch(r"[0-9]+", row[0]):
                break
            if len(row[0]) > 4096:
                continue
            q = int(row[0])
            if 1 < q and q.bit_length() <= p and (q.bit_length() < p or q < (1 << p) - 1) and pow(2, p, q) == 1:
                return {"status": "verified_public_factor", "factor": str(q)}
    if summary.startswith("Composite: proven not-prime with Lucas-Lehmer test"):
        by_residue = {}
        for row in rows:
            if (len(row) == 6 and row[0] == "Verified" and row[2]
                    and re.fullmatch(r"[0-9A-Fa-f]{16}", row[3]) and int(row[3], 16)):
                residue = row[3].upper()
                runs = by_residue.setdefault(residue, {})
                runs.setdefault(row[2].casefold(), {"user": row[2], "date": row[1], "software": row[5]})
                if len(runs) >= 2:
                    return {"status": "published_ll_composite", "res64": residue, "verified_runs": list(runs.values())}
    return None


def lookup(stage, p):
    """Fetch at most once per day after success or once per hour on a network error."""
    stamp = datetime.now(timezone.utc)
    status_file = stage / "primenet-check.json"
    prior = read_json(status_file) or {}
    archive = stage / "primenet-composite.html.gz"
    if prior.get("exponent") == p:
        if prior.get("evidence") and archive.is_file():
            try:
                raw = gzip.decompress(archive.read_bytes())
                if hashlib.sha256(raw).hexdigest() == prior.get("document_sha256") and evidence(raw, p) == prior["evidence"]:
                    return prior
            except (OSError, EOFError, ValueError):
                pass
        if not prior.get("evidence") and stamp.isoformat() < prior.get("next_check_utc", ""):
            return None
    url = f"https://www.mersenne.org/M{p}"
    record = {"exponent": p, "url": url, "checked_utc": stamp.isoformat(timespec="seconds")}
    try:
        with urlopen(Request(url, headers={"User-Agent": "Mersenne research status check"}), timeout=15) as response:
            raw = response.read(2_000_001)
        if len(raw) > 2_000_000:
            raise ValueError("oversized public report")
        result = evidence(raw, p)
    except (OSError, ValueError, HTTPException) as error:
        record.update(error=str(error), next_check_utc=(stamp + timedelta(hours=1)).isoformat(timespec="seconds"))
    else:
        record.update(evidence=result, document_sha256=hashlib.sha256(raw).hexdigest(),
                      next_check_utc=(stamp + timedelta(days=1)).isoformat(timespec="seconds"))
        if result:
            temporary = archive.with_suffix(".pending")
            temporary.write_bytes(gzip.compress(raw))
            temporary.replace(archive)
    write_json(status_file, record)
    return record if record.get("evidence") else None
