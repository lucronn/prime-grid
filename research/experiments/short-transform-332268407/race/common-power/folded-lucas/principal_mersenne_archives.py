"""Replay five PrimeNet factor tables omitted from the original exponent mask."""

import csv
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
import re
from runpy import run_path

from flint import fmpz

from principal_mersenne_sieve import FIRST, STOP, previous
from principal_mersenne_words import trace_check


COFACTOR = Path(__file__).resolve().parents[2] / "cofactor"
CROSSCHECK = COFACTOR / "reuse/factor-crosscheck"
P1 = COFACTOR / "p1-records/factors.csv.gz"
P1_SHA = "8bc3677cdf9a31edc9b53c1b507664be3f63e193bdc01070ead2951d5ef0516e"
TABLES = ("recent", "digits25", "long", "tf76")
EARLIER = (1, 3, 4, 5, 7, 8)


def tables():
    """Reuse the archive's URL, SHA-256, date, width and divisibility checks."""
    audit = run_path(str(CROSSCHECK / "audit.py"))
    reports = audit["load_sources"]()
    for name in TABLES:
        rows = audit["parse_factors"](reports[name+".html.gz"], name)
        yield name, set(rows)

    # The unrestricted window in p1-records/audit.json has the same endpoints
    # as tf76, whose original query only retained 23- and 24-digit factors.
    raw = decompress(P1.read_bytes())
    assert sha256(raw).hexdigest() == P1_SHA
    block, = re.findall(r"<pre [^>]+>(.*?)</pre>", raw.decode(), re.S)
    pairs = {(int(row["Exponent"]), int(row["Factor"]))
             for row in csv.DictReader(block.strip().splitlines())}
    assert len(pairs) == 666
    assert all(340120457 <= p <= 340135417 and (q-1) % (2*p) == 0
               and q > 1 and pow(2, p, q) == 1 for p, q in pairs)
    yield "p1", pairs


def archive_hits():
    """Return one verified witness per exponent before the sparse-word overlay."""
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    prior = set(previous())
    pairs = set().union(*(rows for _, rows in tables()))
    assert len(pairs) == 1982
    selected = {}
    for p, q in sorted(pairs):
        if FIRST <= p <= STOP and p not in prior:
            selected.setdefault(p, q)
    # If 2bp+1 divides M_p here, it must be prime since every prime divisor
    # is at least 2p+1 and (2p+1)^2 exceeds all earlier trial moduli.
    hits = {p: q for p, q in selected.items()
            if all(pow(2, p, 2*b*p+1) != 1 for b in EARLIER)}
    for p, q in hits.items():
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and q.bit_length() < p
        assert trace_check(p, q)
    assert len(hits) == 530 and sum(hits) == 187_620_209_606
    encoded = "".join(f"{p} {q}\n" for p, q in hits.items()).encode("ascii")
    assert sha256(encoded).hexdigest() == "aa9f0c1aa754bfdb920bd39282295e0f02dd4dfec241915fbe6e54ceb2026b93"
    return hits


def check():
    """Recompute membership with all small b and the later daily snapshot."""
    from orbit_product import archive

    hits = archive_hits()
    groups = dict(tables())
    assert groups["p1"] == {(p, q) for p, q in archive() if FIRST <= p <= STOP}
    later = json.loads((CROSSCHECK / "afternoon.json").read_bytes())
    daily = decompress((CROSSCHECK / "afternoon.html.gz").read_bytes())
    assert sha256(daily).hexdigest() == later["sources"]["recent.html.gz"]["sha256"]
    groups["afternoon"] = {(int(p), int(q)) for p, q in
                           re.findall(rb"(?m)^(\d+),(\d+),\d{4}-", daily)}
    assert len(groups["afternoon"]) == 629 and groups["recent"] <= groups["afternoon"]
    prior = set(previous())
    expected = set()
    for name, pairs in groups.items():
        visible = {p for p, q in pairs if FIRST <= p <= STOP and p not in prior
                   and all(pow(fmpz(2), p, 2*b*p+1) != 1 for b in range(1, 9))}
        print(name, "pairs, eligible, new", len(pairs), len(visible), len(visible-expected))
        expected.update(visible)
    assert expected == hits.keys()
    digest = sha256(b"".join(p.to_bytes(4, "little") for p in hits)).hexdigest()
    assert digest == "ec92da72a1e5a872c831b3eb9cc6fceb32e94766fc850f6c0af0e425a2921872"
    print("exponents, sum, SHA-256", len(hits), sum(hits), digest)


if __name__ == "__main__":
    check()
