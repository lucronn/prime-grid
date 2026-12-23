"""Replay Keller's GFN factor tables offline. Use --record for the first run.

Each pair has exactly one normalized entry with 100 to 200 million digits.
When a,b are odd the candidate is (a^L+b^L)/2, otherwise a^L+b^L.
For (8,1) it is (8^L+1)/(2^L+1) = 4^L-2^L+1, as in the tables.
"""
import gzip
import html
import json
import re
import sys
from decimal import Decimal, localcontext
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = "http://www.prothsearch.com/"
TABLES = {"OriginalGFNs.html": 62, "GFNfacs.html": 26}
PAIRS = {(a, b) for a in range(3, 13) for b in range(1, a) if gcd(a, b) == 1}
PAIRS -= {(4, 1), (9, 1), (9, 4)}  # square ratios duplicate a smaller base
SPECIAL = (8, 1)
BOUND = 1 << 46


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def digits(pair, m):
    a, b = pair
    if a == 10:  # 10^L < 10^L+b^L < 2*10^L.
        return (1 << m) + 1
    # (11/12)^8 < 1/2, so all omitted terms change the log by < 10^-100.
    with localcontext() as ctx:
        ctx.prec = 60
        d = Decimal(4 if pair == SPECIAL else a).log10() * (1 << m)
        if a % 2 == b % 2 == 1:
            d -= Decimal(2).log10()
        check(Decimal("1e-40") < d % 1 < 1 - Decimal("1e-40"), "ambiguous size")
        return int(d) + 1


def family():
    targets = {}
    for pair in sorted(PAIRS):
        check(digits(pair, 26) < 100_000_000 and digits(pair, 29) >= 200_000_000, pair)
        m, = [i for i in (27, 28) if 100_000_000 <= digits(pair, i) < 200_000_000]
        targets[pair] = m
    check(len(targets) == 41 and targets[12, 1] == 27, "unexpected candidates")
    return targets


def read_archive(targets):
    sources = {}
    hits = []
    moduli = set()
    for name in (*TABLES, "GFNsrch.txt", "GFN12.html"):
        raw = gzip.decompress((ROOT / (name + ".gz")).read_bytes())
        src = dict(url=BASE + name, sha256=sha256(raw).hexdigest())
        sources[name] = src
        page = raw.decode("latin1")
        if name == "GFNsrch.txt":
            text = " ".join(page.split())
            check("21-30 2500*10^12 31-100 725*10^12" in text, "search limits changed")
            continue
        if name == "GFN12.html":
            text = " ".join(html.unescape(re.sub("<[^>]+>", " ", page)).split())
            check("Character unknown m = 24, 25, 27, 28," in text, "F27(12) status changed")
            continue
        table, = re.findall(r"<pre\b[^>]*>(.*?)</pre>", page, re.I | re.S)
        lines = html.unescape(re.sub("<[^>]+>", "", table)).splitlines()
        seen = set()
        count = 0
        for line, row in enumerate(lines, 1):
            fields = row.split()
            # At small m the tables have continuation lines for long k.
            if len(fields) < 3 or not all(v.isdigit() for v in fields[:3]):
                continue
            a, b, m = map(int, fields[:3])
            if a > 12:
                continue
            pair = (a, b)
            check(pair in targets, row)
            seen.add(pair)
            if len(fields) >= 5 and fields[3].isdigit() and fields[4].isdigit():
                k, n = map(int, fields[3:5])
                if 28 <= n <= 256:
                    check(k > 0 and n > m and k % 2 and k.bit_length() <= 128, row)
                    moduli.add((k << n) + 1)
            if m not in (27, 28):
                continue
            k, n = map(int, fields[3:5])
            check(k > 0 and k % 2 and m < n < 100, row)
            q = (k << n) + 1
            check(q.bit_length() < digits(pair, m), "not a proper divisor")
            L = 1 << m
            check((pow(a, L, q) + pow(b, L, q)) % q == 0, row)
            if pair == SPECIAL:
                check((pow(4, L, q) - pow(2, L, q) + 1) % q == 0, "canceled factor")
            count += 1
            if targets[pair] == m:
                hits.append(dict(a=a, b=b, m=m, k=k, n=n, q=str(q), table=name, line=line))
        check(seen == PAIRS and count == TABLES[name], "incomplete table " + name)
        src["checked_at_m27_or_m28"] = count
    return hits, sources, moduli


def trial_primes():
    # Every odd prime divisor q has ord_q(a/b) = 2L. This also holds
    # for the (8,1) quotient since it divides the corresponding numerator.
    # Thus q = 2^28*t + 1. All such q exceed the integer square root bound.
    limit = isqrt(BOUND - 1)
    small = bytearray([1]) * (limit + 1)
    for s in range(2, isqrt(limit) + 1):
        if small[s]:
            small[s*s::s] = bytes(len(range(s*s, limit + 1, s)))
    count = BOUND >> 28
    keep = bytearray([1]) * count
    keep[0] = 0
    for s in range(3, limit + 1, 2):
        if small[s]:
            first = -pow(2, -28, s) % s
            if first < count:
                keep[first::s] = bytes(len(range(first, count, s)))
    for t, ok in enumerate(keep):
        if ok:
            yield (t << 28) + 1


def match_powers(targets, moduli):
    """Share five exponentiations across all 41 normalized forms for each q."""
    groups = {m: [p for p in targets if targets[p] == m] for m in (27, 28)}
    found = set()
    count = 0
    for q in moduli:
        count += 1
        x = [0, 1] + [0]*11
        for b in (2, 3, 5, 7, 11):
            x[b] = pow(b, 1 << 27, q)
        for b, d in ((4, 2), (6, 2), (8, 2), (9, 3), (10, 2), (12, 2)):
            x[b] = x[d]*x[b//d] % q
        for a, b in groups[27]:
            if x[a] + x[b] == q:
                found.add((a, b, q))
        if (q-1) % (1 << 29):
            continue
        for a, b in groups[28]:
            if (a, b) == SPECIAL:
                r = x[2]**2 % q
                divides = (r*r - r + 1) % q == 0
            else:
                divides = (x[a]**2 + x[b]**2) % q == 0
            if divides:
                found.add((a, b, q))
    return found, dict(moduli=count, powers=5*count, matches=len(found))


def root_test():
    """For B=12, L=2^27, or the smaller control bases, N=B^L+1 is Proth.
    Write B=2^v d, d odd, d<2^v. N is 1 mod 4 and 2 mod 5, so for N
    prime, 5 is a nonsquare. Then h=5^((N-1)/(2L)) has h^L=-1.
    The L distinct roots are precisely +/-B^j, j odd, 0<j<L. Conversely
    a match implies h^L=-1, forcing 2^(vL) | q-1 for every prime q|N.
    Such q exceed sqrt(N). Comparing a low word alone is only a filter.
    """
    positives = []
    count = 0
    for m in range(2, 9):
        L = 1 << m
        for B in range(4, 257, 4):
            two = B & -B
            if B % 5 == 0 or B >= two*two:
                continue
            N = B**L + 1
            h = pow(5, (N-1)//(2*L), N)
            # The even one of h and N-h must have 2-adic valuation v*j.
            value = h if h % 2 == 0 else N-h
            j, rem = divmod((value & -value).bit_length()-1, two.bit_length()-1)
            match = not rem and j % 2 == 1 and j < L and B**j == value
            check(match == (pow(5, (N-1)//2, N) == N-1), "root control")
            if m == 2:
                check(match == all(N % d for d in range(3, isqrt(N)+1, 2)), "trial control")
            count += 1
            if match:
                positives.append(dict(B=B, m=m, j=j, sign=1 if h == value else -1))
    check({p["sign"] for p in positives} == {-1, 1}, "missing sign")
    # For the target, N is 1 modulo 2^64 and every j >= 32 gives 0 modulo 2^64.
    words = {0, 1}
    for j in range(1, 32, 2):
        words.update((12**j % (1 << 64), (1-12**j) % (1 << 64)))
    check(len(words) == 34, "unexpected word count")
    return dict(B=12, m=27, witness=5, h_exponent="3^(2^27) * 2^(2^28 - 28)",
                terminal_squares_replaced=27, necessary_low_words=[f"{x:016X}" for x in sorted(words)],
                controls=count, positive_controls=positives)


def audit():
    targets = family()
    hits, sources, moduli = read_archive(targets)
    unique = {(h["a"], h["b"], int(h["q"])) for h in hits}
    excluded = {(a, b) for a, b, q in unique}
    check(len(hits) == len(unique) == 46 and len(excluded) == 31, "unexpected archive coverage")
    check((12, 1) not in excluded, "target has a factor")
    low, independent = match_powers(targets, trial_primes())
    expected = {item for item in unique if item[2] < BOUND}
    check(low == expected, sorted(low ^ expected))
    # Independently test every target at prime-form entries from other
    # indices too, including moduli listed for just one base pair.
    cross, replay = match_powers(targets, moduli)
    check(len(moduli) == 3076 and cross == unique, sorted(cross ^ unique))
    candidates = [dict(a=a, b=b, m=m, digits=digits((a,b), m),
                       normalization="divide by two" if a*b % 2 else "whole")
                  for (a, b), m in targets.items() if (a,b) not in excluded]
    return dict(sources=sources, candidates=len(targets), excluded=len(excluded), hits=hits,
                surviving=candidates, independent=dict(exclusive_bound=BOUND, **independent),
                cross_table=dict(min_n=28, max_n=256, **replay), proth=root_test())


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "usage: audit.py [--record]")
    report = audit()
    target = ROOT / "audit.json"
    if sys.argv[1:]:
        with target.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    check(json.loads(target.read_bytes()) == report, "saved results differ")
    print(report["excluded"], "exclusions;", len(report["surviving"]), "survivors")
    print(report["independent"])
    print(report["proth"]["controls"], "root controls", len(report["proth"]["positive_controls"]), "positive")
