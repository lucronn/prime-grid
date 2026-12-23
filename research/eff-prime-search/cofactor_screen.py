"""Screen large Mersenne cofactors using previously published whole-number PRP residues."""
import argparse
import csv
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import re
import subprocess
import time
from urllib.request import urlopen


PRIMENET = "https://www.mersenne.org"
RANGE = "exp_lo=332192807&exp_hi=1999999973&txt=2"
REPORT = f"{PRIMENET}/report_prp/?{RANGE}&ver=-1&rel=-1&unv=-1&bad=-1&fac=1"
LL_REPORT = REPORT.replace("report_prp", "report_ll")
EXISTING = f"{PRIMENET}/report_prpcf/?{RANGE}"
WORD = 1 << 64


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def signature(p, divisors, kind, low, h):
    """Given S=3^e mod M, low=S mod 2^64 and h=floor(S/C), predict the
    whole-M residue assuming C=M/f prime. All arithmetic here is small.
    """
    f = prod(divisors)
    require(kind in (1, 4) and p >= 5 and p % 2 and f > 1, "unsupported test")
    # No primality assumption on a published divisor. Check that the
    # proposed exponent reduction for 3 modulo the product is valid.
    period = lcm(*(q - 1 for q in divisors))
    require(pow(3, period, f) == 1, "invalid period")
    # Type 1 is 3^(M-1). Type 4 is 3^((M+1)/2). For the latter,
    # Euler's criterion supplies the sign (3/C) since f is odd.
    if kind == 1:
        e, sign = f - 1, 1
        whole_exp = (pow(2, p, period) - 2) % period
    else:
        e = (f + 1)//2
        c12 = (pow(2, p, 12) - 1) * pow(f, -1, 12) % 12
        sign = 1 if c12 in (1, 11) else -1
        whole_exp = pow(2, p-1, period)
    z = pow(3, whole_exp, f)
    short = pow(3, e, f)
    return lift_word(p, f, low, h, short, sign, z)


def lift_word(p, f, low, h, short, sign, z):
    """Combine S mod f, S mod 2^64 and floor(S/C) with the exact result z mod f."""
    require(0 <= low < WORD and 0 <= h < f, "invalid power summary")
    cmod, rem = divmod(pow(2, p, f*f) - 1, f)
    require(rem == 0 and gcd(cmod, f) == 1, "bad or repeated factor")
    cinv = pow(cmod, -1, f)
    clow = ((pow(2, p, WORD) - 1) * pow(f, -1, WORD)) % WORD
    # First reconstruct the canonical residue modulo C, then lift to M.
    # S is nonzero modulo C, so -S mod C is C-(S-h*C).
    ylow = (low - h*clow) % WORD
    ymod = (short - h*cmod) % f
    if sign < 0:
        ylow = (clow - ylow) % WORD
        ymod = (cmod - ymod) % f
    lift = (z - ymod) * cinv % f
    prediction = (ylow + lift*clow) % WORD
    # Cross-check using the signed unreduced power plus a multiple of C.
    k = (z - sign*short) * cinv % f
    wrap = (sign*h + k - int(sign < 0)) // f
    alternate = (sign*low + k*clow - wrap*(pow(2,p,WORD)-1)) % WORD
    require(prediction == alternate, "CRT disagreement")
    return prediction


def traces(n, modulus):
    """V_n and V_(n+1), with V_0=2, V_1=4 and V_(i+1)=4V_i-V_(i-1)."""
    a, b = 2, 4
    for bit in bin(n)[2:]:
        odd = (a*b-4) % modulus
        if bit == "0":
            a, b = (a*a-2) % modulus, odd
        else:
            a, b = odd, (b*b-2) % modulus
    return a, b


def ll_signatures(p, divisors, low, h):
    f = prod(divisors)
    require(p >= 5 and p % 2 and f % 24 == 7, "need C = 1 mod 24")
    period = lcm(*(q-1 if q%12 in (1,11) else q+1 for q in divisors))
    require(traces(period,f) == (2,4), "invalid trace period")
    z = traces(pow(2,p-2,period), f)[0]
    short = traces((f+1)//4, f)[0]
    return [lift_word(p, f, low, h, short, sign, z) for sign in (1,-1)]


def controls():
    # Each tuple has a prime remaining cofactor. Include composite f,
    # both Jacobi signs, a >64-bit modulus and reductions across M.
    cases = [(11,[23]), (11,[89]), (23,[47]), (29,[233,1103]),
             (37,[223]), (41,[13367]), (67,[193707721])]
    for p, factors in cases:
        m, f = (1 << p) - 1, prod(factors)
        c, rem = divmod(m, f)
        require(rem == 0 and c > 1 and all(c%d for d in range(2,isqrt(c)+1)),
                "invalid prime control")
        for kind, e, expected_exp in [(1, f-1, m-1), (4, (f+1)//2, (m+1)//2)]:
            value = pow(3, e, m)
            prediction = signature(p, factors, kind, value % WORD, value//c)
            require(prediction == pow(3, expected_exp, m) % WORD, "prime control failed")
    # M29/233 = 1103*2089. A mismatch should eliminate this composite.
    m, f = (1 << 29) - 1, 233
    for kind, e, expected_exp in [(1, f-1, m-1), (4, (f+1)//2, (m+1)//2)]:
        value = pow(3, e, m)
        require(signature(29, [f], kind, value, value//(m//f)) != pow(3,expected_exp,m),
                "composite control failed")
    # Mlucas.c, Suyama_CF_PRP example for M109. This one has a wrap
    # across M and a cofactor larger than the published 64-bit word.
    m, f = (1 << 109)-1, 745988807
    a = 91603550890398533251179409971537
    b = 610082383855388688949555345767473
    require(pow(3,m-1,m) == a and pow(3,f-1,m) == b
            and signature(109,[f],1,b % WORD,b//(m//f)) == a % WORD,
            "Mlucas reference failed")
    ll_cases = [(29,[233,1103]), (47,[2351,13264529]), (53,[69431,20394401])]
    for p, factors in ll_cases:
        m, f = (1 << p)-1, prod(factors)
        c, rem = divmod(m, f)
        require(rem == 0 and c%24 == 1 and all(c%d for d in range(2,isqrt(c)+1)),
                "invalid LL control")
        value = traces((f+1)//4, m)[0]
        expected = 4
        for _ in range(p-2):
            expected = (expected**2-2) % m
        require(expected % WORD in ll_signatures(p, factors, value % WORD, value//c),
                "prime LL control failed")
    return dict(positive=2*len(cases), negative=2, ll_positive=len(ll_cases),
                mlucas_m109=f"{a % WORD:016X}")


def decimal_digits(p, f):
    with localcontext() as ctx:
        ctx.prec = 60
        value = p*Decimal(2).log10() - Decimal(f).log10()
        # At these p, the correction log10(1-2^-p) is smaller than
        # 10^-100. Require a comfortable gap from both integer boundaries.
        require(Decimal("1e-40") < value-int(value) < 1-Decimal("1e-40"),
                "digit boundary too close")
        return int(value) + 1


def cached_csv(path, url, fetch, header=None):
    if not path.exists() and fetch:
        with urlopen(url, timeout=20) as response:
            raw = response.read(1_000_001)
        require(len(raw) <= 1_000_000, "oversized report")
        if header is None:
            body = re.search(rb"<pre [^>]+>(.*?)</pre>", raw, re.S)
            require(body and b"Query results limited" not in raw, "invalid factor page")
            raw = body[1].strip()
        time.sleep(0.4)
    else:
        raw = path.read_bytes()
    lines = raw.decode().splitlines()
    if header:
        n, label = lines.pop(0).split(" ", 1)
        require(label == header, "unexpected report section")
    rows = list(csv.DictReader(lines))
    require(rows and all(row["Exponent"].isdigit() for row in rows), "malformed CSV")
    if header:
        require(len(rows) == int(n), "partial report")
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(raw)
    return rows


def power_summary(root, p, f, e, kind, run):
    path = root / f"{p}-{kind}.log"
    if not path.exists() and run:
        idle = subprocess.check_output(["ioreg","-r","-d","1","-c","IOHIDSystem"], timeout=5)
        times = re.findall(rb'"HIDIdleTime"\s*=\s*(\d+)', idle)
        require(times and min(map(int,times)) >= 600_000_000_000 and
                b"AC Power" in subprocess.check_output(["pmset","-g","batt"], timeout=5),
                "idle Mac on AC power required for this benchmark")
        command = ["nice","-n","18","./cofactor-both",str(p),str(f),str(e)]
        if kind == 0:
            command.append("trace")
        raw = subprocess.check_output(command, cwd=root, timeout=45)
    else:
        raw = path.read_bytes()
    parts, = [line.split() for line in raw.decode().splitlines() if line.startswith("CHECK ")]
    _, exponent, divisor, power, low, h, check, elapsed = parts
    correct = traces(e,f)[0] if kind == 0 else pow(3,e,f)
    require((int(exponent),int(divisor),int(power)) == (p,f,e) and int(check) == correct
            and 0 <= int(h) < f and len(low) == 16 and 0 < float(elapsed) < 45,
            "incorrect short power or record")
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(raw)
    return int(low,16), int(h), float(elapsed), sha256(raw).hexdigest()


def get_factors(root, p, fetch):
    url = f"{PRIMENET}/report_factors/?exp_lo={p}&exp_hi={p}&txt=1&dispdate=1"
    rows = cached_csv(root/f"M{p}.csv", url, fetch)
    factors = sorted({int(row["Factor"]) for row in rows})
    f = prod(factors)
    require(all(int(row["Exponent"]) == p for row in rows)
            and all(q > 3 and (q-1) % (2*p) == 0 for q in factors)
            and f.bit_length() < p//2 and pow(2,p,f) == 1, "bad factor data")
    return url, factors


def ll_screen(root, fetch, run):
    reports = cached_csv(root/"ll-factored.csv", LL_REPORT, fetch, "Later Factored LL test results")
    tested, other = [], []
    for row in reports:
        p = int(row["Exponent"])
        url, factors = get_factors(root,p,fetch)
        f = prod(factors)
        digits = decimal_digits(p,f)
        c24 = 7*pow(f,-1,24) % 24
        if c24 != 1 or digits < 100_000_000:
            other.append(dict(p=p, digits=digits, c24=c24))
            continue
        e = (f+1)//4
        low, h, elapsed, digest = power_summary(root,p,f,e,0,run)
        predictions = ll_signatures(p, factors, low, h)
        tested.append(dict(p=p, digits=digits, factors=factors, factor_source=url,
                           predicted=[f"{x:016X}" for x in predictions],
                           published=row["Residue"], error_code=row["Error code"],
                           match=int(row["Residue"],16) in predictions,
                           operations=2*(e.bit_length()-1), seconds=elapsed, log_sha256=digest))
    return dict(source=LL_REPORT, results=tested, outside_method=other,
                matches=[r["p"] for r in tested if r["match"]])


def screen(root, fetch=False, run=False):
    checks = controls()
    records = cached_csv(root/"factored.csv", REPORT, fetch, "Factored PRP test results")
    previous = cached_csv(root/"existing.csv", EXISTING, fetch, "Verified PRP-CF test results")
    prior = {int(row["Exponent"]) for row in previous}
    groups = {}
    for row in records:
        p, kind = int(row["Exponent"]), int(row["ResidueType"])
        require(332192807 <= p < 2000000000 and row["ResidueBase"] == "3"
                and kind in (1,4) and len(row["Residue"]) == 16, "unsupported report")
        groups.setdefault(p, {}).setdefault(kind, []).append(row)
    results, below = [], []
    for p, reports in sorted(groups.items()):
        url, factors = get_factors(root, p, fetch)
        f = prod(factors)
        digits = decimal_digits(p,f)
        if digits < 100_000_000:
            below.append(dict(p=p, digits=digits, factors=factors))
            continue
        trials = []
        for kind, group in sorted(reports.items()):
            e = f-1 if kind == 1 else (f+1)//2
            low, h, elapsed, digest = power_summary(root, p, f, e, kind, run)
            expected = signature(p, factors, kind, low, h)
            published = [r["Residue"].upper() for r in group]
            trials.append(dict(kind=kind, predicted=f"{expected:016X}", published=published,
                               error_codes=[r["Error code"] for r in group],
                               match=any(int(x,16) == expected for x in published),
                               seconds=elapsed, squares=e.bit_length()-4, log_sha256=digest))
        results.append(dict(p=p, digits=digits, factors=factors, factor_source=url,
                            prior_cofactor_report=p in prior, tests=trials))
    tests = [t for row in results for t in row["tests"]]
    ll = ll_screen(root,fetch,run)
    screened = {r["p"] for r in results + ll["results"]}
    return dict(source=REPORT, cofactor_source=EXISTING, controls=checks,
                screened_cofactors=len(screened),
                total_driver_seconds=sum(t["seconds"] for t in tests + ll["results"]),
                total_arithmetic_operations=sum(t["squares"] for t in tests)
                                            + sum(t["operations"] for t in ll["results"]),
                reports=len(records), unique_exponents=len(groups), below_threshold=below,
                eligible=len(results), absent_from_verified_cf=sum(r["p"] not in prior for r in results),
                elapsed_seconds=sum(t["seconds"] for t in tests), powers=len(tests),
                squares=sum(t["squares"] for t in tests),
                matches=[r["p"] for r in results if any(t["match"] for t in r["tests"])],
                results=results, lucas_lehmer=ll)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="evidence directory containing input reports and logs")
    parser.add_argument("--fetch", action="store_true", help="download missing PrimeNet reports")
    parser.add_argument("--run", action="store_true", help="run missing powers on the idle Mac GPU")
    args = parser.parse_args()
    args.root.mkdir(exist_ok=True)
    print(json.dumps(screen(args.root, args.fetch, args.run), indent=2))
