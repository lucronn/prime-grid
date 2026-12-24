"""Time independent checked arithmetic on three signed and three scalar prefixes."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

from flint import arb, ctx
from gmpy2 import mpz, powmod

from gfn_family_four_sign_connected import TARGET, extract
from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_interval import U, grid, power, programs, verify_bounds
from gfn_family_four_sign_match import QUOTAS, targets
from gfn_family_four_sign_spans import WIDTH, scaled_value


CONTROLS = (609_837_546_164, 589_428_981_388, 589_422_391_597)
FIRST, INTERIORS = 1552, 7
STEPS = FIRST+WIDTH*INTERIORS
SOURCE = Path(__file__).with_suffix(".cpp")
PARTS = ("setup", "primary", "rows", "draws", "restart", "finish", "total")


def scalar_prefix(z, precision):
    """Two interval expressions for floor(C^N / 2), retaining one extra step."""
    with ctx.workprec(precision):
        radix = arb(4*z**4)
        exponent = radix**TARGET/2
        log = TARGET*radix.log()/arb(2).log()-1
        shift = int(log.floor().unique_fmpz())
        drop = shift-STEPS-1
        prefix = int((exponent/arb(2)**drop).floor().unique_fmpz())
        assert prefix == int((arb(2)**(log-drop)).floor().unique_fmpz())
        assert exponent > arb(10)**99_999_999/2
        return shift, prefix


def prepare(case, z, n, order):
    x, y, k, sign = case
    prefixes = []
    for precision in (STEPS+193, STEPS+321):
        if z:
            prefixes.append(scalar_prefix(z, precision))
        else:
            prefixes.append(extract(case, TARGET, precision, STEPS+1, WIDTH))
    shift, exponent = prefixes[0]
    assert prefixes[0] == prefixes[1] and exponent.bit_length() == STEPS+2
    bits = bin(exponent)[3:]
    text, observed, (ops,) = programs(case, FIRST, WIDTH, INTERIORS, bits[:-1], styles=("decorated",))
    assert observed == exponent >> 1 and len(bits) == STEPS+1
    print("Prefix k, z, exponent bits, ones, row operations, digest including next bit",
          k, z, shift+1, bits[:-1].count("1"), ops, sha256(bits.encode()).hexdigest())
    return f"{n} {order} {bits[-1]} {z} "+text, (case, z, bits, ops)


def integer_check(lines, job, n):
    case, z, bits, _ = job
    x, y, k, sign = case
    if z:
        radix = (4*z**4, 0)
        p = mpz(radix[0])**n+1
    else:
        radix = grid.eighth(x, y)
        generator = tuple(map(mpz, power.components(x, y, 2*n)[power.SIGNS.index(-sign)]))
        p = generator[2]
    assert gcd(p, 3*U) == 1

    def equal(left, right):
        real = left[0]-right[0]
        radical = left[1]-right[1]
        if z:
            return radical == 0 and real % p == 0
        return power.agrees((real, radical), generator, 0)

    digest = sha256()
    expected = mpz(3)
    start = 0
    for i in range(INTERIORS+1):
        end = FIRST+i*WIDTH
        values = []
        for name in ("sample", "after"):
            line = next(lines)
            tag, index, *digits = line.split()
            assert tag == name and int(index) == i and len(digits) == n
            digest.update((line+"\n").encode())
            values.append(scaled_value(list(map(int, digits)), radix, 0 if z else k))
        (a, b), (c, d) = values
        factor = 3 if bits[end] == "1" else 1
        rhs = factor*(a*a+2*b*b), 2*factor*a*b
        assert equal((U*c, U*d), rhs)
        assert not equal((U*(c+1), U*d), rhs)
        if n == 64:
            chunk = int(bits[start:end], 2)
            expected = powmod(expected, 1 << (end-start), p)*powmod(3, chunk, p) % p
            assert equal((a, b), (U*expected, 0))
            start = end
    if n == 64:
        assert expected == powmod(3, mpz("1"+bits[:-1], 2), p)
    print("Integer checks n, k, scalar, boundaries, digest", n, k, int(bool(z)), INTERIORS+1,
          digest.hexdigest())


def measure(jobs, lines, n, order, linear=False):
    label, tick = next(lines).split()
    assert label == "clock"
    units = int(tick), 10**9
    timings = {}
    for job in jobs:
        case, z, bits, ops = job
        k, scalar = case[2], int(bool(z))
        for pos in range(3):
            mode = (k+scalar+(2-pos if order else pos)) % 3
            if linear:
                mode += 2
            tag, *items = next(lines).split()
            head = tuple(map(int, items[:7]))
            assert tag == "visit" and head == (n, k, scalar, order, mode, *ops)
            values = list(map(int, items[7:]))
            assert len(values) == 2*len(PARTS) and min(values) >= 0
            for clock, unit in enumerate(units):
                sample = dict(zip(PARTS, (x/unit for x in values[clock::2]), strict=True))
                assert min(sample[p] for p in ("primary", "rows", "total")) > 0
                timings[k, scalar, mode, clock] = sample
                if n > 64:
                    print("Times k, scalar, mode, clock", k, scalar, mode, clock,
                          *(f"{sample[p]:.9f}" for p in PARTS))
        integer_check(lines, job, n)
    assert not list(lines) and len(timings) == 6*len(jobs)
    return timings


def report(times, order):
    primary_ok = rows_ok = True
    for clock, name in enumerate(("CPU", "wall")):
        for scalar in (0, 1):
            for k in range(3):
                old, fast, mixed = [times[k, scalar, mode, clock] for mode in range(3)]
                primary_ok &= all(fast[p] <= .9*old[p] for p in ("primary", "total"))
                rows_ok &= mixed["rows"] < fast["rows"]
            for part in ("primary", "rows", "total"):
                charges = [sum(times[k, scalar, m, clock][part] for k in range(3)) for m in range(3)]
                print("Aggregate order, clock, scalar, part, prior, primary, second row",
                      order, name, scalar, part, *(f"{v:.9f}" for v in charges))
        rows_ok &= sum(times[k, s, 2, clock]["total"]-times[k, s, 1, clock]["total"]
                       for k in range(3) for s in (0, 1)) < 0
        for mode in (1, 2):
            for part in ("primary", "total"):
                ratios = [times[k, 0, mode, clock][part]/times[k, 1, mode, clock][part]
                          for k in range(3)]
                price = sum(q*r for q, r in zip(QUOTAS, ratios, strict=True))/sum(QUOTAS)
                print("Family order, clock, mode, part, ratios by k, published mix",
                      order, name, mode, part, *(f"{v:.7f}" for v in (*ratios, price)))
    print("Timing criteria primary, second row", primary_ok, rows_ok)


def report_linear(times, order):
    passed = True
    for clock, name in enumerate(("CPU", "wall")):
        for part in ("primary", "total"):
            totals = [sum(times[k, 1, mode, clock][part] for k in range(3)) for mode in (2, 3, 4)]
            for k in range(3):
                for mode in (2, 3):
                    passed &= times[k, 1, 4, clock][part] < times[k, 1, mode, clock][part]
            if part == "total":
                passed &= totals[2] <= .95*min(totals[:2])
            print("Linear order, clock, part, original, cached, stream, reductions %", order, name, part,
                  *(f"{v:.9f}" for v in totals), *(100*(1-totals[2]/v) for v in totals[:2]))
    print("Linear timing criteria", passed)


def run(directory, cases, check, order, linear=False):
    n = 64 if check else 4096
    cpu, wall = process_time(), perf_counter()
    batch = []
    for case in (reversed(cases) if order else cases):
        k = case[2]
        if linear:
            batch.append(prepare(case, CONTROLS[k], n, order))
            continue
        for pos in range(2):
            scalar = (pos+k+order) % 2
            batch.append(prepare(case, CONTROLS[k] if scalar else 0, n, order))
    data = " ".join(map(str, FIELDS))+f"\n{len(batch)}\n"+"".join(text for text, _ in batch)
    print("Preparation CPU, wall", process_time()-cpu, perf_counter()-wall)
    rows = invoke(SOURCE, Path(directory)/"visits", data, check, ["--linear"] if linear else [])
    start = process_time()
    times = measure([job for _, job in batch], iter(rows), n, order, linear)
    print("Parse and check CPU", process_time()-start)
    if check:
        print("UBSan checked visits", len(times)//2)
    elif linear:
        report_linear(times, order)
    else:
        report(times, order)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    options = cli.add_mutually_exclusive_group()
    options.add_argument("--check-only", action="store_true", help="Run only UBSan and GMP controls")
    options.add_argument("--reverse", action="store_true", help="Repeat optimized visits in reverse order")
    cli.add_argument("--linear", action="store_true", help="Compare three optimized scalar implementations")
    args = cli.parse_args()
    verify_bounds()
    cases = list(targets())
    assert [c[2] for c in cases] == [0, 1, 2]
    print("Part order", *PARTS)
    with TemporaryDirectory() as directory:
        if not args.reverse:
            run(directory, cases, True, 0, args.linear)
        if not args.check_only:
            run(directory, cases, False, int(args.reverse), args.linear)
