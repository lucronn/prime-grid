"""Test two conic power maps together on prime-exponent Mersenne numbers."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from random import Random
import re
from statistics import median
from subprocess import check_output
from time import process_time_ns

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from principal_mersenne import individual


def literal(p, channels):
    m = (1 << p)-1
    value = 1
    for x in range(1, (m+1)//2):
        for d in channels:
            value = value*(1-d*x*x) % m
    return value


def batch(labels, channels, shared_log=None):
    """Read a half-product for each modulus from one block polynomial."""
    if shared_log is None:
        width = 1 << min((max(labels)-1)//2, min(labels)-1)
    else:
        width = 1 << (shared_log//2)
        while width > 2 and width*width*len(channels) > 1 << shared_log:
            width //= 2
    assert labels == sorted(set(labels)) and width >= 2
    modulus = prod((1 << p)-1 for p in labels)
    ring = fmpz_mod_poly_ctx(modulus)
    x = ring.gen()
    # Pair positions about the half-integer center. Use the squared doubled
    # center Y and odd offsets a so each pair is quadratic in Y.
    inv4 = pow(4, -1, modulus)
    layer = []
    for a in range(1, width, 2):
        pair = ring.one()
        for d in channels:
            scale = d*inv4 % modulus
            pair *= (1-scale*(x+a*a))**2 - 4*scale*scale*a*a*x
        layer.append(pair)
    while len(layer) > 1:
        layer = [layer[j]*layer[j+1] for j in range(0, len(layer), 2)]
    count = (1 << (shared_log if shared_log is not None else labels[-1]-1))//width
    centers = [((2*j+1)*width-1)**2 for j in range(count)]
    values = layer[0].multipoint_evaluate(centers)
    result = {}
    state = 1
    for index, value in enumerate(values, 1):
        state = state*int(value) % modulus
        if shared_log is None and index*width == 1 << (labels[len(result)]-1):
            p = labels[len(result)]
            result[p] = state % ((1 << p)-1)
            modulus //= (1 << p)-1
    if shared_log is not None:
        return {p: state % ((1 << p)-1) for p in labels}
    return result


def controls():
    for labels in ([3, 5, 7, 11], [11, 13, 17, 19]):
        for channels in ((-1,), (3,), (-1, 3)):
            observed = batch(labels, channels)
            for p in labels:
                assert observed[p] == literal(p, channels)
                m = (1 << p)-1
                assert observed[p]*(observed[p]-(1 << len(channels))) % m == 0
    for labels in ([13, 17, 19, 23], [17, 19, 23, 29, 31]):
        times = []
        for _ in range(3):
            start = process_time_ns()
            observed = batch(labels, (-1, 3))
            times.append((process_time_ns()-start)/1e6)
            for p, value in observed.items():
                assert value*(value-4) % ((1 << p)-1) == 0
            assert [p for p in labels if observed[p] == 4] == individual(labels)
        repeats = 1000
        start = process_time_ns()
        for _ in range(repeats):
            individual(labels)
        ll_ms = (process_time_ns()-start)/repeats/1e6
        print("Full products, median CPU ms, LL CPU ms, ratio",
              observed, median(times), ll_ms, median(times)/ll_ms)


def probes(labels, draws, length_log):
    """Use CRT to put every sign choice in one block polynomial."""
    active = labels
    channels = []
    for draw in draws:
        positive = 1
        negative = 1
        remaining = []
        for p in active:
            m = (1 << p)-1
            symbol = fmpz(draw).jacobi(m)
            if symbol == 0 and draw % m:
                continue
            remaining.append(p)
            if symbol == 1:
                negative *= m
            else:
                positive *= m
        active = remaining
        if not active:
            return []
        # The multiplier is +1 modulo positive and -1 modulo negative.
        multiplier = 1-2*positive*pow(positive, -1, negative)
        channels.append(draw*multiplier % (positive*negative))
    values = batch(active, channels, length_log)
    return [p for p in active if gcd(values[p], (1 << p)-1) == 1]


def shared_checks():
    rng = Random(1457)
    for limit in (31, 43):
        labels = [p for p in range(3, limit+1) if fmpz(p).is_prime()]
        exact = individual(labels)
        draws = [rng.getrandbits(limit+64) for _ in range(26)]
        length_log = (limit-1)//2
        times = []
        for _ in range(3):
            live = labels
            history = []
            start = process_time_ns()
            for draw in draws:
                live = probes(live, [draw], length_log)
                history.append(len(live))
            times.append((process_time_ns()-start)/1e6)
            assert live == exact
        combined = []
        for _ in range(3):
            start = process_time_ns()
            hits = probes(labels, draws, length_log)
            combined.append((process_time_ns()-start)/1e6)
            assert hits == exact
        start = process_time_ns()
        repeats = 1000
        for _ in range(repeats):
            individual(labels)
        ll_ms = (process_time_ns()-start)/repeats/1e6
        print("Starting labels, first 6 sizes, hits, CPU ms adaptive, combined, LL",
              len(labels), history[:6], live, median(times), median(combined), ll_ms)

    # Independently evaluate short products before the tree compression.
    labels = [3, 5, 7, 11, 13, 17, 19, 23]
    for draw in [0, 1, 7, 23, 89, 2047] + [rng.getrandbits(87) for _ in range(30)]:
        expected = []
        for p in labels:
            m = (1 << p)-1
            if gcd(draw, m) not in (1, m):
                continue
            d = -int(fmpz(draw).jacobi(m))*draw
            if all(gcd(1-d*x*x, m) == 1 for x in range(1 << 11)):
                expected.append(p)
        assert probes(labels, [draw], 11) == expected
    print("Short literal comparisons", 36*len(labels))


URL = "https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt"
DIGEST = "5a917968983744c9eaba595a553b4867952e06ee1ad78eb5dc30c8cb3d278670"


def archive():
    data = check_output(["rtk", "proxy", "curl", "-fsSL", "--max-time", "20", URL])
    assert sha256(data).hexdigest() == DIGEST
    part = data.split(b"Table 2+")[0].decode("ascii")
    lines = re.sub(r'\\[ \r\n]+', '', part)
    lines = re.sub(r'\.\s+\.', '.', lines)
    lines = re.sub(r'\. +(\w)', r'.\1', lines)
    records = {int(n): row for n, row in re.findall(r'^\s*(\d+)\s+(\S+)', lines, re.M)
               if int(n) < 1500 and fmpz(int(n)).is_prime()}
    assert sorted(records) == [p for p in range(3, 1500) if fmpz(p).is_prime()]
    for p, row in records.items():
        number = (1 << p)-1
        components = []
        for field in row.split("."):
            if field.startswith(("P", "C")):
                assert len(str(number)) == int(field[1:])
                if field.startswith("P"):
                    components.append(number)
                number = 1
            else:
                prime = int(field)
                number, rem = divmod(number, prime)
                assert rem == 0
                components.append(prime)
        assert number == 1
        assert all(q % (2*p) == 1 and fmpz(q).is_probable_prime() for q in components)
        yield p, components, "C" in row


def archive_checks():
    sizes = Counter()
    examples = []
    extra = []
    for p, qs, partial in archive():
        sizes["entries"] += 1
        assert all(matches(p, q) for q in qs) == (not partial and len(qs) == 1)
        if partial or len(qs) > 1:
            if all(q % 24 == 7 for q in qs):
                extra.append(p)
                assert any(fmpz(third(p)).jacobi(q) == 1 for q in qs)
        else:
            assert qs[0] % 24 == 7 and fmpz(third(p)).jacobi(qs[0]) == -1
        if partial:
            sizes["partial"] += 1
            continue
        assert prod(qs) == (1 << p)-1
        if len(qs) == 1:
            sizes["prime"] += 1
            assert individual([p]) == [p]
            continue
        sizes["composite"] += 1
        orders = [q - fmpz(3).jacobi(q) for q in qs]
        cube = all(gcd(3, order) == 1 for order in orders)
        degree_p = all(gcd(p, order) == 1 for order in orders)
        assert cube == all(q % 8 == 7 for q in qs)
        assert degree_p == all(fmpz(3).jacobi(q) == -1 for q in qs)
        assert (cube and degree_p) == all(q % 24 == 7 for q in qs)
        sizes["cube passes"] += cube
        sizes["p passes"] += degree_p
        if cube and degree_p:
            assert all(fmpz(q).is_prime() for q in qs)
            assert individual([p]) == []
            examples.append(p)
            print("Exception p, local 2-adic depths", p,
                  [((q+1) & -(q+1)).bit_length()-1 for q in qs])
    assert examples == [349, 577, 631, 647]
    assert extra == examples + [1237, 1423, 1493]
    print("Needing the third test in the published sample", extra)
    print("Archive", sizes, examples)


def third(p):
    return 23*int(fmpz(pow(2, p, 23)-1).jacobi(23))


def matches(p, q):
    """Cross-check the Jacobi tests by residue classes alone."""
    if q % 24 != 7 or p == 11:
        return False
    target = pow(pow(2, p % 11, 23)-1, 11, 23)
    match = pow(q, 11, 23) == target
    assert match == (fmpz(third(p)).jacobi(q) == -1)
    return match


def large_controls():
    from orbit_product import archive as published
    groups = {}
    for p, q in published():
        assert p >= 332_192_807 and fmpz(p).is_prime()
        assert fmpz(q).is_prime() and q.bit_length() < p and pow(2, p, q) == 1
        groups.setdefault(p, []).append(q)
    for cutoff in (0, 76, 84):
        pool = {p: [q for q in qs if q.bit_length() > cutoff] for p, qs in groups.items()}
        pool = {p: qs for p, qs in pool.items() if qs}
        eliminated = Counter()
        for p, qs in pool.items():
            channels = (-1, 3, third(p))
            assert channels[-1]
            assert all(matches(p, q) for q in qs) == all(
                fmpz(d).jacobi(q) == -1 for q in qs for d in channels)
            for k, d in enumerate(channels):
                if any(fmpz(d).jacobi(q) == 1 for q in qs):
                    eliminated[k] += 1
                    break
        print("Cutoff, distinct inputs, new exclusions, no contradiction in records",
              cutoff, len(pool), [eliminated[j] for j in range(3)],
              len(pool)-sum(eliminated.values()))
    print("Signs modulo 11", [third(p) for p in range(1, 11)])


def lift_checks():
    # Verify the identities of the conditional proof with exact rational values
    # for the intermediate variables. Divisibility uses the separate proof.
    cases = 0
    for a in (16, 32, 256, 1024):
        for x in range(1, 10):
            for y in range(x, 17):
                z = a*3-x-y
                if z < y:
                    continue
                number = (a*x-1)*(a*y-1)*(a*z-1)
                r = Fraction(number+1, a**4)
                t = Fraction(x+y+z, a)
                u = (x*x+x*y+y*y+t)/a
                i = (x**4-r)/(a*x-1)
                g = a/r
                big_g = g*u
                j = big_g*t-1
                v = j*x-y
                w = j*v-x-g*u*u
                z1 = j*w-v
                delta = u*w-i
                assert i == r-x*y*t+x*u == (x**3-y*t+u)/a
                assert y*v == x*x+t+g*u*u*x-big_g*i
                assert x*w == v*v+t-big_g*i
                assert v*z1 == w*w+t+big_g*delta
                assert big_g*(t*w*z1-delta) == w*w+w*z1+z1*z1+t
                v0 = Fraction(x*x, y)
                w0 = Fraction(x**3, y*y)
                z0 = Fraction(x**4, y**3)
                assert v-v0 == (x*t*t+(x*u-i)*(v0+x+y))/r
                assert u*(z0-w0)+i == (Fraction(x**6, y**3)+t*(z0-w0-y)+u)/a
                cases += 1
    print("Rational identity controls", cases)
    for p in (332_192_807, 332_268_407, 337_223_773):
        h = (12*(p+40)+58)//59
        assert 59*(h-1) < 12*(p+40) <= 59*h and h >= 8192
        print("p, old suffix, conditional suffix, LL prefix",
              p, (p+3)//4-2, h-2, p-h)


def budget():
    positions = 2_328_349
    # Bound the error of a common draw of max(p)+64 bits plus the zero case.
    risk = positions*(Fraction(1, 2)+Fraction(1, 1 << 63))**26
    assert risk < Fraction(347, 10000)
    print("Model probability minus union bound, union bound", .54159-float(risk), float(risk))
    seconds = 365*86400-2*450_000_000*.0066899223953
    print("One-year seconds per position after two large tests", seconds/positions)
    print("Minimum log2 larger block dimension", (332_192_807+2)//4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    controls()
    shared_checks()
    archive_checks()
    large_controls()
    lift_checks()
    budget()
