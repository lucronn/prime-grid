"""Bound the joint survival gain from real quartic strikes through TF19."""

from collections import defaultdict
from decimal import localcontext
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from prime_norm_window_wheel_quarticwheelcap import census


LOW = 1 << 17
HIGH = 1 << 19
START = 83_048_202
FIRST_Q = 275_923
ANCHORS = [(-154, 1, 83_049_277), (-21, -1, 83_048_393)]


def periods():
    first = list(range(HIGH))
    for p in range(2, isqrt(HIGH) + 1):
        if first[p] == p:
            for i in range(p * p, HIGH, p):
                if first[i] == i:
                    first[i] = p
    primes = [p for p in range(3, HIGH, 2) if first[p] == p]
    powers = census()
    wheel = prod(p**e for p, e in powers.items())
    groups = defaultdict(list)
    steps = {}
    fixed = 0
    for p in primes:
        if p <= LOW:
            continue
        order = n = p - 1
        full = 1
        while n > 1:
            ell = first[n]
            e = 0
            while n % ell == 0:
                n //= ell
                e += 1
            full *= ell**max(0, e - powers[ell])
            while order % ell == 0 and pow(-2, order // ell, p) == 1:
                order //= ell
        step = lcm(order, 2)
        steps[p] = step
        d = gcd(wheel, step)
        m = step // d
        assert full % m == 0
        if m == 1:
            fixed += 1
            continue
        base = first[m]
        groups[base].append((p, step, d, m))
    shared = {b: group for b, group in groups.items() if len(group) > 1}
    print("fixed, moving, coordinates, shared, shared primes, pairs",
          fixed, sum(map(len, groups.values())), len(groups), len(shared),
          sum(map(len, shared.values())), sum(len(g)*(len(g)-1)//2 for g in shared.values()))
    print("nonprime residuals", [(b, row) for b, group in groups.items()
                                 for row in group if row[3] != b][:12])
    print("small shared groups", [(b, len(shared[b])) for b in sorted(shared)[:12]])
    assert [(b, row[0], row[3]) for b, group in groups.items()
            for row in group if row[3] != b] == [(7, 470597, 49)]
    return primes, wheel, shared, steps


def value(v, s, a, modulus):
    x = pow(-2, a, modulus)
    return (x*x*(x*x+s*x+v)+1) % modulus


def eligible(anchors, primes, cutoff, bins=26):
    from prime_norm_window_wheel_quarticdual import (
        JOINT_ORDER, bounds_for, catalog, even, q, width, witnesses,
    )

    fields = catalog(JOINT_ORDER, {v for v, s, a in anchors})
    for v, s, a in anchors:
        cap = min(prod(p for p, _ in fields[v, t]) for t in (-1, 1))
        n = width(cap, bounds_for(v, q.IDENTITY), 6)
        if v%2 and (v+s)%3 == 0:
            n = min(n, even.reference.widths()[v])
        assert 0 <= a-START < min(n, bins*4096)
        witness = 3 if (v+s)%3 == 0 else witnesses.witness(a, s*(-1)**(a%2), v)
        assert witness and pow(value(v, s, a, witness), witness//2, witness) == witness-1
        strikes = [p for p in primes if p <= cutoff and not value(v, s, a, p)]
        print("anchor, width, witness, direct factors", (v, s, a), n, witness, strikes)
        assert not strikes


def read_orbit(line, row):
    p, step, d, m = row
    prime, *codes = map(int, line.split())
    assert prime == p
    hits = defaultdict(list)
    for code in codes:
        h, raw = divmod(code, 1024)
        key = raw%512-239, (1 if raw >= 512 else -1), h%2
        assert h < step
        hits[key].append(h)
    assert all(len(xs) <= 4 for xs in hits.values())
    return hits


def collisions(group, hits):
    # A common lift exists iff h = k modulo the gcd of the full periods.
    for (p, step, d, m), (q, other, e, n) in combinations(group, 2):
        fixed = gcd(d, e)
        joint = gcd(step, other)
        assert joint == fixed*min(m, n)
        count = 0
        equal = []
        for key in hits[p].keys() & hits[q].keys():
            for h in hits[p][key]:
                for k in hits[q][key]:
                    if (h-k) % fixed:
                        continue
                    count += 1
                    if (h-k) % joint:
                        continue
                    shift = (k-h)//joint * pow(step//joint, -1, other//joint)
                    exponent = (h+step*shift) % lcm(step, other)
                    v, s, parity = key
                    assert exponent%2 == parity and value(v, s, exponent, p*q) == 0
                    equal.append((key, exponent))
        yield q, p, count, max(m, n), equal


def local_ratio(anchor, wheel, group, hits):
    v, s, a = anchor
    size = max(row[3] for row in group)
    occupied = set()
    separate = Fraction(1)
    for p, step, d, m in group:
        roots = hits[p].get((v, s, a%2), ())
        active = [h for h in roots if (h-a) % d == 0]
        if not active:
            continue
        inverse = pow(wheel//d, -1, m)
        atoms = {((h-a)//d * inverse) % m for h in active}
        assert len(atoms) == len(active)
        for z in atoms:
            assert value(v, s, a+wheel%step*z, p) == 0
            occupied.update(range(z, size, m))
        separate *= Fraction(m-len(atoms), m)
    return Fraction(size-len(occupied), size) / separate


def survivors(pairs, primes, shared):
    fixed = {p: d for group in shared.values() for p, step, d, m in group}
    passed = []
    for q, p, count, m, equal in pairs:
        for (v, s, parity), h in equal:
            modulus = lcm(fixed[p], fixed[q])
            killers = [r for r in primes if r < LOW and pow(-2, modulus, r) == 1
                       and not value(v, s, h, r)]
            if not killers:
                passed.append((m, v, s, h, modulus, p, q))
            else:
                print("forced", m, v, s, h, modulus, killers)
    passed.sort()
    print("remaining coincidences, first three", len(passed), passed[:3])
    return passed


def first_survivor(record, bins, primes):
    from prime_norm_window_wheel_quarticdual import witnesses

    m, v, s, h, modulus, p, q = record
    for offset in range((h-START)%modulus, bins*4096, modulus):
        a = START+offset
        if (v+s)%3 and witnesses.witness(a, s*(-1)**(a%2), v) is None:
            continue
        if all(value(v, s, a, r) for r in primes):
            return v, s, a
    raise AssertionError(record)


def obstruction(record, shared, selected_hits):
    # On each subclass a = h + j*modulus mod 60*modulus, keep only
    # primes for which every exponent has the same hit count.
    m, v, s, h, modulus, p, q = record
    key = v, s, h%2
    products = [1]*60
    for base, group in shared.items():
        if base <= 16384:
            continue
        assert base <= 87381
        active = [0]*60
        for r, step, d, n in group:
            roots = selected_hits[r].get(key, ())
            if not roots or (60*modulus) % ((r-1)//base):
                continue
            assert n == base and (60*modulus) % d == 0
            for j in range(60):
                if any((h+j*modulus-k)%d == 0 for k in roots):
                    active[j] += 1
        for j, count in enumerate(active):
            if count >= 2:
                products[j] *= base
    bits = min(products).bit_length()
    assert bits > 65
    left = (bits-1-64+16)//17
    ratio = Fraction(m, m-1)*(1-Fraction(1, 87380**2))**left
    print("modulus, obstruction bits, surviving losses, upper ratio",
          modulus, bits, left, float(ratio))
    return ratio


def windows(passed, primes, wheel, shared, selected_hits):
    assert [row[0] for row in passed[:3]] == [127, 5657, 5657]
    assert passed[3][0] > 5657
    _, v, s, h, modulus, p, q = passed[0]
    # For the shorter physical window require an actual TF17 elimination
    # for each occurrence, including candidates outside any width clips.
    for offset in range((h-START)%modulus, 26*4096, modulus):
        r = next(r for r in primes if not value(v, s, START+offset, r))
        assert r < LOW
        print("TF17 exclusion of 127 coincidence", offset, r)
    for record, bins in zip(passed[:3], (53, 26, 26)):
        m = record[0]
        upper = obstruction(record, shared, selected_hits)
        anchor = first_survivor(record, bins, primes)
        eligible([anchor], primes, HIGH, bins)
        changes = {}
        refinement = 1
        for base, group in shared.items():
            ratio = local_ratio(anchor, wheel, group, selected_hits)
            if ratio != 1:
                changes[base] = ratio
            if ratio < 1:
                power = 1
                while wheel % (power*base) == 0:
                    power *= base
                refinement *= power*max(row[3] for row in group)
        bound = Fraction(m, m-1)
        exact = prod(changes.values())
        print("bins, witness, negative coordinates, full ratio, refinement bits", bins, anchor,
              len(changes)-1, float(exact), refinement.bit_length())
        assert 1 < exact <= upper < bound and changes[m] == bound
        assert refinement > 2**64


def scan(primes, wheel, shared, steps):
    from prime_norm_window_wheel_quarticeven import compile_binary

    selected = [row[0] for rows in shared.values() for row in rows]
    enabled = set(selected)
    inputs = [f"{p} {step} 0" for p, step in steps.items() if p not in enabled]
    inputs.extend(f"{p} {steps[p]} 1" for p in selected)
    pairs = []
    ratios = {anchor: {} for anchor in ANCHORS}
    selected_hits = {}
    with TemporaryDirectory(prefix="quartic-coincidence-") as tmp:
        binary = compile_binary(Path(tmp), "coincidence")
        with (Path(tmp)/"hits").open("w+") as output:
            run([binary], input="\n".join(inputs)+"\n", text=True, stdout=output, check=True)
            output.seek(0)
            for base, group in shared.items():
                hits = {row[0]: read_orbit(next(output), row) for row in group}
                pairs.extend(collisions(group, hits))
                for p, orbit in hits.items():
                    selected_hits[p] = {key: orbit[key] for key in
                                        ((59, 1, 1), (94, 1, 0), (94, 1, 1)) if key in orbit}
                prefix = [row for row in group if row[0] <= FIRST_Q]
                if len(prefix) >= 2:
                    for anchor in ANCHORS:
                        ratio = local_ratio(anchor, wheel, prefix, hits)
                        if ratio != 1:
                            ratios[anchor][base] = ratio
            tag, touched, checks, phases = next(output).split()
            assert tag == "checks" and int(touched) == len(enabled) and not output.read()
            print("periods checked, scanned, scalar checks, scanned and all phases",
                  len(steps), touched, checks, phases, sum(steps.values()))
            passed = survivors(pairs, primes, shared)
            windows(passed, primes, wheel, shared, selected_hits)
    for anchor, changes in ratios.items():
        print("anchor, nontrivial group ratios, overall", anchor, changes,
              float(prod(changes.values())))
    assert prod(ratios[ANCHORS[1]].values()) == Fraction(15329, 15328)
    return sorted(pairs)


def certificate(pairs):
    old = [row for row in pairs if row[0] < 2*LOW]
    assert sum(row[2] for row in old) == 34564 and not any(row[4] for row in old)
    positive = [row for row in pairs if row[4]]
    print("earliest", positive[:2])
    assert positive[0][:2] == (FIRST_Q, 214607) and len(positive[0][4]) == 2
    print("earlier new pairs", sum(2*LOW < q and (q, p) < (FIRST_Q, 214607)
                                   for q, p, *_ in pairs))
    keys = [key for row in positive for key, h in row[4]]
    # Each row and parity has at most one overlapping pair, so only
    # one coordinate can give a gain, charged at the finer modulus.
    assert len(keys) == len(set(keys)) == 29
    print("pairs, compatible root pairs, coincident pairs, coincident roots",
          len(pairs), sum(row[2] for row in pairs), len(positive), len(keys))
    for limit in (FIRST_Q, HIGH):
        m = min(row[3] for row in positive if row[0] <= limit)
        print("limit, unrestricted bound, witnesses", limit, Fraction(m, m-1),
              [row for row in positive if row[0] <= limit and row[3] == m])
        assert m == (15329 if limit == FIRST_Q else 61)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        primes, wheel, shared, steps = periods()
        eligible(ANCHORS, primes, FIRST_Q)
        certificate(scan(primes, wheel, shared, steps))
