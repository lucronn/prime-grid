"""Two independent tests of small factors for the pooled Mersenne window."""

import csv
from hashlib import sha256
import json
from math import exp, isqrt, log, prod
from pathlib import Path
import sys
from time import process_time

import numpy as np

from principal_mersenne import FIELD, FIRST, MODULUS, STOP, TAGS, word
from principal_window import prime_table

ARCHIVE = Path(__file__).resolve().parents[2]/"cofactor/reuse/refresh-20261217"
LENGTH = (STOP-FIRST+1)//2
BLOCK = 1 << 21
PRIMES = prime_table(isqrt(8*STOP+1))
LOW = np.array([pow(2, j, FIELD) for j in range(1 << 15)], dtype=np.int64)
HIGH = np.array([pow(2, j << 15, FIELD) for j in range(1 << 14)], dtype=np.int64)


def previous():
    """Set aside every exponent from the prior LL, PRP, cofactor and daily reports."""
    sys.path.insert(0, str(ARCHIVE))
    from catalogue import records, reports, recent

    evidence = json.loads((ARCHIVE/"sparse.json").read_bytes())
    old = reports(evidence)
    parents = set()
    for kind in ("prp", "prpcf", "ll"):
        for _, row in records(old[f"all-{kind}.csv.gz"]):
            parents.add(int(row[0]))
    assert len(parents) == 3533 and recent(evidence, parents) == 346
    with (ARCHIVE/"recent.csv").open() as handle:
        daily = {int(row["Exponent"]) for row in csv.DictReader(handle)}
    return sorted(p for p in parents | daily if FIRST <= p <= STOP)


def form_flags():
    """Mark possible indices by two quadratic forms, including composite q for now."""
    flags = np.zeros(LENGTH, dtype=np.uint8)
    for b, coefficient, step, residues, bit in ((3, 27, 12, (2, 10), 1),
                                                (4, 64, 8, (3, 5), 2)):
        lower, upper = 2*b*FIRST+1, 2*b*STOP+1
        for offset in residues:
            x = np.arange(offset, isqrt(upper)+1, step, dtype=np.int64)
            base = (x*x+coefficient-lower)//(4*b)
            assert (offset*offset+coefficient-lower) % (4*b) == 0
            for y in range(1, isqrt(upper//coefficient)+1, 2):
                yy = coefficient*y*y
                lo = isqrt(max(0, lower-1-yy))
                hi = isqrt(upper-yy)
                start = max(0, (lo-offset)//step+1)
                end = max(0, (hi-offset)//step+1)
                indices = base[start:end]+(yy-coefficient)//(4*b)
                flags[indices] |= bit
    return flags


def progressions(b):
    """Index progression for each trial prime dividing p or 2*b*p+1."""
    base, step = (FIRST, 2) if b == 0 else (2*b*FIRST+1, 4*b)
    return [(q, -base*pow(step, -1, q) % q) for q in PRIMES if step % q]


def prime_slice(progress, start, size):
    flags = np.ones(size, dtype=np.bool_)
    for prime, first in progress:
        flags[(first-start) % prime::prime] = False
    return flags


def by_power(p, b):
    """All products fit in uint64, including the largest possible trial modulus."""
    q = 2*b*p+1
    assert 8*STOP+1 < (1 << 32) and STOP < (1 << 29)
    state = np.ones_like(q)
    for bit in reversed(range(29)):
        state = (state*state) % q
        state = (state << ((p >> bit) & 1)) % q
    return state == 1


def powers_field(p):
    """Mersenne residues in the extra field, using two small tables of powers."""
    return (LOW[p % (1 << 15)]*HIGH[p >> 15]-1) % FIELD


def project(p):
    """Compute the screened input product modulo the short output modulus."""
    moduli = [4, FIELD]+[q for _, q in TAGS]
    assert prod(moduli) == MODULUS
    residues = [pow(3, len(p), 4)]
    terms = powers_field(p)
    field = 1
    while len(terms):
        if len(terms) % 2:
            field = field*int(terms[-1]) % FIELD
            terms = terms[:-1]
        terms = terms[::2]*terms[1::2] % FIELD
    residues.append(field)
    for r, q in TAGS:
        counts = np.bincount((p % r).astype(np.int64), minlength=r)
        residues.append(prod(pow((1 << j)-1, int(n), q)
                             for j, n in enumerate(counts)) % q)
    total = 0
    for q, a in zip(moduli, residues):
        cofactor = MODULUS//q
        total += a*cofactor*pow(cofactor, -1, q)
    return total % MODULUS


def solve():
    start = process_time()
    archive = np.array(previous(), dtype=np.int64)
    assert np.all(archive % 2 == 1)
    theta = form_flags()
    after_forms = process_time()
    print("Archived positions, setup and form CPU s", len(archive), round(after_forms-start, 4))
    steps = {b: progressions(b) for b in (0, 1, 3, 4)}
    totals = {b: [0, 0] for b in (1, 3, 4)}
    total = excluded = overlap = removed = old = 0
    bits = 0
    log_empty = sum_odds = sum_squares = mass = prior = 0.0
    digests = {b: sha256() for b in (0, 1, 3, 4)}
    examples = {}
    confirmed = []
    power_time = project_time = 0
    projected = 1
    for first in range(0, LENGTH, BLOCK):
        size = min(BLOCK, LENGTH-first)
        eligible = prime_slice(steps[0], first, size)
        local = np.flatnonzero(eligible)
        p = (FIRST+2*(local+first)).astype(np.uint64)
        total += len(p)
        seen = np.zeros(len(local), dtype=np.uint8)
        for b, mask in ((1, 0), (3, 1), (4, 2)):
            both = prime_slice(steps[b], first, size)[local]
            valid = np.flatnonzero(both)
            factors = p[valid]
            if b == 1:
                hit = factors % 4 == 3
            else:
                hit = (theta[local[valid]+first] & mask) != 0
            checkpoint = process_time()
            assert np.array_equal(hit, by_power(factors, b))
            power_time += process_time()-checkpoint
            totals[b][0] += len(factors)
            totals[b][1] += int(hit.sum())
            seen[valid[hit]] += 1
            matches = factors[hit]
            if len(matches) and b not in examples:
                examples[b] = int(matches[0]), 2*b*int(matches[0])+1
            digests[b].update(matches.astype("<u4").tobytes())

        confirmed.append(p[seen > 0].astype(np.uint32))
        old_rows = np.isin(p.astype(np.int64), archive)
        old += int(old_rows.sum())
        excluded += int((seen > 0).sum())
        overlap += int((seen > 1).sum())
        keep = (seen == 0) & ~old_rows
        removed += int((~keep).sum())
        bits += int(p[keep].sum())
        remaining = p[keep].astype("<u4")
        digests[0].update(remaining.tobytes())
        checkpoint = process_time()
        projected = projected*project(remaining) % MODULUS
        assert project(remaining[:31]) == word(map(int, remaining[:31]))
        project_time += process_time()-checkpoint
        # Coarse independent Wagstaff weights, with no uplift for surviving the sieve.
        probs = exp(np.euler_gamma)*np.log(p)/(log(2)*p)
        prior += float(probs.sum())
        probs = probs[keep]
        odds = probs/(1-probs)
        mass += float(probs.sum())
        log_empty += float(np.log1p(-probs).sum())
        sum_odds += float(odds.sum())
        sum_squares += float((odds*odds).sum())
    assert old == len(archive)
    for exponent, q in examples.values():
        assert pow(2, exponent, q) == 1
    one = exp(log_empty)*sum_odds
    two = exp(log_empty)*(sum_odds**2-sum_squares)/2
    print("Raw, factored, multiple matches, removed, kept", total, excluded,
          overlap, removed, total-removed)
    print("Sieve, projection and power checks CPU s", round(process_time()-after_forms, 4),
          "including independent powers", round(power_time, 4))
    print("Both prime and hit counts", totals, "examples", examples)
    print("Before and after weights, one, two, sum", prior, mass, one, two, one+two)
    print("Sum p, TB, dense write years", bits, bits/8e12, bits*STOP/(8*320e9*365*86400))
    print("SHA256, increasing little-endian uint32", {b: d.hexdigest() for b, d in digests.items()})
    assert digests[0].hexdigest() == "7b276ebba42bf3f31abeeee211189445fd9ee4d02b773c8545b02264536d00c2"
    print("Screened input projection, CPU s", projected, round(project_time, 4))
    return np.concatenate(confirmed), projected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    solve()
