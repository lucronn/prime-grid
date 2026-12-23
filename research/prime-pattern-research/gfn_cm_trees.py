"""Exact hindsight ceilings for adaptive signs on two reduced GFN panels."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, log2, prod
from time import process_time

import gmpy2 as g
import numpy as np
from flint import fmpz

from gfn_cm_base_three import certified, rank
from gfn_cm_yield import factors, sign_bits
from structure import primes_through


SCALE = 100_000
PRICES = ((49_999, 65_100), (49_999, 73_510), (49_999, 60_000), (50_000, 50_000))
LAWS = {(12*a+2*j, 12*a+2*j+1, 24+4*j+a) for a in range(2) for j in range(3)}


def signed_row(m, n, z, check):
    row = 0
    index = 0
    for w in (z, z*z % n):
        for u in (1, m):
            for j in range(6):
                a = u*3**j
                for offset in (-a, a):
                    sign = g.jacobi(w+offset, n)
                    if not sign:
                        return None
                    row |= int(sign < 0) << index
                    index += 1
    for i, j, k in LAWS:
        assert ((row >> i) ^ (row >> j) ^ (row >> k)) & 1 == 0
    if check:
        assert row == sign_bits(z, m, n) | (sign_bits(z*z % n, m, n) << 24)
    return row


def panel(e, low, high):
    primes = [q for q in primes_through(65535) if q % (2*e) == 1]
    divisor = g.mpz(prod(primes))
    strata = {1: [[], []], 2: [[], []]}
    zeros = {1: [0, 0], 2: [0, 0]}
    counts = Counter()
    digest = sha256()
    for d in range(low, high, 2):
        if d % 3 == 0 or g.is_power(d):
            continue
        b = 16*d
        m = g.mpz(b)**(e//2)
        n = m*m+1
        screened = g.gcd(n, divisor) != 1
        if counts["eligible"] % 251 == 0:
            assert screened == any(pow(b, e, q) == q-1 for q in primes)
            counts["division_checks"] += 1
        counts["eligible"] += 1
        if screened:
            continue
        z = g.powmod(3, m//2, n)
        check = counts["survivors"] % 251 == 0
        row = signed_row(m, n, z, check)
        if check and row is not None:
            counts["sign_checks"] += 1
        counts["survivors"] += 1
        if g.powmod(z, m, n) != n-1:
            label = 0
            counts["Euler"] += 1
        elif certified(n, factors(b)):
            label = 1
            counts["proof"] += 1
        else:
            label = int(fmpz(int(n)).is_prime())
            counts["fallback"] += 1
        if row is None:
            zeros[b % 3][label] += 1
        else:
            strata[b % 3][label].append(row)
        digest.update(f"{d} {label} {row}\n".encode("ascii"))
    print("Panel", e, "sieve", len(primes), dict(counts), "zero [composite,prime]", zeros)
    print("Digest", digest.hexdigest())
    return strata, zeros


def triple_counts(rows, bits=48):
    """Every ordered triple of signed literals, allowing repeated questions."""
    columns = [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(bits)]
    triples = list(combinations_with_replacement(range(bits), 3))
    coords = np.array(triples).T
    values = [(columns[i] & columns[j] & columns[k]).bit_count() for i, j, k in triples]
    cube = np.empty((2*bits,)*3, dtype=np.int32)
    neg = cube[::2, ::2, ::2]
    for i, j, k in permutations(coords):
        neg[i, j, k] = values
    # Complement one axis at a time from the lower-order marginals.
    pair = np.array([[(a & b).bit_count() for b in columns] for a in columns])
    cube[1::2, ::2, ::2] = pair[None, :, :]-neg
    sizes = np.diag(pair)
    mixed = np.empty((2*bits, bits), dtype=np.int32)
    mixed[::2] = pair
    mixed[1::2] = sizes[None, :]-pair
    cube[:, 1::2, ::2] = mixed[:, None, :]-cube[:, ::2, ::2]
    both = np.empty((2*bits, 2*bits), dtype=np.int32)
    both[:, ::2] = mixed
    both[:, 1::2] = np.stack((sizes, len(rows)-sizes), axis=1).ravel()[:, None]-mixed
    cube[:, :, 1::2] = both[:, :, None]-cube[:, :, ::2]
    assert cube.min() >= 0 and np.array_equal(cube, cube.transpose(2, 0, 1))
    return cube


def fourth_support(positive, negative):
    """For each occupied triple cell, find constant later signs."""
    columns = [sum(((row >> j) & 1) << i for i, row in enumerate(positive)) for j in range(48)]
    full = (1 << len(positive))-1
    holes = []
    matched = set()
    for i, j, k in combinations(range(47), 3):
        for a in (0, 1):
            first = columns[i] if a else full ^ columns[i]
            for b in (0, 1):
                pair = first & (columns[j] if b else full ^ columns[j])
                for c in (0, 1):
                    cell = pair & (columns[k] if c else full ^ columns[k])
                    if not cell:
                        assert (i, j, k) in LAWS
                        continue
                    for last in range(k+1, 48):
                        subset = cell & columns[last]
                        if subset and subset != cell:
                            continue
                        if any((u, v, last) in LAWS for u, v in ((i, j), (i, k), (j, k))):
                            continue
                        mask = (1 << i) | (1 << j) | (1 << k) | (1 << last)
                        want = (a << i) | (b << j) | (c << k) | (int(not subset) << last)
                        assert all(row & mask != want for row in positive)
                        matched.update(t for t, row in enumerate(negative) if row & mask == want)
                        holes.append((mask, want))
    feasible = 16*comb(48, 4)-8*len(LAWS)*45
    print("Four signs feasible, holes, matching composites", feasible, len(holes), len(matched))
    return holes


def challenge(mask, want):
    indices = [i for i in range(48) if (mask >> i) & 1]
    print("Hole signs", [(i, -1 if (want >> i) & 1 else 1) for i in indices])
    for d in range(524001, 526001, 2):
        if d % 3 != 1 or g.is_power(d):
            continue
        m = (16*d)**4
        n = m*m+1
        if not g.is_probab_prime(n):
            continue
        z = pow(3, m//2, n)
        values = [w+c*u*3**j for w in (z, z*z % n) for u in (1, m)
                  for j in range(6) for c in (-1, 1)]
        if not all(pow(values[i], (n-1)//2, n) == (n-1 if (want >> i) & 1 else 1)
                   for i in indices):
            continue
        assert fmpz(n).is_prime()
        assert signed_row(m, n, z, True) & mask == want
        print("Regular prime counterexample d", d)
        return
    print("No counterexample in range")


def coverage(cube, rows):
    indices = np.array(list(combinations(range(48), 3)))
    i, j, k = (2*indices).T
    cells = np.stack([cube[i+a, j+b, k+c] for a in range(2) for b in range(2) for c in range(2)])
    assert np.all(cells.sum(axis=0) == len(rows))
    known = {tuple(row) for row in indices[(cells == 0).sum(axis=0) == 4]}
    assert LAWS <= known
    print("Prime rows, rank with constant, occupied, missing feasible, min positive",
          len(rows), rank([r | (1 << 48) for r in rows]), np.count_nonzero(cells),
          138344-np.count_nonzero(cells), cells[cells > 0].min())


@dataclass
class Stratum:
    prime: np.ndarray
    composite: np.ndarray
    positives: int
    negatives: int
    zero_prime: int
    zero_composite: int


def optimize(scores):
    """Choose third question per pair of responses, second per first, then root."""
    third = scores[..., ::2]+scores[..., 1::2]
    pairs = third.max(axis=2)
    second = pairs[:, ::2]+pairs[:, 1::2]
    singles = second.max(axis=1)
    first = singles[::2]+singles[1::2]
    root = 2*int(first.argmax())
    leaves = []
    for i in (root, root+1):
        split = 2*int(second[i].argmax())
        for j in (split, split+1):
            end = 2*int(third[i, j].argmax())
            leaves.extend(((i, j, end), (i, j, end+1)))
    return first.max(), leaves


def direct(rows, weights, bits, depth):
    if depth == 0:
        return max(0, sum(weights[r] for r in rows))
    best = 0
    for bit in range(bits):
        value = 0
        for flag in (0, 1):
            subset = [r for r in rows if (r >> bit) & 1 == flag]
            value += direct(subset, weights, bits, depth-1)
        best = max(best, value)
    return best


def audit(positives, negatives):
    # Include a cross-level relation and an independent coordinate.
    chosen = (0, 1, 24, 13, 43)
    rows = positives[:13]+negatives[:31]
    small = [sum(((r >> b) & 1) << i for i, b in enumerate(chosen)) for r in rows]
    pc = triple_counts(small[:13], len(chosen))
    nc = triple_counts(small[13:], len(chosen))
    for a, b in ((1, 1), (17, 3), (9, 7)):
        weights = Counter()
        for index, row in enumerate(small):
            weights[row] += a if index < 13 else -b
        scores = np.maximum(a*pc-b*nc, 0)
        score, leaves = optimize(scores)
        assert sum(scores[cell] for cell in leaves) == score
        assert score == direct(list(weights), weights, len(chosen), 3)


def totals(data, rare):
    positives = sum(s.positives+s.zero_prime for s in data)
    negatives = sum(s.negatives+s.zero_composite for s in data)
    return positives, negatives if rare else positives+negatives


def best_ratio(data, rare, c, d, optimizer=optimize):
    """Exact fractional optimization by successive linear objectives."""
    p, total = totals(data, rare)
    assert (c+2*d)*total*p < 2**62
    retained, continued = p, total
    tree = None
    iterations = 0
    while True:
        iterations += 1
        cost = c*total+d*continued
        price = d*retained
        new_p = new_q = 0
        new_tree = []
        for s in data:
            gain = np.multiply(s.prime, cost if rare else cost-price, dtype=np.int64)
            gain -= np.multiply(s.composite, price, dtype=np.int64)
            np.maximum(gain, 0, out=gain)
            optimum, leaves = optimizer(gain)
            kept = [cell for cell in leaves if gain[cell] > 0]
            new_tree.append(kept)
            hits = sum(int(s.prime[cell]) for cell in kept)
            misses = sum(int(s.composite[cell]) for cell in kept)
            assert sum(int(s.prime[cell]) for cell in leaves) == s.positives
            assert sum(int(s.composite[cell]) for cell in leaves) == s.negatives
            count = misses if rare else hits+misses
            assert optimum == cost*hits-price*count
            new_p += hits+s.zero_prime
            new_q += count+s.zero_composite+(0 if rare else s.zero_prime)
        delta = cost*new_p-retained*(c*total+d*new_q)
        assert delta >= 0
        if delta == 0:
            ratio = SCALE*total*retained/(p*cost)
            return (retained, continued, round(ratio, 9), iterations), tree
        retained, continued = new_p, new_q
        tree = new_tree


def relative_entropy(data, rare, optimizer=optimize):
    p, total = totals(data, rare)
    result = 0.
    for s in data:
        q = s.composite if rare else s.prime+s.composite
        if np.any((s.prime > 0) & (q == 0)):
            return float("inf")
        ratio = np.ones(s.prime.shape)
        np.divide(s.prime, q, out=ratio, where=s.prime > 0)
        score = s.prime*np.log2(ratio*(total/p))/p
        result += optimizer(score)[0]
        if s.zero_prime:
            zero_q = s.zero_composite+(0 if rare else s.zero_prime)
            if not zero_q:
                return float("inf")
            result += s.zero_prime/p*log2(s.zero_prime*total/(p*zero_q))
    return result


def hurdle(c, d):
    if c+d == SCALE:
        return 0.
    c, d = c/SCALE, d/SCALE
    lo, hi = 0., (1-c)/d
    for _ in range(50):
        q = (lo+hi)/2
        r = c+d*q
        derivative = d*log2(r*(1-q)/(q*(1-r)))+(q-r)*log2(np.e)/(q*(1-q))
        if derivative < 0:
            lo = q
        else:
            hi = q
    return r*log2(r/q)+(1-r)*log2((1-r)/(1-q))


def passes(row, leaves):
    # Even literal indices denote negative signs.
    return any(all(((row >> (literal//2)) & 1) != literal % 2 for literal in leaf)
               for leaf in leaves)


def apply_tree(rows, zeros, tree):
    result = []
    for group, leaves in enumerate(tree, 1):
        negative, positive = rows[group]
        failed, proved = zeros[group]
        retained = sum(passes(row, leaves) for row in positive)+proved
        continued = retained+sum(passes(row, leaves) for row in negative)+failed
        result.append((len(negative)+len(positive)+failed+proved, len(positive)+proved,
                       continued, retained))
    return result


def transfer_report(strata):
    print("Transfer by group (total, positives, continued, retained)", strata)
    n, p, q, r = map(sum, zip(*strata))
    print("Recall, fraction, lift", r/p, q/n, r*n/(p*q))
    for c, d in PRICES:
        print("Transfer C D finite, rare", c, d, SCALE*r/(p*(c+d*q/n)),
              SCALE*r/(p*(c+d*(q-r)/(n-p))))
    # Exact hypergeometric convolution under uniform within-group permutations.
    mass = Counter({0: 1})
    for size, positives, accepted, _ in strata:
        joint = Counter()
        for hits in range(max(0, positives+accepted-size), min(positives, accepted)+1):
            weight = comb(accepted, hits)*comb(size-accepted, positives-hits)
            for old, ways in mass.items():
                joint[old+hits] += ways*weight
        assert joint.total() == mass.total()*comb(size, positives)
        mass = joint
    total = mass.total()
    quantiles = []
    for cutoff in (25, 500, 975):
        cumulative = 0
        for hits in sorted(mass):
            cumulative += mass[hits]
            if 1000*cumulative >= cutoff*total:
                quantiles.append(hits)
                break
    print("Null counts 2.5/50/97.5%, upper p", quantiles,
          sum(ways for hits, ways in mass.items() if hits >= r)/total)


def transfer(tree):
    print("Frozen leaves", tree)
    start = process_time()
    rows, zeros = panel(32, 500001, 524001)
    strata = apply_tree(rows, zeros, tree)
    # Collapse the first optimal tree into one rejected conjunction per stratum.
    for group, mask, wanted in ((1, (1 << 3) | (1 << 33) | (1 << 37), (1 << 3) | (1 << 33)),
                                (2, 1 | (1 << 18) | (1 << 19), 0)):
        for sample in rows[group]:
            assert all(passes(row, tree[group-1]) == (row & mask != wanted) for row in sample)
    transfer_report(strata)
    print("Transfer CPU", round(process_time()-start, 4))


def run():
    print("Information hurdles", [hurdle(c, d) for c, d in PRICES])
    for e, low, high in ((8, 220001, 260001), (16, 260001, 320001)):
        start = process_time()
        rows, zeros = panel(e, low, high)
        print("Generation CPU", round(process_time()-start, 4))
        data = []
        for group, (negative, positive) in rows.items():
            audit(positive, negative)
            pc = triple_counts(positive)
            coverage(pc, positive)
            holes = fourth_support(positive, negative)
            if e == 8 and group == 1:
                only, = holes
                challenge(*only)
            else:
                assert not holes
            data.append(Stratum(pc, triple_counts(negative), len(positive), len(negative),
                                zeros[group][1], zeros[group][0]))
        for rare in (False, True):
            print("Rare", rare, "P/Q", totals(data, rare), "max KL bits", relative_entropy(data, rare))
            for c, d in PRICES:
                summary, tree = best_ratio(data, rare, c, d)
                print("C D, retained, continued, speed, steps", c, d, summary)
                if e == 16 and not rare and c == d:
                    frozen = tree
                    _, _, q, r = map(sum, zip(*apply_tree(rows, zeros, frozen)))
                    assert (r, q) == summary[:2] == (583, 6508)
        print("Whole panel CPU", round(process_time()-start, 4))
    transfer(frozen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and optimizer checks")
    run()
