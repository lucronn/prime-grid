"""Joint divisor witnesses and square dilations for the doubled grid's first probe."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time
import zlib

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_run_inverse import theta
from grid_scalar_double import (FIRST, POWER, SIEVE_HASH, PARITY_HASH, SIZE,
                                compile_native, ratio)
from grid_strip_holdout import small_primes
from grid_read_square import WITNESSES as SQUARE_WITNESSES
from proth_cm58wraplogarchive import ARTIN, SHIFT, WALK, CM, WITNESSES, mersenne
from proth_cm58wraplogreuse import PAIRED_SHA, TAG, proth_root
from proth_eta import COUNT, EXPONENT, HERE, LIMIT
from proth_eta_band import BAND, RECORD_DIGEST
from proth_eta_band31 import FILE as BAND31, DIGEST as SHA31
from proth_eta_band34 import FILE as BAND34, DIGEST as SHA34
from proth_eta_products import EXTRA_PRIMES, even_parity
from sieve import BASE

CACHE = Path(__file__).with_suffix(".bits.z")
DIGEST = "fdea6f8e2dbb35daa124eb2094f88b71ef66c824381dc97507d19a2104373f3e"
CERTIFICATES = "13028f68d62412f1929c852861f921c48084b94a8dd7b1f6a2eb9d766675d201"
RESIDUAL = "ee7fb3122d2859d4d745dd932ff7bb8fe461371230710758787f74e65f39606a"
BOUND = 217_733
WITNESS_TESTS = tuple((p, pow(2, EXPONENT-1, p), frozenset(x*x % p for x in range(p)))
                      for p in small_primes(89) if p >= 5)


def root(modulus):
    return (-pow(2, 1-EXPONENT, modulus)-1)*pow(3, -1, modulus) % modulus


def radicals(labels):
    """Product of the small primes whose squares divide each selected number."""
    result = np.ones(len(labels), dtype=np.uint64)
    present = np.zeros(FIRST+1, bool)
    present[labels] = True
    for p in small_primes(BOUND):
        if p <= 3:
            continue
        square = p*p
        start = root(square)
        if start > FIRST:
            continue
        hits = start+square*np.flatnonzero(present[start::square])
        if not len(hits):
            continue
        assert (1+(3*start+1)*pow(2, EXPONENT-1, square)) % square == 0
        positions = labels.searchsorted(hits)
        assert int(result[positions].max())*p < 1 << 64
        result[positions] *= p
    return result


def divisors(r):
    """Nonunit squarefree divisors."""
    values = [1]
    for p, e in fmpz(r).factor():
        assert e == 1
        values += [v*int(p) for v in values]
    return values[1:]


def minimum_dilations(profiles):
    """Solve the subset-incidence equations, enumerating only nonpivot columns."""
    rows = {r: divisors(r) for r in profiles}
    columns = {d for values in rows.values() for d in values}
    free = sorted(columns-set(rows))
    costs = Counter()
    best = None
    for pick in range(1 << len(free)):
        chosen = {d for j, d in enumerate(free) if (pick >> j) & 1}
        for r, ds in rows.items():
            if len(chosen.intersection(ds)) % 2 == 0:
                chosen.add(r)
        costs[len(chosen)] += 1
        candidate = tuple(sorted(chosen))
        if best is None or (len(candidate), candidate) < (len(best), best):
            best = candidate
    assert all(len(set(best).intersection(ds)) % 2 for ds in rows.values())
    print("Profiles, effective columns, free columns", len(rows), len(columns), free)
    print("Solutions by number of added terms", sorted(costs.items()))
    return best


def verify_dilations(chosen):
    """An odd p-adic valuation changed by a dilation needs p^3 dividing N."""
    tests = [(s, pow(2, EXPONENT-1, s), {x*x % s for x in range(s)})
             for s in small_primes(313) if s > 3]
    primes = {int(p) for d in chosen for p, _ in fmpz(d).factor()}
    checks = 0
    for p in sorted(primes):
        if p % 24 != 17:
            continue
        for u in range(root(p**3), FIRST+1, p**3):
            assert any(p*(1+(3*u+1)*b) % s not in sq for s, b, sq in tests)
            checks += 1
    print("Selected primes and verified cube multiples", len(primes), checks)


def square_filter(labels):
    """Return the retained u array and the extra dilations, excluding the unit."""
    labels = np.asarray(labels, dtype=np.int64)
    assert labels.ndim == 1 and np.all(labels[1:] > labels[:-1])
    assert not len(labels) or (labels[0] >= 0 and labels[-1] <= FIRST)
    profile = radicals(labels)
    groups = np.unique(profile[profile > 1]).tolist()
    chosen = minimum_dilations(groups)
    verify_dilations(chosen)
    retained = labels[profile == 1]
    print("Changed read, canceled and retained", len(labels)-len(retained), len(retained))
    return retained, chosen


def check_floor(labels):
    """Relax a large prime-square test to an arbitrary one-label correction."""
    multiplicity = Counter(radicals(labels).tolist())
    multiplicity.pop(1, None)
    columns = sorted({d for r in multiplicity for d in divisors(r)})
    assert len(columns) == 308 and BOUND**2 > FIRST
    switches = []
    for r in columns:
        # Toggling every multiple of r changes only the constraint at r.
        mask = sum(1 << i for i, d in enumerate(columns) if d % r == 0)
        if multiplicity[r] < mask.bit_count():
            switches.append((mask, multiplicity[r]))
    assert len(switches) == 16
    states = [((1 << len(columns))-1, 0)]
    for mask, cost in switches:
        states += [(bits ^ mask, fee+cost) for bits, fee in states]
    assert min(bits.bit_count() for bits, fee in states if fee == 0) == 300
    best = min((bits.bit_count()+fee, fee) for bits, fee in states)
    assert best == (289, 12)
    print("Relaxed optimum and singleton charges", *best)


def prefix_support(folder):
    """Only the first 6,989,132 bits of the parent's translation kernel are needed."""
    size = 64*(FIRST//64+1)
    exe = compile_native(folder, "grid_scalar_wave")
    bits = run([exe, str(size), str(POWER)], capture_output=True, check=True).stdout
    data = np.unpackbits(np.frombuffer(bits, np.uint8), bitorder="little")
    assert len(data) == size
    support = data[:FIRST+1][::-1]
    assert int(support.sum()) == 3_250_980
    return support


def verify_cache(folder, support, cached):
    """Optional reproduction of the two archived masks at their original limit."""
    exe = compile_native(folder, "proth_eta", "-DDOUBLE_GRID")
    raw = run([exe, "--powers"], capture_output=True, check=True).stdout
    trial, possible = np.frombuffer(raw, np.uint8).reshape(2, SIZE//8)
    assert sha256(trial).hexdigest() == SIEVE_HASH
    assert sha256(possible).hexdigest() == PARITY_HASH
    first = np.unpackbits(possible[:FIRST//8+1], bitorder="little")[:FIRST+1] & support
    ordinary = np.unpackbits(trial[:FIRST//8+1], bitorder="little")[:FIRST+1]
    data = np.packbits(first, bitorder="little").tobytes()
    data += np.packbits(ordinary[first != 0], bitorder="little").tobytes()
    assert data == cached


def first_masks(rebuild=False):
    """Cache order: the first support after parity sieving, then trial flags on it."""
    cached = zlib.decompress(CACHE.read_bytes())
    assert sha256(cached).hexdigest() == DIGEST
    with TemporaryDirectory() as folder:
        support = prefix_support(folder)
        if rebuild:
            verify_cache(folder, support, cached)
    packed = np.frombuffer(cached, np.uint8)
    nbytes = FIRST//8+1
    left = np.unpackbits(packed[:nbytes], bitorder="little")[:FIRST+1]
    assert int(left.sum()) == 309_023 and np.all(left <= support)
    ordinary = np.zeros(FIRST+1, bool)
    ordinary[left != 0] = np.unpackbits(packed[nbytes:], bitorder="little", count=int(left.sum()))
    assert int(ordinary.sum()) == 281_718
    return left, ordinary


def prior_mask(left):
    """Replay the old odd-label exclusions before looking for additional ones."""
    active = left.copy()
    for path, check in ((BAND, RECORD_DIGEST), (BAND31, SHA31), (BAND34, SHA34)):
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == check
        if path == BAND34:
            entries = np.frombuffer(raw, "<u8")
            t, q = entries % COUNT, entries // COUNT
        else:
            t, q = np.frombuffer(raw, "<u4").reshape(-1, 2).T
        selected = np.flatnonzero(2*t+1 <= FIRST)
        for i in selected[active[2*t[selected]+1] != 0].tolist():
            even_parity(int(t[i]), int(q[i]))
            active[2*t[i]+1] = 0
    for t, _, q in SQUARE_WITNESSES:
        even_parity(t, q)
        active[2*t+1] = 0
    assert (int(active.sum()), int(active[1::2].sum())) == (286_169, 120_208)
    return active


def project(h, q, active):
    """For q above the sieve cutoff there is at most one relevant multiplier."""
    assert 3*FIRST+1 < LIMIT and q.min() > LIMIT
    keep = (h <= 3*FIRST+1) & (h % 3 == 1)
    pos = np.flatnonzero(keep)
    return pos[active[h[pos]//3] != 0]


def paired_records(active):
    raw = (HERE/"paired_band.u32le").read_bytes()
    assert sha256(raw).hexdigest() == PAIRED_SHA
    rows = np.frombuffer(raw, dtype="<u4").reshape(-1, 2)
    out = set()
    for k in range(0, len(rows), 1 << 15):
        block = rows[k:k+(1 << 15)]
        rec, q = block[block[:, 1] > LIMIT].T.astype(np.uint64)
        if not len(q):
            continue
        plus = rec >= TAG
        r = q-2*(BASE+6*rec) % q
        r[plus] = proth_root(rec[plus]-TAG, q[plus])
        h = 2*r % q
        use = project(h, q, active)
        out.update(zip((h[use]//3).tolist(), q[use].tolist()))
    return out


def historical_records(active):
    out = set()
    for p, q in mersenne():
        # At most 44 bits. Split the square after bit 12 to avoid overflow.
        assert q.max() < 1 << 44
        x = np.ones_like(q)
        for bit in bin(EXPONENT-1)[2:]:
            a, b = x >> 12, x & 4095
            tmp = (((a*a % q) << 12)+2*a*b) % q
            x = ((tmp << 12)+b*b) % q
            if bit == "1":
                x = (x+(x & 1)*q) >> 1
        h = q-x
        for i in project(h, q, active):
            prime, exponent = int(q[i]), int(p[i])
            assert fmpz(exponent).is_prime() and pow(2, exponent, prime) == 1
            out.add((int(h[i])//3, prime))
    return out


def explicit_records(active):
    hits = list(WITNESSES.items())+ARTIN+SHIFT+WALK+CM
    for q in EXTRA_PRIMES:
        h = -pow(2, -EXPONENT, q) % q
        assert h % 3 == 2
        hits.append((h//3, q))
    return {(2*t+1, q) for t, q in hits if 2*t+1 <= FIRST and active[2*t+1]}


def verify(u, q):
    """Verify q || N and, when necessary, prove N/q nonsquare by a Legendre symbol."""
    u, q = int(u), int(q)
    assert LIMIT < q and fmpz(q).is_prime()
    h = 3*u+1
    square = q*q
    value = (1+h*pow(2, EXPONENT-1, square)) % square
    assert value and value % q == 0
    if q % 24 != 17:
        return 0
    for p, power, residues in WITNESS_TESTS:
        if q*(1+h*power) % p not in residues:
            return p
    raise AssertionError((u, q))


def fresh(active):
    paired = paired_records(active)
    historic = historical_records(active)
    extra = explicit_records(active)
    assert (len(paired), len(historic), len(extra)) == (485, 122, 2)
    records = sorted(paired | historic | extra)
    assert sha256(np.asarray(records, "<u8")).hexdigest() == CERTIFICATES
    tests = [verify(u, q) for u, q in records]
    assert (len(records), len(tests)-tests.count(0), max(tests)) == (607, 86, 19)
    selected = sorted({u for u, _ in records})
    assert len(selected) == 605 and sum(u % 2 == 0 for u in selected) == 569
    assert all(active[u] for u in selected)
    result = active.copy()
    result[selected] = 0
    assert int(result.sum()) == 285_564
    assert sha256(np.packbits(result, bitorder="little")).hexdigest() == RESIDUAL
    print("Distinct factors, labels, remaining", len(records), len(selected), int(result.sum()))
    print("Records above 34 bits", [(u, q) for u, q in records if q > 1 << 34])
    return result, records


def small(chosen):
    """Compare a single weighted theta product to independent divisor counts."""
    changed = cases = 0
    for m, n, v in ((5, 210, 31), (7, 254, 13), (9, 127, 5)):
        b = 1 << (m-1)
        target = 1+b*(3*n+2+3*v)
        w = theta(target)
        w3 = [0]*(target+1)
        for a in range(1, isqrt(target//3)+1):
            if a % 3:
                w3[3*a*a] = 1
        kernel = w.pow_trunc(b, target+1).mul_low(
            nmod_poly(w3, 2).pow_trunc(v*b, target+1), target+1)
        p = w.pow_trunc(17, target+1)+w.pow_trunc(20, target+1)
        weights = ratio(n+1).mul_low(theta(n+1).right_shift(1).pow_trunc(v, n+1), n+1)
        for dilations in ((1,), (1, *chosen)):
            series = np.zeros(target+1, np.uint8)
            for d in dilations:
                if 17*d*d > target:
                    break
                series[::d*d] ^= np.array([int(p[i]) for i in range(target//(d*d)+1)], np.uint8)
            direct = 0
            for u in range(n+1):
                number = 1+b*(3*u+1)
                bit = 0
                for d in dilations:
                    if d*d > number:
                        break
                    if number % (d*d) == 0:
                        tau = prod(e+1 for _, e in fmpz(number//(d*d)).factor())
                        bit ^= (tau//2) & 1
                assert bit == series[number]
                changed += bit != int(p[number])
                direct ^= bit & int(weights[n-u])
                cases += 1
            product = nmod_poly(series.tolist(), 2).mul_low(kernel, target+1)
            assert direct == product[target]
    assert changed
    print("Checked scaled inputs and changed bits", cases, changed)


def unresolved(verify_cache=False, *, with_trial=False):
    """Sorted unresolved u labels, optionally with the full first-probe trial mask."""
    first, ordinary = first_masks(verify_cache)
    active, _ = fresh(prior_mask(first))
    labels = np.flatnonzero(active)
    return (labels, ordinary) if with_trial else labels


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify-cache", action="store_true",
                        help="Also rerun the complete existing 28-bit trial sieve")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    labels, ordinary = unresolved(args.verify_cache, with_trial=True)
    retained, chosen = square_filter(labels)
    assert np.array_equal(retained, labels[ordinary[labels]])
    check_floor(labels)
    assert (len(retained), len(chosen)) == (258_346, 300)
    assert sha256(np.asarray(chosen, "<u4")).hexdigest() == (
        "464ed47fa4862e19dcdb7c83c76459bdc01270c1a0b011f0128229ed81389fb1")
    small(chosen)
    print("CPU seconds excluding subprocesses", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
