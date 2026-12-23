"""Check exact and prematurely folded Dirichlet products on the screened power grid."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat
from gmpy2 import powmod, powmod_base_list

from grid_census import YEAR, checked_ms
from grid_heritage_adaptive import D, FIRST, STOP, W
from grid_heritage_density import active, candidates
from grid_heritage_shift import HIGH, screened
from grid_heritage_window import BITS, first_divisors, roots
from grid_strip_holdout import small_primes

M = 2*D
ELL = 13*(1 << 20)+1
END = HIGH+(1 << 37)
PATH = Path(__file__).with_suffix(".bits")
DIGEST = "2921994338c0574819f81b85886e3caac81f80d087d3d8110c1fdc39dfbb5bd6"


def survivors():
    data = PATH.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("The saved mask differs from the verified extension")
    return np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").astype(bool)


def defect(x, ell):
    """(x^ell-x)/ell, including nonunits, in the prime field."""
    value = pow(x, ell, ell**2)-x
    assert value % ell == 0
    return value//ell % ell


def folded(x, k, ell):
    """Coefficient at the unit after reducing the indices modulo M*k first."""
    size = k
    for p, _ in fmpz(k).factor():
        if p != 2:
            size = size//int(p)*(int(p)-1)
    blocks = x*pow(k, -1, ell**2) % ell**2
    return defect(1+blocks*size, ell)*pow(size, -1, ell) % ell


def direct_product(a, b, m, mod):
    """Ordinary index cutoff. At least one factor is at most sqrt(max index)."""
    limit = 1 + m*(len(a)-1)
    result = np.zeros_like(a)
    for i in range((isqrt(limit)-1)//m+1):
        step = 1+m*i
        # Multiply 1+m*i and 1+m*j for every j >= i.
        dest = result[i+step*i::step]
        tail = slice(i, i+len(dest))
        dest += a[i]*b[tail] + b[i]*a[tail]
        dest[0] -= a[i]*b[i]
    return result % mod


def direct_fold(n, m, k, ell):
    """Literal finite multiplication on residues, keeping all diagonal terms."""
    period = m*k
    seq = np.arange(1, n+1, m, dtype=np.int64) % period
    table = np.bincount(seq, minlength=period)
    diagonal = int(sum(int(table[i]) for i in range(period) if pow(i, ell, period) == 1))
    slots = np.outer(np.arange(period), np.arange(period)) % period
    start = table.copy()
    for _ in range(ell-1):
        tmp = np.zeros_like(table)
        np.add.at(tmp, slots, np.outer(table, start))
        table = tmp % ell**2
    value = int(table[1])-diagonal
    assert value % ell == 0
    return value//ell % ell


def ordinary_power(start, m, ell):
    value = start
    exponent = 1
    for bit in bin(ell)[3:]:
        value = direct_product(value, value, m, ell**2)
        exponent *= 2
        if bit == "1":
            value = direct_product(value, start, m, ell**2)
            exponent += 1
    assert exponent == ell
    return value


def reduced():
    m, ell = 4, 53
    labels = [1+36*t**4 for t in range(1, 11)]
    start = np.ones((labels[-1]-1)//m+1, dtype=np.int64)
    value = ordinary_power(start, m, ell)
    exact = [int(value[(n-1)//m]) for n in labels]
    assert exact == [ell*int(fmpz(n).is_prime()) for n in labels]
    print("Exact reduced prime positions", [i+1 for i, v in enumerate(exact) if v])
    for k in (1, 3, 9):
        results = [direct_fold(n, m, k, ell) for n in labels]
        assert results == [folded((n-1)//m, k, ell) for n in labels]
        print("Reduced k, folded values", k, results)
    prime, composite = (1+36*t**4 for t in (28, 45))
    assert fmpz(prime).is_prime() and not fmpz(composite).is_prime()
    assert (prime-composite) % (36*ell**2) == 0
    print("Reduced collision", prime, composite, fmpz(composite).factor())
    # Use a common factor of four in x, so both exact truncations end on block boundaries.
    for t in range(1, 5):
        n = 1+144*t**4
        x = (n-1)//m
        for s in (1, 2):
            prefix = np.zeros(x+1, dtype=np.int64)
            prefix[:x//s] = 1
            marked = (int(ordinary_power(prefix, m, ell)[x])+ell) % ell**2
            assert marked == ell*int(fmpz(n).is_prime())
            for k in (1, 2):
                fast = defect(x//s, ell)*pow(k, -1, ell) % ell
                assert direct_fold((n-1)//s, m, k, ell) == fast


def keys(check_all):
    """Compute x=(N-1)/M mod ell^2 with two base-ell digits, bounded intermediates."""
    scale = pow(W, D, ELL**2)*pow(M, -1, ELL**2) % (ELL**2)
    high_scale, low_scale = divmod(scale, ELL)
    result = np.empty(STOP-FIRST, dtype=np.uint64)
    for start in range(FIRST, STOP, 32_768):
        t = np.arange(start, min(start+32_768, STOP), dtype=np.uint64)
        high, low = np.divmod(t, ELL)
        for _ in range(M.bit_length()-1):
            carry, square = np.divmod(low*low, ELL)
            high = (2*low*high+carry) % ELL
            low = square
        carry, residue = np.divmod(low*low_scale, ELL)
        upper = (low*high_scale + high*low_scale + carry) % ELL
        result[start-FIRST:start-FIRST+len(t)] = upper*ELL+residue
    for i in range(0, len(result), 1021):
        assert int(result[i])*M % ELL**2 == pow(W*(FIRST+i)**2, D, ELL**2)
    if check_all:
        for start in range(FIRST, STOP, 65_536):
            ts = range(start, min(start+65_536, STOP))
            powers = powmod_base_list(list(ts), M, ELL**2)
            direct = np.fromiter((int(a)*scale % ELL**2 for a in powers), np.uint64, len(ts))
            assert np.array_equal(result[start-FIRST:start-FIRST+len(ts)], direct)
    assert sha256(result.astype("<u8", copy=False).tobytes()).hexdigest() == (
        "eec860d8ec06dbd71243cba522e874eb4143797432578e00c60f1c45a436a9d6")
    return result


def pilot(keep):
    """Collect known composite controls inside the 41-bit mask."""
    primes = [p for p in range(HIGH+1, END, M) if fmpz(p).is_prime() and active(W, p)]
    witness = first_divisors(primes)
    excluded = keep & (witness != 0)
    for i in np.flatnonzero(excluded):
        p = primes[int(witness[i])-1]
        assert pow(W*(FIRST+int(i))**2, D, p) == p-1
    print("Pilot active primes, verified composites, still clear", len(primes),
          excluded.sum(), keep.sum()-excluded.sum())
    assert (len(primes), excluded.sum()) == (1121, 12_836)
    assert np.array_equal(keep & ~excluded, survivors())
    return excluded


def rank_check(values, keep, known):
    residues = sorted({pow(W*t*t, D, ELL)*pow(M, -1, ELL) % ELL for t in range(1, 500)})
    assert len(residues) == 13 and FIRST > 3*ELL and STOP < 4*ELL
    choices = [1] + [int(p) for p, _ in fmpz(W).factor() if p != 2]
    rows = []
    for k in choices:
        slope = -pow(k, -1, ELL) % ELL
        row = [folded(r, k, ELL) for r in residues]
        for r, intercept in zip(residues, row):
            for u in (1, 77, ELL-1):
                assert folded(r+u*ELL, k, ELL) == (intercept+slope*u) % ELL
        rows.append(row + [slope])
    assert nmod_mat(rows, ELL).rank() == 14
    total = 0
    size = []
    distinct = []
    denials = []
    dyadic_hits = {s: [] for s in (1, 2, 4, HIGH)}
    collision_count = 0
    tags = values % ELL
    for r in residues:
        mask = tags == r
        live = values[mask & keep]
        total += len(live)
        size.append(len(live))
        distinct.append(len(np.unique(live)))
        bad = np.unique(values[mask & known])
        denials.append(len(bad))
        collision_count += int(np.isin(live, bad, kind="sort").sum()) - int((mask & known).sum())
        # At cutoff (N-1)/s, a folded one requires x/s to equal its Teichmuller lift.
        indices = np.flatnonzero(mask & keep)
        for s, hits in dyadic_hits.items():
            want = s*pow(r*pow(s, -1, ELL) % ELL, ELL, ELL**2) % ELL**2
            hits.extend((indices[live == want]+FIRST).tolist())
    assert total == keep.sum()
    print("Positions in the 13 classes", size)
    print("Distinct keys per class", distinct)
    print("Verified composite keys per class", denials)
    print("Distinct live keys, smallest class, minimum degree", sum(distinct), min(distinct),
          min(denials))
    print("Folded marks by cutoff divisor", dyadic_hits)
    print("Additional positions indistinguishable from a verified composite", collision_count)
    assert (sum(distinct), min(distinct), min(denials), collision_count) == (
        6_182_487, 474_928, 948, 450)
    assert dyadic_hits == {1: [], 2: [45_759_347], 4: [], HIGH: []}
    assert defect(2, ELL)*pow(2, -1, ELL) % ELL == 5_243_653
    a, b = 41_977_918, 47_023_719
    assert keep[a-FIRST] and not known[a-FIRST] and known[b-FIRST]
    assert values[a-FIRST] == values[b-FIRST] == 141_350_070_924_125
    assert pow(W*b*b, D, 2_225_740_972_033) == 2_225_740_972_032
    return dyadic_hits[2][0]


def aliases():
    """Bound an interval containing a composite with every given folded input."""
    q = next(p for p in range(END+1, 2*END, M) if fmpz(p).is_prime() and active(W, p))
    eligible = candidates(D, END)
    active_primes = [p for p in eligible if active(W, p)]
    assert q == 2_336_940_359_681 and all(gcd(q*ELL, p) == 1 for p in eligible)
    bound = sum(((1 << 60)*M+p-1)//p for p in active_primes)
    length = 1 << 37
    losses = (length*bound >> 60) + M*len(active_primes)
    assert losses == 124_555_348_427 < length
    assert STOP+ELL**2*q*length < 1 << 127
    print("Active primes, union bound, maximum excluded, choices",
          len(active_primes), bound/(1 << 60), losses, length)
    root, _ = roots(q)
    start = FIRST + ELL**2*((root-FIRST)*pow(ELL, -2, q) % q)
    for j in range(100):
        t = start+j*ELL**2*q
        if all(pow(W*t*t, D, p) != p-1 for p in eligible):
            assert t > STOP and (t-FIRST) % ELL**2 == 0 and pow(W*t*t, D, q) == q-1
            assert t == 243_549_886_918_842_939_358_901_334
            print("Explicit match for first survivor, t, divisor", t, q)
            return
    raise ArithmeticError("No short example in the first hundred lifts")


def control(available):
    """Test the same cutoff and dyadic fold on labels small enough to prove."""
    from grid_heritage_signal import features, reduced_prime

    ell = 53
    rng = np.random.default_rng(53)
    indices = rng.choice(np.flatnonzero(available), 131_072, replace=False)
    t = (indices+FIRST).astype(np.uint64)
    keep, _ = features(2, 1024, t)
    t = t[keep & (t % ell != 0)]
    assert (1+(W*STOP**2)**2).bit_length() < 10*ell
    keys = np.array([pow(W*int(v)**2, 2, ell**2)*pow(4, -1, ell**2) % ell**2
                     for v in t])
    chosen = np.array([defect(int(x)*pow(2, -1, ell**2), ell) == 0 for x in keys])
    assert len(np.unique(keys % ell)) == 12  # One residue class is eliminated by 53 itself.
    primes = [int(p) for p, _ in fmpz(W).factor()]
    assert all(fmpz(p).is_prime() for p in primes)
    truth = np.array([reduced_prime(int(v), 2, primes) for v in t])
    for v, flag in zip(t[chosen], truth[chosen]):
        assert bool(fmpz(1+(W*int(v)**2)**2).is_prime()) == flag
    print("Reduced labels, primes, selected, prime hits, expected",
          len(t), truth.sum(), chosen.sum(), truth[chosen].sum(), chosen.sum()*truth.mean())
    assert (len(t), truth.sum(), chosen.sum(), truth[chosen].sum()) == (63_597, 3656, 1250, 61)
    good = np.unique(keys[truth])
    bad = np.unique(keys[~truth])
    print("Mixed groups, hits sharing key with composite, composite marks",
          len(np.intersect1d(good, bad)), np.isin(keys[truth], bad).sum(), (chosen & ~truth).sum())
    assert len(np.intersect1d(good, bad)) == 635 and np.isin(keys[truth], bad).all()
    for flag in [True, False]:
        i = int(np.flatnonzero(chosen & (truth == flag))[0])
        print("Example", int(t[i]), keys[i], flag)


def check_pick(t):
    assert survivors()[t-FIRST]
    b = W*t*t
    assert int((D*arb(b).log()/arb(10).log()).floor().unique_fmpz()) == 100_157_249
    count = 0
    for p in range(END+1, 1 << 45, M):
        if fmpz(p).is_prime():
            assert pow(b, D, p) != p-1
            count += 1
    assert count == 515_687
    # Independently sieve the entire progression and test every divisor with GMP.
    flags = np.ones((1 << 45)//M, dtype=bool)
    flags[0] = False
    for p in small_primes(isqrt(1 << 45)):
        if p == 2:
            continue
        first = -pow(M, -1, p) % p
        if 1+M*first == p:
            first += p
        flags[first::p] = False
    assert flags.sum() == 556_258
    for j in np.flatnonzero(flags):
        q = 1+int(j)*M
        assert powmod(b, D, q) != q-1
    print("Additional and total trial primes checked on the pick", count, flags.sum())


def model():
    p = arb.const_euler().exp()*arb(END).log()/(BITS*arb(2).log())
    calls = int((-arb(2).log()/(1-p).log()).ceil().unique_fmpz())
    assert calls == 3_146_479
    years = calls*332_192_492*checked_ms()["checked_ms"]/1000/YEAR
    print("Modeled calls at common cutoff and T4-years", calls, years)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="rebuild the pilot, verify all keys and test the pick")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    assert fmpz(ELL).is_prime() and ELL > 333_295_293//41
    start = process_time()
    reduced()
    keep = screened()
    later = survivors()
    assert not (later & ~keep).any() and later.sum() == 6_279_994
    known = pilot(keep) if args.full else keep & ~later
    values = keys(args.full)
    pick = rank_check(values, keep, known)
    aliases()
    if args.full:
        check_pick(pick)
    control(later)
    model()
    print("Python process CPU seconds", process_time()-start)
