"""Real conic root proposals and conditional short arguments on reused TF64 controls."""

from collections import Counter
from math import gcd, isqrt, prod

from bank_parameter import BANK
from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from root_descent import auxiliaries, dyadic_roots
from root_descent_check import short_root
from root_power import certificate, lift, reduced
from signed_root import factors, run_controls
from structure import primes_through


def parameters(k):
    primes = tuple(p for p, e in factors(2*k) if e % 2)
    return prod(primes), tuple(p for p in primes if p != 2)


def compatible(d, disc, odd):
    ell = abs(d)
    return jacobi(disc, ell) == 1 and all(jacobi(d, p) == 1 for p in odd)


def arguments(n, q, odd, primes, counts):
    """Use only public local signs, with no trial labels at the candidate."""
    for ell in primes:
        counts["inspected"] += 1
        if q % ell == 0:
            counts["ramified"] += 1
            continue
        sign = jacobi(ell, n)
        if not sign:
            counts["nonunit"] += 1
            continue
        if compatible(sign*ell, q*n, odd):
            yield ell


def auxiliary(n, ell, sign, menu, counts):
    for p in menu:
        counts["auxiliary trials"] += 1
        if n % p and jacobi(ell, p) == sign:
            return p
    return None


def convergents(disc, v, modulus, length):
    """Convergents h/y to (±v+sqrt(D))/L give x=v*y∓L*h on the lattice."""
    root = isqrt(disc)
    assert root*root < disc
    for sign in (1, -1):
        p, q = sign*v, modulus
        prev_h, h, prev_y, y = 0, 1, 1, 0
        for _ in range(length):
            digit = (p+root+(q < 0))//q
            prev_h, h = h, digit*h+prev_h
            prev_y, y = y, digit*y+prev_y
            x = v*y-sign*modulus*h
            p = digit*q-p
            q, remainder = divmod(disc-p*p, q)
            assert not remainder and q and y > 0
            yield x, y


def propose(n, exponent, q, odd, ell, menu, field, method, counts):
    sign = jacobi(ell, n)
    assert sign
    d = sign*ell
    if field == "free":
        chosen = auxiliary(n, ell, sign, menu, counts)
        if chosen is None:
            return None
        disc = n*chosen
    else:
        disc = n*q
        if not compatible(d, disc, odd):
            counts["local failure"] += 1
            return None
    nr = auxiliary(n, ell, -1, menu, counts)
    if nr is None:
        return None
    root = short_root(disc % ell, ell, nr)
    known = isqrt((n+1)//q)
    assert known*known*q == n+1
    last_shift = exponent if disc % 8 == 1 else 2 if disc % 4 == 1 else 0
    for power in range(1, 16, 2):
        value, odd_power = lift(disc, ell, root, power, counts)
        for j in range(0, last_shift+1, 2):
            modulus = odd_power << j
            inverse = pow(1 << j, -1, odd_power)
            for residue in dyadic_roots(disc, j):
                for z in (value, -value):
                    offset = (z-residue)*inverse % odd_power
                    v = centered(residue+(offset << j), modulus)
                    counts["orientations"] += 1
                    out = certificate(n, d, disc, v, 1, j, power, odd_power, q, known, counts)
                    if out:
                        return out
                    if method == "basis":
                        vectors = reduced(modulus, v, disc, counts)
                    else:
                        vectors = convergents(disc, v, modulus, 16)
                    for a, c in vectors:
                        counts["extra vectors"] += 1
                        out = certificate(n, d, disc, a, c, j, power, odd_power, q, known, counts)
                        if out:
                            return out
    return None


def literal(n, ell, counts):
    counts["powers"] += 1
    x = pow(ell, (n+1)//4, n)
    return (x*x-ell*jacobi(ell, n)) % n == 0


def profile(cases, menu, primes):
    for field in ("near", "free", "filtered"):
        totals = Counter()
        examples = {}
        for n, (e, k) in cases.items():
            q, odd = parameters(k)
            fs = factors(n)
            bank = BANK
            if field == "filtered":
                source = arguments(n, q, odd, primes, totals)
                bank = [next(source) for _ in BANK]
            for ell in bank:
                d = jacobi(ell, n)*ell
                key = "+" if d > 0 else "-"
                totals["requests "+key] += 1
                if field != "free":
                    totals["public "+key] += compatible(d, n*q, odd)
                eligible = all(jacobi(d, p) == 1 for p, _ in fs)
                totals["unit at N "+key] += eligible
                for method in ("basis", "cf"):
                    out = propose(n, e, q, odd, ell, menu, field, method, Counter())
                    if out:
                        assert eligible
                        if len(fs) == 1:
                            x, y = out
                            u = pow(ell, (n+1)//4, n)
                            assert (x-y*u) % n == 0 or (x+y*u) % n == 0
                            totals[method+" prime"] += 1
                        totals[method+" "+key] += 1
                    elif eligible:
                        examples.setdefault(method, (n, ell, q))
        print("full grid", field, dict(totals), "first eligible misses", examples)


def benchmark():
    times = Counter()
    with timed(times, "pool"):
        cases = pool()
    with timed(times, "trial"):
        trial = primes_through(997)
    with timed(times, "menu"):
        menu = auxiliaries()
    with timed(times, "stream"):
        primes = [p for p in primes_through(509) if p >= 17]
    run_controls(cases, "uniform", lambda n, c: True, times["pool"])
    run_controls(cases, "TF997", lambda n, c: all(n == p or n % p for p in trial),
                 times["pool"]+times["trial"])
    for field, methods in (("near", ("powers", "basis", "cf")),
                           ("free", ("basis", "cf")),
                           ("filtered", ("powers", "basis", "cf", "fallback"))):
        for method in methods:
            def keep(n, counts):
                exponent, k = cases[n]
                q, odd = parameters(k)
                source = arguments(n, q, odd, primes, counts) if field == "filtered" else iter(BANK)
                for _ in BANK:
                    ell = next(source, None)
                    if ell is None:
                        counts["out of arguments"] += 1
                        return False
                    counts["requests"] += 1
                    if method == "powers":
                        if not literal(n, ell, counts):
                            return False
                        continue
                    out = propose(n, exponent, q, odd, ell, menu, field, method, counts)
                    if not out and (method != "fallback" or not literal(n, ell, counts)):
                        return False
                return True

            setup = times["pool"]+(times["stream"] if field == "filtered" else 0)
            if method != "powers":
                setup += times["menu"]
            run_controls(cases, field+" "+method, keep, setup)
    print("setup", dict(times))
    profile(cases, menu, primes)


if __name__ == "__main__":
    benchmark()
