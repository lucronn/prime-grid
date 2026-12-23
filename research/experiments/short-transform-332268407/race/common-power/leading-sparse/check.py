"""Verify the cubic test, orbit identities, and a small prize-size sieve."""

from math import gcd, prod
import json

from flint import arb, ctx, fmpz


def cubic_controls():
    counts = []
    for ell in range(1, 14):
        f = 3 ** ell
        tested = primes = 0
        for u in range(1, 513, 2):
            if u * u + u >= f:
                break
            x = f * u
            n = x * x - x + 1
            prime = bool(fmpz(n).is_prime())
            assert (pow(2, (n - 1) // 3, n) == n - x) == prime
            tested += 1
            primes += int(prime)
        counts.append({"L": ell, "inputs": tested, "primes": primes})
    return counts


def orbit_check(b, d):
    x = pow(b, d)
    n = x * x - x + 1
    order = 12 * d
    z = pow(b, d // 2, n)
    # b = 3 * root^2 in these small checks.
    root, remainder = fmpz(b // 3).sqrtrem()
    assert remainder == 0
    g = int(root) * (z + pow(z, -1, n)) % n
    assert g * g % n == b % n
    factors = fmpz(n).factor()
    totient = n
    for p, exponent in factors:
        p = int(p)
        assert (p - 1) % order == 0 and pow(g, order, p) == 1
        assert all(pow(g, order // prime, p) != 1 for prime in (2, 3))
        totient = totient // p * (p - 1)
    assert bool(totient // order % 2) == (len(factors) == 1)
    assert (n - 1) % (2 * order) == order
    if n <= 200_000:
        k = (n - 1) // order
        seen = set()
        units = 0
        for a in range(1, n):
            if a in seen:
                continue
            orbit = {a * pow(g, j, n) % n for j in range(order)}
            assert len(orbit) == order and not (orbit & seen)
            seen.update(orbit)
            units += int(gcd(a, n) == 1)
        assert units == totient // order
        for j in range(order):
            assert sum(gcd(a, n) == 1 for a in range(j * k + 1, (j + 1) * k + 1)) == units
        return {"b": b, "D": d, "N": n, "orbits": k, "unit_orbits": units}
    return None


def controls():
    rows = cubic_controls()
    checks = 0
    explicit = []
    for d, roots in [(4, range(1, 20, 2)), (8, range(1, 8, 2)), (16, [1])]:
        for r in roots:
            record = orbit_check(3 * r * r, d)
            checks += 1
            if record:
                explicit.append(record)
    return {"cubic": rows, "inputs": sum(row["inputs"] for row in rows),
            "primes": sum(row["primes"] for row in rows),
            "orbit_factorizations": checks, "explicit_orbits": explicit}


def screen():
    s, t = 19, 149
    d = 1 << s
    width = 128
    first = 1_374_619_003_989
    last = first + 2 * (width - 1)
    base = 3 ** t
    assert base > 27 * last ** 4
    ctx.prec = 192
    log_ten = arb(10).log()
    lower = arb(base * first * first - 1).log() * (2 * d) / log_ten
    upper = arb(base * last * last).log() * (2 * d) / log_ten
    assert lower > 100_000_000 and upper < 100_000_001

    modulus = 12 * d
    cutoff = 1 << 36
    trial = [p for p in range(modulus + 1, cutoff + 1, modulus) if fmpz(p).is_prime()]
    product = prod(trial)
    roots = [(p, pow(base, d, p)) for p in trial]
    eliminated = []
    survivors = []
    for w in range(first, last + 1, 2):
        for p, multiplier in roots:
            x = multiplier * pow(w, 2 * d, p) % p
            if (x * x - x + 1) % p == 0:
                eliminated.append([w, p])
                break
        else:
            survivors.append(w)
    # Independently compute X by one powering modulo the whole prime product.
    checked = survivors[:3] + [w for w, _ in eliminated[:3]]
    for w in checked:
        x = pow(fmpz(base * w * w), d, fmpz(product))
        factor = gcd(int(x * x - x + 1), product)
        assert (factor == 1) == (w in survivors)
    assert survivors and eliminated
    return {"s": s, "t": t, "L": t * d, "D": d, "w_first": first, "w_last": last,
            "w_step": 2, "digits": 100_000_001, "log10_lower": str(lower),
            "log10_upper": str(upper), "prime_progression_step": modulus, "bound": cutoff,
            "trial_primes": len(trial), "inputs": width, "survivors": len(survivors),
            "first_survivor": survivors[0], "eliminated_with_divisor": eliminated,
            "prime_product_cross_checks": checked}


if __name__ == "__main__":
    print(json.dumps({"controls": controls(), "screen": screen()}, indent=2))
