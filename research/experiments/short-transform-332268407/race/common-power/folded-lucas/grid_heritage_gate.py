"""Small rational seeds for a one-doubling exclusion on the quartic grid."""

from hashlib import sha256
from math import gcd
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import gmpy2 as g
from flint import fmpz

from grid_heritage_supply import H, LIMIT, S
from grid_reuse_construct import affine_mul

BOUND = 2*LIMIT
HEIGHT = 512


def norm(a, b):
    value = (a*a - b*b)**2 + 4*a**4
    return value // 4 if a % 2 and b % 2 else value


def coefficient(modulus):
    return pow(2, H, modulus) * (pow(2, S, modulus) - 1) % modulus


def seed_sign(a, b, v):
    odd = abs(a*b*(a*a-b*b))
    odd //= odd & -odd
    value = 1 + pow(coefficient(odd)*v, 4, odd)
    return g.jacobi(value, odd)


def seed_trials():
    """All eligible prime divisors above the bound for this finite box."""
    assert 5*HEIGHT**4 < BOUND**2
    trials = {}
    for a in range(1, HEIGHT+1):
        for b in range(1, HEIGHT+1):
            if a == b or gcd(a, b) > 1:
                continue
            value = norm(a, b)
            # A possible trial prime is 1 mod 8 and its cofactor is below 1280.
            for k in range(value % 8, (value-1)//BOUND + 1, 8):
                if value % k:
                    continue
                q = value // k
                if fmpz(q).is_prime():
                    trials.setdefault(q, []).append((a, b, k))
                    break
    return trials


def hits(q, a, b):
    i = (a*a - b*b)*pow(2*a*a, -1, q) % q
    assert q % 8 == 1 and i*i % q == q-1
    r = int(fmpz(i).sqrtmod(q))*pow(coefficient(q), -1, q) % q
    # Independently enumerate both sign pairs via a nonresidue and GMP powers.
    base = 2
    while g.jacobi(base, q) == 1:
        base += 1
    u = g.powmod(base, (q-1)//8, q)
    inv = g.invert(g.powmod(2, S+H, q)-g.powmod(2, H, q), q)
    assert {(r*w) % q for w in (1, -1, i, -i)} == {
        int(inv*u**k % q) for k in (1, 3, 5, 7)}
    for root in (r, r*i % q):
        v = root if root % 2 else q-root
        if v < LIMIT and v % 3:
            y = (pow(2, S+H, q) - pow(2, H, q))*v
            assert pow(y, 4, q) == q-1
            yield v


def earlier_survivors(values):
    """Recreate the previous sieve and read membership only for new strikes."""
    source = Path(__file__).with_name("grid_heritage_supply.cpp").read_text()
    kernels = source[:source.index("int main()")]
    main = """
int main() {
    constexpr Word stop = 2*limit;
    std::vector<bool> trial(stop/8, true);
    for (Word d = 3; d*d < stop; d += 2)
        for (Word j = (d*d-1)/8; j < trial.size(); j += d) trial[j] = false;
    std::vector<bool> live(limit/2, true);
    for (Word j = 1; j < live.size(); j += 3) live[j] = false;
    Word count = 0;
    for (Word j = 1; j < trial.size(); ++j) {
        if (!trial[j]) continue;
        strike(live, 8*j+1);
        ++count;
    }
    report(live, stop, count, 0);
    Word v;
    while (std::scanf("%u", &v) == 1)
        if (live[v/2]) std::printf("%u\\n", v);
}
"""
    with TemporaryDirectory() as directory:
        program = Path(directory) / "previous"
        run(["clang++", "-O3", "-std=c++17", "-x", "c++", "-", "-o", program],
            input=kernels + main, text=True, check=True)
        result = check_output([program], text=True, input=" ".join(map(str, values)))
    summary, *kept = result.splitlines()
    assert summary.split()[:3] == [str(BOUND), "3657088", "6932549"]
    assert summary.split()[-2:] == ["465255793382247", "76915a6afb8317aa"]
    return set(map(int, kept))


def experiment():
    trials = seed_trials()
    scale = 1 << 72
    upper = sum((4*scale + q-2)//(q-1) for q in trials)
    print("finite-box upper probability", upper/scale)
    direct, selected, prime_values = {}, {}, set()
    for q, seeds in trials.items():
        a, b, _ = seeds[0]
        for v in hits(q, a, b):
            direct[v] = q
            for a, b, k in seeds:
                assert norm(a, b) == k*q
                x = a*pow(b, -1, q) % q
                assert affine_mul((x, 1), 2, x**3-x, q)[0] == q-x
                if k == 1:
                    prime_values.add(v)
                if seed_sign(a, b, v) == (1 if v % 5 else -1):
                    selected[v] = (q, a, b, k)
    live = earlier_survivors(direct)
    gated = live.intersection(selected)
    print("trial primes, prime values", len(trials),
          sum(any(k == 1 for a, b, k in seeds) for seeds in trials.values()))
    print("raw hits, gated, prime values", len(direct), len(selected), len(prime_values))
    print("new hits, gated, prime values", len(live), len(gated), len(live & prime_values))
    print("examples (v,q,a,b,k)", [(v, *selected[v]) for v in sorted(gated)[:3]])
    records = [(v, direct[v]) for v in sorted(live)]
    body = "".join(f"{v},{q}\n" for v, q in records)
    digest = sha256(body.encode("ascii")).hexdigest()
    assert (len(trials), len(live), len(gated), len(live & prime_values)) == (26205, 406, 198, 117)
    assert digest == "33f037eb0070273fa1520362f8dfacf59263c229d2dbdafccb5bf59613d56efb"
    print("new hit digest", digest)
    return records


def reciprocal_bound():
    """Upward-rounded bound for the infinite list of prime values."""
    scale, cutoff = 1 << 72, 1 << 16
    units = 0
    for j in range(2, cutoff+1):
        fourth = j**4
        # Lower bounds for q-1 in the four parity and size cases.
        estimates = ([4*fourth//5-1, fourth//5-1, fourth-1]
                     if j % 2 else [4*fourth-1])
        for bound in estimates:
            lower = max(BOUND, bound)
            units += (j//2)*((4*scale + lower-1)//lower)
    units += 24*scale//cutoff**2
    assert units*1_000_000 < 295*scale
    print("upper probability, expected exclusions", units/scale, units*6_932_549/scale)


def controls():
    primes = roots = split = 0
    for f in range(2, 2049, 2):
        n = f**4+1
        for sign in (-1, 1):
            z = pow(1+sign*2*f*f, -1, n)
            predicted = 1 if f*f % 5 in (0, -sign % 5) else -1
            assert g.jacobi(z, n) == predicted
        if not fmpz(n).is_prime():
            continue
        primes += 1
        split += f % 5 == 0
        for sign in (-1, 1):
            z = pow(1+sign*2*f*f, -1, n)
            if g.jacobi(z, n) != 1:
                continue
            a = int(fmpz(z).sqrtmod(n))
            d = a**3-a
            assert g.jacobi(d, n) == g.jacobi(5, n)
            assert affine_mul((a, 1), 5, d, n) is None
            assert (5*a**4 - 2*a*a + 1) % n == 0
            roots += 2
    assert roots == 2*(primes+split)
    print(f"{primes=} {split=} {roots=}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    controls()
    reciprocal_bound()
    experiment()
