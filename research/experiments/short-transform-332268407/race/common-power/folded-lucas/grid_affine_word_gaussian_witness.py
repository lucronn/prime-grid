"""Produce and verify a marked elliptic primality certificate for Gaussian descendants."""
from math import gcd
from statistics import median
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_affine_word_gaussian_orbit import A, B, P, label
from grid_reuse_construct import add_x, affine_add, affine_mul, double_x


def lengths(h, parent):
    """Odd r=2k+1 above h/2, or exactly h/2 under the stronger size guard."""
    k = (h+2)//4
    if h % 4 == 2 and parent >= 61 and h//2 > parent.bit_length():
        k -= 1
    return h-1-k, k


def orientation(a, b, h, n):
    """Use the root of -1 at which 1 + 2^h(a+bi) vanishes."""
    if gcd(b, n) != 1:
        return None
    return -(1+(a << h))*pow(b << h, -1, n) % n


def finite_x(pair, n):
    x, z = pair
    if gcd(z, n) != 1:
        return None
    return x*pow(z, -1, n) % n


def produce(a, b, h, seed):
    """Project the seed to the required two-primary depth. A proposal may fail."""
    n = mpz(label(h, a, b))
    i = orientation(a, b, h, n)
    if i is None:
        return None
    steps, _ = lengths(h, a*a+b*b)
    point = mpz(seed), mpz(1)
    for _ in range(steps):
        point = double_x(point, n)
    x, z = point
    # x([1+i]Q)=(x(Q)^2-1)/(2i x(Q)) on the normalized twist.
    return finite_x(((x+z)*(x-z) % n, 2*i*x % n*z % n), n)


def coordinates(t, scalar, n):
    """Return x([scalar]V) and 2*d*y(V)*y([scalar]V) on d*y^2=x^3-x."""
    left = t, mpz(1)
    right = double_x(left, n)
    for bit in bin(abs(scalar))[3:]:
        middle = add_x(left, right, t, n)
        if bit == "0":
            left, right = double_x(left, n), middle
        else:
            left, right = middle, double_x(right, n)
    x = finite_x(left, n)
    neighbor = finite_x(right, n)
    if x is None or neighbor is None:
        return None
    # Chord identity including the tangent case at scalar one.
    cross = (x**3-x+t**3-t-(neighbor+x+t)*(x-t)**2) % n
    return x, cross if scalar > 0 else -cross % n


def marked(t, a, b, i, n):
    """Check [a+bi]V=(0,0), including the oriented ordinate equality."""
    if t is None or gcd(t*(t*t-1), n) != 1:
        return False
    first = coordinates(t, a, n)
    second = coordinates(t, b, n)
    if first is None or second is None:
        return False
    x, dx = first
    y, dy = second
    return (x*y-1) % n == 0 and (i*dy % n*x*x+dx) % n == 0


def verify(a, b, h, witness):
    """True certifies primality. False only rejects this particular witness."""
    parent = a*a+b*b
    if h < 3 or not a or not b or parent < 29 or not fmpz(parent).is_prime():
        return False
    if witness is None:
        return False
    n = mpz(label(h, a, b))
    i = orientation(a, b, h, n)
    if i is None or not 1 < witness < n-1 or gcd(witness**3-witness, n) != 1:
        return False
    _, steps = lengths(h, parent)
    point = mpz(witness), mpz(1)
    for _ in range(steps):
        point = double_x(point, n)
    return marked(finite_x(point, n), a, b, i, n)


def affine_control(a, b, h, seed, witness):
    """Check the proposal and its terminal relation via the independent group law."""
    n = label(h, a, b)
    assert fmpz(n).is_prime()
    d = (seed**3-seed) % n
    i = int(orientation(a, b, h, n))
    start, finish = lengths(h, a*a+b*b)
    point = affine_mul((seed, 1), 1 << start, d, n)
    x, y = point
    point = affine_add(point, (-x % n, i*y % n), d, n)
    assert point[0] == witness
    terminal = affine_mul(point, 1 << finish, d, n)
    t, w = terminal
    components = []
    for scalar in (a, b):
        x, y = affine_mul(terminal, abs(scalar), d, n)
        if scalar < 0:
            y = -y % n
        assert coordinates(mpz(t), scalar, mpz(n)) == (x, 2*d*w*y % n)
        components.append((x, y))
    first, (x, y) = components
    assert affine_add(first, (-x % n, i*y % n), d, n) == (0, 0)
    assert not marked(mpz(t), a, b, -i, mpz(n))
    assert not verify(a, b, h, affine_add(point, point, d, n)[0])
    missing = affine_mul(point, a*a+b*b, d, n)
    assert not verify(a, b, h, missing[0])


def positive_controls():
    tested = 0
    for a, b, shifts in ((5, 2, (9, 21)), (2561, 1024, (121, 277)),
                         (90923, 128, (79, 115)), (41783, 524288, (99, 151))):
        for h in shifts:
            n = label(h, a, b)
            witness = produce(a, b, h, 7)
            assert verify(a, b, h, witness)
            assert verify(a, -b, h, witness)
            assert not verify(a, b, h, (witness+1) % n)
            affine_control(a, b, h, 7, witness)
            if h == 9:
                print("Small prime, witness, generation and verification doubles",
                      n, witness, lengths(h, a*a+b*b))
            tested += 1
    for h, a, b in ((7, B, A), (167, B, A), (310, B, A), (360, -B, -A)):
        witness = produce(a, b, h, 305)
        assert verify(a, b, h, witness)
        affine_control(a, b, h, 305, witness)
        tested += 1
    print("Affine confirmations, largest bit length", tested, label(360, -B, -A).bit_length())


def unsafe_boundary():
    """One fewer doubling without the boundary guard certifies a composite."""
    a, b, h, x = -5, 4, 10, 39_369_776
    n = mpz(label(h, a, b))
    assert n == 1321*32537 and gcd(x**3-x, n) == 1
    i = orientation(a, b, h, n)
    point = double_x(double_x((mpz(x), mpz(1)), n), n)
    t = finite_x(point, n)
    assert t == 30_315_091 and marked(t, a, b, i, n)
    assert lengths(h, a*a+b*b)[1] == 3 and not verify(a, b, h, x)
    print("Unguarded false positive rejected", n, x)


def exhaustive():
    """Enumerate the entire witness set and pull it back by each possible eta prefix."""
    for a, b, h in ((-5, 2, 3), (2, 5, 4), (-2, 5, 5), (-2, 5, 6)):
        n = label(h, a, b)
        assert fmpz(n).is_prime()
        p = a*a+b*b
        _, k = lengths(h, p)
        depth = 2*h-(2*k+1)
        accepted = {x for x in range(n) if verify(a, b, h, x)}
        assert all(fmpz(x**3-x).jacobi(n) == 1 for x in accepted)
        size = (p-1)*(1 << (2*k-1))
        assert len(accepted) == size
        squares = {x*x % n for x in range(n)}
        seeds = {x for x in range(n) if x not in squares and (x*x-1) % n not in squares}
        assert len(seeds) == p << (2*h-2)
        i = orientation(a, b, h, n)
        # Zero maps to infinity and infinity stays there.
        eta = [None]+[(x*x-1)*pow(2*i*x, -1, n) % n for x in range(1, n)]
        counts = []
        for j in range(depth+2):
            assert len(accepted) == (size << j if j <= depth else 0)
            good = len(accepted & seeds)
            assert good == (len(accepted) if j == depth else 0)
            counts.append(good)
            accepted = {x for x, y in enumerate(eta) if y in accepted}
        print("Abscissas, witnesses, seeds, accepted by projection depth",
              n, size, len(seeds), counts)


def survey():
    """Probe signs, swapped coordinates, composite inputs and seeds missing the mark."""
    totals = [0, 0, 0, 0]
    missing = None
    for a in range(-12, 13):
        for b in range(1, 13):
            parent = a*a+b*b
            if parent < 29 or not fmpz(parent).is_prime():
                continue
            for h in range(3, 28):
                n = label(h, a, b)
                is_prime = bool(fmpz(n).is_prime())
                for x in range(2, 100):
                    if fmpz(x).jacobi(n) == -1 and fmpz(x*x-1).jacobi(n) == -1:
                        break
                else:
                    assert not is_prime
                    continue
                witness = produce(a, b, h, x)
                accepted = verify(a, b, h, witness)
                assert not accepted or is_prime
                totals[0] += 1
                totals[1] += is_prime
                totals[2] += accepted
                if is_prime and not accepted:
                    assert affine_mul((x, 1), 1 << h, x**3-x, n) is None
                    if missing is None:
                        missing = (a, b, h, x)
                    for other in range(x+1, n):
                        if verify(a, b, h, produce(a, b, h, other)):
                            totals[3] += 1
                            break
                    else:
                        raise AssertionError("No alternate witness")
    assert totals[1] == totals[2]+totals[3]
    print("Tried labels, primes, first successes, recovered by retry", totals)
    print("Example missing the odd component", missing)


def timings():
    """Time each stage on proven primes using the actual 113-bit parent."""
    for a, b, h, seed in ((B, A, 310, 305), (-B, -A, 360, 305), (A, B, 598, 10)):
        n = mpz(label(h, a, b))
        assert fmpz(int(n)).is_prime()
        base = 1+((a+2*b) << h)
        samples = []
        for _ in range(7):
            t0 = process_time()
            witness = produce(a, b, h, seed)
            t1 = process_time()
            accepted = verify(a, b, h, witness)
            t2 = process_time()
            euler = powmod(base, n//2, n)
            t3 = process_time()
            assert accepted and euler == n-1
            samples.append((t1-t0, t2-t1, t2-t0, t3-t2))
        print("Bits, median ms to produce, verify, both, Euler", n.bit_length(),
              [round(1000*median(column), 4) for column in zip(*samples, strict=True)])


def production():
    assert fmpz(P).is_prime()
    for h in (166_096_347, 166_096_350, 166_096_419):
        start, finish = lengths(h, P)
        r = 2*finish+1
        assert h <= 2*r <= 2*h and 2*start+1+r == 2*h
        assert 2*r > h or (P >= 61 and r > P.bit_length())
        print("Shift, producer doubles, verifier doubles, marked depth, projection degree log2",
              h, start, finish, r, 2*h-r)
    assert A*A+B*B == P


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    production()
    positive_controls()
    unsafe_boundary()
    survey()
    exhaustive()
    timings()
    print("CPU seconds", round(process_time()-started, 3))
