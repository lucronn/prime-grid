"""Signed dyadic reduction for 1 + v^4 2^(4h) (2^s-1)^4."""
from random import Random
from statistics import median
from time import process_time

import gmpy2 as g
from flint import fmpz


class Fourth:
    def __init__(self, s, h, v):
        self.s = s
        self.h = h
        self.v = v
        self.k = v**4
        self.p = (g.mpz(1) << s) - 1
        assert v > 0 and v % 2 and h > 0
        assert self.p + 1 >= self.k**2 << (4*h + 10)
        self.n = 1 + self.k * (self.p << h)**4
        self.r = 4*(s + h)
        self.half = g.mpz(1) << (self.r + self.k.bit_length())
        self.mask = 2*self.half - 1
        self.masks = [(self.half >> (4*h + j*s - 1)) - 1 for j in range(5)]
        self.inv = -(self.p << h)**4

    def encode(self, x):
        return self.inv*x % self.n

    def decode(self, x):
        return self.k*x % self.n

    def quotient(self, z):
        s = self.s
        a = z >> (self.r - 8)
        t = (a << 2) + 10*(a >> s) + 20*(a >> (2*s)) + 35*(a >> (3*s))
        return (a + (t >> s) - (a >> self.r)//self.k + 128) >> 8

    def square(self, x):
        # Only the low bits of the product by (D-1)^4 enter the carry.
        z = x*x
        q = self.quotient(z)
        s = self.s
        m = self.masks
        w = ((q & m[1]) << (s+2)) - (q & m[0])
        w -= (6*(q & m[2])) << (2*s)
        w += ((q & m[3]) << (3*s+2)) - ((q & m[4]) << (4*s))
        low = (z & self.mask) + (w << (4*self.h))
        value = (self.k*low - q) & self.mask
        return value if value < self.half else value - 2*self.half

    def checkpoints(self, degree, start, sparse):
        x = g.powmod(3, self.v**degree, self.n)
        if sparse:
            x = self.encode(x)
        a = []
        for j in range(degree + 1):
            length = self.s if j else start
            if sparse:
                for _ in range(length):
                    x = self.square(x)
                a.append(self.decode(x))
            else:
                x = g.powmod(x, 1 << length, self.n)
                a.append(x)
        return a

    def producer(self, sparse):
        u, v, w, end = self.checkpoints(3, 3*self.h, sparse)
        n = self.n
        top = end*g.powmod(v, 3, n) % n
        bottom = u*g.powmod(w, 3, n) % n
        return top*g.invert(bottom, n) % n

    def fused(self):
        a = self.checkpoints(4, 4*self.h-1, True)
        n = self.n
        euler = (a[4]*a[0]*a[2]**6 + a[3]**4*a[1]**4) % n == 0
        extra = (a[3]*a[1]**3 + a[0]*a[2]**3) % n != 0
        assert euler == (g.powmod(3, (n-1)//2, n) == n-1)
        assert extra == (g.powmod(3, (n-1)//(2*self.p), n) != n-1)
        return euler and extra


def checks():
    count = steps = full_order = 0
    primes = []
    for s in (61, 89, 107):
        assert fmpz((1 << s)-1).is_prime()
        for h in range(1, 7):
            for v in range(1, 127, 2):
                if v % 3 == 0 or 1 << s < v**8 << (4*h + 10):
                    continue
                f = Fourth(s, h, v)
                passed = f.fused()
                assert passed == bool(fmpz(int(f.n)).is_prime())
                assert f.p**8 > f.n
                z = f.producer(True)
                order = v*f.p << h
                assert z == g.powmod(3, order**3, f.n)
                y = g.powmod(z, v << (h-1), f.n)
                assert passed == (g.powmod(y, 1 << s, f.n) == -y % f.n
                                  and y != f.n-1)
                if passed:
                    primes.append((s, h, v))
                    factors = [2, f.p] + [int(q) for q, _ in fmpz(v).factor()]
                    assert g.powmod(z, order, f.n) == 1
                    missed = [q for q in factors if g.powmod(z, order//q, f.n) == 1]
                    if missed:
                        for base in range(4, 61):
                            retry = g.powmod(base, order**3, f.n)
                            if all(g.powmod(retry, order//q, f.n) != 1 for q in factors):
                                print("short order and retry", (s, h, v), missed, base)
                                break
                        else:
                            raise AssertionError("No full-order retry for a reduced prime")
                    else:
                        full_order += 1
                    assert g.gcd(g.powmod(3, (f.n-1)//f.p, f.n) - 1, f.n) == 1
                count += 1
                steps += f.r - 1
    print("complete chains, steps, primes, order F", count, steps, len(primes), full_order, primes)


def boundary_checks():
    # The quotient bound is tightest at the smallest permitted D.
    rng = Random(521)
    for v in (1, 3, 5, 127, 134217719):
        for h in (1, 5, 64):
            s = 4*h + 10 + (v**8 - 1).bit_length()
            f = Fourth(s, h, v)
            for i in range(100):
                x = f.n - 1 - i if i < 10 else g.mpz(rng.randrange(1-f.n, f.n))
                out = f.square(x)
                assert 5*abs(out) < 3*f.n
                assert out == f.k*x*x - f.n*f.quotient(x*x)
                assert f.decode(out) == f.decode(x)**2 % f.n


def time_producers():
    for s in (2203, 4423):
        f = Fourth(s, s//180, 134217719)
        reference = f.producer(False)
        samples = {False: [], True: []}
        for trial in range(4):
            for sparse in (False, True) if trial % 2 else (True, False):
                before = process_time()
                result = f.producer(sparse)
                samples[sparse].append(process_time() - before)
                assert result == reference
        a, b = (1000*median(samples[sparse]) for sparse in (False, True))
        print("producer", s, f.h, f.n.bit_length(), 3*(s+f.h),
              *(round(x, 3) for x in (a, b, a/b)))


def benchmark():
    rng = Random(2310)
    for v in (1, 134217719):
        for s, steps in ((4423, 128), (19937, 32), (86243, 8), (216091, 4)):
            h = max(1, s // 180)
            f = Fourth(s, h, v)
            n = f.n
            for x in [0, 1, -1, n-1, 1-n, n//2, 1-n//2] + [
                g.mpz(rng.randrange(1-n, n)) for _ in range(8)
            ]:
                out = f.square(x)
                assert out == f.k*x*x - n*f.quotient(x*x)
                assert 5*abs(out) < 3*n
                assert f.decode(out) == f.decode(x)**2 % n
            start = g.mpz(rng.randrange(n))
            enc = f.encode(start)

            def direct():
                x = start
                for _ in range(steps):
                    x = x*x % n
                return x

            def sparse():
                x = enc
                for _ in range(steps):
                    x = f.square(x)
                return x

            def power():
                return g.powmod(start, 1 << steps, n)

            cases = (power, direct, sparse)
            samples = {method: [] for method in cases}
            correct = power()
            for trial in range(6):
                for method in (cases if trial % 2 else cases[::-1]):
                    before = process_time()
                    out = method()
                    elapsed = process_time() - before
                    if method == sparse:
                        out = f.decode(out)
                    assert out == correct
                    samples[method].append(elapsed * 1e6 / steps)
            a, b, c = (median(samples[method]) for method in cases)
            print(v, n.bit_length(), steps, *(round(t, 3) for t in (a, b, c, a/c, b/c)))


if __name__ == "__main__":
    boundary_checks()
    checks()
    time_producers()
    benchmark()
