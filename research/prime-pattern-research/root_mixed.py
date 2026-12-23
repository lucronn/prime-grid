"""Recover radix digits from prescribed carries by two short-field square roots."""

from collections import Counter
from itertools import product
from math import gcd

from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from root_descent_check import short_root
from root_real import literal
from signed_root import run_controls
from structure import primes_through


class BinomialField:
    """Power-of-two degree over a prime one mod four, with z^m a nonsquare."""

    def __init__(self, prime, degree, constant, counts):
        assert prime % 4 == 1 and degree >= 2 and degree & (degree-1) == 0
        assert jacobi(constant, prime) == -1
        self.p = prime
        self.m = degree
        self.constant = constant % prime
        self.one = (1,)+(0,)*(degree-1)
        self.counts = counts
        self.actions = {}
        step = 1
        while step < degree:
            # The monomial exponent only matters modulo m(p-1).
            power = pow(prime, step, degree*(prime-1))
            action = []
            for i in range(degree):
                wrap, j = divmod(i*power, degree)
                action.append((j, pow(constant, wrap, prime)))
            self.actions[step] = action
            step *= 2

    def mul(self, left, right):
        self.counts["field products"] += 1
        result = [0]*(2*self.m)
        for i, x in enumerate(left):
            if x:
                for j, y in enumerate(right):
                    result[i+j] += x*y
        return tuple((result[i]+self.constant*result[i+self.m]) % self.p for i in range(self.m))

    def power(self, value, exponent):
        assert exponent > 0
        result = value
        for bit in bin(exponent)[3:]:
            result = self.mul(result, result)
            if bit == "1":
                result = self.mul(result, value)
        return result

    def frobenius(self, value, step):
        self.counts["Frobenius"] += 1
        result = [0]*self.m
        for x, (j, multiplier) in zip(value, self.actions[step]):
            result[j] = x*multiplier % self.p
        return tuple(result)

    def square_root(self, value):
        if not any(value):
            self.counts["zero"] += 1
            return value
        twists = {1: self.power(value, (self.p-1)//2)}
        for step in self.actions:
            t = twists[step]
            twists[2*step] = self.mul(t, self.frobenius(t, step))
        if twists[self.m] != self.one:
            assert twists[self.m] == (self.p-1,)+(0,)*(self.m-1)
            self.counts["nonsquares"] += 1
            return None

        # Project successively to the fixed spaces of the twisted involutions.
        v = self.one
        for step in reversed(self.actions):
            w = self.mul(twists[step], self.frobenius(v, step))
            total = tuple((x+y) % self.p for x, y in zip(v, w))
            if any(total):
                v = total
            else:
                self.counts["sign flips"] += 1
                shift = self.m//(2*step)
                v = tuple(x*self.constant % self.p for x in v[-shift:])+v[:-shift]
        rv = self.mul(value, v)
        scalar = self.mul(rv, v)
        assert scalar[0] and not any(scalar[1:])
        root = short_root(scalar[0], self.p, -self.constant)
        inv = pow(root, -1, self.p)
        result = tuple(x*inv % self.p for x in rv)
        assert self.mul(result, result) == value
        self.counts["roots"] += 1
        return result


class DigitSolver:
    """Small exact implementation. Large target prices use symbolic dimensions only."""

    def __init__(self, n, k, d, degree, limit, counts):
        self.n, self.k, self.d = n, k, d
        self.m = degree
        self.ell = abs(d)
        self.limit = limit
        assert 2*limit < self.ell
        self.shifts = [j*n//degree for j in range(degree+1)]
        self.c = k << n
        self.field = BinomialField(self.ell, degree, pow(self.c, -1, self.ell), counts)
        self.counts = counts
        self.scales = [pow(2, -s, self.ell) for s in self.shifts[:-1]]
        self.inverse = pow(2*k, -1, self.ell)

    def recover(self, coefficients):
        # Coefficients are in the ordinary z^i basis, scaled by 2k.
        radicand = tuple(value*self.inverse % self.ell for value in coefficients)
        root = self.field.square_root(radicand)
        if root is None:
            return None
        digits = tuple(centered(x*scale, self.ell) for x, scale in zip(root, self.scales))
        if max(map(abs, digits)) > self.limit:
            self.counts["outside box"] += 1
            return None
        return digits

    def exact_square(self, digits):
        self.counts["integer convolutions"] += 1
        scaled = [x << s for x, s in zip(digits, self.shifts)]
        result = [0]*(2*self.m)
        for i, x in enumerate(scaled):
            for j, y in enumerate(scaled):
                result[i+j] += x*y
        square = []
        for i in range(self.m):
            # T_i T_j for a wrapped pair is a multiple of 2^(n-1).
            quotient, rem = divmod(result[i+self.m], 1 << (self.n-1))
            assert not rem
            square.append(2*self.k*result[i]+quotient)
        return square

    def solve(self, carries):
        self.counts["patterns"] += 1
        seam = (*carries, self.k*carries[0])
        positions = [x << s for x, s in zip(seam, self.shifts)]
        target = [y-x for x, y in zip(positions, positions[1:])]
        top = self.recover(target)
        if top is None:
            return None
        remaining = []
        for x, y in zip(self.exact_square(top), target):
            value, rem = divmod(x-y, self.d)
            assert not rem
            remaining.append(value)
        bottom = self.recover(remaining)
        if bottom is None or self.exact_square(bottom) != remaining:
            self.counts["second failure"] += 1
            return None
        a, b = (sum(x << s for x, s in zip(digits, self.shifts)) for digits in (top, bottom))
        if gcd(b, self.c-1) != 1:
            self.counts["nonunit"] += 1
            return None
        assert (a*a-self.d*b*b) % (self.c-1) == 0
        self.counts["verified"] += 1
        return top, bottom


def patterns(degree):
    for i, j in product(range(1, degree, 2), range(0, degree, 2)):
        for odd, even in product((2, -2), (1, -1)):
            row = [0]*degree
            row[i], row[j] = odd, even
            yield tuple(row)


def arguments(candidate, primes, counts):
    for ell in primes:
        counts["inspected"] += 1
        if ell % 4 == 1 and candidate % ell and jacobi(candidate+1, ell) == -1:
            yield ell


def search(n, k, d, counts, full=False):
    found = False
    for degree in (2, 4, 8):
        solver = DigitSolver(n, k, d, degree, 2, counts)
        for row in patterns(degree):
            solution = solver.solve(row)
            if solution:
                found = True
                counts["degree "+str(degree)] += 1
                if not full:
                    return True
    return found


def benchmark():
    setup = Counter()
    with timed(setup, "pool"):
        cases = pool()
    with timed(setup, "trial"):
        trial = primes_through(997)
    with timed(setup, "bank"):
        primes = [p for p in primes_through(509) if p >= 17]
    run_controls(cases, "uniform", lambda v, c: True, setup["pool"])
    run_controls(cases, "TF997", lambda v, c: all(v == p or v % p for p in trial),
                 setup["pool"]+setup["trial"])
    for mode in ("literal", "mixed", "fallback"):
        def keep(candidate, counts):
            n, k = cases[candidate]
            source = arguments(candidate, primes, counts)
            for _ in range(5):
                ell = next(source)
                counts["requests"] += 1
                if mode != "literal" and search(n, k, ell*jacobi(ell, candidate), counts):
                    continue
                if mode == "mixed" or not literal(candidate, ell, counts):
                    return False
            return True
        run_controls(cases, mode, keep, setup["pool"]+setup["bank"])
    counts = Counter()
    for candidate, (n, k) in cases.items():
        source = arguments(candidate, primes, counts)
        for _ in range(5):
            ell = next(source)
            d = ell*jacobi(ell, candidate)
            counts["requests"] += 1
            counts["served"] += search(n, k, d, counts, full=True)
    print("full profile", dict(counts))


if __name__ == "__main__":
    benchmark()
