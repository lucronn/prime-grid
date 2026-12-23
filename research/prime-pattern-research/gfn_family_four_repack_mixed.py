"""Half-length 21-plane carry at the original fourth-power targets."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import ceil, gcd, prod
from pathlib import Path
from random import Random

from flint import ctx

import gfn_midpoint_guard as guard
from gfn_aligned_carry import paired
from gfn_discovery_direct_short import choice
from gfn_discovery_wide_grid import midpoint_risk
from gfn_dither import center, dot, nearest, shift, square, value
from gfn_family_four_repack import BALANCED, REFERENCE, base, fields, load
from gfn_family_four_repack_carry import divide, solve


R = 1 << 32
N = 1 << 20
UNIT = 1 << 16
PRECISION = R*UNIT


def reduce_word(raw, q):
    """Compare before subtracting so the two-word correction never needs a signed sum."""
    assert abs(raw) < R*q < 1 << 63
    high = raw >> 32
    low = center((2-q)*raw, R)
    correction = (low*q) >> 32
    lower, upper = correction-q//2, correction+q//2
    assert -R//2 <= lower <= upper < R//2
    offset = q if high < lower else -q if high > upper else 0
    result = center((high-correction+offset) % R, R)
    assert abs(result) <= q//2 and (R*result-raw) % q == 0
    return result


def limits(parity):
    """Recompute the span risk with half the positions and the same number of states."""
    if not parity:
        return F(495, 1000), 7620, midpoint_risk(7620)[1]
    count, fixed, mean, cap, variance = guard.moments(13, False)
    assert count == N and guard.EVENTS == 4*N*(N+683)
    rho = F(995, 1000)
    threshold = rho*3781-fixed-N*mean-F(1, 10**10)
    upper = guard.positive_tail(count//2, cap, variance, threshold)[1]/2
    return rho, 3781, upper


class Bank:
    def __init__(self, primes, parity):
        self.left, self.right = primes[:10], primes[10:]
        self.parity = parity
        self.M = UNIT >> parity
        self.S, self.T = prod(self.left), prod(self.right)
        self.parts, self.terms, self.scales, self.kappa = [], [], [], []
        for i, q in enumerate(primes):
            assert R//4 < q < R//2 and (q-1) % (N//4) == 0
            if i < 10:
                weight = (1+parity)*(self.S//q)
                k, scale = choice(R*pow((N//8)*weight, -1, q) % q, q)
                self.parts.append(k*weight)
            else:
                weight = ((q-1)//self.M)*(self.T//q)
                k, scale = choice(R**2*pow((N//8)*self.S*weight, -1, q) % q, q)
                self.terms.append(k*weight)
                self.kappa.append(k)
            self.scales.append(scale)
        self.matrix = [
            [center(R*R*x*pow(self.S*term, -1, q), q) for x in self.parts]
            for q, term in zip(self.right, self.terms, strict=True)
        ]

    def coefficients(self, a, index):
        """Constant output weights, excluding the two radix-dependent carry terms."""
        q = (self.left+self.right)[index]
        coefficient = R*a*self.scales[index]
        if index >= 10:
            return [center(coefficient*self.terms[index-10], q)]
        gain = coefficient*pow(self.M, -1, q)
        weights = [-k*(self.T//t) for k,t in zip(self.kappa, self.right, strict=True)]
        return [center(gain*f, q) for f in weights+[self.T]]

    def bounds(self, lo, hi):
        rho, ratio, risk = limits(self.parity)
        assert risk < guard.ball(guard.SPAN_RISK)
        Q = self.S*self.T
        assert Q >= ratio*hi**2
        self.limit = int(rho*Q)
        left = [q//2 for q in self.left]
        right = [q//2 for q in self.right]
        radius = rho + F((hi+1)*dot(left, self.parts), Q)
        alpha = ceil(radius*self.M + F(sum(self.kappa), 2))
        assert alpha < UNIT//2
        slope = F(3*self.T, self.M*lo)
        psi = [nearest(3*k*(self.T//q)*PRECISION, self.M*lo)
               for k, q in zip(self.kappa, self.right, strict=True)]
        error = F(sum(right), 2*PRECISION)+F(alpha, 2*R)
        height = ceil(3*radius*self.T/lo+error+1)
        assert error+F(height, lo) < F(4, UNIT)
        assert N*(F(2*height, lo)+F(height**2, lo**2)) < F(1, 10**10)
        assert max(psi)+max(right) < R//2
        assert alpha*(ceil(slope)+1) < R//2 and height < R//2
        residual = dot(psi, right)+PRECISION
        assert residual < 1 << 63 and alpha*(R//2)+ceil(F(residual, UNIT)) < 1 << 63
        first, final = [], []
        for row, q in zip(self.matrix, self.right, strict=True):
            first.append(F(dot(left, list(map(abs, row))), R*q))
            assert (q//2)**2+q < R*q
        for index,q in enumerate(self.left+self.right):
            sizes = right+[alpha] if index < 10 else [right[index-10]]
            for a in (1, 3):
                weights = self.coefficients(a, index)
                peak = dot(sizes, list(map(abs, weights)))+2*height*(q//2)
                final.append(F(peak, R*q))
            for raw in (-R*q+1, -R*q//2, -1, 0, 1, R*q//2, R*q-1):
                reduce_word(raw, q)
        assert max(first+final) < 1
        print("Parity, minimum Q/B², conditional risk, kappa", self.parity, Q/hi**2,
              risk.str(10), self.kappa)
        print("Radius, alpha, psi, error, h, peak transfer and output / Rq",
              float(radius), alpha, max(psi), float(error), height, float(max(first)), float(max(final)))

    def transport(self, c, B, transformed):
        """Check the normalized inverse words and apply the word-size rows."""
        assert max(map(abs,c)) <= self.limit
        columns = []
        for index,q in enumerate(self.left+self.right):
            scale = self.scales[index]
            raw = [x*scale**2 % q for x in c]
            if index < 10:
                raw = solve(raw, B, q)
            columns.append([center(x*(N//8)*pow(R, -1, q), q) for x in raw])
        if transformed is not None:
            assert transformed == columns
            columns = transformed
        rows = list(zip(*columns[:10], strict=True))
        k = [dot(row, self.parts) for row in rows]
        exact = divide(c, k, B, self.S)
        fixed = []
        for q, row, original in zip(self.right, self.matrix, columns[10:], strict=True):
            sent = [reduce_word(paired(u, row), q) for u in rows]
            incoming = shift([x-p for x,p in zip(original, sent, strict=True)])
            assert max(map(abs,incoming)) < R//2
            fixed.append([reduce_word(x*center(B, q)+y, q)
                          for x,y in zip(sent,incoming,strict=True)])
        return exact, list(zip(*fixed, strict=True))

    def update(self, c, B, a, draws, stats, *, transformed=None):
        exact, words = self.transport(c,B,transformed)
        total = nearest(a*self.T*R, self.M*B)
        whole = nearest(total, R)
        frac = total-whole*R
        psi = [nearest(-a*k*(self.T//q)*PRECISION, self.M*B)
               for k,q in zip(self.kappa, self.right, strict=True)]
        h, lifts = [], []
        for d, v, previous, draw in zip(exact, words, shift(c), draws, strict=True):
            beta = previous & self.parity
            assert d & self.parity == beta
            alpha = center(dot(v, self.kappa)+self.M*beta, UNIT)
            dot_term = sum(k*x*(self.T//t) for k,x,t in zip(self.kappa,v,self.right,strict=True))
            assert self.M*d == alpha*self.T-dot_term
            assert self.M*d != center(alpha+UNIT//2,UNIT)*self.T-dot_term
            residual = paired(v[:10],psi[:10])+v[-1]*psi[-1]
            est = total*alpha*UNIT+residual
            assert abs(est*B-a*d*PRECISION) < 4*R*B
            level = whole*alpha + ((frac*alpha+((residual+draw*R) >> 16)) >> 32)
            assert level == (est+draw*R)//PRECISION
            stats["round changes"] += level != (a*d*UNIT+draw*B)//(UNIT*B)
            h.append(level)
            lifts.append(alpha)
        output = [a*d-B*y+z for d,y,z in zip(exact, h, shift(h), strict=True)]
        assert max(map(abs,output)) <= B
        if self.parity:
            assert all((x-y-z) % 2 == 0 for x,y,z in zip(output,shift(c),shift(h),strict=True))
        if h[-1]:
            bad = output.copy()
            bad[0] += 2*h[-1]
            assert value(bad,B) != value(output,B)
            stats["wrong wrap"] += 1
        for j,q in enumerate(self.left+self.right):
            row = self.coefficients(a, j)
            terms = [center(f*self.scales[j]*R,q) for f in (-B,1)]
            for v,alpha,x,y,z in zip(words,lifts,output,h,shift(h),strict=True):
                raw = paired([y,z],terms)
                if j < 10:
                    raw += paired([*v,alpha],row)
                else:
                    raw += v[j-10]*row[0]
                assert reduce_word(raw,q) == center(x*self.scales[j],q)
                stats["residues"] += 1
        stats["lift faults"] += len(c)
        return output


def study(bank, z, n, rng, stats):
    B = base(z, 20)
    P = B**n+1
    assert gcd(B*P,bank.S*bank.T) == 1
    decoder = B*pow(bank.S,-1,P) % P
    tests = [[0]*n,[-1]+[0]*(n-1),[B//2]*n,[B,-B]*(n//2)]
    tests += [[rng.randint(-B,B) for _ in range(n)] for _ in range(4)]
    for digits in tests:
        target = value(digits,B)*decoder % P
        for a in (3,1,1,3,3,1,3,1):
            c = square(digits)
            parity = [0]*n
            for i,x in enumerate(digits):
                parity[2*i % n] ^= x & 1
            assert parity == [x & 1 for x in c]
            draws = [rng.randrange(8192)*8+4 for _ in digits]
            digits = bank.update(c, B, a, draws, stats)
            target = a*target**2 % P
            assert value(digits,B)*decoder % P == target
            stats["updates"] += 1
    for a in (1,3):
        c = [bank.limit,-bank.limit,bank.limit-1,1-bank.limit,0,1,-1,0]*(n//8)
        out = bank.update(c,B,a,[4,65532]*(n//2),stats)
        assert value(out,B)*bank.S % P == a*B*value(c,B) % P
        stats["edges"] += 1


def run(path):
    live = load(path,"<u8",REFERENCE[40][2])
    assert len(live) == 4_093_353 and (live[1:] > live[:-1]).all()
    start, stop = int(live[0]), int(live[-1])
    narrow, wide = fields(20)
    for parity in (0,1):
        bank = Bank(wide[:19-parity]+narrow[:2+parity],parity)
        bank.bounds(base(start,20),base(stop,20))
        stats = Counter()
        rng = Random(20261223983)
        for z in (start, stop, BALANCED):
            for n in (8,16):
                study(bank,z,n,rng,stats)
        assert stats["updates"] == 384 and stats["edges"] == 12
        assert stats["residues"] == 99_792 and stats["wrong wrap"] > 0
        print("Checked",dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable row and carry checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", type=Path)
    with ctx.workprec(224):
        run(cli.parse_args().live)
