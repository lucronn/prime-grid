"""Test dyadic character cosets for the single-residue Gaussian log scan."""

from math import log, pi
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from proth_cm58wraplogscan import EXPONENT, PERIOD, SCANS, estimate, evaluate, mobius_correction, unit_grid

STEPS, LAST, _ = SCANS[0]
SIEVE = fmpz.primorial_ui(1024)


def stop(gap):
    return 2*(-arb.pi()*LAST*gap/PERIOD).exp()


def prime(t, k):
    """The fixed base is exact on 17 mod 24 in the Proth range."""
    n = fmpz(1+(k << t))
    if t < 3 or n < 1025 or k >= 1 << t:
        return bool(n.is_prime())
    assert n % 24 == 17
    return n.gcd(SIEVE) == 1 and pow(fmpz(3), (n-1)//2, n) == n-1


def isolate(t):
    period = 3 << t
    hits = []
    for k in range(1+t % 2, 3000, 3):
        if not prime(t, k):
            continue
        next_prime = 1+(k << t)
        if hits:
            p = hits[-1]
            gap = min(arb(1)/2, (arb(next_prime)/p).log())
            if len(hits) > 1:
                gap = min(gap, (arb(p)/hits[-2]).log())
            total = arb(p)/period + sum((arb(p)/q)**2 for q in hits[:-1])
            bound = total*stop(gap)
            if bound < arb(1)/20:
                assert next_prime < ((1 << t)+1)**3
                assert p < 1000*period and p < 1 << 525
                if t <= 32:
                    actual = [n for n in range(1+((1+t % 2) << t), next_prime+1, period)
                              if fmpz(n).is_prime()]
                    assert actual == hits + [next_prime]
                return k, len(hits), float(gap), float(bound)
        hits.append(next_prime)
    raise AssertionError(t)


def forced(t, i, factor):
    k = 1+t % 2 + 3*i
    assert factor > i and (1+k*pow(2, t, factor)) % factor == 0
    assert all((1+k*pow(2, t, d)) % d for d in range(2, i+1))
    return k


def certificates():
    r = arb(3)/2
    alpha = r.zeta()*(1-2**(-r))*(1-3**(-r))
    assert -(2-alpha).log() < arb(1)/2
    omitted = arb(6)**(1-r)/(3*(r-1))
    envelope = 3**r + r.zeta()*(1 + alpha/(1-alpha*omitted))
    assert alpha*omitted < 1 and envelope < 16
    assert (arb(10)/9).log() > arb(1)/10
    leakage = 32*(81*arb(3).sqrt()*stop(arb(1)/10)
                  + 27*((arb(1)/10-PERIOD)/2).exp())
    assert leakage < arb("0.023")
    assert PERIOD == 56 and LAST == 2304
    # The permitted small divisors in indices 1 through 8 are 5 and 7.
    patterns = []
    for residue in range(60):
        t = 60+residue
        choice = next((i, p) for i in range(1, 9) for p in (5, 7, 11)
                      if p > i and (1+(1+t % 2+3*i)*pow(2, t, p)) % p == 0
                      and all((1+(1+t % 2+3*i)*pow(2, t, d)) % d for d in range(2, i+1)))
        forced(t, *choice)
        patterns.append(choice)
    assert all(pow(2, 60, p) == 1 for p in (5, 7, 11))
    for t in range(2, 62):
        i, p = patterns[t % 60]
        k = forced(t, i, p)
        assert p < 1+(k << t) < (3 << t)**2
    for name, near in (("shortened", ((4, 17), (1, 13), (1, 5))),
                       ("full", ((4, 17), (7, 11), (8, 401)))):
        for b, (i, p) in enumerate(near, 1):
            k = forced(EXPONENT-b, i, p)
            assert (k-(2 << b)) % (3 << b) and k < 27 and 5*(k+1) < 12*(3 << b)
        print("Near-modulus witnesses", name, near)
    print("Periodic cases, largest witness index, envelope, filtered signed leakage",
          len(patterns), max(i for i, p in patterns), float(envelope), float(leakage))
    assert (arb("-111").exp() + 1000*arb("-55.5").exp()) < arb(2)**-69
    assert 1050-EXPONENT//2 < -500
    records = [isolate(t) for t in range(1, 514)]
    print("Low levels, last multiplier, max prime rank, minimum log gap, maximum leakage",
          len(records), max(v[0] for v in records), max(v[1] for v in records),
          min(v[2] for v in records), max(v[3] for v in records))


def channels(m, t, *, short=False, shift=None):
    """All cosets from a full transform, or one from a twisted folded transform."""
    q = 1 << m
    period = 3 << t
    count = 1 << (m-t)
    small = 1 << (t-2)
    grid = unit_grid(q)
    amplitude = 1.0/grid.astype(float)**2
    amplitude[0, 0, 0] = 0
    if short:
        amplitude[grid >= period] = 0
    phase = (-2j*pi/PERIOD)*np.log(grid)
    if shift is not None:
        twist = np.exp(-2j*pi*shift*np.arange(q//4)/(q//4))
        amplitude = amplitude*twist
    out = np.empty((LAST+1, count if shift is None else 1), complex)
    block = 65536//q
    for start in range(0, len(out), block):
        h = np.arange(start, min(start+block, len(out)))
        data = amplitude*np.exp(h[:, None, None, None]*phase)
        if shift is not None:
            data = data.reshape(len(h), 2, 2, count, small).sum(axis=3)
        logs = np.log1p(np.fft.fftn(data, axes=(1, 2, 3)))
        vals = (logs[:, 0]-logs[:, 1]).sum(axis=1)/4
        vals = vals.reshape(len(h), small, -1).mean(axis=1)
        out[h] = vals*((3*q)**2*np.exp((2j*pi/PERIOD*log(3*q))*h))[:, None]
    return out


def trial(m, t):
    correction = mobius_correction(m, 1 << (m-2))
    target = next(i for i in range(len(correction)) if fmpz(1+((2+3*i) << m)).is_prime())

    def answer(row):
        y, _, result = evaluate(row, m, correction, STEPS)
        hit = estimate(y, result, m, STEPS)
        return None if hit is None else hit[0]

    projections = channels(m, t)
    exact = projections.mean(axis=1)
    assert answer(exact) == target
    for short in (False, True):
        if short:
            projections = channels(m, t, short=True)
        errors = np.max(abs(projections-exact[:, None]), axis=0)
        single = [answer(row) for row in projections.T]
        paired = [answer((projections[:, i]+projections[:, -i])/2) for i in range(len(errors))]
        folded = channels(m, t, short=short, shift=1)
        delta = np.max(abs(projections[:, 1]-folded[:, 0]))
        assert delta < 1e-8
        if m == 9:
            assert target not in single and target not in paired
        print("m, t, shortened, shifts, best max error, folding error, single and paired hits",
              m, t, short, len(errors), min(errors), delta, single.count(target), paired.count(target))


if __name__ == "__main__":
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    certificates()
    for m, t in ((7, 3), (9, 3), (9, 6), (9, 8)):
        trial(m, t)
    print("CPU seconds", round(process_time()-start, 4))
