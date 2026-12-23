"""Compact witnesses of nontrivial triangular solutions for Mersenne inputs."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_nine import (
    FIRST, STOP, REMAINING, archive_hits, prior_exponents, prime_pairs, remove_verified,
    trace_check, START,
)
from principal_triangular import direct
from principal_triangular_lines import short_line
from principal_window import prime_table

BEGIN = FIRST+(1-FIRST) % 12
QMIN = 22*BEGIN+1
QMAX = 22*STOP+1
STRIDE = 22*12
WITNESSES = "ea902293fb6a5b5feb25e1b744584a369de5d8105eb8803f9af0abf08860ced2"
ADDITIONS = "a5cfbb8da891c9afea5a0aedd7f5ce590a62059030522e8ccbfc650290f249a8"
FINAL = "9beec3e5cd64b7f58915b5c007226ac6cbfd62ba63d026075c6c20542a1923b7"


def previous():
    exponents = prior_exponents()
    reused = np.array(sorted(archive_hits()), dtype="<u4")
    exponents = remove_verified(exponents, reused)
    # Use divisibility directly, independently of any forecast flags.
    pairs = START + 4*prime_pairs()
    excluded = np.fromiter((p for p in map(int, pairs) if pow(fmpz(2), p, 18*p+1) == 1),
                           dtype="<u4")
    rows = np.searchsorted(exponents, excluded)
    found = exponents[rows.clip(max=len(exponents)-1)] == excluded
    remaining = np.delete(exponents, rows[found])
    assert sha256(remaining).hexdigest() == REMAINING
    return remaining


def joint_sieve():
    flags = np.ones((STOP-BEGIN)//12+1, dtype=np.bool_)
    for ell in prime_table(isqrt(QMAX)):
        if 12 % ell:
            flags[-BEGIN*pow(12, -1, ell) % ell::ell] = False
        if STRIDE % ell:
            flags[-QMIN*pow(STRIDE, -1, ell) % ell::ell] = False
    return flags


def enumerate_norms(flags):
    """Each eligible q has one representation q=2v^2-u^2 with 0<u<v."""
    assert QMIN % STRIDE == 23
    vmax = isqrt(QMAX)
    odd = np.arange(1, vmax, 2, dtype=np.int64)
    by_residue = {}
    for r in range(0, 66, 2):
        us = odd[(2*r*r-odd**2-QMIN) % STRIDE == 0]
        by_residue[r] = us, us**2
    batches = []
    first_v = isqrt((QMIN-1)//2)+1
    for v in range(first_v+first_v%2, vmax+1, 2):
        us, squares = by_residue[v % 66]
        upper = 2*v*v
        lo = squares.searchsorted(upper-QMAX)
        hi = squares.searchsorted(min(upper-QMIN, v*v-1), side="right")
        positions = (upper-QMIN-squares[lo:hi])//STRIDE
        matched = us[lo:hi][flags[positions]]
        if len(matched):
            batches.append((v, matched))

    u = np.concatenate([group for _, group in batches])
    v = np.repeat([v for v, _ in batches], [len(group) for _, group in batches])
    q = 2*v*v-u*u
    assert np.all((q-QMIN) % STRIDE == 0)
    p = (q-1)//22
    order = np.argsort(p)
    assert np.array_equal(p[order], BEGIN+12*np.flatnonzero(flags))
    return p[order], u[order], v[order]


def rotation(p, u, v, sign):
    """Return U,V with norm q^2 in the central chamber, solving the divisibility test."""
    q = 2*v*v-u*u
    big = u*u+2*v*v
    small = sign*2*u*v
    if 2*abs(small) > big:
        big, small = 3*big-4*sign*small, 3*small-2*sign*big
    assert big*big-2*small*small == q*q
    assert 0 < 2*abs(small) < big and gcd(big, small) == 1
    assert big > q and small % 2 == 0
    # The large numbers x,y are represented by their linear numerators in t.
    t_mod = pow(2, (p-1)//2, q)
    assert (big+2*small*t_mod) % q == (small+big*t_mod) % q == 0
    assert (p-1)//2 >= (4*q).bit_length()
    return big, small


def controls():
    """Check both orientations by expanding the coordinates at reduced sizes."""
    checked = 0
    chambers = set()
    for h in range(4, 18):
        p = 2*h+3
        t = 2 << h
        expected = direct(h)
        for v in range(2, isqrt(t//4)+1, 2):
            for u in range(1, v, 2):
                q = 2*v*v-u*u
                if 4*q >= t or gcd(u, v) != 1:
                    continue
                for sign in (-1, 1):
                    if (t*u+sign*v) % q:
                        continue
                    big, small = rotation(p, u, v, sign)
                    x = abs(big+2*small*t)//q
                    y = (small+big*t)//q
                    assert (x//2, (y-t)//2) in expected and y > t
                    assert x*x-2*y*y == 1-(1 << p)
                    chambers.add((sign, sign*small < 0))
                    checked += 1
    print("expanded controls, orientations", checked, sorted(chambers))
    assert checked and len(chambers) == 4


def decisions():
    began = process_time()
    flags = joint_sieve()
    sieved = process_time()
    p, u, v = enumerate_norms(flags)
    q = 22*p+1
    built = process_time()
    t = np.fromiter((pow(fmpz(2), (k-1)//2, 22*k+1) for k in map(int, p)), dtype=np.int64,
                    count=len(p))
    assert int(u.max())*QMAX < 2**63
    residue = t*u % q
    signs = (residue == q-v).astype(np.int8) - (residue == v).astype(np.int8)
    hit = signs != 0
    predicted = process_time()
    direct_hit = np.fromiter((pow(fmpz(2), k, 22*k+1) == 1 for k in map(int, p)),
                             dtype=np.bool_, count=len(p))
    assert np.array_equal(direct_hit, hit)
    checked = process_time()
    witnesses = {}
    for k, a, b, sign in zip(p[hit], u[hit], v[hit], signs[hit], strict=True):
        k = int(k)
        divisor = 22*k+1
        assert fmpz(k).is_prime() and fmpz(divisor).is_prime() and trace_check(k, divisor)
        witnesses[k] = rotation(k, int(a), int(b), int(sign))
    assert len(witnesses) == hit.sum()
    print("pairs, hits", len(p), len(witnesses))
    print("CPU seconds sieve, norms, orientations, direct, witnesses",
          *(round(y-x, 5) for x, y in zip((began, sieved, built, predicted, checked),
                                        (sieved, built, predicted, checked, process_time()))))
    return witnesses


def recover(residue):
    """Read a rational V/(2q) from its low 67 bits, without supplying p or q."""
    modulus = 1 << 67
    assert QMAX**4 < 2*modulus**2
    previous, current = modulus, residue
    a, b = 0, 1
    while current:
        quotient, rest = divmod(previous, current)
        following = a-quotient*b
        if abs(following) > QMAX:
            break
        previous, current = current, rest
        a, b = b, following
    q = abs(b)
    small = 2*current if b > 0 else -2*current
    big = isqrt(q*q+2*small*small)
    assert big*big == q*q+2*small*small
    assert (q-1) % 22 == 0
    return (q-1)//22, big, small


def prefix_line(residue):
    """Lift the low bits on their own and find the short line, without a factor."""
    s = 70
    g = 0
    for exponent in (2, 4, 8, 16, 32, 64, 128, 141):
        modulus = 1 << exponent
        g = (g*g+2*residue*residue)*pow(2*g+1, -1, modulus) % modulus
    assert (g*(g+1)-2*residue*residue) % modulus == 0
    u, v, value = short_line(residue, 1+2*g, s)
    factor = gcd(u, abs(v))
    assert value % factor == 0 and 8*value**2 == 8*u*u-v*v
    return u//factor, v//factor, value//factor


def main():
    controls()
    witnesses = decisions()
    prior = previous()
    hits = np.array(sorted(witnesses), dtype="<u4")
    positions = np.searchsorted(prior, hits)
    fresh = hits[prior[positions.clip(max=len(prior)-1)] == hits]
    remaining = remove_verified(prior, fresh)
    assert len(remaining)+len(fresh) == len(prior)
    assert int(remaining.sum())+int(fresh.sum()) == int(prior.sum())
    valuations = Counter()
    digest = sha256()
    prefixes = set()
    started = process_time()
    for p in map(int, fresh):
        big, small = witnesses[p]
        q = 22*p+1
        residue = (small//2)*pow(q, -1, 1 << 70) % (1 << 70)
        low = residue % (1 << 67)
        assert recover(low) == (p, big, small)
        orientation = 1 if (big-q) % 4 == 0 else -1
        assert big+abs(small) < 1 << 35
        assert prefix_line(residue) == (big, -4*orientation*small, orientation*q)
        prefixes.add(low)
        v = (abs(small) & -abs(small)).bit_length()-2
        valuations[v] += 1
        digest.update(f"{p} {big} {small}\n".encode("ascii"))
    assert len(prefixes) == len(fresh)
    assert digest.hexdigest() == WITNESSES
    assert sha256(fresh).hexdigest() == ADDITIONS and sha256(remaining).hexdigest() == FINAL
    print("prefix checks CPU seconds", round(process_time()-started, 5))
    print("v2(c)", sorted(valuations.items()))
    print("examples p,U,V", [(p, *witnesses[p]) for p in map(int, fresh[:3])])
    print("witnesses", digest.hexdigest())
    print("fresh", len(fresh), sha256(fresh).hexdigest())
    print("remaining", len(remaining), int(remaining.sum()), sha256(remaining).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
