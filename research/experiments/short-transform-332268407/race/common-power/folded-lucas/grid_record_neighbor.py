"""Replay a one-squaring trace test on aligned Prime Grid midpoints."""
from hashlib import sha256
from math import gcd
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_midpoints import (
    BASE, D, DEPTH, FINAL, FIRST, LENGTH, RECORD, S, pairs, small_primes, strike,
)
from grid_record_minus import trace

SHIFTED_P = 110_564_921
SHIFTED_S = 111_062_969


def coefficient(m):
    value = pow(2, SHIFTED_S, m)*(pow(2, SHIFTED_P, m)-1)**2 % m
    check = pow(2, S+2*RECORD, m)-pow(2, SHIFTED_S+SHIFTED_P+1, m)+pow(2, SHIFTED_S, m)
    assert value == check % m
    return value


def viewer():
    assert SHIFTED_P == RECORD-121*212520
    assert SHIFTED_S+2*SHIFTED_P == S+2*RECORD == 332_192_811
    assert SHIFTED_S > SHIFTED_P+2*FINAL.bit_length()+5
    assert SHIFTED_S < 2*SHIFTED_P and SHIFTED_S % 2
    for label in FIRST, FINAL:
        top = (S+2*RECORD)*arb(2).log()+2*arb(label).log()
        digits = int((top/arb(10).log()).floor().unique_fmpz())+1
        assert top > (digits-1)*arb(10).log()+arb(2)**-100
        print("Endpoint and digits", label, digits)
    data = pairs()
    flags = bytearray(b"\x01")*LENGTH
    aligned = []
    for q in small_primes(DEPTH):
        if q % 8 in (1, 7):
            c = coefficient(q)
            if c*D**2 % q == 1:
                aligned.append(q)
            if c:
                strike(flags, q, c)
    index = (data-BASE)//6
    survivors = data[np.frombuffer(flags, np.uint8)[index] != 0]
    assert aligned == [7, 17, 23, 31, 41, 47, 71, 79, 97, 151, 8849]
    assert len(survivors) == 474_901
    assert sha256(survivors).hexdigest() == "8629c0fef50a1b95e6f874a45082d47884cd885c03b661a184da64df7e1de07f"
    print("Aligned, matched through cutoff, digest", aligned, len(survivors),
          sha256(survivors).hexdigest())
    pending = survivors
    for d in range(3, 44, 2):
        m = d*d+4
        c = coefficient(m)
        ok = np.array([fmpz((c*r*r-1) % m).jacobi(m) == -1 for r in range(m)])
        selected = ok[pending % m]
        if selected.any():
            assert d <= DEPTH and d % 2 == 1
            print("Seed d, count, first midpoint", d, int(selected.sum()), int(pending[selected][0]))
        pending = pending[~selected]
        if not len(pending):
            break
    assert not len(pending)
    return survivors, np.frombuffer(flags, np.uint8)


def repeated(value, steps, n):
    for _ in range(steps):
        value = (value*value-2) % n
    return value


def mersenne_trace(value, p, n):
    """Direct V_(2^p-1) by maintaining the traces of 2^j-1 and 2^j."""
    left, right = value, (value*value-2) % n
    for _ in range(p-1):
        left, right = (left*right-value) % n, (right*right-2) % n
    return left


def bridge(initial, p, n):
    """Test whether the three traces satisfy the Fricke relation."""
    middle = repeated(initial, p, n)
    second = (middle*middle-2) % n
    end = repeated(second, p-1, n)
    delta = initial*initial + second*second + end*end - 4
    ok = (delta-(initial*second % n)*end) % n == 0
    return ok, middle, end


def seed(n):
    for d in range(3, 200, 2):
        if gcd(d, n) == 1 and fmpz(d*d+4).jacobi(n) == -1:
            return d*d+2
    raise ArithmeticError("Missing seed in the control range")


def initial_value(u, a, s, n):
    return -repeated(trace(u, a*a, n), s-1, n) % n


def controls():
    # P may be composite in the shifted construction.
    totals = 0
    for p in (27, 29, 31, 33, 35, 39, 61, 89, 127):
        s = p+26
        prime_count = 0
        for a in range(3, 768, 6):
            assert p+2*a.bit_length()+5 <= s <= 2*p
            m = (1 << p)-1
            n = fmpz((a*m)**2 << s)-1
            expected = bool(n.is_prime())
            u = seed(n)
            initial = initial_value(u, a, s, n)
            accepted, _, _ = bridge(initial, p, n)
            direct = mersenne_trace(mersenne_trace(initial, p, n), p, n)
            assert accepted == expected == (direct == 2)
            assert accepted == (trace(u, (int(n)+1)//2, n) == n-2)
            prime_count += expected
            totals += 1
        print("Shifted p, s, primes", p, s, prime_count)
    print("Shifted labels checked", totals)


def originals():
    """On the original labels a hit is followed by the P-order proof."""
    for p, s, count in ((31, 3, 6), (61, 5, 400), (89, 15, 400), (127, 31, 400)):
        m = (1 << p)-1
        assert fmpz(m).is_prime()
        passed = primes = certificates = trivial = 0
        for a in range(3, count*6, 6):
            b = a*a << s
            assert (4*b)**2 < m
            n = fmpz(b*m*m-1)
            assert (n % 8 == 7 and n % 5 != 0)
            u = 6*pow(fmpz(5), -1, n) % n
            assert (u*u-4).jacobi(n) == -1
            initial = repeated(trace(u, a*a, n), s, n)
            ok, middle, end = bridge(initial, p, n)
            prime = bool(n.is_prime())
            primes += prime
            assert ok or not prime
            if not ok:
                continue
            passed += 1
            if gcd(n, middle) > 1:
                assert not prime
                continue
            witness = (end+initial)*pow(middle, -1, n) % n
            if prime:
                assert witness == trace(u, b*m, n)
            if gcd(witness-2, n) != 1:
                trivial += 1
                continue
            if mersenne_trace(witness, p, n) == 2:
                assert prime
                certificates += 1
        print("Original p, labels, primes, hits, certified, trivial",
              p, count, primes, passed, certificates, trivial)


def benchmark():
    # Same shifted candidate and starting trace, both methods use sparse powers.
    for p in (521, 1279):
        a = 26_320_299
        s = p+66
        n = fmpz(((a*((1 << p)-1))**2 << s)-1)
        u = seed(n)

        def single():
            return bridge(initial_value(u, a, s, n), p, n)[0]

        def double():
            first = mersenne_trace(initial_value(u, a, s, n), p, n)
            return mersenne_trace(first, p, n) == 2

        assert single() == double()
        times = {single: [], double: []}
        for turn in range(6):
            for run in ((single, double) if turn % 2 else (double, single)):
                started = process_time()
                run()
                times[run].append(process_time()-started)
        fast, prior = median(times[single]), median(times[double])
        print("Bits, single ms, double ms, speed ratio", int(n).bit_length(),
              round(1000*fast, 3), round(1000*prior, 3), round(prior/fast, 3))


def spurious():
    # Different wrong signs at the two primes. The base was chosen by CRT.
    p, s, a = 89, 11, 219
    m = (1 << p)-1
    b = a*a << s
    n = b*m*m-1
    q = 2521
    assert n % q == 0 and fmpz(n//q).is_prime() and (4*b)**2 < m
    u = 17511016064751062522694163318015955097199432899457976865948161
    assert fmpz(u*u-4).jacobi(n) == -1
    initial = trace(u, b, n)
    assert gcd(initial-2, n) == 1
    assert trace(initial, 7, q) == trace(initial, 9, n//q) == 2
    assert trace(initial, 3, n//q) != 2
    ok, middle, end = bridge(initial, p, n)
    witness = (end+initial)*pow(middle, -1, n) % n
    assert ok and gcd(witness-2, n) == 1 and trace(witness, m, n) != 2
    print("Spurious composite and factor", n, q)


def joint_control():
    """Enumerate F_127[i] independently of the counting argument."""
    n, y = 127, 8
    hits = 0
    for x in range(n):
        for z in range(n):
            norm = (x*x+z*z) % n
            if not norm or pow(norm, y-1, n) != 1:
                continue
            real = (x*x-z*z)*pow(norm, -1, n) % n
            imag = -2*x*z*pow(norm, -1, n) % n
            for _ in range(4):
                real, imag = (real*real-imag*imag) % n, 2*real*imag % n
            hits += real == 1 and imag == 0
    assert hits == gcd(n*n-1, (n+1)*(y-1), (n-1)*2*y) == 224
    print("Complementary hits and total", hits, n*n-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    ctx.threads = 1
    ctx.prec = 180
    joint_control()
    spurious()
    originals()
    controls()
    benchmark()
    viewer()
