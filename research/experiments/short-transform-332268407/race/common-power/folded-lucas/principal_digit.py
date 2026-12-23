"""Test a two-trit Proth criterion, random prefix filters and position splits."""
from math import gcd
from random import Random
from statistics import median
from time import process_time

import numpy as np
from flint import fmpz

from principal_window import FIRST


def trit(a, b, j):
    """Digit j of a/b, numbered from 1 after the ternary point."""
    return int((pow(fmpz(3), j-1, b)*a % b)*3//b)


def match(h, j):
    n = h+1
    return trit(1, n, j) == trit(n+h, n*h, j)


def direct(h):
    return pow(fmpz(3), h//2, h+1) == h


def check_labels():
    counts = np.zeros((3, 3), dtype=int)
    for m in range(3, 402, 2):
        h = 5 << m
        n, e = h+1, h//2
        assert pow(3, e, h) == 1
        x = trit(1, n, e)
        y = trit(h+n, n*h, e)
        r = pow(3, e, n)
        assert x == r % 3
        assert y == (x-1+(r == h)) % 3
        assert (x == y) == bool(fmpz(n).is_prime()) == direct(h)
        if m <= 15:
            power = 3**e
            assert (power//n % 3, power*(n+h)//(n*h) % 3) == (x, y)
        counts[x, y] += 1
    print("200 labels, two-digit counts by row", counts.tolist())


def check_filter():
    # Compare directly computed leading blocks with their shifted complements.
    tested = [0]*4
    collisions = [0]*4
    prime_blocks = 0
    for m in range(3, 14, 2):
        h = 5 << m
        n = h+1
        r = pow(3, h//2, n)
        prime = bool(fmpz(n).is_prime())
        if not prime:
            assert gcd(r+1, n) == 1
        for i, scale in enumerate((3, 9, 27, 81)):
            hits = 0
            for k in range(1, n):
                left = (scale*k)//n
                right = scale*(k*r % n)//n
                if left+right == scale-1:
                    hits += 1
                    if not prime:
                        distance = (k*(r+1)) % n
                        assert scale*min(distance, n-distance) < n
            if prime:
                assert hits == h
                prime_blocks += h
            else:
                assert hits <= 2*((n-1)//scale)
                tested[i] += h
                collisions[i] += hits
    print("random multiplier control, prime blocks", prime_blocks,
          "composite blocks per depth", tested, "passes", collisions)
    assert (1 << 78)*27_363_492*3 < 3**66


def matrix(m, bits, cap=4096):
    h = 5 << m
    n, width = h+1, 1 << bits
    assert direct(h) and h % (width*width) == 0
    height = h//width
    rows = range(height)
    if height > cap:
        # Use complete pairs of rows related by the half-period shift.
        selected = Random(2*m+bits).sample(range(height//2), cap//2)
        rows = selected + [a+height//2 for a in selected]
    table = np.empty((len(rows), width))
    for i, a in enumerate(rows):
        x = pow(3, a*width+1, n)
        y = pow(3, a*width, h)
        for b in range(width):
            table[i, b] = ((x*h+3*y*n)//(n*h)) % 3 == 0
            if i < 4:
                assert bool(table[i, b]) == match(h, 1+a*width+b)
            x = 3*x % n
            y = 3*y % h
    # The squared singular values are the eigenvalues of the column Gram matrix.
    values = np.linalg.eigvalsh(table.T @ table)
    errors = np.cumsum(values)/table.size
    ranks = [width-int(np.count_nonzero(errors <= error**2)) for error in (1/16, 1/4)]
    delta = table[:len(rows)//2]-table[len(rows)//2:]
    print("position split", m, len(rows), width, "ranks at RMS 1/16 and 1/4", ranks,
          "mean squared row difference", round(float(np.mean(delta**2)), 5))


def check_arcs():
    # A direct count on two full grids and all translates of their stride.
    for m, width in ((3, 1), (7, 4)):
        h = 5 << m
        n = h+1
        step = 20*width
        x = np.arange(n)
        y = np.arange(h)[:, None]
        forward = (x*h+3*y*n) % (3*n*h) < n*h
        reverse = ((-x % n)*h+3*y*n) % (3*n*h) < n*h
        differences = (forward != reverse).astype(int)
        assert sum(2*abs(n-2*k) for k in range(1, n)) == (n-1)**2
        for offset in range(step):
            count = int(differences[offset::step].sum())
            # The symmetric difference of two arcs has at most two components.
            assert abs(3*n*count-(h//step)*(n-1)**2) <= 6*n*n


def phase_checks():
    rng = Random(8297)
    checked = 0
    # Directly check translated phase cancellation in both coordinates.
    for m in (7, 13, 15, 25, 39, 55, 75, 85, 127):
        h = 5 << m
        n, width = h+1, 1 << (m//4)
        height = h//width
        assert pow(3, height*width//2, n) == n-1
        assert pow(3, height*width//2, h) == 1
        assert (pow(3, height, h)-1)*(pow(3, width, h)-1) % h == 0
        if width >= 4:
            assert gcd(pow(3, width, h)-1, h) == 20*width
        for _ in range(40):
            a = rng.randrange(height)
            i, j = rng.sample(range(width), 2)
            first, second = a*width+i*height, a*width+j*height
            assert pow(3, first, n) != pow(3, second, n)
            phase = pow(3, first, h)-pow(3, second, h)
            assert phase % h == (pow(3, i*height, h)-pow(3, j*height, h)) % h
            checked += 1
    print("shift checks", checked)
    last = 3*FIRST-2
    assert last < 10**9 and FIRST//4-256 == 83_047_945
    # ln(2)<7/10, so the two Fourier norm bounds use this rational majorant.
    assert 2*(40+7*(2*last+8))*(40+7*(last+3)) < 100*(1 << 61)


def benchmark():
    for start in (255, 1023, 2047, 4095):
        labels = [5 << m for m in range(start, start+8, 2)]
        t_direct, t_digits = [], []
        for turn in range(3):
            jobs = [(direct, t_direct), (lambda h: match(h, h//2), t_digits)]
            if turn % 2:
                jobs.reverse()
            answers = []
            for operation, timings in jobs:
                before = process_time()
                answers.append([operation(h) for h in labels])
                timings.append(1000*(process_time()-before)/len(labels))
            assert answers[0] == answers[1]
        print("first m", start, "direct ms", round(median(t_direct), 4),
              "digits ms", round(median(t_digits), 4),
              "ratio", round(median(t_digits)/median(t_direct), 2))


if __name__ == "__main__":
    check_labels()
    check_filter()
    check_arcs()
    phase_checks()
    for exponent, split in ((7, 2), (13, 4), (15, 6), (25, 6), (39, 9)):
        matrix(exponent, split, 32768 if exponent < 20 else 1024)
    benchmark()
