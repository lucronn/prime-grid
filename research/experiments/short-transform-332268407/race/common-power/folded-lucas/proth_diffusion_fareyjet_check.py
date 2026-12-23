"""Independent threshold, polynomial evaluation, and proof timing checks."""
from decimal import Decimal, localcontext
from heapq import heappop, heappush
from itertools import product
from statistics import median
from time import process_time

from flint import ctx, fmpz
from proth_diffusion_fareyjet import monomials, polynomial_jets


def check_thresholds():
    m = 332_192_807
    last = 3073+6*((1 << 26)-1)
    assert (1 << 64)-29*last**2 > 9
    answers = [
        (1, 110730958, 221461916),
        (2, 99657869, 398631476),
        (3, 96889596, 581337576),
        (6, 91132573, 1087710994),
        (12, 87606436, 2084321527),
        (32, 84898340, 5414784358),
        (64, 83996764, 10732614547),
        (128, 83528614, 21363084752),
    ]
    for degree, length, expected in answers:
        n = len(monomials(degree))
        height = ((m-3)//2+32)*sum(i+j for i, j in monomials(degree))
        with localcontext() as context:
            context.prec = 64
            penalty = n*(Decimal(n-1)/4+Decimal(n).ln()/Decimal(2).ln()/2)
            margins = []
            for low in (length-1, length):
                heap = [m*j for j in range(n)]
                total = 0
                for _ in range(n):
                    weight = heappop(heap)
                    total += weight
                    heappush(heap, weight+low)
                margins.append(total-height-penalty)
            assert margins[0] < 0 < margins[1] and expected == weight
            print("Degree, sufficient length and margins", degree, length,
                  *(round(v, 5) for v in margins))


def check_evaluations():
    count = 0
    terms = monomials(4)
    for m, length, precision in ((11, 3, 27), (19, 6, 55), (31, 9, 93)):
        modulus = 1 << precision
        for a0 in (0, 1, 2, (1 << length)-1):
            rows, moduli = polynomial_jets(a0, length, m, precision, terms)
            for u, w in product((-1, 0, 2, 7), (-3, 0, 1, 8)):
                a = a0+(u << length)
                k = (5 << (m-3))+(w << m)
                z = 0
                for bit in range(precision):
                    if (a*a+2*z*z+z-k) & (1 << bit):
                        z += 1 << bit
                assert (a*a+2*z*z+z-k) % modulus == 0
                evaluation = [u**i*w**j << (length*i+m*j)
                              for j in range(precision//m+1)
                              for i in range(precision//length+1) if length*i+m*j < precision]
                assert len(evaluation) == len(moduli)
                for row, (b, c) in zip(rows, terms, strict=True):
                    value = sum(p*q for p, q in zip(row, evaluation, strict=True))
                    assert (value-a**b*z**c) % modulus == 0
                    count += 1
    print("Monomial evaluations", count)


def time_proth():
    for r, count in ((4, 2), (5, 3), (5, 1), (8, 2), (9, 1), (10, 1), (12, 1), (10, 16)):
        m = 2*r+3
        numbers = [1+(29*(1+6*i)**2 << m) for i in range(count)]
        assert all(n % 24 == 17 and n < (1 << (2*m)) for n in numbers)
        expected = [bool(fmpz(n).is_prime()) for n in numbers]
        repeats = 10000//count
        runs = []
        for _ in range(5):
            start = process_time()
            for _ in range(repeats):
                flags = [pow(3, (n-1)//2, n) == n-1 for n in numbers]
            runs.append((process_time()-start)/repeats)
            assert flags == expected
        print("r, count, primes and median batch microseconds", r, count,
              sum(expected), round(median(runs)*1e6, 4))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_thresholds()
    check_evaluations()
    time_proth()
    print("CPU", process_time()-start)
