"""Independent seed certificates and prime progression for the 61/73 step."""

from collections import Counter
from math import isqrt

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_quartet_check import is_prime, primes


BASES = (61, 73)
W = 1 << 29
S = W // 4
GAP = 2*S
D = 1 << 30
MOD = 4*D
L = 332_192_807
MIN_K = 7*W//8 + 2
SMALL = tuple(primes(isqrt(2*W)))


def lucas(n):
    """Centered Lucas test on the full seed, using traces of 2+sqrt(3)."""
    assert n % 24 == 7 and (n+1) % D == 0 and n < D**3//8
    a, b = 2, 4
    for bit in bin((n+1)//2)[2:]:
        middle = (a*b - 4) % n
        if bit == '0':
            a, b = (a*a - 2) % n, middle
        else:
            a, b = middle, (b*b - 2) % n
    if a != n-2:
        return False
    product, delta = divmod((n+1)//D + D//2, D)
    disc = (delta-D//2)**2 + 4*product
    assert product == 0 or isqrt(disc)**2 != disc
    return True


def classify(n):
    """An odd valuation settles the mark. Strip even valuations and continue."""
    left = n
    for p in SMALL:
        if p % 8 not in (1, 7) or left % p:
            continue
        v = 0
        while left % p == 0:
            left //= p
            v += 1
        if v % 2:
            return v % 4 == 1 and isqrt(left)**2 == left, 'valuation'
    if left == n and lucas(n):
        return True, 'Lucas'
    if left != n and is_prime(left):
        return True, 'residual prime'
    # A squarefree composite has at least two simple prime divisors.
    assert left > 1 and fmpz(left).moebius_mu()
    return False, 'squarefree residual'


def seeds(d):
    methods = Counter()
    result = []
    center = 1 << (d+2)
    for j in range((isqrt(center)+1)//(D//2) + 1):
        for w in (j*(D//2)-1, j*(D//2)+1):
            if w <= 0 or w*w >= center or w % 3 == 0:
                continue
            assert w*w % D == 1
            hit, method = classify(center - w*w)
            methods[method] += 1
            if hit:
                result.append(w)
    print('base, total, certificates, marked', d, sum(methods.values()), methods, result)
    return result


def sign(w):
    return 1 if w % 12 in (1, 11) else -1


def lift_sign(w, m):
    # The trace recurrence modulo twelve has period eight at every odd height >=3
    # after the first step. Use the first positive exponent with the same residue.
    assert m % 2 and w % 6 in (1, 5)
    a, b = 2, w % 12
    values = []
    for _ in range(16):
        values.append(b)
        a, b = b, (w*b - 8*a) % 12
    assert values[:8] == values[8:]
    return sign(values[(m-1) % 8])


def parities(q, marked):
    words = {}
    for d in BASES:
        for source in (1, 5):
            target = lift_sign(source, d)
            bits = [0]*4
            for w in marked[d]:
                if lift_sign(w, q) == target:
                    square = pow(w*w, q, MOD)
                    assert square % D == 1
                    bits[(square-1)//D] ^= 1
            words[d, sign(source)] = target, bits
    odd = []
    for source in (1, -1):
        if sum(sum(words[d, source][1][:2]) for d in BASES) % 2:
            odd.append(source)
    return words, odd


def trial_prime(n):
    assert 2 <= n < 2*W
    for p in SMALL:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return True


def progression(marked):
    start = (max(2*L+4096, 2*MIN_K + 1-GAP) + 60)//61
    print('first integer, minimum late index', start, MIN_K)
    matches = []
    for q in range(start | 1, start + 30_000, 2):
        if q % 24 == 7 or q % 3 == 0 or not trial_prime(q):
            continue
        if 73*q + GAP >= 2*W:
            break
        if not all(trial_prime(d*q + GAP) for d in BASES):
            continue
        words, odd = parities(q, marked)
        assert min((d*q+GAP-1)//2 for d in BASES) >= MIN_K
        print('q, residue, marked words, odd signs', q, q % 24, words, odd)
        if not odd:
            continue
        matches.append(q)
        if len(matches) >= 5:
            margins = [d*(2*matches[-5] - q) + shift + 2 - 2*L
                       for d in BASES for shift in (0, GAP)]
            if min(margins) > 0:
                print('first valid window, margins', matches[-5:], margins)
                return
    raise AssertionError('No five valid rows in the allotted range')


if __name__ == '__main__':
    assert pow(9, S, MOD) == D+1
    marked_seeds = {d: seeds(d) for d in BASES}
    for residue in (1, 5, 11, 13, 17, 19, 23):
        print('residue, parity words and odd signs', residue, parities(residue, marked_seeds))
    progression(marked_seeds)
