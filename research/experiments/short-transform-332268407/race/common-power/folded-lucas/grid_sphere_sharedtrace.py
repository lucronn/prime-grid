"""A coupled scalar recurrence for the signed strip's joint Lucas product."""
from math import factorial, gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_mat
import numpy as np

from grid_sphere_lucas import candidate, odd_trace, powers, term
from grid_sphere_orbitsigns import remaining_labels
from grid_translate_family import B, J, R


def factors(x, y, modulus, b, count):
    """D_{Q-j²}(Y) + D_j(X), starting at j=1 and stepping by two."""
    q = 2 << (2*b)
    if not 0 < count <= (isqrt(q)+1)//2:
        raise ValueError("Odd index outside the strip")
    stride = y
    for _ in range(3):
        stride = (stride*stride-2) % modulus
    step = (x*x-2) % modulus
    previous_scale, scale = 2, stride
    previous_linear = linear = x
    previous_main = main = odd_trace(y, q-1, modulus)
    previous_offset = offset = odd_trace(y, q+7, modulus)
    yield (main+linear) % modulus
    for _ in range(count-1):
        next_main = (scale*main-previous_offset) % modulus
        next_offset = (scale*offset-stride*previous_offset+previous_main) % modulus
        previous_main, main = main, next_main
        previous_offset, offset = offset, next_offset
        previous_scale, scale = scale, (stride*scale-previous_scale) % modulus
        previous_linear, linear = linear, (step*linear-previous_linear) % modulus
        yield (main+linear) % modulus


def product(values, modulus):
    iterator = iter(values)
    total = next(iterator)
    for value in iterator:
        total = total*value % modulus
    return total


def dickson(x, index, modulus):
    """D_index(x) also at zero and even indices."""
    left, right = 2, x
    for bit in bin(index)[2:]:
        middle = (left*right-x) % modulus
        if bit == "0":
            left, right = (left*left-2) % modulus, middle
        else:
            left, right = middle, (right*right-2) % modulus
    return left


def batch(r, b):
    bound = isqrt(2 << (2*b))
    return {j: candidate(r, b, j) for j in range(-bound, bound+1)
            if j % 2 and (1+(j << r)) % 3}


def controls():
    inputs = primes = batches = compared = 0
    for b in range(1, 6):
        for r in (2*b+2, 2*b+3, 2*b+7):
            labels = batch(r, b)
            for selection in (labels, dict(list(labels.items())[::3])):
                modulus = prod(selection.values())
                expected = [n for n in selection.values() if fmpz(n).is_prime()]
                inputs += len(selection)
                primes += len(expected)
                batches += 1
                x, y = powers(modulus, r)
                count = (isqrt(2 << (2*b))+1)//2
                terms = list(factors(x, y, modulus, b, count))
                for i, value in enumerate(terms):
                    assert value == term(x, y, modulus, b, 2*i+1)
                compared += count
                chosen = sorted({abs(j)//2 for j in selection})
                selected = product((terms[i] for i in chosen), modulus)
                assert gcd(modulus, selected) == prod(expected)
                assert gcd(modulus, product(terms, modulus)) == prod(expected)
    print("Batches, labels, primes, terminal comparisons", batches, inputs, primes, compared)


def small_alias():
    r, b = 8, 3
    labels = batch(r, b)
    modulus = prod(labels.values())
    count = (isqrt(2 << (2*b))+1)//2
    x, y = powers(modulus, r)
    base = factorial(257)
    c = 1+base//(base & -base)
    assert c % 2 == 0
    alternate = (dickson(x, c, modulus), dickson(y, c, modulus))
    original = product(factors(x, y, modulus, b, count), modulus)
    changed = product(factors(*alternate, modulus, b, count), modulus)
    expected = prod(n for n in labels.values() if fmpz(n).is_prime())
    assert gcd(modulus, original) == expected > 1 and gcd(modulus, changed) == 1
    for m in range(2, 258):
        pair = powers(m, r)
        assert tuple(dickson(t, c, m) for t in pair) == pair
    print("Alias index bits, equal small observations, original gcd, changed gcd",
          c.bit_length(), 256, expected, gcd(modulus, changed))


def short_modulus():
    # A known prime divisor of the rejected label j=26180729.
    p = 878_814_913
    assert fmpz(p).is_prime()
    assert (pow(2, 2*R+2*B+1, p)-(1+26_180_729*pow(2, R, p))**2) % p == 0
    x = dickson(4, pow(2, R, p*p-1), p)
    y = dickson(4, pow(2, 2*R-1, p*p-1), p)
    count = 8192
    costs = [[], []]
    for run in range(3):
        for direct in (run % 2, 1-run % 2):
            started = process_time()
            if direct:
                reference = [term(x, y, p, B, 2*i+1) for i in range(count)]
                full = product(reference, p)
            else:
                trial = list(factors(x, y, p, B, count))
                fast = product(trial, p)
            costs[direct].append((process_time()-started)*1000)
        assert reference == trial and full == fast
    checks = 0
    for order in range(1, 8):
        for degree in range(5):
            size = (order+1)*(degree+1)
            rows = [[pow(i, d, p)*trial[i+k] % p for k in range(order+1)
                     for d in range(degree+1)] for i in range(size)]
            assert nmod_mat(rows, p).det()
            checks += 1
    print("Short prime, terms, product, full-rank matrices", p, count, fast, checks)
    print("Recurrence and direct median ms", *(round(median(c), 3) for c in costs))


def inside(labels, bound):
    high = np.searchsorted(labels, bound, side="right")
    return int(high-np.searchsorted(labels, -bound))


def ladder_cost(labels):
    """Sum the bit lengths minus one by counting exact threshold crossings."""
    q = 2 << (2*B)
    total = sum(inside(labels, isqrt(q-(1 << i))) for i in range(1, 2*B+1))
    total += sum(len(labels)-inside(labels, (1 << i)-1)
                 for i in range(1, J.bit_length()))
    return total*2


def selected_costs():
    size = unique = total = 0
    for residue, labels in remaining_labels():
        size += len(labels)
        if residue == 3:
            left = np.append(labels, J+1)
        if residue == 9:
            opposite = -labels
            labels = labels[left[np.searchsorted(left, opposite)] != opposite]
        unique += len(labels)
        total += ladder_cost(labels)
    assert (size, unique, total) == (12_266_645, 11_940_393, 1_887_337_932)
    count = (J+1)//2
    initial = 4+2*(2*B+(2*B+1))
    first = 2*R-1
    direct = total+unique-1
    coupled = initial+5*(count-1)+unique-1
    print("Survivors, distinct absolute indices, lower bytes", size, unique,
          size*(2*R+26)//8+1)
    print("Direct and recurrence terminal products, whole-chain products",
          direct, coupled, first+direct, first+coupled)
    # Only charge one fixed-width output for each starting-trace iteration.
    # The bit-width sum is the same when labels are split into batches.
    byte_floor = size*(2*R+26)*first//8
    year = 365*86400
    print("Starting-trace writes alone, PB/s for one year, years at 320 GB/s",
          byte_floor/year/10**15, byte_floor/year/(320*10**9))
    return size


def bounds(size):
    width = 2*J
    bits = (size*(R+25)-12*width*width.bit_length())//2
    assert bits == 1_018_656_842_928_017
    pairs, extra = divmod(size, 2)
    q = 2 << (2*B)
    # The leading coefficients are smallest at the two outer ends.
    edge = pairs*(q-J**2)+2*J*pairs*(pairs-1)
    edge -= 4*pairs*(pairs-1)*(2*pairs-1)//6
    span_x = 2*edge+extra*(q-(J-2*pairs)**2)
    span_y = 2*pairs*pairs+extra*(2*pairs+1)
    print("Common odd index lower bits, X span, Y span, terms",
          bits, span_x, span_y, 2*size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    controls()
    small_alias()
    short_modulus()
    bounds(selected_costs())
    print("CPU seconds", round(process_time()-start, 4))
