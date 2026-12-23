"""A standalone Lucas proof with one index pair for translated sphere labels."""
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_sphere_lucas import candidate, certify, odd_trace, powers, term
from grid_translate_family import B, R


def joint(trace, b, index, n):
    """Return D_(2^(2b+1)-index²)(trace), D_index(trace), and product count."""
    if b < 1 or index <= 0 or not index % 2 or index.bit_length() > b+1:
        raise ValueError("Expected a positive odd index below 2^(b+1)")
    bits = "1"+format(index, f"0{b+1}b")
    # a=2, u=1. Keep traces of a, u and a-u. The next signs read low to high.
    large = (trace*trace-2) % n
    small = complement = trace % n
    products = 1
    for i in range(b, 0, -1):
        plus = bits[i] == bits[i-1]
        added = (large*small-complement) % n
        large = (large*large-2) % n
        if plus:
            small = added
        else:
            small, complement = complement, added
        products += 2

    # a=2^(b+1), u=index. Each remaining bit changes a to 2a or 2a-u.
    if bits[1] == "1":
        large, complement = complement, (complement*small-large) % n
        products += 1
    for i in range(2, b+1):
        middle = (large*complement-small) % n
        if bits[i] == "0":
            large, complement = (large*large-2) % n, middle
        else:
            large, complement = middle, (complement*complement-2) % n
        products += 2
    return (large*complement-small) % n, small, products+1


def proof(e, b, j):
    """Generate the witness and test the complete Lucas condition, with costs."""
    n = candidate(e, b, j)
    x = 4
    for _ in range(e):
        x = (x*x-2) % n
    large, small, products = joint(x, b, abs(j), n)
    for _ in range(e-1):
        large = (large*large-2) % n
    return (large+small) % n, products+2*e-1


def pair_checks():
    cases = 0
    for b in range(1, 11):
        for j in range(1, 2 << b, 2):
            top = abs((2 << (2*b))-j*j)
            for x, n in ((-4, 35), (2, 81), (0, 2), (97, 1_000_003)):
                large, small, products = joint(x, b, j, n)
                assert large == odd_trace(x, top, n) % n
                assert small == odd_trace(x, j, n) % n
                assert products == 4*b+(j >> b)
                cases += 1
    print("Joint trace pairs checked", cases)


def price(e, b, j):
    top = (2 << (2*b))-j*j
    old = 2*e-1+2*(top.bit_length()+abs(j).bit_length()-2)
    new = 2*e-1+4*b+(abs(j) >> b)
    return old, new


def translations():
    r, b = 70, 5
    radius = isqrt(2 << (2*b))
    count = primes = upper = savings = 0
    for j in range(-radius, radius+1):
        if not j % 2 or not (1+(j << r)) % 3:
            continue
        for mask in range(16):
            delta = (357*mask) << 51
            e = (delta & -delta).bit_length()-1 if delta else r
            width = r+b-e
            moved = ((j << r)-delta) >> e
            n = candidate(e, width, moved)
            assert n == (2 << (2*(r+b)))-(1+(j << r)-delta)**2
            observed, products = proof(e, width, moved)
            reference = term(*powers(n, e), n, width, moved)
            assert observed == reference
            assert (observed == 0) == bool(fmpz(n).is_prime())
            previous, current = price(e, width, moved)
            assert products == current
            count += 1
            primes += observed == 0
            upper += abs(moved) >> width
            savings += previous-current
    print("Translated controls, primes, high-index cases, total products saved",
          count, primes, upper, savings)


def bounds():
    assert (R, B) == (166_096_393, 27)
    least = (2*(R+B)+4)//3
    free = R-4-least-48_402_919
    largest = least+free-1
    assert (least, free, largest) == (110_730_948, 6_962_522, 117_693_469)
    for e in (least, largest):
        width = R+B-e
        old_low = 6*R-4*e+49
        new_high = 2*e+4*width
        assert 10000*new_high < 8160*old_low
        print("e, old lower, new upper, minimum savings", e, old_low, new_high,
              old_low-new_high)


def benchmark():
    """Compare generation and verification on short translated examples."""
    for e in (96, 192, 384, 768):
        width = (e-2)//2
        offset = 3*((1 << (width-10))+17)
        labels = [(j << (width-4))-offset for j in (-15, -9, 3, 9, 15, 21)]
        elapsed = {False: [], True: []}
        for run in range(4):
            outputs = {}
            for fresh in (bool(run % 2), not bool(run % 2)):
                started = process_time()
                if fresh:
                    outputs[fresh] = [proof(e, width, j)[0] == 0 for j in labels]
                else:
                    outputs[fresh] = [certify(e, width, j) for j in labels]
                elapsed[fresh].append(1000*(process_time()-started)/len(labels))
            assert outputs[False] == outputs[True]
        old, new = (median(elapsed[fresh]) for fresh in (False, True))
        print("e, earlier and joint ms per label, ratio",
              e, round(old, 4), round(new, 4), round(old/new, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    pair_checks()
    translations()
    bounds()
    benchmark()
    print("CPU seconds", round(process_time()-started, 4))
