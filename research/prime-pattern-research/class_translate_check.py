"""Independent local filters and square-product controls for class_translates.py."""

from collections import Counter, defaultdict
from math import gcd, isqrt, prod

from class_translates import dependencies
from dyadic import N_BITS
from structure import primes_through


def half_products(norms, signs):
    out = [(0, 1)]
    for norm, sign in zip(norms, signs):
        out += [(bits ^ sign, value*norm) for bits, value in out]
    return out


def square_masks(norms):
    """Join half products by quadratic character. Check all matches exactly."""
    signs = [0]*len(norms)
    for p in primes_through(151)[1:]:
        if any(v % p == 0 for v in norms):
            continue
        for i, value in enumerate(norms):
            signs[i] = (signs[i] << 1) | (pow(value, p//2, p) != 1)
    split = len(norms)//2
    left = defaultdict(list)
    for i, (bits, value) in enumerate(half_products(norms[:split], signs[:split])):
        left[bits].append((i, value))
    for j, (bits, value) in enumerate(half_products(norms[split:], signs[split:])):
        for i, a in left[bits]:
            square = a*value
            if (i or j) and isqrt(square)**2 == square:
                yield (j << split) + i


def controls():
    primes = primes_through(16000)
    for normalized in (False, True):
        counts = Counter()
        examples = {}
        seen = set()
        for n in range(7, 16, 2):
            for k in range(1, 65, 3):
                q = k << (n-2)
                value = 4*q-1
                if not normalized and value in seen:
                    continue
                seen.add(value)
                shifts = [16*k*i for i in range(1, 16)] if normalized else list(range(16))
                norms = [(value+(2*x+1)**2)//4 for x in shifts]
                kernel = set(square_masks(norms))
                assert kernel == set(dependencies(norms, primes))
                individual = any(1 < gcd(value, 2*x+1) < value for x in shifts)
                survived = all(value % p for p in primes if p <= 64)
                counts["inputs"] += 1
                counts["individual"] += individual
                counts["TF64"] += survived
                counts["TF64 individual"] += survived and individual
                found = False
                for mask in sorted(kernel):
                    xs = [x for i, x in enumerate(shifts) if mask >> i & 1]
                    left = isqrt(prod(value+(2*x+1)**2 for x in xs))
                    right = prod(2*x+1 for x in xs)
                    counts["relations"] += 1
                    counts["zero"] += 0 in xs
                    counts["nonunit"] += gcd(right, value) > 1
                    counts["TF64 relations"] += survived
                    for sign in (-1, 1):
                        divisor = gcd(value, left+sign*right)
                        if 1 < divisor < value:
                            found = True
                            examples.setdefault((survived, individual), (value, xs, divisor))
                counts["factored"] += found
                counts["TF64 factored"] += survived and found
                counts["new"] += found and not individual
                counts["TF64 new"] += survived and found and not individual
        print("normalized", normalized, dict(counts), examples)


def local_filters():
    primes = primes_through(1 << 20)
    allowed = [p for p in primes if p > 2**14 and (-pow(2, N_BITS-18, p)) % p < 65536]
    assert (len(allowed), sum(allowed)) == (19324, 5170008758)
    small = [p for p in primes if p <= 30 and p != 3]
    split = []
    for p in primes:
        if p > 30 and all(pow(t, p//2, p) == 1 for t in small):
            split.append(p)
            if len(split) == 48:
                break
    assert split[11::12] == [150329, 265711, 396881, 564041]
    # Build periodic bits for each shift independently. Bit j denotes k=3j+1.
    masks = [0]*15
    limit = ((1 << 16)+2)//3
    for x in range(1, 16):
        indices = range(limit)
        for q in split[:12]:
            base = pow(2, N_BITS-2, q)
            indices = [j for j in indices if pow((3*j+1)*base+x*(x+1), q//2, q) != q-1]
        masks[x-1] = sum(1 << i for i in indices)
    occupied = 0
    for mask in masks:
        occupied |= mask
    mask_sum = sum(mask.bit_count() << j for j, mask in enumerate(masks))
    print("split prefix through 2^16", occupied.bit_count(), "mask sum", mask_sum)


if __name__ == "__main__":
    controls()
    local_filters()
