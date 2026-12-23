"""One-way readout bound and exact tests of a fast power-of-two root."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
import sys
from time import perf_counter

from flint import fmpz

from phase_screen import cube_average
from shift_test import HERE, M, negative, shifted_count


def lift(z, bits):
    """Solve w+2w²=z by Newton steps, carrying the inverse derivative."""
    if bits < 1:
        raise ValueError("the precision must be positive")
    root, inverse, width, mask = z & 1, 1, 1, 1
    while width < bits:
        width = min(2*width, bits)
        mask = (1 << width)-1
        root = (root-(root+2*root*root-z)*inverse) & mask
        inverse = inverse*(2-(4*root+1)*inverse) & mask
    assert (root+2*root*root-z) & mask == 0
    assert (inverse*(4*root+1)) & mask == 1
    return root, inverse


def phase(root, n):
    return negative(root, n) ^ negative(2*root, n)


def arithmetic(n):
    bits, height = n.bit_length(), 10
    slots = height-(bits+1)//2
    radix, step = 1 << bits, 1 << (height-slots)
    assert slots >= 1 and n % (1 << height) == (1 << height)-1 and step*step % radix == 0
    # Direct polynomial image, independent of Newton lifting.
    roots = [-1]*radix
    for w in range(radix):
        z = (w+2*w*w) % radix
        assert roots[z] == -1
        roots[z] = w
    first = [0]*(n+1)
    for base in range(n+1):
        if base & (step*((1 << slots)-1)):
            continue
        root, slope = lift(base, bits)
        high, low = divmod(root, step)
        for y in range(1 << slots):
            z = base+step*y
            recovered = low+step*((high+slope*y) % (radix//step))
            assert recovered == roots[z]
            first[z] = recovered

    signs = {key: bytearray() for key in ("prime_power_control", "lift", "parity", "fold", "jacobi")}
    modulus = fmpz(n)
    prime = bool(modulus.is_prime())
    for t in range(n):
        z = t*t % n
        full = pow(z, (n+1)//4, n)
        if prime:
            assert full in (t, -t % n)
        w = first[z]
        signs["prime_power_control"].append(phase(full, n))
        signs["lift"].append(phase(w, radix))
        signs["parity"].append(w.bit_count() % 2)
        signs["fold"].append(phase(w*w % n, n))
        signs["jacobi"].append(fmpz(w+1).jacobi(modulus) < 0)
    length = (n+1)//32
    results = {}
    for key, values in signs.items():
        hits = shifted_count(values, length)
        cube = cube_average([1-2*v for v in values], length//4)
        results[key] = dict(pair_count=hits, cube=str(cube))
    return dict(n=n, prime=prime, slot_bits=slots, lifted_labels=n+1,
                pairs=n*length, results=results)


def product_trace(indices):
    """Trace of a product of X, Z, -X, -Z, using their action on both basis states."""
    trace = 0
    for start in (0, 1):
        state = start
        sign = 1
        for y in reversed(indices):
            if y >= 2:
                sign = -sign
            if y % 2 == 0:
                state ^= 1
            elif state:
                sign = -sign
        if state == start:
            trace += sign
    return trace


def multiply(left, right, p):
    out = Counter()
    for a, c in left.items():
        for b, d in right.items():
            out[(a+b) % p] += c*d
    return out


def group_ring(p, height, r, multiplier, offset):
    """Compare every coefficient in Z[T]/(T^p-1) of a matrix moment."""
    step = 1 << (height-2)
    k = (p+1) >> height
    assert (k << height) == p+1
    bases = [x for x in range(p) if k*x % p < k*step]
    assert len(bases) == k*step
    assert sorted(x+step*y for x in bases for y in range(4)) == list(range(p+1))
    labels = [[] for _ in range(p)]
    for t in range(p):
        labels[(multiplier*t*t+offset) % p].append(t)
    matrices = {indices: product_trace(indices) for indices in product(range(4), repeat=2*r)}
    even = sum(all(indices.count(y) % 2 == 0 for y in range(4)) for indices in matrices)
    assert even <= (2*r)**r*4**r
    branches = 0
    for x in bases:
        roots = [labels[(x+step*y) % p] for y in range(4)]
        # S = A X + B Z, so S²=(A²+B²)I before the Y normalization.
        total = Counter()
        for j in range(2):
            component = Counter(roots[j])
            component.subtract(roots[j+2])
            total.update(multiply(component, component, p))
        moment = Counter({0: 2})
        for _ in range(r):
            moment = multiply(moment, total, p)
        direct = Counter()
        for indices, trace in matrices.items():
            if trace:
                for pts in product(*(roots[y] for y in indices)):
                    direct[sum(pts) % p] += trace
                    branches += 1
        assert moment == direct
    return dict(p=p, height=height, r=r, multiplier=multiplier, offset=offset,
                rows=len(bases), branches=branches, even=even)


def signed_slots():
    """Check the multiplicity expansion including slots with a zero root."""
    p = 127
    cases = 0
    for value in range(p):
        roots = [t for t in range(p) if t*t % p == value]
        for count in range(1, 9):
            direct = Counter(sum(t) % p for t in product(roots, repeat=count))
            expansion = Counter()
            for signs in product((-1, 1), repeat=count-1):
                coefficient = 1+sum(signs)
                if count % 2:
                    assert coefficient % p
                for root in roots:
                    expansion[coefficient*root % p] += 1
            if value == 0:
                assert expansion[0] == 1 << (count-1)
            else:
                assert direct == expansion
            cases += 1
    return cases


def constants(j, r):
    b = M+31
    assert b == 332192839 and 2*r < 1 << 38 and b+2 < 1 << 29
    assert 2*(M-j) >= b
    # Use only integer bit lengths and the lower endpoint p ≥ 2^(b−1).
    diagonal = (j-(8*r-1).bit_length())*r
    other = (b-1)//2-j-2*r-70
    message = min(diagonal, other)-1-66*r
    assert message >= 100_000_000
    word = b-(M-j)
    fold_bits = 2*word + 3*(2*word+j+5)
    return dict(j=j, half_moment=r, diagonal=diagonal, other=other,
                message_bits=message, entangled_qubits=message//2,
                high_word=word, lifted_parities=message//(2*word+1),
                folded_signs=message//fold_bits, bits_per_fold=fold_bits)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the initial calculation only")
    start = perf_counter()
    samples = [arithmetic((k << 10)-1) for k in (41, 65, 83, 101, 107, 113, 143)]
    assert sum(s["prime"] for s in samples) == 4
    moments = [group_ring(p, height, r, a, c)
               for p, height, r in ((31, 5, 2), (47, 4, 2), (79, 4, 3), (127, 7, 2))
               for a, c in ((1, 0), (3, 5))]
    result = dict(samples=samples, moments=moments, signs=signed_slots(),
                  limits=[constants(192, 971000), constants(100000, 1660)],
                  precision_doublings=(M+30).bit_length())
    elapsed = perf_counter()-start
    path = HERE/"hensel_phase.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result["limits"], result["signs"], "doublings", result["precision_doublings"])
    print(sum(s["pairs"] for s in samples), "pairs per method",
          sum(s["lifted_labels"] for s in samples), "reconstructions",
          sum(m["branches"] for m in moments), "matrix terms", round(elapsed, 4), "s")
    for prime in (True, False):
        for key in samples[0]["results"]:
            rows = [s for s in samples if s["prime"] == prime]
            pairs = [s["results"][key]["pair_count"]/s["pairs"] for s in rows]
            cubes = [float(Fraction(s["results"][key]["cube"])) for s in rows]
            print(prime, key, [round(v, 7) for v in (min(pairs), max(pairs), min(cubes), max(cubes))])


if __name__ == "__main__":
    main()
