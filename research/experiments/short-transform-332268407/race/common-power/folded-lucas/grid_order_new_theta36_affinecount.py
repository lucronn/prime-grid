"""Half-period counts, sparse position recovery and bounds for affine prime draws."""
from functools import reduce
from math import comb, gcd, isqrt, prod
from operator import xor
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from grid_companion_powers import viewer_sieve
from grid_order_new_theta36_screenyield import N, TWO, Y, prove
from grid_record_ternary_sparse import number, solve
from grid_strip_holdout import small_primes
from mersenne_grid_selection import GRID, LAST, WIDTH

M = 4_759_883
BITS = 23
CAP = 9
STEPS = (1, WIDTH-1, WIDTH, WIDTH+1)
Z = fmpz_mod_poly_ctx(2).gen()
MODULUS = Z**BITS + Z**5 + 1
assert MODULUS.is_irreducible() and M < 1 << BITS
FIELD = fq_default_ctx(modulus=MODULUS)
RING = fq_default_poly_ctx(FIELD)


def element(value):
    return FIELD([(value >> j) & 1 for j in range(BITS)])


def tag(position):
    assert 1 <= position <= M
    a = element(position)
    return sum(number(a**(2*j+1)) << (BITS*j) for j in range(CAP))


def decode(word, limit):
    if not word:
        return []
    sums = [FIELD.zero()]
    for j in range(1, 2*CAP+1):
        if j % 2:
            sums.append(element(word >> (BITS*(j//2))))
        else:
            sums.append(sums[j//2]**2)
    for size in range(CAP, 0, -1):
        coefficients = solve([sums[i+1:i+size+2] for i in range(size)])
        if coefficients is None:
            continue
        roots = RING(coefficients+[FIELD.one()]).roots()
        positions = sorted(number(a) for a, _ in roots)
        if len(positions) != size or positions[0] < 1 or positions[-1] > limit:
            return None
        if reduce(xor, map(tag, positions), 0) != word:
            return None
        return positions
    return None


def interval_checks():
    # Apply the directed wheel ratio bounds in grid_order_new_theta36_screenyield.
    lower = arb("33.53087395208")*(1-TWO**-26)/(N*TWO.log())
    upper = arb("33.53087395218")*(1+TWO**-58)/(N*TWO.log())
    log_k = 221_243_946
    powers = 35*M*(N+1)*TWO**((N+2)//2-log_k)
    assert powers < TWO**-55_000_000
    tail = comb(M, CAP+1)*upper**(CAP+1)
    success = 1-(1-lower)**M-TWO**-41-tail-powers
    assert success > arb("0.500000013304")
    entropy = sum(comb(M, j) for j in range(CAP+1)).bit_length()
    print("Tail upper, success lower, necessary bits, transmitted bits",
          tail.str(12), success.str(18), entropy, BITS*CAP)

    log_y = arb(Y).log()
    error = arb("0.05")/log_y**2
    rate = (1+5*error)/(2*Y**2*log_y)
    assert 216_442_000+108+105 < log_k and max(STEPS) < Y
    for axes, length, necessary in ((4, LAST, M), (4, 2**34, M), (1, 2**36, M),
                                    (1, 2**40, M-6), (4, 2**40, M-25)):
        assert max(STEPS) < length and length+max(STEPS) < min(Y**2, 2**54)
        delta = axes*length*(1+TWO**-99)*rate
        ceiling = upper/(1-delta)
        before = 1-(1-ceiling)**(necessary-1)+TWO**-41
        assert before < arb("0.5") < 1-(1-ceiling)**necessary+TWO**-41
        print("Directions, length, nonempty upper, expected count upper, required, prior upper",
              axes, length, delta.str(12), (M*delta).str(12), necessary, before.str(18))


def viewer_check(labels):
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    coords = source[source.index("function at(n,"):source.index("function separator(")]
    classify = source[source.index("function smallFactor("):source.index("function describe(")]
    flags = viewer_sieve(LAST, f"""
        const W={WIDTH}, X=(W-1)/2, C=X, both=true, downward=false;
        {coords}
        {classify}
        const steps=[[1,0],[-1,1],[0,1],[1,1]].map(([dx,dy])=>-changeInNumber(dx,dy));
        if(steps.join()!=={list(STEPS)}.join()) throw Error("direction mismatch");
        const labels={labels};
        for(const n of labels) {{
            for(const lower of [true,false]) {{
                const pt=at(n,lower);
                if(numberAt(Math.floor(pt.x),Math.floor(pt.y))!==n) throw Error("coordinate");
            }}
        }}
        process.stdout.write(Buffer.from(labels.map(n=>smallFactor(n)===0 ? 1 : 0)));
    """)
    assert list(flags) == [int(fmpz(n).is_prime()) for n in labels]


def reduced():
    rng = Random(92_771)
    wheel = 30*prod(STEPS)
    rows = []
    for q in small_primes(83):
        if q < 17:
            continue
        k = (2048+q-1)//q
        labels = [1+q*h for h in range(k, 2*k) if gcd(1+q*h, wheel) == 1]
        assert fmpz(q).is_prime() and max(labels) < q**3
        rows.append((q, labels))
    all_labels = [n for _, labels in rows for n in labels]
    viewer_check(all_labels)
    largest = max(all_labels)
    powers = set()
    for p in small_primes(isqrt(largest)):
        value = p*p
        while value <= largest:
            powers.add(value)
            value *= p
    cells = primes = aliases = proofs = selected = batches = rejected_powers = 0
    start = process_time()
    for _ in range(100):
        reference = [bool(fmpz(n).is_prime()) for n in all_labels]
    direct = (process_time()-start)/100
    start = process_time()
    for q, labels in rows:
        for first in range(0, len(labels), CAP):
            batch = labels[first:first+CAP]
            expected = []
            words = [0]*len(STEPS)
            for position, n in enumerate(batch, 1):
                prime = bool(fmpz(n).is_prime())
                primes += prime
                aliases += n in powers
                if prime or n in powers:
                    expected.append(position)
                unit = np.gcd(np.arange(n), n) == 1
                weight = tag(position)
                for direction, stride in enumerate(STEPS):
                    isolated = unit & ~np.roll(unit, stride) & ~np.roll(unit, -stride)
                    half = isolated[1:(n+1)//2]
                    assert np.array_equal(half, isolated[:n//2:-1])
                    cells += len(half)
                    if np.count_nonzero(half) % 2 == 0:
                        words[direction] ^= weight
            assert len(set(words)) == 1
            found = decode(words[0], len(batch))
            assert found == expected
            batches += 1
            if found:
                selected += 1
                n = batch[found[0]-1]
                rejected_powers += n in powers
                base = rng.randrange(1, n)
                passed = prove(n, [q], 0, base)
                assert passed == (bool(fmpz(n).is_prime()) and pow(base, (n-1)//q, n) != 1)
                proofs += passed
    elapsed = process_time()-start
    assert primes == sum(reference)
    print("Labels, primes, aliases, half-cells, batches, selected, rejected powers, proofs",
          len(all_labels), primes, aliases, cells, batches, selected, rejected_powers, proofs)
    print("Replay CPU, direct FLINT CPU", elapsed, direct)
    cases = 0
    for count in range(CAP+1):
        for _ in range(12):
            addresses = sorted(rng.sample(range(1, M+1), count))
            if count >= 2:
                addresses[0], addresses[-1] = 1, M
            result = decode(reduce(xor, map(tag, addresses), 0), M)
            assert result == addresses
            cases += 1
    print("Full address range synthetic cases", cases)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    interval_checks()
    reduced()
