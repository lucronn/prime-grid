"""Doubling a divisibility test for all quotients in Legendre's formula."""

from math import prod
from time import process_time

from flint import ctx, fmpz

M = 332_192_807
BITS = M + 63


def shifts(stages):
    return [0] + [1 << i for i in range(stages)]


def coupled(bits):
    steps = [1]
    while 7 * steps[-1] < 2 * bits + 4:
        a = steps[-1]
        limit = bits // a
        penalty = (limit - 1).bit_length()
        extra = max(a, 2 * a - penalty)
        assert extra == a or extra + penalty == 2 * a
        steps.append(a + extra)
    return steps


def coupled_checks():
    """Test the stronger condition looking only at carries at p, never p^2 or beyond."""
    steps = coupled(71)
    assert steps == [1, 2, 4, 8, 21]
    primes = composites = 0
    last = []
    for m in range(3 * steps[-1], 71):
        if m % 3 == 0:
            continue
        for k in range(1, 1 << (71 - m), 2):
            n = 1 + (k << m)
            factors = [int(p) for p, _ in fmpz(n).factor()]
            if factors == [n]:
                assert all(((n - 1) >> b) % n <= ((n - 1) >> a) % n
                           for a, b in zip(steps, steps[1:]))
                primes += 1
                continue
            composites += 1
            for a, b in zip(steps, steps[1:]):
                assert all((p - 1) % (1 << a) == 0 for p in factors)
                if any(((n - 1) >> b) % p > ((n - 1) >> a) % p for p in factors):
                    if b == steps[-1]:
                        last.append(n)
                    break
            else:
                raise AssertionError(n)
    assert last == [(1 << 64) + 1]
    print("coupled sample primes, composites, last-step failures", primes, composites, last)


def carries(n, p, stages):
    """Kummer carries at all p-power positions. Check every stage separately."""
    upper = n - 1
    steps = shifts(stages)
    assert upper % (1 << steps[-1]) == 0
    counts = [0] * stages
    modulus = p
    while modulus <= upper:
        quotient = upper // modulus
        seen = False
        for i, (a, b) in enumerate(zip(steps, steps[1:])):
            here = (upper >> b) % modulus > (upper >> a) % modulus
            counts[i] += here
            seen |= here
            assert seen == (quotient % (1 << b) != 0)
        modulus *= p
    return counts


def direct():
    """Literal integer binomials, multinomials and prime valuations."""
    checked = divisions = primes = 0
    for n in range(17, 8193, 16):
        sizes = [(n - 1) >> b for b in shifts(3)]
        factors = [fmpz.bin_uiui(a, b) for a, b in zip(sizes, sizes[1:])]
        parts = [a - b for a, b in zip(sizes, sizes[1:])] + [sizes[-1]]
        assert sum(parts) == n - 1
        assert prod(factors) * prod(fmpz.fac_ui(x) for x in parts) == fmpz.fac_ui(n - 1)
        if fmpz(n).is_prime():
            assert prod(factors).gcd(n) == 1
            primes += 1
        for p, _ in fmpz(n).factor():
            for value, expected in zip(factors, carries(n, int(p), 3)):
                assert value % (p**expected) == 0
                assert value % (p**(expected + 1)) != 0
                divisions += 1
        checked += 1
    print("literal multinomials, primes, individual valuations", checked, primes, divisions)


def reduced():
    """Proth inputs satisfying the D^5 and D^3 bounds with smaller D."""
    for stages in (4, 5):
        depth = shifts(stages)[-1]
        divisor = 1 << depth
        numbers = primes = repeated = smaller = valuations = 0
        for exponent in range(24 if stages == 4 else 32, 33):
            limit = min(2048, 1 << ((5 if stages == 4 else 3) * depth - exponent))
            for odd in range(5 if exponent % 2 else 1, limit, 6):
                n = 1 + (odd << exponent)
                assert n % 3 == 2 and odd < 1 << exponent
                factors = [(int(p), e) for p, e in fmpz(n).factor()]
                prime = len(factors) == 1 and factors[0][1] == 1
                assert prime or len(factors) >= 2
                if stages == 4:
                    assert (n - 1) % divisor**3 == 0 and n < divisor**5
                else:
                    assert (n - 1) % divisor**2 == 0 and n < divisor**3
                for p, e in factors:
                    counts = carries(n, p, stages)
                    hits = sum(counts)
                    if prime:
                        assert hits == 0
                    if p * p < n:
                        assert hits >= 1
                        smaller += 1
                    if stages == 5 and not prime:
                        assert sum(counts[1:]) >= e
                        valuations += 1
                numbers += 1
                primes += prime
                repeated += any(e > 1 for p, e in factors)
        print("stages, labels, primes, repeated, small factors, full powers",
              stages, numbers, primes, repeated, smaller, valuations)


def examples():
    for multiplier, exponent, stages in ((29 * 55**2, 17, 3), (12_538_387, 24, 4)):
        n = 1 + (multiplier << exponent)
        assert n % 3 == 2 and multiplier < 1 << exponent
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        assert len(factors) == 2
        for p, _ in factors:
            counts = carries(n, p, stages + 1)
            assert not any(counts[:-1]) and counts[-1]
        depth = shifts(stages)[-1]
        if stages == 4:
            assert 5 * depth < n.bit_length() <= 6 * depth
            assert 3 * depth == exponent
        print("first missing stage", n, factors, stages + 1)


def actual():
    """Known divisor, using two independently reduced forms of the large inputs."""
    assert 3 * shifts(27)[-1] <= M and 5 * shifts(27)[-1] >= BITS
    assert 2 * shifts(28)[-1] <= M and 3 * shifts(28)[-1] >= BITS
    fast = coupled(BITS)
    assert len(fast) == 20 and 3 * fast[-1] <= M and M % 3 != 0
    assert 7 * fast[-1] >= 2 * BITS + 4
    print("coupled shifts", fast)
    p = 420_778_751
    s = 3073 + 6 * 10_988_687
    assert fmpz(p).is_prime() and (1 + 29 * s * s * pow(2, M, p)) % p == 0
    steps = shifts(28)
    counts = [0] * 28
    width = 128
    top = p**width
    state = [29 * s * s * pow(2, M - b, top) % top for b in steps]
    original = 58 * s * s * pow(4, M // 2, top) % top
    assert original == state[0]
    modulus = 1
    for j in range(1, width + 1):
        modulus *= p
        carries_here = [v % modulus > u % modulus for u, v in zip(state, state[1:])]
        if j == 1:
            assert [x % p for x in state] == [(-pow(2, -b, p)) % p for b in steps]
            print("at p, stages with a carry",
                  [a for a, flag in enumerate(carries_here, 1) if flag])
        # The full multinomial also counts the sum of the part residues divided by p^j.
        total = sum((u - v) % modulus for u, v in zip(state, state[1:])) + state[-1] % modulus
        assert total // modulus == sum(carries_here)
        counts = [a + b for a, b in zip(counts, carries_here)]
        for index, b in enumerate(steps[1:6], 1):
            # Only the cumulative carry predicate equals the divisibility condition.
            q = (29 * s * s * pow(2, M, modulus << b) % (modulus << b)) // modulus
            assert any(carries_here[:index]) == (q != 0)
    print("first 128 digit positions", counts, sum(counts[:27]), sum(counts[1:]))
    values = [(-pow(2, -b, p)) % p for b in fast]
    assert values == [29 * s * s * pow(2, M - b, p) % p for b in fast]
    print("coupled first digit carries", [i for i in range(1, len(fast)) if values[i] > values[i - 1]])


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct()
    reduced()
    coupled_checks()
    examples()
    actual()
    print("CPU", process_time() - start)
