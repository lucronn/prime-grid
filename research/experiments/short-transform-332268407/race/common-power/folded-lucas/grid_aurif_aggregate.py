"""Shared quartic powers and a derivative that retains exactly the prime labels."""
from collections import defaultdict
from math import lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd, mpz, powmod, remove

from grid_aurif_quintic import label, prediction


def phi(x):
    # Phi_10, including exact evaluation when the full integer is small.
    square = x*x
    return square*(square-x+1) - x + 1


def key(a, b, exponent):
    # When b is zero the cubic can contribute extra powers of five.
    return a, b+1 if b else 1 + remove(exponent, 5)[1]


def direct(cells, modulus=None):
    blocks = defaultdict(lambda: (mpz(1), mpz(1)))
    for a, b, sign in cells:
        n = label((mpz(sign) << a)*5**b)
        exponent = (n-1)//10
        x = mpz(3)**exponent if modulus is None else powmod(3, exponent, modulus)
        group = key(a, b, exponent)
        value, weight = blocks[group]
        value *= phi(x)
        weight *= n
        if modulus is not None:
            value %= modulus
            weight %= modulus
        blocks[group] = value, weight
    return evaluate(blocks, modulus)


def evaluate(blocks, modulus):
    value, derivative = mpz(1), mpz(0)
    for term, weight in blocks.values():
        derivative = derivative*term + value*weight
        value *= term
        if modulus is not None:
            derivative %= modulus
            value %= modulus
    return value, derivative


def advance(state, da, db, modulus):
    assert da >= 0 and db >= 0
    if da == db == 0:
        return state
    step = (mpz(1) << da)*5**db
    return tuple(powmod(value, step**j, modulus) for j, value in enumerate(state, 1))


def shared(cells, modulus, verify=False):
    # The four powers at a rectangular corner determine all points above it.
    rows = defaultdict(lambda: defaultdict(list))
    for a, b, sign in cells:
        assert a >= 2 and b >= 0 and sign in (-1, 1)
        assert sign not in rows[b][a]
        rows[b][a].append(sign)
    grid = [(b, sorted(columns.items())) for b, columns in sorted(rows.items())]
    blocks = defaultdict(lambda: (mpz(1), mpz(1)))

    def leaf(a, b, signs, state):
        x = (mpz(1) << a)*5**b
        one, two, three, four = state
        even = four*two % modulus
        odd = three*one % modulus
        for sign in signs:
            n = label(sign*x)
            exponent = (n-1)//10
            residue = even*odd if sign == 1 else even*powmod(odd, -1, modulus)
            residue %= modulus
            if verify:
                assert residue == pow(3, int(exponent), int(modulus))
            group = key(a, b, exponent)
            term, weight = blocks[group]
            blocks[group] = term*phi(residue) % modulus, weight*n % modulus

    def visit(lo, hi, a0, b0, state):
        if hi-lo == 1:
            b, columns = grid[lo]
            for a, signs in columns:
                state = advance(state, a-a0, b-b0, modulus)
                leaf(a, b, signs, state)
                a0, b0 = a, b
            return
        mid = (lo+hi)//2
        for first, last in ((lo, mid), (mid, hi)):
            a = min(columns[0][0] for _, columns in grid[first:last])
            b = grid[first][0]
            visit(first, last, a, b, advance(state, a-a0, b-b0, modulus))

    a0 = min(columns[0][0] for _, columns in grid)
    b0 = grid[0][0]
    x0 = (mpz(1) << a0)*5**b0
    state = [powmod(3, x0//2, modulus)]
    for _ in range(3):
        state.append(powmod(state[-1], x0, modulus))
    state = [powmod(value, c, modulus) for value, c in zip(state, (1, 3, 5, 5))]
    visit(0, len(grid), a0, b0, state)
    return evaluate(blocks, modulus)


def controls():
    # Literal gcd with no candidate modulus.
    for cells in ([(3, 0, 1), (3, 0, -1), (4, 0, -1), (4, 0, 1)],
                  [(2, 0, 1), (2, 0, -1), (3, 0, -1)]):
        f, d = direct(cells)
        ns = [label(sign*2**a*5**b) for a, b, sign in cells]
        answer = prod(n for n in ns if fmpz(n).is_prime())
        assert remove(gcd(f, d), 5)[0] == answer
        print("Literal product bits, prime product", f.bit_length(), answer)

    # A naive derivative with one term per sign/coordinate can vanish falsely.
    for q, inputs, cells in [(401, [80, -80], [(4, 1, 1), (4, 1, -1)]),
                             (133201, [8, 40], [(3, 0, 1), (3, 1, 1)])]:
        assert fmpz(q).is_prime()
        for t in inputs:
            n = label(t)
            assert n % q and phi(pow(3, (n-1)//10, q)) % q == 0
        f, d = direct(cells, mpz(q))
        assert f == 0 and d and d == prod(label(t) for t in inputs) % q

    assert label(-40) == 11*31*61*3001 and fmpz(3001).is_prime()
    assert pow(3, 250, 3001) == 3000 and pow(3, 100, 3001) != 1
    # Cross match at q=101 between distinct grid points.
    cells = [(2, 1, 1), (2, 4, -1)]
    ns = [label(20), label(-2500)]
    assert ns[1] % 101 == 0 and ns[0] % 101 != 0
    assert phi(pow(3, (ns[0]-1)//10, 101)) % 101 == 0
    f, d = shared(cells, mpz(prod(ns)), verify=True)
    assert f % 101 == 0 and d % 101 != 0
    assert gcd(gcd(f, d), prod(ns)) == ns[0] and fmpz(ns[0]).is_prime()

    cases = hits = shared_inputs = 0
    tested, prime_values = set(), set()
    for a0 in range(2, 15, 2):
        for b0 in range(4):
            cells = [(a, b, sign) for b in range(b0, b0+3)
                     for a in range(a0, a0+3) for sign in (1, -1)
                     if (a + 2*b + sign + a0) % 5]
            ns = [label(sign*2**a*5**b) for a, b, sign in cells]
            p = mpz(prod(ns))
            f, d = shared(cells, p, verify=True)
            assert (f, d) == direct(cells, p)
            primes = [n for n in ns if fmpz(n).is_prime()]
            assert gcd(gcd(f, d), p) == prod(primes)
            tested.update(ns)
            prime_values.update(primes)
            shared_inputs += sum(gcd(p//n, n) != 1 for n in ns)
            cases += len(ns)
            hits += len(primes)
    print("28 rectangles, signed inputs, primes, labels sharing factors", cases, hits, shared_inputs)
    print("Distinct labels and primes in rectangles", len(tested), len(prime_values))

    # Disjoint batches spanning both signs, including the b=0 boundary.
    cells = [(a, b, sign) for a in range(2, 65) for b in range(16) for sign in (-1, 1)]
    Random(625).shuffle(cells)
    seen = set()
    hits = shared_batches = 0
    for start in range(0, len(cells), 8):
        batch = cells[start:start+8]
        ns = [label(sign*2**a*5**b) for a, b, sign in batch]
        seen.update(ns)
        modulus = mpz(lcm(*ns))
        shared_batches += modulus < prod(ns)
        value, derivative = shared(batch, modulus)
        assert (value, derivative) == direct(batch, modulus)
        primes = [n for n in ns if fmpz(n).is_prime()]
        assert gcd(gcd(value, derivative), modulus) == prod(primes)
        hits += len(primes)
    assert len(seen) == len(cells) == 2016 and tested <= seen
    print("LCM batches, distinct labels, primes, batches with shared factors",
          len(cells)//8, len(seen), hits, shared_batches)


def timing(first_a):
    print("First power of two", first_a)
    for size in (2, 4, 8, 16):
        # Consecutive powers of 40, as on the reduced diagonal.
        cells = [(first_a+3*i, 1+i, sign) for i in range(size//2) for sign in (1, -1)]
        values = [mpz(sign)*2**a*5**b for a, b, sign in cells]
        ns = [label(t) for t in values]
        modulus = prod(ns)
        expected = prod(n for n in ns if fmpz(int(n)).is_prime())

        def individual():
            answer = mpz(1)
            for a, b, sign in cells:
                t = (mpz(sign) << a)*5**b
                n = label(t)
                if powmod(3, (n-1)//10, n) == prediction(t):
                    answer *= n
            return answer

        def common(method):
            f, d = method(cells, modulus)
            return gcd(gcd(f, d), modulus)

        methods = [individual, lambda: common(direct), lambda: common(shared)]
        elapsed = [[] for _ in methods]
        for k in range(7):
            for i in (range(3) if k % 2 else reversed(range(3))):
                start = process_time()
                result = methods[i]()
                elapsed[i].append(1000*(process_time()-start))
                assert result == expected
        print("Size, bits, CPU ms individual / direct batch / shared batch",
              size, modulus.bit_length(), [round(median(ts), 4) for ts in elapsed])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    timing(4)
    timing(142)
