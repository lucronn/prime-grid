"""Find the primitive Gaussian pairs by lifting small real quadratic cycles."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_walk import EXPONENT, selected, walk_mask


def reduced(d, root, state):
    # State (a,b) denotes (a,-b;-b,-c), ac+b^2=d.
    a, b = state
    return 0 < b <= root and root - b < a <= root + b


def advance(d, root, state):
    a, b = state
    # When the denominator is negative the irrational numerator rounds up.
    digit = (root + b + (a < 0)) // a
    next_b = digit * a - b
    return (d - next_b * next_b) // a, next_b


def orbit(d, start):
    """One cycle of the two-step continued-fraction operation."""
    root = isqrt(d)
    state = start
    while True:
        yield state
        state = advance(d, root, advance(d, root, state))
        if state == start:
            return


def reduced_states(d):
    """Independent enumeration of primitive reduced states, for small tests."""
    root = isqrt(d)
    for b in range(1, root + 1):
        norm = d - b*b
        for a in range(root - b + 1, isqrt(norm) + 1):
            c, rest = divmod(norm, a)
            if not rest and gcd(a, 2*b, c) == 1:
                yield a, b
                if a != c:
                    yield c, b


def cycle_starts(d):
    seen = set()
    for start in reduced_states(d):
        if start in seen:
            continue
        seen.update(orbit(d, start))
        yield start


def pell(d):
    """Least solution x+y sqrt(d) > 1 of norm +1."""
    root = isqrt(d)
    a, b = 1, 0
    x, prev_x, y, prev_y = 1, 0, 0, 1
    while True:
        digit = (root + b) // a
        x, prev_x = digit*x + prev_x, x
        y, prev_y = digit*y + prev_y, y
        a, b = advance(d, root, (a, b))
        if a == 1 and x*x - d*y*y == 1:
            return x, y


def normalize(d, state):
    """Put an odd value first, then adjust the second vector by a shear."""
    a, b = state
    c = (d - b*b) // a
    if not a % 2:
        a, b, c = -c, -b, -a
    # Replace the second vector by itself + k times the first.
    k = b % 2
    b -= k*a
    c = (d - b*b) // a
    assert a % 2 and not (b % 2 or c % 2)
    return a, b, c


def lift_seeds(d, scale):
    """One small pair (A,B) per lifted class, before scaling B."""
    _, y = pell(d)
    for state in cycle_starts(d):
        a, b, c = normalize(d, state)
        for u in range(gcd(scale, y)):
            yield a - 2*b*u - c*u*u, b + c*u


def reduce_seed(d, root, a, b):
    # A translation suffices for scale much larger than every seed.
    b = root - (root - b) % abs(a)
    while not reduced(d, root, (a, b)):
        a, b = advance(d, root, advance(d, root, (a, b)))
    return a, b


def calculate(d, scale, check=False):
    target = d * scale**2
    root = isqrt(target)
    points = set()
    all_states = set()
    starts = visits = kept = 0
    for a, b in lift_seeds(d, scale):
        starts += 1
        viable = a % 4 == 3
        if not viable and not check:
            continue
        kept += viable
        first = reduce_seed(target, root, a, b*scale)
        for a, b in orbit(target, first):
            visits += viable
            if check:
                assert (a, b) not in all_states and reduced(target, root, (a, b))
                all_states.add((a, b))
            if a*(a+1) + b*b == target:
                assert viable
                if gcd(2*a+1, b) == 1:
                    points.add((2*a+1, 2*b))
    if check:
        assert all_states == set(reduced_states(target))
    assert 2 * kept == starts
    return points, kept, visits


def direct(n):
    points = set()
    for y in range(4, isqrt(n) + 1, 4):
        x = isqrt(n - y*y)
        if x*x + y*y == n and gcd(x, y) == 1:
            points.add((x, y))
    return points


def coefficients(m, labels):
    for t in range(labels):
        d = 4 + 6*t
        if d//2 >= 1 << m or isqrt(d)**2 == d:
            continue
        yield t, d


def controls():
    cases = starts = visits = pairs = 0
    for m in (5, 7, 9, 11):
        scale = 1 << ((m-3)//2)
        for t, d in coefficients(m, 36):
            n = 1 + 4*d*scale**2
            found, count, steps = calculate(d, scale, check=True)
            assert found == direct(n)
            assert len(found) % 2 == int(fmpz(n).is_prime())
            cases += 1
            starts += count
            visits += steps
            pairs += len(found)
    print("Exhaustive inputs, kept classes, kept states, primitive pairs",
          cases, starts, visits, pairs, flush=True)


def timings():
    for m in (13, 17, 21, 25):
        scale = 1 << ((m-3)//2)
        cases = list(coefficients(m, 16))
        start = process_time()
        answers = [calculate(d, scale) for _, d in cases]
        cycle_time = process_time() - start
        start = process_time()
        reference = [direct(1+4*d*scale**2) for _, d in cases]
        direct_time = process_time() - start
        primality = []
        for ((t, d), (points, _, _), expected) in zip(cases, answers, reference):
            assert points == expected
            n = 1 + 4*d*scale**2
            prime = pow(3, (n-1)//2, n) == n-1
            assert len(points) % 2 == prime == bool(fmpz(n).is_prime())
            if prime:
                primality.append(t)
        print("m, cases, primes, kept classes, visits, cycles ms, circle ms",
              m, len(cases), primality, sum(row[1] for row in answers),
              sum(row[2] for row in answers), round(cycle_time*1000, 3),
              round(direct_time*1000, 3), flush=True)


def fixed_class_checks():
    d = 58
    assert pell(d) == (19_603, 2_574)
    assert [len(list(orbit(d, start))) for start in cycle_starts(d)] == [7, 5]
    for power in range(2, 14):
        scale = 1 << power
        target = d * scale**2
        root = isqrt(target)
        found = []
        windows = set()
        length = 4*power + 20
        for a, b in ((3, 2), (7, 3)):
            first = reduce_seed(target, root, a, b*scale)
            digits = []
            marked = []
            for x, y in orbit(target, first):
                digits.append((root+y)//x)
                u, v = advance(target, root, (x, y))
                digits.append((root+v)//u)
                if x*(x+1) + y*y == target and gcd(2*x+1, y) == 1:
                    marked.append((2*x+1, 2*y))
            if power == 5:
                assert len(marked) == (2 if a == 3 else 0)
            found.extend(marked)
            wrapped = digits * (2 + length//len(digits))
            for i in range(0, len(digits), 2):
                word = tuple(wrapped[i:i+length])
                assert word not in windows
                windows.add(word)
        assert sorted(found) == sorted(direct(4*target+1))
        if power == 5:
            print("At scale 32, primitive pairs", found)
        if power == 13:
            print("Distinct digit windows at scale 8192", len(windows))
    bits = (EXPONENT - 3) // 2
    assert (1 << 28) > bits + 5
    # Each orbit has 2L ordinary steps. The return unit is at least
    # (19603+2574 sqrt(58))^(2^(bits-1)), each step norm <2^(bits+5).
    assert 15 * (1 << 26) > 4*(bits + 5)
    print("Positions per viable cycle exceed 2^", bits - 26)
    length = 4*bits + 20
    assert length - 2 > 5 + 2*(2*bits + 6) and length < 1 << 30
    print("Unique digit window, binary concatenations above 2^", length, bits - 56)


def gap_checks():
    """Build many states in both surviving classes without walking the periods."""
    scale = 1 << 46
    target = 58*scale**2
    root = isqrt(target)
    gap = target - root*root
    for k in (32, 64, 128):
        assert gap > (28*k*k)**2
        for lead, middle in ((3, 2), (7, 3)):
            last = (58 - middle**2) // lead
            seen = set()
            for u in range(k+1, 2*k, 2):
                for v in range(2, k//16 + 1, 2):
                    if gcd(u*lead, v) != 1:
                        continue
                    a = lead*u*u - 2*middle*u*v - last*v*v
                    residue = (lead*u - middle*v)*pow(v, -1, a) % a
                    b = root - (root - scale*residue) % a
                    c, rest = divmod(target - b*b, a)
                    assert not rest and gcd(a, 2*b, c) == 1
                    assert a % 8 == lead and 2*k*k < a < 28*k*k
                    assert reduced(target, root, (a, b)) and c > a+1
                    assert (a, b) not in seen
                    seen.add((a, b))
            assert len(seen) > k*k//256
            print("Gap check K, class, distinct states", k, lead, len(seen))


def shared_windows():
    """Check window uniqueness across distinct discriminants at a common scale."""
    scale = 16
    labels = list(coefficients(11, 36))
    height = isqrt(max(d for _, d in labels)*scale**2).bit_length()
    length = 4*height + 10
    words = set()
    for _, d in labels:
        target = d*scale**2
        root = isqrt(target)
        for start in reduced_states(target):
            digits = []
            a, b = start
            for _ in range(length):
                digits.append((root+b)//a)
                a, b = advance(target, root, (a, b))
            word = tuple(digits)
            assert word not in words
            words.add(word)
    print("Distinct candidates, digits, distinct words", len(labels), length, len(words))
    bits = (EXPONENT-3)//2
    assert 4*(bits+17) < 1 << 30 and 4*(bits+15)+10 < 1 << 30
    print("Prize batch digits, log2 concatenation lower bound",
          4*(bits+15)+10, bits - 30 + 22 - 30)


def prize_seeds():
    mask = walk_mask()
    assert next(i for i in range(10) if selected(mask, i)) == 9
    assert int.from_bytes(mask, "little").bit_count() == 4_798_646 > 2**22
    del mask
    bits = (EXPONENT - 3) // 2
    start = process_time()
    root, gap = (fmpz(58) << (2*bits)).sqrtrem()
    assert 0 < gap <= 2*root
    assert gap.bit_length() == 166_096_405
    k_bits = 41_524_098
    assert 4*k_bits + 10 < gap.bit_length() - 1
    print("Excluded states per class exceed 2^", 2*k_bits - 8)
    for prime in (1_000_000_007, 1_000_000_009):
        assert (int(root % prime)**2 + int(gap % prime)) % prime == (
            58 * pow(2, 2*bits, prime)) % prime
    print("Target sqrt bits, remainder bits, CPU seconds", root.bit_length(),
          gap.bit_length(), round(process_time()-start, 4), flush=True)
    print("Floor root modulo 116", int(root % 116))
    for a, b in ((3, 2), (7, 3)):
        shift = int((root - b*pow(2, bits, a)) % a)
        assert shift == {3: 1, 7: 6}[a]
        first_b = root - shift
        c, remainder = divmod(gap + shift*(2*root - shift), a)
        assert not remainder and c > 0 and c != a+1
        digit = (root + first_b) // a
        print("Seed, b offset from floor root, c bits, digit bits, low 64 bits",
              a, shift, c.bit_length(), digit.bit_length(), hex(int(digit % 2**64)))
    print("Prize seed CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    timings()
    fixed_class_checks()
    gap_checks()
    shared_windows()
    prize_seeds()
