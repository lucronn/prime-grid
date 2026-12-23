"""Legal high-word orbits with isolated prime and square-times-prime rows."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt


def prime(n):
    """Sorenson and Webster's deterministic first-thirteen-base bound."""
    assert 2 <= n < 3_317_044_064_679_887_385_961_981
    odd = n-1
    exponent = 0
    while not odd & 1:
        odd //= 2
        exponent += 1
    for base in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n % base == 0:
            return n == base
        value = pow(base, odd, n)
        if value in (1, n-1):
            continue
        for _ in range(exponent-1):
            value = value*value % n
            if value == n-1:
                break
        else:
            return False
    return True


def crt(equations):
    residue, step = 0, 1
    for p, value in equations:
        delta = (value-residue)*pow(step, -1, p) % p
        residue += step*delta
        step *= p
    return residue, step


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            top = row.bit_length()-1
            if top not in basis:
                basis[top] = row
                break
            row ^= basis[top]
    return len(basis)


def signed_control(stats):
    width = 512
    bound = isqrt(width)
    counts = Counter(2*x*x+x+9*v*v-2*v for x in range(-bound, bound+1)
                     for v in range(-bound, bound+1))
    for t in range(width):
        label = 72*t+17
        pairs = sum(label % d == 0 for d in range(1, isqrt(label)+1))
        assert pairs % 2 == counts[t] % 2
        assert prime(label) == (pairs == 1)
        stats["signed"] += 1


WHEEL = 5*7*11
GUARD = 7
K = 2*WHEEL*GUARD
P = 1 << 73
Y = 1 << 60
SLOPE = 72*K
POSITIONS = [(i, d) for i in range(2) for d in range(4)]
SLOTS = [(j, pos) for j in range(2) for pos in POSITIONS]
POOL = [p for p in range(15, 79, 4) if prime(p)]
SPARE = 79


def start_words(stats):
    assert len(POOL) == 8 and prime(SPARE)
    c = ((7-17)*pow(72, -1, 49)-4*P) % 49
    c += 49*(c % 2)
    permitted = []
    for y in range(WHEEL//GUARD):
        t = c+2*GUARD**2*y
        if all(gcd(72*(t+d*P)+17, WHEEL) == 1 for d in range(4)):
            permitted.append(t)
    assert len(permitted) == 7
    bases, words = [], []
    for j, t in enumerate((permitted[0], permitted[-1])):
        label = 72*t+17
        constraints = [(p, (1-label)*pow(SLOPE, -1, p)) for p in POOL]
        constraints.append((SPARE, (j+1-label)*pow(SLOPE, -1, SPARE)))
        z, step = crt([(2, j)]+constraints)
        assert z % 2 == j and z < step < Y//4
        words.append(z)
        base = label+SLOPE*z
        bases.append(base)
        assert (base+72*4*P) % 49 == 7
        assert (base+72*(4*P+21)) % 49 == 0
        stats["broken guard"] += 1
    assert all((bases[0]-bases[1]) % p == 0 for p in POOL)
    assert (bases[0]-bases[1]) % SPARE
    assert all((bases[0]-bases[1]-2*SLOPE) % p for p in POOL)
    stats["broken alignment"] += len(POOL)
    labels = {(j, (i, d)): bases[j]+72*(i*K+d*P) for j, (i, d) in SLOTS}
    assert len(set(labels.values())) == len(SLOTS)
    return labels, Y-max(words)


def assignments(labels, anchor):
    """One shared prime per position, then a separating prime at the anchor."""
    choices = {}
    for pos in POSITIONS:
        if anchor is None or pos != anchor[1]:
            gap = labels[0, pos]-labels[anchor] if anchor is not None else 1
            choices[pos] = [p for p in POOL if gap % p]
    used = set()
    selected = {}
    for pos in sorted(choices, key=lambda pos: len(choices[pos])):
        p = next(p for p in choices[pos] if p not in used)
        used.add(p)
        for j in range(2):
            selected[j, pos] = p
    if anchor is not None:
        j, pos = anchor
        selected[1-j, pos] = SPARE
    return selected


def find_row(labels, length, anchor, low, cofactor, stats):
    selected = assignments(labels, anchor)
    equations = {2: low}
    for slot, p in selected.items():
        residue = -labels[slot]*pow(SLOPE, -1, p) % p
        assert equations.setdefault(p, residue) == residue
        if anchor is not None:
            assert (labels[anchor]-labels[slot]) % p
    if cofactor > 1:
        square = cofactor**2
        equations[square] = -labels[anchor]*pow(SLOPE, -1, square) % square
    start, step = crt(equations.items())
    for h in range(start, length, step):
        stats["trials"] += 1
        if anchor is not None:
            ell, remainder = divmod(labels[anchor]+SLOPE*h, cofactor**2)
            assert remainder == 0
            if not prime(ell) or ell == cofactor:
                continue
        if any((labels[s]+SLOPE*h) % (p*p) == 0 for s, p in selected.items()):
            stats["forbidden square"] += 1
            continue
        break
    else:
        raise AssertionError((anchor, low, cofactor, length, start, step))

    assert h % 2 == low
    marks = primes = 0
    for k, slot in enumerate(SLOTS):
        j, (i, d) = slot
        label = labels[slot]+SLOPE*h
        assert gcd(label, WHEEL) == 1
        assert (label+72*(4-d)*P) % 49 == 7
        assert label % 72 == 17
        stats["passing slots"] += 1
        if slot == anchor:
            assert label == ell*cofactor**2 and prime(ell) and ell != cofactor
            assert prime(label) == (cofactor == 1)
            marks |= 1 << k
            primes |= (cofactor == 1) << k
        else:
            p = selected[slot]
            assert p % 4 == 3 and label % p == 0 and label % (p*p) != 0
            assert not prime(label)
            stats["isolated rivals"] += 1
    bad, p = next(iter(selected.items()))
    original = labels[bad]+SLOPE*h
    lift = -(original//p)*pow(SLOPE*(step//p), -1, p) % p
    assert lift and (original+lift*step*SLOPE) % (p*p) == 0
    stats["broken lift"] += 1
    return marks, primes


def toy_checks(stats):
    labels, length = start_words(stats)
    size = 2*len(SLOTS)
    rows = []
    constant = 1 << (2*size)
    for low in (0, 1):
        assert find_row(labels, length, None, low, 1, stats) == (0, 0)
        for k, slot in enumerate(SLOTS):
            for f in (1, 13):
                marks, primes = find_row(labels, length, slot, low, f, stats)
                assert marks == 1 << k
                assert primes == (1 << k if f == 1 else 0)
                offset = low*len(SLOTS)
                rows.append(constant | (marks << offset) | (primes << (offset+size)))
    rows.append(constant)
    assert rank(rows) == 2*size+1
    assert rank(rows[:-1]+[rows[0]]) == 2*size
    print("joint affine rank", rank(rows))


def physical_checks():
    f = (1 << 31)-1
    assert all(f % d for d in range(2, isqrt(f)+1))
    length_bits = 221_229_713-(159_249_935-110_730_963-2*116_054)
    pool_bits = 26*((1 << 18)+55)+6*41
    used_bits = 26*(4*32768-1+55)+6*(41-26)
    assert length_bits-2 > pool_bits+166_100_000
    main_bits = length_bits-2-3_400_000-used_bits-62-28
    assert main_bits > 166_096_436+23+36_000
    assert 56*4*32768-1 < 2**23
    assert 159_249_935+7+3_400_000+used_bits+41 < 166_096_404
    print("lower L, pool bits, assigned bits, lower main exponent",
          length_bits, pool_bits, used_bits, main_bits)
    difference_bits = 26*(2*4*32768-1)+8*(41-26)
    difference_main = length_bits-8-30_000-difference_bits-62-28
    union_exponent = 2*56*4*32768+1+30_000+6-length_bits
    assert difference_main > 166_096_436+18+400
    assert 159_249_935+7+30_000+difference_bits+41 < 166_096_404
    print("shift difference bits, lower main exponent, union log2 upper",
          difference_bits, difference_main, union_exponent)


def sieve_columns(base, length, primes, stats):
    """Factor a short progression, including the final rank beyond the word."""
    residual = [base+i*SLOPE for i in range(length+1)]
    divisors = [1]*(length+1)
    for p in primes:
        if SLOPE % p == 0:
            assert base % p
            continue
        start = -base*pow(SLOPE, -1, p) % p
        for i in range(start, length+1, p):
            exponent = 0
            while residual[i] % p == 0:
                residual[i] //= p
                exponent += 1
            divisors[i] *= exponent+1
    marks = flags = 0
    for i in range(length+1):
        tau = divisors[i]*(2 if residual[i] > 1 else 1)
        assert tau % 2 == 0
        if i % 251 == 0:
            assert prime(base+i*SLOPE) == (tau == 2)
            stats["sample prime tests"] += 1
        marks |= ((tau//2) % 2) << i
        flags |= (tau == 2) << i
        stats["segmented labels"] += 1
        stats["segmented false"] += tau > 2 and tau % 4 == 2
    mask = (1 << length)-1
    return [word >> i & mask for i in (0, 1) for word in (marks, flags)]


def orbit_rank_checks(stats):
    length, period = 8192, 1 << 26
    c = period+((7-17)*pow(72, -1, 49)-5*period) % 49
    c += 49*(c % 2)
    bases = [72*(c+2*GUARD**2*y)+17 for y in range(WHEEL//GUARD)]
    bases = [base for base in bases
             if all(gcd(base+72*d*period, WHEEL) == 1 for d in range(4))]
    limit = isqrt(max(bases)+3*72*period+SLOPE*length)
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    primes = [p for p in range(2, limit+1) if sieve[p]]
    starts = range(0, length, length//16)
    orbits = []
    for base in (bases[0], bases[-1]):
        assert (base+72*4*period) % 49 == 7
        words = []
        for d in range(4):
            words.extend(sieve_columns(base+72*d*period, length, primes, stats))
        orbits.append([[word >> z | word << (length-z) for word in words] for z in starts])
    differences = Counter()
    joint = Counter()
    for half in (0, 1):
        for low in (0, 1):
            mask = ((1 << (length//2))-1)//3 << (half*length//2+low)
            for orbit in orbits:
                for left, right in combinations(orbit, 2):
                    differences[rank([(x ^ y) & mask for x, y in zip(left, right)])] += 1
                assert rank([(x ^ x) & mask for x in orbit[0]]) == 0
            for first in orbits[0]:
                for last in orbits[1]:
                    joint[rank([x & mask for x in first+last]+[mask])] += 1
    print("difference and joint ranks", dict(differences), dict(joint))


if __name__ == "__main__":
    counts = Counter()
    signed_control(counts)
    toy_checks(counts)
    physical_checks()
    orbit_rank_checks(counts)
    print(dict(counts))
