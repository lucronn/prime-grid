"""Independent checkpoint and midpoint oracle for E(B) = S*x(B) mod (B^n+1).

Use the existing twelve unsigned replay fields, eleven signed compact planes
and a parity byte.  Short rings exercise the actual exchange square.  The
physical controls compress repeated coordinates algebraically.
"""

from collections import Counter
from math import gcd, prod
from random import Random

from gfn_aligned_octet_boundary import REPLAY
from gfn_aligned_supply import HIGH, LOW
from gfn_discovery_five_exchange import (
    Exchange, FIXED, GUARD, M, N, R, S, SEED, UNIT, first, second,
)
from gfn_dither import center, nearest, shift, value


def compose(left, right, q):
    """Apply left first, then right.  The two affine maps act modulo q."""
    a, b = left
    c, d = right
    return c*a % q, (c*b+d) % q


def affine_scan(digits, base, q):
    """Independent trees per prime. Each level can run in parallel."""
    levels = [[(base % q, -e % q) for e in reversed(digits)]]
    while len(levels[-1]) > 1:
        row = levels[-1]
        levels.append([compose(u, v, q) for u, v in zip(row[::2], row[1::2], strict=True)])
    # The map of the complete ring sends the last c to its negative.
    a, b = levels[-1][0]
    inputs = [-b*pow(a+1, -1, q) % q]
    for row in reversed(levels[:-1]):
        children = []
        for x, (a, b) in zip(inputs, row[::2], strict=True):
            children.extend((x, (a*x+b) % q))
        inputs = children
    return inputs[::-1]


def export_carries(digits, base):
    residue = 0
    for e in reversed(digits):
        residue = (base*residue+e) % S
    last = center(residue*pow(pow(base, len(digits), S)+1, -1, S), S)
    c = last
    reverse = []
    for e in reversed(digits):
        reverse.append(c)
        c = center(base*c-e, S)
    assert c == -last
    serial = reverse[::-1]

    planes = [affine_scan(digits, base, q) for q in FIXED]
    weights = [(S//q)*pow(S//q, -1, q) for q in FIXED]
    parallel = [center(sum(x*w for x, w in zip(row, weights, strict=True)), S)
                for row in zip(*planes, strict=True)]
    assert parallel == serial
    return serial


def read_digit(fields, words, scales, bound, signed):
    """Successive lifts from six planes, then check the full image."""
    x, product = 0, 1
    for q, w, scale in zip(fields[:6], words[:6], scales[:6], strict=True):
        x += product*((w-x*scale)*pow(product*scale, -1, q) % q)
        product *= q
    assert product > 2*bound
    x = center(x, product)
    if abs(x) > bound:
        raise ValueError("digit outside the checkpoint interval")
    for q, w, scale in zip(fields, words, scales, strict=True):
        lo = 1-q if signed else 0
        if not lo <= w < q or (w-x*scale) % q:
            raise ValueError("damaged checkpoint word")
    return x


def ordinary(digits):
    return [[x % q for x in digits] for q in REPLAY]


def read_image(plan, image, parity=None):
    compact = parity is not None
    fields = plan.fields if compact else REPLAY
    if len(image) != len(fields) or any(len(row) != plan.n for row in image):
        raise ValueError("wrong checkpoint dimensions")
    if compact and len(parity) != plan.n:
        raise ValueError("wrong parity length")
    digits = []
    for i, row in enumerate(zip(*image, strict=True)):
        if compact:
            scales = [pow(plan.base, i % 8, q) for q in FIXED]+plan.scale
            e = read_digit(fields, row, scales, plan.base, True)
            if parity[i] != e % 2:
                raise ValueError("stale parity")
        else:
            e = read_digit(fields, row, [1]*len(fields), 2*plan.base, False)
        digits.append(e)
    return digits


def export(plan, image, parity):
    digits = read_image(plan, image, parity)
    carries = export_carries(digits, plan.base)
    plain = []
    for e, c, incoming in zip(digits, carries, shift(carries), strict=True):
        x, remainder = divmod(e+incoming-plan.base*c, S)
        assert not remainder and abs(x) < plan.base
        plain.append(x)
    result = ordinary(plain)
    assert read_image(plan, result) == plain
    return result


def restore(plan, checkpoint):
    plain = read_image(plan, checkpoint)
    b = plan.base
    k = [nearest(S*x, b) for x in plain]
    assert max(map(abs, k)) <= 2*S
    digits = [S*x-b*h+incoming for x, h, incoming in zip(plain, k, shift(k), strict=True)]
    assert max(map(abs, digits)) <= b//2+2*S < b
    parity = [(x ^ v) & 1 for x, v in zip(plain, shift(k), strict=True)]
    words = plan.import_words(digits)
    assert read_image(plan, words, parity) == digits
    return digits, parity, words


def refresh(frozen, draws, base):
    """One fresh 13-bit midpoint per frozen position, in 16-bit units."""
    if any(not 4 <= u <= 65532 or u % 8 != 4 for u in draws):
        raise ValueError("invalid midpoint")
    h = [(65536*e+u*base)//(65536*base) for e, u in zip(frozen, draws, strict=True)]
    assert max(map(abs, h)) <= 1
    fresh = [e-base*y+v for e, y, v in zip(frozen, h, shift(h), strict=True)]
    assert max(map(abs, fresh)) <= base
    assert all((e ^ v ^ x) & 1 == 0 for e, v, x in zip(frozen, shift(h), fresh, strict=True))
    return fresh


def damage(plan, image, bits, plain, stats):
    def reject(data, tags=None):
        try:
            read_image(plan, data, tags)
        except ValueError:
            stats["rejected"] += 1
            return
        raise AssertionError("damaged checkpoint accepted")

    for planes, tags, fields in ((image, bits, plan.fields), (plain, None, REPLAY)):
        reject(planes[:-1], tags)
        reject([p[:-1] for p in planes], tags)
        for j, q in enumerate(fields):
            copy = planes.copy()
            copy[j] = [(planes[j][0]+1) % q, *planes[j][1:]]
            reject(copy, tags)
    reject(image, [bits[0] ^ 1, *bits[1:]])
    reject(image, bits[:-1])
    reject(ordinary([2*plan.base+1]*plan.n))
    reject(plan.import_words([plan.base+1]*plan.n), [1]*plan.n)


def short_checks(plan, rng, stats):
    b, n = plan.base, plan.n
    modulus = b**n+1
    inverse = pow(S, -1, modulus)
    source = [b, -b, b-1, 1-b, 0, 1, -1, S, -S]
    draws = [4, 65532, 4, 65532, 32764, 32772, 4, 65532, 4]
    for u in (4, 32764, 32772, 65532):
        for sign in (0, 1):
            edge = ((65536*sign-u)*b)//65536
            source.extend((edge, edge+1))
            draws.extend((u, u))
    while len(source) < n:
        source.append(rng.randint(-b, b))
        draws.append(8*rng.randrange(8192)+4)
    changed = refresh(source, draws, b)
    assert value(source, b) == value(changed, b)
    for i in range(9, 25, 2):
        # The midpoint is never an integer threshold on either control.
        assert (65536*source[i]+b*draws[i])//(65536*b)+1 == (
            65536*source[i+1]+b*draws[i+1])//(65536*b)
        stats["thresholds"] += 1

    bits = [e & 1 for e in source]
    image = plan.import_words(source)
    # Exercise alternate legal representatives in each plane.
    for row, q in zip(image, plan.fields, strict=True):
        for i, w in enumerate(row):
            if w and i % 2:
                row[i] = w-q if w > 0 else w+q
    checkpoint = export(plan, image, bits)
    plain = read_image(plan, checkpoint)
    assert value(plain, b) == inverse*value(source, b) % modulus
    damage(plan, image, bits, checkpoint, stats)

    edges = [2*b, -2*b, b//2, -b//2, b+2**24, -b-2**24, 3, -1]*4
    assert nearest(S*(b//2), b) == (S+1)//2
    assert nearest(-S*(b//2), b) == -(S//2)
    for x in (plain, edges, [3]+[0]*(n-1)):
        z = value(x, b)
        for a in (1, 3):
            frozen, _, _ = restore(plan, ordinary(x))
            assert value(frozen, b) == S*z % modulus
            if x[-1]:
                wrong = frozen.copy()
                wrong[0] += 2*nearest(S*x[-1], b)
                if wrong != frozen:
                    assert value(wrong, b) != value(frozen, b)
                    stats["wrap faults"] += 1
            # Freeze and verify the import before drawing.  The square
            # receives its own table, independent of the restart draws.
            fresh = refresh(frozen, [8*rng.randrange(8192)+4 for _ in x], b)
            assert value(fresh, b) == S*z % modulus
            table = [(8*rng.randrange(8192)+4)*(UNIT//65536) for _ in x]
            digits, parity, words = plan.step(
                fresh, [v & 1 for v in fresh], plan.import_words(fresh), a, table, stats)
            assert read_image(plan, words, parity) == digits
            x = read_image(plan, export(plan, words, parity))
            z = a*z*z % modulus
            assert value(x, b) == z
            stats["connected restarts"] += 1


def physical(plan):
    """Check the seam and every scale class without expanding a physical image."""
    b = plan.base
    assert plan.n == N == 2**21 and LOW <= b <= HIGH
    assert 4*S < LOW and gcd(S, pow(b, N, S)+1) == 1
    assert min(FIXED) > max(REPLAY) and prod(REPLAY[:6]) > 4*HIGH
    assert S*min(plan.right) > 2*HIGH
    assert len(plan.fields)*N == 23_068_672 and len(REPLAY)*N == 25_165_824
    for q, k, scale in zip(plan.right, plan.kappa, plan.scale, strict=True):
        assert ((N//8)*S*k*(plan.t//q)*scale**2+R**2*M) % q == 0

    # Ordinary witness x_0=3 imports at zero, with no wrap or rounding.
    assert 6*S < b and nearest(3*S, b) == 0
    witness = [row[0] for row in plan.import_words([3*S])]
    assert witness[:5] == [0]*5 and all(witness[5:]) and (3*S) & 1
    assert read_digit(plan.fields, witness, [1]*5+plan.scale, b, True) == 3*S

    # For constant x, all k agree. The first digit sees -k, the others +k.
    # Exponentiate the bulk affine map, then apply the exceptional first map.
    for x in (b//2, -b//2, 2*b, -2*b):
        k = nearest(S*x, b)
        low, bulk = S*x-b*k-k, S*x-b*k+k
        c = center(-k, S)
        for q in FIXED:
            power, total = (b % q, -bulk % q), (1, 0)
            length = N-1
            while length:
                if length & 1:
                    total = compose(total, power, q)
                power = compose(power, power, q)
                length >>= 1
            a, t = compose(total, (b % q, -low % q), q)
            assert (a-pow(b, N, q)) % q == 0
            assert -t*pow(a+1, -1, q) % q == c % q
            assert (b*c-bulk-c) % q == 0
        for i in range(9):
            e = low if i == 0 else bulk
            scales = [pow(b, i % 8, q) for q in FIXED]+plan.scale
            words = [center(e*plan.scale_at(j, i), q) for j, q in enumerate(plan.fields)]
            assert read_digit(plan.fields, words, scales, b, True) == e
            incoming = -c if i == 0 else c
            y, r = divmod(e+incoming-b*c, S)
            assert not r and abs(y) < b
            assert y == x-(b+1 if i == 0 else b-1)*((k+c)//S)

    # A correct checkpoint can still lose the raw square guard. At N-1
    # there are two low*bulk terms and N-2 bulk*bulk terms, with no wrap.
    limit = GUARD*S*plan.t
    k = (S+1)//2
    low, bulk = -b//2-k, -b//2+k
    assert 2*low*bulk+(N-2)*bulk**2 > limit
    # Force a failing table, discard it and retry from the same frozen
    # image. These adversarial tables exercise arithmetic, not frequencies.
    e = S*(b//(64*S))
    failed = refresh([e, e], [65532, 65532], b)
    low, bulk = failed
    assert 2*low*bulk+(N-2)*bulk**2 > limit
    assert refresh([e, e], [4, 4], b) == [e, e]
    assert N*e**2 < limit
    print("d, physical compact/ordinary words, parity bytes, guard retry",
          plan.d, 11*N, 12*N, N, "passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checkpoint assertions")
    rng = Random(SEED)
    for control in (first(), second()):
        stats = Counter()
        short_checks(Exchange(control.radix, 32), rng, stats)
        physical(Exchange(control.radix, N))
        assert stats["wrap faults"] and stats["rejected"] == 31
        print("d and short checkpoint checks", control.d, dict(stats))
