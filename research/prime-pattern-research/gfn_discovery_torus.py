"""Wrapping fixed-point words in the paired generalized Fermat square."""

from fractions import Fraction as F
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_monomial import square as direct_square
from gfn_discovery_parity_check import output_limit
from gfn_dither import nearest
from gfn_half_fold_check import (
    LIMIT, R, center, encode, folded_bound, half_fold, raw_bounds, signed, square,
)
from structure import progression_primes


Q = 1_103_626_241
DEPTH = 18
GATES = 1 << (DEPTH-1)


def high(x, y):
    return (x*y+LIMIT) >> 32


def multiplier(w, q):
    target = nearest(R*R*center(w, q), q)
    lo = signed(target)
    hi = (target-lo)//R
    assert hi == signed(hi) and hi*R+lo == target
    assert abs(target*q-R*R*center(w, q)) <= q//2
    return hi, lo


def put(y, constant):
    hi, lo = constant
    return signed(y*hi+high(y, lo))


def subtract_high(y, constant):
    """Opposite tie direction when the table stores a negated low limb."""
    hi, lo = constant
    assert signed(-lo) == -lo
    return signed(y*hi-high(y, -lo))


def expand(quotient, unit, q):
    """Recover an approximate low limb from an existing one-word deep root."""
    residue = -signed(q*quotient)
    assert abs(residue) <= q//2
    return quotient, put(residue, unit)


def get(x, q):
    return high(signed(x), q)


def delta(x, q):
    return high(-nearest(R, q), signed(q*x))


def ranges(q):
    """Certify all stages, including the two entries and signed exit."""
    h = q//2
    raw = raw_bounds(q, h, 0)
    join = max(x+folded_bound(x, q) for x in raw)
    assert join < LIMIT
    cap = F(LIMIT, q)
    fresh = F(R+h, 2*R)
    reset = (1+abs(F(R, q)-nearest(R, q)))/2
    # Before the first refresh both forward inputs can be as large as q.
    # Both children of the second inverse join may be the same type.
    deep = F(1, 2)+F(h, R)*fresh
    deep_entry = F(1, 2)+F(join, R)*fresh
    ordinary = reset+2*fresh
    forward = max(F(R+q, R)+fresh, ordinary, reset+fresh+deep)
    inverse = max(2*deep_entry, ordinary)
    assert max(forward, inverse) < cap
    assert (LIMIT*q+h*h)//R <= output_limit(q)
    return cap-max(forward, inverse)


def check_words(q, rng):
    h = q//2
    root = pow(nonsquare(q), (q-1) >> 19, q)
    assert pow(root, 1 << 18, q) == q-1
    unit = multiplier(1, q)
    roots = [1, -1, h, -h, root, pow(root, -1, q)]
    roots.extend(pow(root, rng.randrange(1, 1 << 19, 2), q) for _ in range(32))
    changed = 0
    for w in roots:
        const = multiplier(w, q)
        compressed = expand(encode(w, q)[1], unit, q)
        assert subtract_high(signed(q*compressed[0]), unit) == -compressed[1]
        assert compressed[0] == const[0] and abs(compressed[1]-const[1]) <= 1
        changed += compressed != const
        difference = abs((compressed[0]*R+compressed[1])*q-R*R*center(w, q))
        assert 2*R*difference <= q*(R+h)
        values = [-LIMIT, -q, -h, -1, 0, 1, h, q, LIMIT-1]
        values.extend(rng.randrange(-LIMIT, LIMIT) for _ in range(32))
        for y in values:
            x = put(y, const)
            residue = center(y*w, q)
            assert get(x, q) == residue
            error = signed(q*x)
            assert 2*R*abs(error) <= q*(R+abs(y))
            assert get(put(y, compressed), q) == residue
            for table in (const, compressed):
                opposite = subtract_high(y, table)
                assert get(opposite, q) == residue
                assert signed(put(y, table)-opposite) == int(signed(y*table[1]) == -LIMIT)
    # Every non-tie signed low word is reachable since q is odd.
    inv = pow(q, -1, R)
    for z in (-LIMIT+1, -LIMIT//2, -1, 0, 1, LIMIT//2, LIMIT-1):
        x = signed(inv*z)
        assert q*x-R*get(x, q) == z
        assert get(x+delta(x, q), q) == get(x, q)
    return len(roots)*len(values), changed


def replay(values, q, levels, *, compressed):
    """Forward split, signed octets and inverse with a local fused refresh."""
    assert levels >= 4 and levels % 2 == 0 and len(values) == 8 << levels
    seed = nonsquare(q)
    unit = multiplier(1, q)

    def node(data, depth, group):
        size = len(data)//2
        order = 4 << depth
        odd = 1+2*int(f"{group:0{depth}b}"[::-1], 2)
        w = pow(seed, odd*((q-1)//order), q)
        inv = pow(w, -1, q)
        reverse = bool(group & 2)
        terminal = depth == levels-1

        def constant(factor):
            if terminal and compressed:
                return expand(encode(factor, q)[1], unit, q)
            return multiplier(factor, q)

        weight = constant(inv if reverse else w)
        left, right = [], []
        for a, b in zip(data[:size], data[size:], strict=True):
            x, y = (b, a) if reverse else (a, b)
            if depth == 0:
                x, y = put(x, unit), put(y, weight)
            else:
                if depth % 2 == 0:
                    x += delta(x, q)
                y = put(get(y, q), weight)
            left.append(signed(x+y))
            right.append(signed(x-y))

        if terminal:
            root = encode(w, q)
            left, _ = square([get(x, q) for x in left], 1, 0, root, q)
            right, _ = square([get(x, q) for x in right], -1, 0, root, q)
            right = [half_fold(x, q) for x in right]
        else:
            left = node(left, depth+1, 2*group)
            right = node(right, depth+1, 2*group+1)

        swap = not terminal and group & 1
        weight = constant(w if swap else inv)
        plain, weighted = [], []
        for i, (a, b) in enumerate(zip(left, right, strict=True)):
            if terminal:
                assert abs(a)+abs(b) < LIMIT
                p, t = put(a+b, unit), put(a-b, weight)
            elif depth == 0:
                p = get(a+b, q)
                y = get(a-b, q)
                root, quotient = encode(inv, q)
                t = y*root-q*high(y, quotient)
            else:
                if depth % 2:
                    # Previous groups 2g, 2g+1 place plain on opposite halves.
                    if i < size//2:
                        a += delta(a, q)
                    else:
                        b += delta(b, q)
                p, t = signed(a+b), put(get(a-b, q), weight)
            plain.append(p)
            weighted.append(t)
        return weighted+plain if swap else plain+weighted

    return node(values, 0, 0)


def controls():
    # Four individually nearest encodings can cross the decode boundary.
    h = Q//2
    a = center(-h*pow(R, -1, Q), Q)
    x = nearest(R*a, Q)
    assert Q*x-R*a == h and get(3*x, Q) == center(3*a, Q)
    assert get(4*x, Q) != center(4*a, Q)
    # The two-limb encoder chooses the other adjacent integer on this input.
    unit = multiplier(1, Q)
    actual = put(a, unit)
    assert actual == x-1 and get(4*actual, Q) != center(4*a, Q)
    # At z=1, arithmetic shift rounds down and two more errors break decoding.
    clean = signed(pow(Q, -1, R))
    assert clean == put(get(clean, Q), unit) and delta(clean, Q) == 0
    assert high(2, LIMIT//2) == 1 and high(-2, LIMIT//2) == 0
    target = center(get(clean, Q)+2*a, Q)
    assert get(clean+2*actual, Q) == target
    assert get(clean+((-4*signed(Q*clean)) >> 32)+2*actual, Q) != target
    print("Four-word and floor controls", a, x, clean)


def price():
    # First gate emits two fresh terms. Later gates emit either two or three.
    two, three = 0, float("inf")
    for d in range(1, DEPTH):
        best = min(two, three)
        two, three = 2*best+(1 << d), two+best
    assert (two, three) == (800_996, 713_614)
    uniform = 8*GATES
    reference = (36*3+19*2+2*3)*GATES
    fixed = (4+17*3+2+4+16*3+5)*GATES
    assert reference == 152*GATES and fixed == 114*GATES
    for label, forward, cost in (("Unfused ideal", three, 3),
                                 ("Fused ideal", three, 2),
                                 ("Fused uniform", uniform, 2)):
        charge = fixed+cost*(forward+uniform)
        saving = F((reference-charge)*11*8, 32)
        print(label, charge, "warp saving", saving, "share of roles %",
              float(100*saving/123_633_664))
    # One extra word in each direction for the two compressed deep planes.
    print("Extra deep root bytes", 2*GATES*11*4)
    extra_high = (2+17*2+8+2)+(2+16*2+8+3)-36
    print("Uniform crossover for high multiply", 1+F(6, extra_high))
    root_extra = 2*2*(GATES//8)
    saving = (6*GATES-root_extra)*11*8//32
    print("Compressed saving, role share %, high crossover", saving,
          100*saving/123_633_664, 1+F(6*GATES-root_extra, extra_high*GATES))


def full_square():
    from gfn_discovery_phase_square import ROOT, rounded, setup

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        records = setup(folder)
        layout = folder/rounded.LAYOUT
        source = layout.read_text()
        for i in range(8):
            fold = f"half_fold(v[{i}],nq)"
            assert source.count(fold) == 1
            source = source.replace(fold, f"v[{i}]")
        layout.write_text(source)
        binary = folder/"square"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             "-I", ROOT, ROOT/"gfn_discovery_phase_square.cpp", "-o", binary], check=True)
        result = run([binary, "--torus"], input=records, text=True, stdout=PIPE,
                     timeout=90, check=True)
        assert "torus verified 23068672 scale and wrap controls 22" in result.stdout
        print(result.stdout.strip())


def main():
    fields = [q for q in progression_primes(1 << 19, Q) if q >= 810_024_961]
    assert len(fields) == 64 and max(fields) == Q
    slack = min((ranges(q), q) for q in fields)
    print("Minimum decode slack and field", float(slack[0]), slack[1])
    rng = Random(2026122101)
    words, changes = zip(*(check_words(q, rng) for q in fields), strict=True)
    assert sum(changes)
    print("Word probes per encoder, changed limbs", sum(words), sum(changes))
    controls()
    levels = 6
    for q in fields:
        values = [rng.randint(-q, q) for _ in range(8 << levels)]
        values[:5] = [-q, -q//2, 0, q//2, q]
        expected = direct_square(values, -1, q)
        for compressed in (False, True):
            actual = replay(values, q, levels, compressed=compressed)
            assert max(map(abs, actual)) <= output_limit(q)
            assert [R*x % q for x in actual] == [(x << levels) % q for x in expected]
            assert [R*x % q for x in actual] != [(x << (levels-1)) % q for x in expected]
    print("Square words, wrong-scale controls per encoder", len(fields)*(8 << levels), len(fields))
    price()
    full_square()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification")
    main()
