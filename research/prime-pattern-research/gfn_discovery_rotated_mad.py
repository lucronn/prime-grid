"""Fold the running prefix directly into each signed joint octet dot."""

from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_rotated_carry import FIXED, ORDER, RADICES, VARIABLE
from gfn_half_fold_check import K, LIMIT, R, signed
from gfn_skip_layers import arithmetic
from gfn_skip_middle_cut import root, times


MAD = """PAIR_INLINE S scan_step(oriented::I z, S previous, S q) {
    const S d = 4*((1<<30)-q);
    const U low = U(z);
    const U m = low*(2u-U(q));
    const S h = S(z>>32)+previous;
    const S t = S(m-4u*U(h));
    const S a = S((oriented::I(h)*d+low)>>32);
    return a-oriented::high(t,q);
}

"""


WIDE = """PAIR_INLINE oriented::I scan_term(oriented::I z, S q) {
    const S d = 4*((1<<30)-q);
    return oriented::I(S(z>>32))*d+U(z);
}

"""


def bounds(q):
    """Induct from a centered last split through the two prefix corrections."""
    half = q//2
    assert q*(2-q) % R == 1 and 2*half < LIMIT
    wrapped = (LIMIT*q+half**2)//R
    # At degree i there are i+1 ordinary and 7-i wrapped products per child.
    dot = max((i+1)*half**2+(7-i)*half*wrapped for i in range(8))
    joint = 2*dot
    assert joint < 1 << 63

    # h = floor(z/R) + previous. The low words of h*d+low and t*q
    # coincide because d = R-4q and t = low/q-4h modulo R.
    # Subtracting their signed high words therefore divides exactly by R.
    d = abs(R-4*q)
    cap = half+2*abs(K-q)+1
    high = (joint+R-1)//R+cap
    assert high < LIMIT and high*d+R-1 < 1 << 63
    top = (high*d+R-1)//R
    assert top+(q+1)//2 <= cap

    # Both totals feed a sum and a difference before the half-weighted
    # correction. Check both the folded and the direct final numerators.
    assert 2*cap < LIMIT
    correction = (LIMIT*q+2*cap*half)//R
    folded = K//2+2*abs(q-K)
    assert 2*correction < 3*K//2
    final = max(2*correction, folded)+cap
    assert final < LIMIT
    assert (final*half+R-1)//R <= (q+3)//4
    assert max(q-K, 2*(K-q)) <= (q+3)//4
    # The anchor scan has three independent groups of up to three steps.
    # Its last relative prefix is the sum of two group prefixes.
    assert 3*cap < LIMIT and 2*cap+folded < LIMIT
    assert 2*folded < LIMIT
    anchored_pair = 2*((LIMIT*q+2*folded*half)//R)
    assert anchored_pair+cap < LIMIT
    # The split variant feeds one child total to each unhalved correction.
    assert 2*((LIMIT*q+cap*half)//R) < LIMIT
    return joint, high, cap, 2*correction, final


def wide_bounds(q, dot, *, split):
    """Bound the unreduced sum of eight shortened signed dots."""
    half = q//2
    term = ((dot+R-1)//R)*abs(R-4*q)+R-1
    accumulator = 8*term
    assert accumulator+LIMIT*q < 1 << 63
    cap = (accumulator+LIMIT*q)//R
    # A joint total is x+y or x-y. A split total is already x or y.
    width = cap if split else 2*cap
    assert width < LIMIT
    pair = 2*((LIMIT*q+width*half)//R)
    folded = K//2+2*abs(q-K)
    assert pair < 3*K//2
    final = folded+2*cap if split else max(pair, folded)+cap
    assert final < LIMIT and (final*half+R-1)//R <= (q+3)//4
    return accumulator, cap, pair, final


def step(z, previous, q, cap, tests):
    """Use exact integer division here. The compiled code uses two high words."""
    h = z//R+previous
    t = signed((z % R)*(2-q)-4*h)
    result, remainder = divmod(h*(R-4*q)+z % R-t*q, R)
    assert remainder == 0 and abs(result) <= cap
    assert (R*(result-previous)-z) % q == 0
    tests.append(f"{q} {z} {previous} {result}\n")
    return result


def edges(q, joint, cap, tests):
    """Force t across the signed cut and hit both extremes of the joint dot."""
    for previous in (-cap, -1, 0, 1, cap):
        for z in (-joint, 1-joint, -1, 0, 1, joint-1, joint):
            step(z, previous, q, cap, tests)
        for hi in (-joint//R+1, -1, 0, joint//R-1):
            h = hi+previous
            for t in (-LIMIT, 1-LIMIT, -1, 0, 1, LIMIT-1):
                low = (t+4*h)*q % R
                z = hi*R+low
                assert abs(z) <= joint
                step(z, previous, q, cap, tests)


def scan(row, q, cap, tests):
    values = [0]
    for z in row:
        values.append(step(z, values[-1], q, cap, tests))
    return values


def anchored(row, q, cap, tests):
    """Build signed prefix offsets relative to the end of the first group."""
    _, a2, a1, a = scan(row[2::-1], q, cap, tests)
    _, b1, b2, b = scan(row[3:6], q, cap, tests)
    _, c1, c = scan(row[6:], q, cap, tests)
    relative = [-a, -a1, -a2, 0, b1, b2, b, b+c1]
    total = a+b+c
    assert abs(total) < LIMIT
    total -= q*((total+K//2)//K)
    assert (total*R-sum(row)) % q == 0
    return total, a, relative


def wide(row, q, limits, tests):
    """Accumulate Y(z) congruent to z. No individual prefix feeds the sum."""
    bound, cap, _, _ = limits
    accumulator = 0
    values = [0]
    for z in row:
        previous = accumulator
        accumulator += (z//R)*(R-4*q)+z % R
        assert abs(accumulator) <= bound
        t = signed(accumulator*(2-q))
        value, rem = divmod(accumulator-t*q, R)
        assert rem == 0 and abs(value) <= cap
        assert (R*(value-values[-1])-z) % q == 0
        tests.append(f"{q} {z} {previous} {accumulator} {value}\n")
        values.append(value)
    return values


def corrections(q, radix, dot, cap, rng, tests, wide_tests):
    """Compare joint scans with separate signed-child sums at physical roots."""
    omega = root(q, ORDER)
    joint_limits = wide_bounds(q, 2*dot, split=False)
    child_limits = wide_bounds(q, dot, split=True)
    for sample in range(16):
        v = pow(omega, 2*rng.randrange(ORDER//2)+1, q)*pow(radix, -8, q) % q
        plus = v*pow(v-1, -1, q) % q
        minus = v*pow(v+1, -1, q) % q
        if sample < 4:
            left = [dot if sample&1 else -dot]*8
            right = [dot if sample&2 else -dot]*8
        else:
            left = [rng.randint(-dot, dot) for _ in range(8)]
            right = [rng.randint(-dot, dot) for _ in range(8)]
        rows = [[x+s*y for x, y in zip(left, right, strict=True)] for s in (1, -1)]
        targets = []
        for i in range(8):
            u = plus*sum(left)-sum(left[:i])
            w = minus*sum(right)-sum(right[:i])
            targets.append((u+w, u-w))

        def verify(da, db, anchors, prefixes, *, direct):
            for (pa, pb), (u, w) in zip(prefixes, targets, strict=True):
                for z, previous, target in ((da+db-anchors[0], pa, u), (da-db-anchors[1], pb, w)):
                    assert abs(z) < LIMIT
                    folded = z-q*((z+K//2)//K)
                    value = folded-previous
                    assert abs(value) < LIMIT and (R*value-target) % q == 0
                    if direct:
                        assert abs(z-previous) < LIMIT and (R*(z-previous)-target) % q == 0

        def joint(a, b, anchors, prefixes, *, direct):
            da = times(a+b, plus*((q+1)//2) % q, q, True)
            db = times(a-b, minus*((q+1)//2) % q, q, True)
            verify(da, db, anchors, prefixes, direct=direct)

        for a, b in ([scan(r, q, cap, tests) for r in rows],
                     [wide(r, q, joint_limits, wide_tests) for r in rows]):
            joint(a[-1], b[-1], (0, 0), zip(a[:-1], b[:-1], strict=True), direct=True)
        (a, ax, px), (b, ay, py) = [anchored(r, q, cap, tests) for r in rows]
        joint(a, b, (ax, ay), zip(px, py, strict=True), direct=False)

        for x, y in ([scan(r, q, cap, tests) for r in (left, right)],
                     [wide(r, q, child_limits, wide_tests) for r in (left, right)]):
            da = times(x[-1], plus, q, True)
            db = times(y[-1], minus, q, True)
            pairs = [(p+r, p-r) for p, r in zip(x[:-1], y[:-1], strict=True)]
            verify(da, db, (0, 0), pairs, direct=False)


def check():
    tests, wide_tests, peaks = [], [], []
    rng = Random(20261222923)
    for q in VARIABLE:
        peaks.append(bounds(q))
        joint, _, cap, _, _ = peaks[-1]
        edges(q, joint, cap, tests)
        for radix in RADICES:
            corrections(q, radix, joint//2, cap, rng, tests, wide_tests)
    print("Max joint dot, h, prefix, correction pair and final input", *map(max, zip(*peaks)))
    for split in (False, True):
        limits = [wide_bounds(q, p[0]//(2 if split else 1), split=split)
                  for q, p in zip(VARIABLE, peaks, strict=True)]
        print("Wide split, accumulator, prefix, correction and final", split, *map(max, zip(*limits)))
    code = arithmetic(VARIABLE+FIXED)+"""
#include <cstdio>
#include <cassert>
using namespace oriented;
#define PAIR_INLINE inline
"""+MAD+WIDE+"""
int main() {
    S q, previous, expected;
    long long z, acc, next;
    int steps, terms;
    assert(std::scanf("%d %d", &steps,&terms)==2);
    for (int i=0; i<steps; ++i) {
        assert(std::scanf("%d %lld %d %d", &q,&z,&previous,&expected)==4);
        assert(scan_step(z,previous,q)==expected);
    }
    for (int i=0; i<terms; ++i) {
        assert(std::scanf("%d %lld %lld %lld %d", &q,&z,&acc,&next,&expected)==5);
        acc += scan_term(z,q);
        assert(acc==next && oriented::finish(acc,q)==expected);
    }
}
"""
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"scan"
        run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
            input=code.removeprefix("#pragma once\n"), text=True, check=True, timeout=20)
        payload = f"{len(tests)} {len(wide_tests)}\n"+"".join(tests)+"".join(wide_tests)
        run([binary], input=payload, text=True, check=True, timeout=5)
    print("Compiled MAD steps, wide terms, vectors per mode", len(tests), len(wide_tests),
          16*len(VARIABLE)*len(RADICES))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all signed scan checks")
    check()
