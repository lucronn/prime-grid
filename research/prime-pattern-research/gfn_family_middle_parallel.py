"""Check the shared-butterfly obstructions on generated middle root positions."""

from itertools import product
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_family_middle_balance_bound import (
    COMPILER, K, L, Q, R, ROOTS, SITES, cheap_helpers, constructions, integrated, plan, rounded,
)


OTHER = 1_102_053_377
CHEAP = {((u << k)+v) % R for u, v, k in product(range(-3, 4), range(-3, 4), range(32))}
SHIFTED = {(s*Q+t*(1 << k)) % R for s, t, k in product((-1, 1), (-1, 1), range(32))}


def sources():
    """Run the original host emitter once per field using the same binary."""
    p = plan()
    assert {Q, OTHER} <= set(p.fixed)
    data = integrated(p)
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
            (folder/name).write_text(data[name])
        binary = folder/"roots"
        run([*COMPILER, "-x", "c++", "-", "-o", binary], input=ROOTS, text=True,
            cwd=folder, check=True, timeout=120)
        for q in (Q, OTHER):
            result = run([binary], input=str(q), text=True, stdout=PIPE, check=True, timeout=30)
            yield iter(result.stdout.splitlines())


def coefficients(q, w):
    return (1, w, -q, -q), (-1, w, q, -q)


def subtract(left, right):
    return tuple((x-y) % R for x, y in zip(left, right, strict=True))


def variation(w, alternate, other):
    """Witness the b,j,h order-two axes using three differences."""
    first, second = coefficients(Q, w)
    change = subtract(coefficients(Q, alternate)[0], first)
    one, two = coefficients(OTHER, other)
    ds, dd = subtract(one, first), subtract(two, second)
    assert change[1] % 2 == 1
    assert (Q-OTHER) % (1 << 20) == 1 << 19
    # L times an odd coefficient is L. The two q differences add or
    # subtract to a coefficient divisible by precisely 2^20.
    b = tuple(L*x % R for x in change)
    j = tuple((x << 11) % R for x in subtract(ds, dd))
    cancel = (ds[1]+dd[1])*pow(change[1], -1, R) % R
    h = tuple(((x+y-cancel*z) << 11) % R for x, y, z in zip(ds, dd, change, strict=True))
    assert (b, j, h) == ((0, L, 0, 0), (0, 0, L, 0), (0, 0, 0, L))


def shifted_control(forbidden):
    """The original four-gate hypotheses alone do not give a three-product floor."""
    w = Q-K
    assert w not in CHEAP and w % L not in forbidden and w in SHIFTED
    assert pow(w, 1 << 19, Q) != 1
    for a, b, j, h in product((-1, 0, 1), repeat=4):
        left, right = b-j-h, b+j-h
        x, y = a-K*b, -a-K*b
        assert Q*left+x-Q == a+w*b-Q*j-Q*h-Q
        assert Q*right+y == -a+w*b+Q*j-Q*h


def main():
    forbidden = cheap_helpers()
    shifted_control(forbidden)
    assert Q not in CHEAP and -Q % R not in CHEAP and Q//2 > 3
    primary, secondary = sources()
    total = 0
    print("Base, site, covered, exceptions, odd differences (first changed offsets by group)")
    for base in (512, 8192):
        for name, groups in SITES:
            original, changed, alternate = {}, {}, {}
            exceptions = []
            for index, group in product(range(base), range(groups)):
                w, t = map(int, next(primary).split())
                v, u = map(int, next(secondary).split())
                constructions(w, t)
                assert 0 < abs(v) <= OTHER//2 and 0 < abs(u) < L and abs(R*v-OTHER*u) <= OTHER//2
                assert pow(w, 1 << 19, Q) == pow(v, 1 << 19, OTHER) == 1
                if w % R in CHEAP or w % L in forbidden or w % R in SHIFTED:
                    exceptions.append((index, group, w))
                if index == 0:
                    original[group], changed[group] = w, v
                elif (w-original[group]) % 2 and group not in alternate:
                    variation(original[group], w, changed[group])
                    alternate[group] = index
            covered = base*groups-len(exceptions)
            total += covered
            print(base, name, covered, len(exceptions), sorted(alternate.items()))
            assert not exceptions and len(alternate) == groups
    assert next(primary, None) is None and next(secondary, None) is None
    assert total == 60_928
    print("Use-site positions per field", total, "independent variation rows", 3*2*sum(n for _, n in SITES))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the coefficient and variation checks")
    main()
