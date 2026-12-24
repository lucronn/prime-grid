"""Audit depth-two four-gate obstructions on the real corrected middle roots."""

from itertools import product
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_family_middle_balance import COMPILER, PRIMES, integrated, plan, rounded


Q = 1_103_626_241
R = 1 << 32
L = R // 2
K = R // 4
SITES = (("F0", 1), ("F2", 4), ("I1", 2))

ROOTS = r"""
#include <iostream>
#include <memory>
#include "gfn_pair_transform.cuh"
using namespace pair_transform;

template<bool Inverse, int Base, int Depth>
void emit(const Bank& bank) {
    for (int start = Base; start < 2*Base; ++start) {
        const auto roots = detail::layer_roots<Inverse,Base,Depth>(&bank, start);
        for (const Root& w : roots.group)
            std::cout << w.value << ' ' << w.quotient << '\n';
    }
}

int main() {
    auto bank = std::make_unique<Bank>();
    U q;
    if (!(std::cin >> q)) return 1;
    detail::make_roots(bank.get(), q);
    emit<false,512,0>(*bank);
    emit<false,512,2>(*bank);
    emit<true,512,1>(*bank);
    emit<false,8192,0>(*bank);
    emit<false,8192,2>(*bank);
    emit<true,8192,1>(*bank);
}
"""


def packed_roots():
    data = integrated(plan())
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
            (folder/name).write_text(data[name])
        binary = folder/"roots"
        run([*COMPILER, "-x", "c++", "-", "-o", binary], input=ROOTS, text=True,
            cwd=folder, check=True, timeout=120)
        result = run([binary], input=str(Q), text=True, stdout=PIPE, check=True, timeout=30)
    return iter(result.stdout.splitlines())


def cheap_helpers():
    """Enumerate first-gate rows, including repeated wires and zero operands."""
    vectors = [(0, 0, 0, 0)]
    for i, sign in product(range(4), (-1, 1)):
        vectors.append(tuple(sign if j == i else 0 for j in range(4)))
    rows = {tuple(map(sum, zip(*terms))) for terms in product(vectors, repeat=3)}
    for left, right, k in product(vectors, vectors, range(32)):
        rows.add(tuple((x << k)+y for x, y in zip(left, right)))

    # det(T[a,h]) = -2Q. Multiplying by the adjugate of the output
    # matrix forces j = -Q*a and Q*b = -w*h in each helper modulo L.
    # Each helper must supply an odd a or h. Otherwise the other helper
    # supplies both, requiring nonzero a,j,h,b on a single first gate.
    forbidden = set()
    for a, b, j, h in rows:
        if (j+Q*a) % L or not ((a | h) & 1):
            continue
        assert h & 1
        forbidden.add(-Q*b*pow(h, -1, L) % L)
    print("Cheap helper rows and exceptional residues", len(rows), len(forbidden))
    return forbidden


def constructions(w, t):
    assert 0 < abs(w) <= Q//2 and 0 < abs(t) < L
    assert abs(R*w-Q*t) <= Q//2
    # Subtract the origin and order the columns a,j,b,h. Each diagonal
    # two-by-two block has rows (1, floor(s)) and (-1, floor(-s)).
    assert 1//K + (-1)//K == -1 and t//R + (-t)//R == -1
    first = (1, w, -Q, -Q)
    second = (-1, w, Q, -Q)
    assert first[0]*second[3]-second[0]*first[3] == -2*Q
    prepared = w*(2-Q) % R
    c = Q//2
    for a, b in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
        j, h = a//K, b*t//R
        values = (a, b, j, h)
        target = ((sum(x*y for x, y in zip(first, values))-Q) % R,
                  sum(x*y for x, y in zip(second, values)) % R)
        # Three products at depth three, using the B offset.
        x = a-Q*(j+1-c)
        pending = b*prepared-(h+1-c)
        delta = Q*pending-x
        assert ((2*x+1+delta) % R, delta % R) == target
        # Four products at depth two, with a complement as an affine sign.
        x = Q*(j+c)-a
        pending = b*prepared-(h+c)
        assert ((Q*pending+~x) % R, (Q*pending+x) % R) == target
        # A fifth gate permits three products followed by two ternary adds.
        high, low = -Q*(h+c), b*w
        assert ((low+high+~x) % R, (low+high+x) % R) == target


def main():
    assert Q in PRIMES and Q*(2-Q) % R == 1
    # At most two exceptional inputs can acquire arbitrary coefficients
    # through first gates. The remaining coordinates of a cheap final gate
    # have this form, including all ternary sums of magnitude at most nine.
    cheap = {((u << k)+v) % R for u, v, k in product(range(-3, 4), range(-3, 4), range(32))}
    assert Q not in cheap and -Q % R not in cheap
    forbidden = cheap_helpers()
    roots = packed_roots()
    total = 0
    print("Base, site, covered, exceptions, witness (start, group, w, t)")
    for base in (512, 8192):
        for name, groups in SITES:
            witness, exceptions = None, []
            for start, group in product(range(base, 2*base), range(groups)):
                w, t = map(int, next(roots).split())
                constructions(w, t)
                total += 1
                # The raw-input alternative would need a ternary helper
                # with equal coefficients up to sign on b, j and h.
                if w % R in cheap or abs(w) == Q or w % L in forbidden:
                    exceptions.append((start, group, w, t))
                elif witness is None:
                    witness = start, group, w, t
            print(base, name, base*groups-len(exceptions), len(exceptions), witness)
            for row in exceptions:
                print("Unresolved", base, name, *row)
            assert witness is not None
    assert next(roots, None) is None and total == 60_928
    print("Use-site roots, independent point checks for each construction", total, 5*total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all coefficient checks")
    main()
