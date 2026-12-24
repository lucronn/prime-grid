"""Check the common Winograd term and compare matched scalar and quadratic rows."""

from fractions import Fraction as F
from itertools import combinations
from random import Random

import gfn_family_four_sign_rotate as carry


FIELDS = carry.VARIABLE+carry.FIXED
VARS = ("v0", "v1", "v2", "v3", "v4", "v5")
LIMIT = (1 << 27)-1
MODES = ("canonical", "charged", "free")


def shifted(words):
    a, b, c, d = words
    return b-d, a+c, b+d, c-a


def product_checks():
    rng = Random(20261223702)
    checks = missed = dots = 0
    boundary = [(-LIMIT, 0, LIMIT, LIMIT), (LIMIT, -LIMIT, LIMIT, -LIMIT),
                (-LIMIT, LIMIT, LIMIT, -LIMIT), (0, 0, 0, 0)]
    for x, y, _, _ in carry.LABELS:
        a, b = carry.grid.eighth(x, y)
        for sign in (-1, 1):
            for multiplier in (1, 3):
                vectors = boundary+[[rng.randint(-LIMIT, LIMIT) for _ in range(4)]
                                    for _ in range(32)]
                for h in vectors:
                    t = shifted(h)
                    assert list(t) == carry.power.root_action(list(h))
                    # Recover the fourth common product by the bipartite identity.
                    common = [h[i]*t[i] for i in range(3)]
                    common.append(common[0]+common[2]-common[1])
                    for i, shared in enumerate(common):
                        assert shared == h[i]*t[i]
                        prev = rng.randint(-LIMIT, LIMIT)
                        level = rng.randint(-(1 << 18), (1 << 18)-1)
                        v = [rng.randint(-(q//2), q//2) for q in carry.FIXED]
                        for j, q in enumerate(FIELDS):
                            left = carry.centered(a, q)
                            right = carry.centered(-sign*b, q)
                            m, n = h[i]+right, t[i]+left
                            assert max(abs(m), abs(n)) < 2**31
                            raw = m*n-left*right
                            target = a*h[i]-sign*b*t[i]
                            assert raw-shared == left*h[i]+right*t[i]
                            # Test an emission with either a coded V row or all seven U terms.
                            if j < 5:
                                coefficients = [carry.V]+[-c for c in carry.COFACTORS]
                                scale = multiplier*pow(1 << 18, -1, q)
                                coeffs = [carry.centered(scale*c, q) for c in coefficients]
                                data = [level]+v
                            else:
                                scale = multiplier*((q-1) >> 18)*carry.COFACTORS[j-5]
                                coeffs = [carry.centered(scale, q)]
                                data = [v[j-5]]
                            residue = sum(r*w for r, w in zip(data, coeffs, strict=True))
                            answer = residue+prev+shared-raw
                            assert abs(answer) < 2**63 and (answer-residue-prev+target) % q == 0
                            assert (answer-shared-residue-prev+target) % q == (-shared) % q
                            missed += int(shared % q != 0)
                            checks += 1
                            if j < 5:
                                # Give the scalar control the shared h/level product too.
                                paired = (h[i]+coeffs[0])*(level-left)+left*coeffs[0]-h[i]*level
                                assert paired == coeffs[0]*level-left*h[i]
                                dots += 1
    print("Field checks, changed by omitted product, matched scalar pair checks",
          checks, missed, dots)


def transfer_checks():
    rng = Random(20261223703)
    checks = 0
    for x, y, _, _ in carry.LABELS:
        a, b = carry.grid.eighth(x, y)
        for q in carry.FIXED:
            bound = q//2
            for sign in (-1, 1):
                left = carry.centered(a, q)
                right = carry.centered(-sign*b, q)
                for i in range(32):
                    k = [rng.randint(-bound, bound) for _ in range(4)]
                    if i == 0:
                        k = [bound, bound, -bound, -bound]
                    t = shifted(k)
                    common = [k[j]*t[j] for j in range(3)]
                    common.append(common[0]+common[2]-common[1])
                    for u, v, correction in zip(k, t, common, strict=True):
                        assert max(abs(u+right), abs(v+left)) < 2**31
                        raw = (u+right)*(v+left)-correction-left*right
                        assert abs(raw) < 2**63 and raw == u*left+v*right
                        checks += 1
    print("Field-local transfer checks", checks)


def matchings(vertices):
    """Every perfect matching on this even set of columns."""
    if not vertices:
        yield ()
        return
    first = vertices[0]
    for i in range(1, len(vertices)):
        rest = vertices[1:i]+vertices[i+1:]
        for tail in matchings(rest):
            yield ((first, vertices[i]),)+tail


def options(mode, quadratic, projection):
    """Count shared edges and row uses, allowing global pairs used only in V."""
    common = ("h",)
    if mode != "canonical":
        common += ("prev",)
    if quadratic:
        common += ("shift",)
    columns = common+("level",)+VARS
    skip = int(mode == "free")
    u = len(columns)-skip
    v = len(common)+1-skip
    dense = 5*u+6*v+6*projection
    choices = {(0, 0)}
    globals_ = tuple(combinations(common, 2))
    for subset in combinations(columns, u-u % 2):
        for edges in matchings(subset):
            used = set(edges)
            on_v = {b: a for a, b in edges if a in common and b in VARS}
            shared = {e for e in edges if e in globals_}
            outside = [e for e in globals_ if e not in used]
            base = 5*len(edges)+projection*sum(a in VARS and b in VARS for a, b in edges)
            for count in range(len(outside)+1):
                for extra in combinations(outside, count):
                    global_edges = shared.union(extra)
                    uses = base
                    for x in VARS:
                        one = bool(global_edges) or x in on_v
                        two = v >= 4 and x in on_v and any(on_v[x] not in e for e in global_edges)
                        uses += one+two
                    choices.add((len(used)+count, uses))
    return dense, choices


def bill(schedule, w, f):
    dense, choices = schedule
    return min(((dense+common-uses)*w+2*uses*f, common, uses)
               for common, uses in choices)


def compare():
    premium = F(1_540_626, 1_522_712)-1
    for mode in MODES:
        for projected in (False, True):
            scalar = options(mode, False, projected)
            quadratic = options(mode, True, projected)
            assert quadratic[0]-scalar[0] == 11
            print(mode, "with six shared projection columns" if projected else "emissions only")
            for w, f in ((1, F(1, 2)), (2, F(1, 2)), (1, F(0)), (2, F(0))):
                old, old_count, old_uses = bill(scalar, w, f)
                new, new_count, new_uses = bill(quadratic, w, f)
                line = (w, float(f), old_count, old_uses, new_count, new_uses, float(new-old))
                if not projected:
                    print(*line)
                    continue
                # Original price minus its emitted rows and the six projection coefficients.
                transfer = 2*min(12*w, 7*w+12*f)+6*w
                ordinary = 11*(18*(F(7, 2)+2*f)+F(11, 2)+F(3, 16)+F(9*w, 2))
                ref = ordinary+53+transfer+7*w+old
                if mode == "charged":
                    assert ref == ordinary+min(53+106*w, 53+71*w+82*f)
                added = new-old+6*w
                # Optimistically grant the quarter cancellation on the new side only.
                credit = max(0, w-2*f)/4 if new_uses else 0
                transfer_credit = 6*max(0, F(w, 4)-F(5, 2)*f)
                best = added-credit-transfer_credit
                assert best <= added
                print(*line, float(ref), round(float(ref*premium), 5), float(added), float(best))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    product_checks()
    transfer_checks()
    compare()
