"""Small exact controls for a CM certificate on inert Riesel inputs."""

from collections import Counter
import json
from math import gcd, isqrt
import sys
from time import perf_counter

from flint import ctx, fmpz

from transfer import HERE, LENGTH, M, RECORD, apply_to_mask, digest, reconstruct

ZERO = (0, 0)
ONE = (1, 0)


class Curve:
    """Affine arithmetic on y²=x³−35x−98 over (Z/n)[u]/(u²+7).

    For split controls only, specialize u to either ordinary root.
    A failed inversion stops the calculation.
    """

    def __init__(self, n, root=None):
        self.n = n
        u = (0, 1) if root is None else (root, 0)
        assert self.sq(u) == (-7 % n, 0)
        self.lam = self.scale(pow(2, -1, n), self.add(ONE, u))
        self.r = self.add(self.lam, (-4, 0))
        self.kernel = (self.r, ZERO)
        self.b = self.add(self.scale(3, self.sq(self.r)), (-35, 0))
        self.d = self.add((5, 0), self.scale(-3, self.lam))
        assert self.sq(self.d) == self.b
        self.lam2 = self.sq(self.lam)
        self.inv2 = self.inv(self.lam2)
        self.inv3 = self.mul(self.inv2, self.inv(self.lam))
        assert self.on_curve(self.kernel)

    def add(self, x, y):
        return ((x[0]+y[0]) % self.n, (x[1]+y[1]) % self.n)

    def scale(self, a, x):
        return (a*x[0] % self.n, a*x[1] % self.n)

    def mul(self, x, y):
        return ((x[0]*y[0]-7*x[1]*y[1]) % self.n,
                (x[0]*y[1]+x[1]*y[0]) % self.n)

    def sq(self, x):
        a, b = x
        ab = a*b
        return (((a+b)*(a-7*b)+6*ab) % self.n, 2*ab % self.n)

    def inv(self, x):
        a, b = x
        return self.scale(pow(a*a+7*b*b, -1, self.n), (a, -b))

    def on_curve(self, point):
        if point is None:
            return True
        x, y = point
        rhs = self.mul(x, self.add(self.sq(x), (-35, 0)))
        return self.sq(y) == self.add(rhs, (-98, 0))

    def neg(self, point):
        if point is None:
            return None
        x, y = point
        return (x, self.scale(-1, y))

    def plus(self, p, q):
        if p is None:
            return q
        if q is None:
            return p
        if p == self.neg(q):
            return None
        x, y = p
        z, w = q
        if p == q:
            num = self.add(self.scale(3, self.sq(x)), (-35, 0))
            den = self.scale(2, y)
        else:
            num = self.add(y, self.scale(-1, w))
            den = self.add(x, self.scale(-1, z))
        slope = self.mul(num, self.inv(den))
        u = self.add(self.sq(slope), self.scale(-1, self.add(x, z)))
        v = self.add(self.mul(slope, self.add(x, self.scale(-1, u))), self.scale(-1, y))
        return (u, v)

    def phi(self, point):
        if point is None or point == self.kernel:
            return None
        x, y = point
        d = self.inv(self.add(x, self.scale(-1, self.r)))
        yfactor = self.add(ONE, self.scale(-1, self.mul(self.b, self.sq(d))))
        result = (self.mul(self.inv2, self.add(x, self.mul(self.b, d))),
                  self.mul(self.inv3, self.mul(y, yfactor)))
        assert self.on_curve(result)
        return result

    def x_step(self, x, z):
        """Two projective squares for the degree-two map on abscissas."""
        shifted = self.add(x, self.scale(-1, self.mul(self.r, z)))
        dz = self.mul(self.d, z)
        left = self.sq(self.add(shifted, dz))
        right = self.sq(self.add(shifted, self.scale(-1, dz)))
        diff = self.add(left, self.scale(-1, right))
        xnew = self.add(self.scale(2, self.mul(self.d, self.add(left, right))),
                        self.mul(self.r, diff))
        return xnew, self.mul(self.lam2, diff)

    def apply(self, point, a, b):
        """Simultaneous binary evaluation of [a]P + [b]phi(P)."""
        image = self.phi(point)
        p = point if a >= 0 else self.neg(point)
        q = image if b >= 0 else self.neg(image)
        table = (None, p, q, self.plus(p, q))
        a, b = abs(a), abs(b)
        result = None
        for i in reversed(range(max(a, b).bit_length())):
            result = self.plus(result, result)
            result = self.plus(result, table[((a >> i) & 1)+2*((b >> i) & 1)])
        return result


def coefficients(exponent):
    """Write lambda^exponent = a + b lambda, with lambda²=lambda−2."""
    a, b = fmpz(1), fmpz(0)
    for bit in bin(exponent)[2:]:
        a, b = a*a-2*b*b, 2*a*b+b*b
        if bit == "1":
            a, b = -2*b, a+b
    assert a*a+a*b+2*b*b == fmpz(1) << exponent
    return int(a), int(b)


def schedule(m, bits):
    s = (6*(m+bits+12)+28)//29
    if s < 4 or 4*s > m:
        raise ValueError("no CM schedule for these inputs")
    return s


def verify_small(k, m, point):
    """Reference verifier for small inputs. The affine implementation uses inversions."""
    if k < 1 or m < 1 or k % 2 == 0 or point is None:
        return False
    n = (k << m)-1
    if gcd(n, 42) != 1 or n % 7 not in (3, 5, 6):
        return False
    if m % 2 == 0 and isqrt(k)**2 == k:
        return False
    if m % 3 == 0 and fmpz(k).root(3)**3 == k:
        return False
    if any(not 0 <= a < n for coord in point for a in coord):
        return False
    try:
        s = schedule(m, k.bit_length())
        curve = Curve(n)
        return (curve.on_curve(point) and
                curve.apply(point, *coefficients(s-1)) == curve.kernel)
    except ValueError:
        return False


def prime_point(p, multiplier):
    """Find a rational point with nonzero projection to the top 2-torsion."""
    curve = Curve(p)
    for x in range(p):
        rhs = (x**3-35*x-98) % p
        y = pow(rhs, (p+1)//4, p)
        if y*y % p != rhs:
            continue
        point = ((x, 0), (y, 0))
        if curve.apply(point, (p+1)//2, 0) == ((7, 0), ZERO):
            return curve.apply(point, multiplier, 0)
    raise AssertionError("missing full-order point")


def witnesses():
    examples = []
    for m in range(150, 271, 12):
        for k in range(5, 513, 6):
            p = (k << m)-1
            if p % 7 not in (3, 5, 6) or not fmpz(p).is_prime():
                continue
            curve = Curve(p)
            s = schedule(m, k.bit_length())
            point = prime_point(p, k << (m-s))
            # Independent construction using s successive conjugate isogenies.
            for _ in range(s):
                point = curve.plus(point, curve.neg(curve.phi(point)))
            assert verify_small(k, m, point) and verify_small(k, m, curve.neg(point))
            assert not verify_small(k, m, curve.plus(point, point))
            assert not verify_small(k, m, ((1, 0), ZERO))
            check = point
            x, z = point[0], ONE
            for _ in range(s-1):
                check = curve.phi(check)
                x, z = curve.x_step(x, z)
                assert z != ZERO and x == curve.mul(check[0], z)
            assert check == curve.kernel and x == curve.mul(curve.r, z)
            a, b = coefficients(s-1)
            assert max(abs(a), abs(b)).bit_length()-1 <= s//2
            examples.append(dict(k=k, m=m, s=s, a=a, b=b,
                                 joint_doublings=max(abs(a), abs(b)).bit_length()-1))
    assert len(examples) == 9
    return examples


def local_checks():
    stats = Counter()
    for q in range(5, 320, 2):
        if q == 7 or not fmpz(q).is_prime():
            continue
        points = []
        roots = []
        squares = {}
        for y in range(q):
            squares.setdefault(y*y % q, []).append(y)
            if (y*y+7) % q == 0:
                roots.append(y)
        for x in range(q):
            for y in squares.get((x**3-35*x-98) % q, []):
                points.append(((x, 0), (y, 0)))
        order = len(points)+1
        if not roots:
            stats["inert"] += 1
            assert order == q+1
        else:
            stats["split"] += 1
            assert len(roots) == 2
        depths = []
        for root in roots or [None]:
            curve = Curve(q, root)
            depth = 0
            for point in points:
                image = curve.phi(point)
                x, z = curve.x_step(point[0], ONE)
                if image is None:
                    assert z == ZERO and x != ZERO
                else:
                    assert z != ZERO and x == curve.mul(image[0], z)
                assert curve.phi(image) == curve.plus(image, curve.neg(curve.plus(point, point)))
                stats["phi_identities"] += 1
                if roots:
                    test = point
                    for s in range(1, (order & -order).bit_length()):
                        if test == curve.kernel:
                            depth = max(depth, s)
                            break
                        test = curve.phi(test)
            depths.append(depth)
        if roots:
            base = 1 << min(depths)
            assert base >= 2 and (q-1) % base == order % (base*base) == 0
            trace = (q-1-order)//base
            norm = order//(base*base)
            assert 4*norm-trace**2 == 7*isqrt((4*norm-trace**2)//7)**2
            stats["largest_split_depth"] = max(stats["largest_split_depth"], min(depths))
    return dict(stats)


def coverage():
    """Count inert candidates before and after the recorded trial-factor extension."""
    def inert_count(raw):
        assert M % 3 == 0 and (1 << 30) % 7 == 1
        # n_j = 1-j mod 7. Select classes 2,3,5 with a periodic mask.
        period = ((1 << (LENGTH+6))-1)//127
        assert (LENGTH+6) % 7 == 0
        return (int.from_bytes(raw, "little") & (period*44)).bit_count()

    raw = reconstruct()
    old = inert_count(raw)
    mask = apply_to_mask(raw)
    record = json.loads((HERE/"paired_band.json").read_bytes())["result"]
    data = (HERE/"paired_band.u32le").read_bytes()
    assert digest(data) == record["certificate_sha256"]
    for index, _ in RECORD.iter_unpack(data):
        if index < LENGTH:
            mask[index//8] &= ~(1 << (index % 8))
    assert digest(mask) == record["families"]["riesel"]["after_sha256"]
    return dict(original_inert=old, original_total=int.from_bytes(raw, "little").bit_count(),
                extended_inert=inert_count(mask), extended_total=record["families"]["riesel"]["after"])


def benchmark():
    s = schedule(M, 31)
    assert s % 2 == 0 and 6*(M+31+12) <= 29*s
    assert (29*(s-1)) < 6*(M+31+12)
    a, b = coefficients(s-1)
    digits = abs(a) | abs(b)
    doubles = digits.bit_length()-1
    adds = digits.bit_count()-1
    return dict(m=M, s=s, a_bits=abs(a).bit_length(), b_bits=abs(b).bit_length(),
                joint_doublings=doubles, joint_additions=adds,
                jacobian_base_products=21*doubles+30*adds,
                x_only_base_products=4*(s-1), rational_prefix=M-s)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--coverage"]):
        raise SystemExit("enable assertions, use --coverage for both full bitmaps")
    ctx.threads = 1
    start = perf_counter()
    result = dict(local=local_checks(), prime_controls=witnesses(), benchmark=benchmark())
    elapsed = perf_counter()-start
    path = HERE/"cm_order.json"
    if sys.argv[1:]:
        result["coverage"] = coverage()
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(dict(result=result, small_seconds=elapsed, total_seconds=perf_counter()-start),
                      out, indent=2)
            out.write("\n")
    saved = json.loads(path.read_bytes())["result"]
    if not sys.argv[1:]:
        saved.pop("coverage")
    assert saved == result
    print(result["local"], result["benchmark"], result.get("coverage"), elapsed)


if __name__ == "__main__":
    main()
