"""Centered word replay and matched sensitivities for the fifteen-term square."""

from math import log
from random import Random

from gfn_discovery_odd_fifteen import constants, fields, fifth_root, fixtures, forward, inverse, twist
from gfn_discovery_odd_price import REFERENCE, cost
from gfn_discovery_odd_strip import DEPTH, TARGETS, VARIABLE, sensitivity


R = 1 << 32
WORDS = 15*12*2**17


class Centered:
    """Center after each operation and count the modular additions actually requested."""

    p = 0
    additions = 0
    constants = 0

    def __init__(self, value):
        p = self.p
        assert -p < value < p
        if value > p//2:
            value -= p
        elif value < -(p//2):
            value += p
        assert abs(value) <= p//2
        self.x = value

    def __add__(self, other):
        Centered.additions += 1
        return Centered(self.x+other.x)

    def __sub__(self, other):
        Centered.additions += 1
        return Centered(self.x-other.x)

    def __neg__(self):
        return Centered(-self.x)

    def __rmul__(self, coefficient):
        if coefficient in (-3, -1):
            return -((-coefficient)*self)
        if coefficient == 1:
            return self
        if coefficient == 2:
            return self+self
        if coefficient == 3:
            return (self+self)+self
        if coefficient == 4:
            both = self+self
            return both+both
        Centered.constants += 1
        p = self.p
        w = (coefficient+p//2) % p-p//2
        t = (w*R+p//2)//p
        assert -R//2 <= t < R//2
        result = self.x*w-p*((self.x*t+R//2)//R)
        assert abs(result) < p
        return Centered(result)


def mont(x, p):
    assert -R*p//2 < x < R*p//2
    lo = ((2-p)*x + R//2) % R - R//2
    diff = x-lo*p
    assert diff % R == 0 and abs(diff) < 2**63
    return Centered(diff//R)


def squares(row, singles, p):
    outputs = []
    for j, (u, v) in enumerate(row):
        if j < singles:
            outputs.append((mont(u.x*u.x, p), 0))
        else:
            twice = 2*u.x*v.x
            real = (u+v).x*(u-3*v).x + twice
            outputs.append((mont(real, p), mont(twice, p)))
    return outputs


def word_replay():
    rng = Random(202612220419)
    counts = {}
    checks = 0
    for p in fields():
        Centered.p = p
        phase = twist(p)
        coeff = constants(fifth_root(p), p)
        imaginary = p % 5 == 4
        assert (p-1) % 65536 == 0 and 3*(p//2)**2 < R*p//2
        for digits in fixtures(p, rng):
            Centered.additions = Centered.constants = 0
            weights = [pow(phase, j, p) for j in range(15)]
            x = [Centered(d*t % p) for d, t in zip(digits, weights)]
            a, b = forward(x, coeff, imaginary)
            front = Centered.additions
            a = squares(a, 1 if imaginary else 5, p)
            b = squares(b, 0, p)
            point = Centered.additions
            y = inverse(a, b, coeff, imaginary)
            profile = (front, point-front, Centered.additions-point, Centered.constants)
            assert profile == counts.setdefault(p % 15, profile)
            assert Centered.constants == 24
            oracle = [0]*15
            for i, u in enumerate(digits):
                for j, v in enumerate(digits):
                    oracle[(i+j) % 15] += u*v*(2 if i+j >= 15 else 1)
            assert all((out.x*R-3840*t*z) % p == 0 for out, t, z in zip(y, weights, oracle))
            checks += len(y)
    print("Checked words. By p mod 15, modular adds forward/point/inverse, constants", checks, counts)
    total = sum(sum(counts[p % 15][:3]) for p in fields())
    print("Modular additions per word", total/(len(fields())*15))


def price_gate():
    factors = (8/15, 8/15*23856/15364, 4/15)
    for wide, ref in REFERENCE.items():
        products = cost(15, 17, 12, wide, "split")+3*24*12*2**17+wide*15*2**17
        ratio = products/ref
        for _, budget in TARGETS:
            fixed_fee = (budget-(budget-VARIABLE)*ratio)/(16*VARIABLE)
            low, high = 0., 2.
            for _ in range(60):
                mid = (low+high)/2
                if sensitivity(ratio, 19, budget, mid)[1] < budget:
                    low = mid
                else:
                    high = mid
            print("Wide, budget, break-even fee fixed/optimized", wide, budget, fixed_fee, high)
            for fee in factors:
                fixed, minimum, bits = sensitivity(ratio, 19, budget, fee)
                # Independent optimum check using the stationary identity, with endpoint tests.
                late = 16*VARIABLE*fee*2**(bits-DEPTH)
                work = (budget-VARIABLE)*ratio*DEPTH/bits
                assert 70 < bits < DEPTH
                assert abs(work/bits-log(2)*late) < 1e-6
                print("Fee, fixed and optimized changes, depth", round(fee, 7), round(fixed-budget, 4),
                      round(minimum-budget, 4), round(bits, 6))
            low, high = -15., 15.
            for _ in range(60):
                mid = (low+high)/2
                if sensitivity(ratio+mid*WORDS/ref, 19, budget, factors[0])[1] < budget:
                    low = mid
                else:
                    high = mid
            print("Extra per word at break-even, optimized fee 8/15", high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    word_replay()
    price_gate()
