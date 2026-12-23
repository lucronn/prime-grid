"""Independent integer and range checks for direct signed terminal reductions."""

from flint import fmpz


R = 1 << 32
HALF = R//2
K = R//4
ORDER = 1 << 19


def center(x, q):
    return (x+q//2) % q-q//2


def inverse_bounds(q, start, final_error):
    """Propagate the sibling bound and evaluate the final plain fold at every edge."""
    pad = max(q-K, 2*(K-q))
    m = peak = start
    for _ in range(8):
        restored = q+pad+(m*(q//2)+R-1)//R
        m = restored+(HALF*q+restored*(q//2))//R
        peak = max(peak, restored, m)
    assert peak < HALF
    edges = {-m, m}
    for j in range(-2, 2):
        cut = j*K+K//2
        edges.update(x for x in (cut-1, cut) if abs(x) <= m)
    plain = max(abs(x-q*((x+K//2)//K)) for x in edges)
    weighted = (HALF*q+m*final_error)//R
    return peak, max(plain, weighted)


def bounds(q, root):
    h = q//2
    wrapped = (HALF*q+h*h)//R
    # The largest term count is one ordinary and seven wrapped products.
    assert wrapped >= h
    cap = 2*h*(h+7*wrapped)
    high = (cap+R-1)//R
    # With t=4 and no bias the unit has error H(R-4q)+L in numerator units.
    unit_pad = (high*abs(R-4*q)+R-1)//R
    assert 4*unit_pad < q
    # For b=t>>1 the rounding contribution |Rw/2-qb| is below 3q/4.
    # For b=sign(w)*K the term |Lw-qb| is at most qK.
    root_pad = (high*h+max(HALF*h+q, q*K))//R
    initial = q+2*max(unit_pad, root_pad)
    pad = max(q-K, 2*(K-q))
    old, prior = inverse_bounds(q, q+2*max(pad, (q+3)//4), h)
    # Either sign of the order-four root has this exact rounding residual.
    last = pow(root, ORDER//4, q)
    assert last*last % q == q-1
    peak, carry = inverse_bounds(q, initial, abs(center(R*last, q)))
    generic = inverse_bounds(q, initial, h)[1]
    assert old < HALF and carry <= prior < q
    return (cap, unit_pad, root_pad, initial, peak, carry), generic-prior


def check(q, root, cap, unit_pad, root_pad):
    h = q//2
    high = (cap+R-1)//R
    totals = {cap, cap-1, -cap, 1-cap}
    for a in (-high, 1-high, -1, 0, 1, high-1, high):
        for b in (0, 1, h, HALF-1, HALF, HALF+1, R-2, R-1):
            if abs(a*R+b) <= cap:
                totals.add(a*R+b)
    # Odd exponents in the actual half-table of 131072 deep inverse selectors.
    selectors = [*range(8), 32767, 32768, 65535, 65536, 131070, 131071]
    weights = [center(pow(root, -2*j-1, q), q) for j in selectors]
    assert min(weights) < 0 < max(weights)
    reciprocal = pow(R, -1, q)
    checked = damaged = 0
    for w in [1, *weights]:
        t = 4 if w == 1 else (R*w+h)//q
        v = (-w*(2-q)) % R
        e = (w+q*v)//R
        assert 0 <= e < q and R*e == w+q*v
        radius = unit_pad if w == 1 else root_pad
        biases = (0,) if w == 1 else (t >> 1, K if w > 0 else -K)
        for s in totals:
            hi, lo = divmod(s, R)
            target = s*w*reciprocal % q
            for bias in biases:
                numerator = hi*t+lo*v+bias
                quotient = (numerator % (R*R)) >> 32
                raw = hi*w+lo*e
                z = center(raw-quotient*q, R)
                assert z == raw-(numerator//R)*q and z % q == target
                assert -radius <= z <= q+radius
                checked += 1
                if s == 1:
                    # Perturb the low-word multiplier without changing the quotient.
                    assert center(raw+lo-quotient*q, R) % q != target
                    damaged += 1
    return checked, damaged


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    fields = [q for q in range(810_024_961, 1_103_626_242, ORDER) if fmpz(q).is_prime()]
    assert len(fields) == 64
    limits = []
    checks = []
    excess = []
    for q in fields:
        seed = next(a for a in range(2, 32) if pow(a, q//2, q) == q-1)
        root = pow(seed, (q-1)//ORDER, q)
        caps, difference = bounds(q, root)
        limits.append(caps)
        excess.append(difference)
        checks.append(check(q, root, *caps[:3]))
    peaks = tuple(map(max, zip(*limits, strict=True)))
    assert peaks[0] == 5_419_665_401_996_902_400
    print("Fields, exact comparisons and damaged low weights", len(fields), *map(sum, zip(*checks)))
    print("Dot, unit pad, inverse pad, sibling, later and carry maxima", *peaks)
    print("Fields exceeding the prior cap with generic rounding, worst excess",
          sum(x>0 for x in excess), max(excess))
    print("Minimum signed and carry margins", HALF-peaks[4],
          min(q-values[-1] for q, values in zip(fields, limits, strict=True)))
