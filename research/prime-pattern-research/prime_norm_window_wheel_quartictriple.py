"""Three-field deterministic native quartic square and threshold-free costs."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from json import loads
from math import prod
from random import Random

from flint import nmod_mat

from prime_norm_window_wheel_quarticramp import CHARGES, KEY, calendar, fifo, verify
from prime_norm_window_wheel_quarticreserve import CACHE, original
from prime_norm_window_wheel_quarticrows import triangle
from prime_norm_window_wheel_quarticswitch import reserve
from prime_norm_window_wheel_quarticwide import LENGTH, VALUES, m, q
from prime_norm_window_wheel_signedfold import divide


N = 1 << 20
END = q.START+LENGTH-1
ROWS = tuple(v for v in VALUES if abs(v) <= 239)
WORD = 1 << 64
READ = D(6*4*m.SHORT//8)/m.RATE
DIRECT = (CHARGES[0]-READ)*3*N*m.additions(N)/(2*m.SHORT*m.additions(m.SHORT))
INTERMEDIATE = D(2*4*N*24)/m.RATE


def offset(p):
    k, r = divmod(WORD-1-p, 1 << 33)
    assert not r and 0 < k < 12000
    return k


def digit_mod(value, p):
    hi, lo = divmod(value, WORD)
    assert abs(hi) <= 2**16
    correction = hi+((offset(p)*hi) << 33)
    assert abs(correction) < 2**63
    z = lo+correction
    assert -p < z < 2*p
    if z < 0:
        z += p
    if z >= p:
        z -= p
    assert z == value%p
    return z


def recover(residues, primes):
    r0, r1, r2 = residues
    p0, p1, p2 = primes
    a = (r1-r0)*pow(p0, -1, p1)%p1
    intermediate = (r2-r0)*pow(p0, -1, p2)%p2
    b = (intermediate-a)*pow(p1, -1, p2)%p2
    if b > p2//2:
        b -= p2
    k0, k1 = offset(p0), offset(p1)
    small_a = k0*a
    small_b = (k0+k1)*b
    mixed = 4*k0*k1*b
    assert max(map(abs, (small_a, small_b, mixed))) < 2**94
    result = r0-a+b+((small_b-small_a) << 33)
    result += (a-2*b+mixed) << 64
    result -= small_b << 97
    result += b << 128
    assert result == r0+p0*(a+p1*b)
    return result


def conversion_checks(primes, rng, stats):
    capacity = prod(primes)
    limit = capacity//2-primes[0]*primes[1]
    points = [0, 1, -1, limit, -limit, WORD, -WORD]
    points += [rng.randint(-limit, limit) for _ in range(8)]
    for value in points:
        assert recover([value%p for p in primes], primes) == value
        stats["signed CRT"] += 1
    outside = -(capacity//2)
    assert recover([outside%p for p in primes], primes) == outside+capacity
    stats["outside margin"] += 1
    for p in primes:
        for value in (-(1 << 80), 2**80-1, -WORD, WORD, -1, 0, 1):
            digit_mod(value, p)


def miniature(fields, v, t, a, top, rng, stats):
    n = 4
    x = 1 << a
    modulus = x**4+t*x**3+v*x*x+1
    assert modulus%24 == 17
    e = [(j*a+n-1)//n for j in range(8*n)]
    radices = [1 << (e[j+1]-e[j]) for j in range(4*n)]
    digits = [rng.randrange(-b//2, b//2) for b in radices]
    digits[0], digits[1] = -radices[0]//2, radices[1]//2-1
    raw = q.old.raw(digits, e)
    native = [q.row(w, t, v) for w in q.IDENTITY]
    exact = [q.dot(r, raw[i::n]) for r in native for i in range(n)]
    primes = [field[0] for field in fields]
    residues = []
    for p, order, root, values in fields:
        reduced = [digit_mod(d, p) for d in digits]
        roots = [z*t%p for z in values]
        channels = [q.mini_channel(p, root, order, n, a, z, reduced, e) for z in roots]
        vandermonde = nmod_mat([[z**j%p for j in range(4)] for z in roots], p)
        result = vandermonde.inv()*nmod_mat(channels, p)
        residues.append([int(z) for z in result.entries()])
    coeffs = [recover(r, primes) for r in zip(*residues)]
    assert coeffs == exact == q.lift(residues, primes, [z%2 for z in exact])
    stats["field squares"] += 1
    stats["exceeds two-field range"] += sum(abs(z) >= 2**128 for z in exact)
    high = q.reduce_poly([0]*6+[1], t, v)
    for j, r in enumerate(native):
        for i in range(n):
            coeffs[j*n+i] += 2*top*q.dot(r[4:], digits[i::n])
        coeffs[j*n] += top*top*high[j]

    def value(d, h):
        return sum(z << e[i] for i, z in enumerate(d))+h*x**4

    original = value(digits, top)
    for scale in (1, 3, 6):
        first, carry = q.old.scan([scale*z for z in coeffs], radices)
        first[0] -= carry
        first[2*n] -= v*carry
        first[3*n] -= t*carry
        out, h = q.old.scan(first, radices)
        y = value(out, h)
        assert abs(h) <= 1 and 100*abs(y) < 51*x**4
        assert (y*x*x-scale*original**2)%modulus == 0
        if scale > 1:
            adjusted = divide(y, scale, modulus)
            assert (adjusted*x*x-original**2)%modulus == 0
            assert 100*abs(adjusted) < 51*x**4
            stats["signed divisions"] += 1
        stats["endpoints"] += 1


def certify():
    catalog = q.split_catalog(64, ROWS, count=3, attempts=12000, limit=512)
    assert len(ROWS) == 159 and all(len(records) == 3 for records in catalog.values())
    height = m.cycle(N, 2*END)
    assert height == 1469970 << 159
    assert q.START//N == 79 and (END+N-1)//N == 81
    assert 2*(1+2*239)*2**80+239**2+239+1 < 2**91
    assert (3*239+7)*height < 2**189
    assert 3*(2**189+2**91)+2**113+2**81 < 2**191
    assert 6*(2**189+2**91)+2**113+2**81 < 2**(79+113)
    assert 239*2**113+2**42+2**81 < 2**(79+42)
    rng = Random(20261220380)
    stats = Counter()
    worst = D(0)
    for v, fields in catalog.items():
        primes = [x[0] for x in fields]
        capacity = prod(primes)
        conversion_checks(primes, rng, stats)
        for t in (-1, 1):
            cap = max(triangle(q.row(row, t, v)) for row in q.IDENTITY)
            assert cap <= 3*abs(v)+7
            assert cap*height+primes[0]*primes[1] < capacity//2
            worst = max(worst, D(cap*height)/capacity)
            for p, order, root, roots in fields:
                for z, a in product(roots, (q.START, END)):
                    q.twist(p, root, order, N, a, z*t%p)
                    stats["twists"] += 1
            parity = int(q.high_sign(v, 0) != t)
            for top, a in ((-1, 318+parity), (1, 320+parity)):
                miniature(fields, v, t, a, top, rng, stats)
    print("largest offset, maximum load", max(offset(p) for fields in catalog.values()
                                             for p, *_ in fields), round(worst, 12))
    print("checks", dict(stats))


def charges(primary):
    # Keep the independent base-six proof, remove one shared threshold table.
    return primary, CHARGES[1]+1000-1-READ, CHARGES[2]


def allowed(plan, ns, target):
    _, fixed, handoff = charges(D(0))
    fixed += handoff*sum(row[2] for row in plan)
    remaining = sum(amount*(4*q.last(end-1)-1) for _, end, amount, _ in plan)
    end = 0
    room = D("Infinity")
    for depth, last, amount, _ in plan:
        setup, slope = fifo.publication(depth, ns)
        fixed += setup+slope*(last-end)
        room = min(room, (target*q.YEAR-fixed)/remaining-DIRECT)
        remaining -= amount*(4*q.last(last-1)-1)
        end = last
    assert remaining == 0
    return room


def pricing():
    counts = next(c for mode, k, raw, c in loads(CACHE.read_text()) if (mode, k) == KEY)
    uniform, ramp = original([0]+list(accumulate(counts)))
    target = D("130114.11444")
    print("primary ms, extra pass ms", DIRECT*1000, INTERMEDIATE*1000)
    for label, plan in (("uniform", uniform), ("19", ramp), ("12", reserve())):
        score = verify(counts, plan)[0]+fifo.LOSS-q.LOST
        assert score >= D(".5")
        for ns in (.8, 1):
            baseline = calendar(plan, ns)[0]
            times = [calendar(plan, ns, charges(DIRECT+extra))[0]
                     for extra in (D(0), D(".0001"), INTERMEDIATE, CHARGES[0]-READ-DIRECT)]
            margin = allowed(plan, ns, target)
            if DIRECT+margin < 0:
                assert calendar(plan, ns, charges(D(0)))[0] > target
                room = "CPU alone exceeds target"
            else:
                assert abs(calendar(plan, ns, charges(DIRECT+margin))[0]-target) < D("1e-18")
                room = round(margin*10**6, 5)
            print(label, ns, "score, old, direct, +100us, materialize, flat, room us",
                  round(score, 12), *(round(z, 5) for z in [baseline]+times), room)
            print("matched savings %, speed, relative to prior best %", round(100*(1-times[0]/baseline), 6),
                  round(baseline/times[0], 6), round(100*(1-times[0]/target), 6))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        certify()
        pricing()
