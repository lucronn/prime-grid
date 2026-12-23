# Independent cubic moment check on two complete signed rows

## Protocol · 2026-12-19

Test the [cubic prediction](quadratic_line_radius_strip_singular_grid_cmspinoddeiscubic.md)
on the first legal plant of each sign from seed 802019,
\(K=600,\ d=402,\ l=180,\ s=2\). The gap is \(K/30\).
Use the full signed row without revealing the slot.
Predict rank six in the moment equations and recover
each plant with a certified projection of rank zero.
Report unresolved prefixes even if rounding is right.
Reject the implementation on a single false exclusion,
failed moment, basis, bound or reconstruction identity.

Recover the six nonconstant coefficients of the original
equation from integer evaluations of the relative norm
at \(0,\pm1\), including a unit change of the slot. For
each polynomial multiply by a monomial via addition of
exponent triples. Use a different column order, with
\(t\) before \(z\). Construct the weighted radius by
evaluating the same monomials on componentwise absolute
bounds. Use the existing plant generator, affine
reduction, coordinate operations and geometric height
support. Discard the original linearized coefficients
and right-hand side. Independently perform integer
elimination and use fraction-free elimination on the
augmented Gram matrix to certify and round.

~~~python
from random import Random
from flint import fmpz_mat
import quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn as base
from quadratic_line_radius_strip_singular_grid_cmspinoddeisproject import height_bounds

k, d, l, q = 600, 402, 180, 4
m, stride = 1 << l, (1 << k)//q
zero = (0, 0, 0)
z, t, slot = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def certificate(point):
    x, y, _ = base.coordinates(point)
    address = x % stride
    r = tuple(a % m for a in point)
    w, u, v, det, _, _ = base.system(r, address, y, m, stride)
    limits = height_bounds(w, u, v, m, y)
    size = max(1, 2*max(limits))

    def evaluate(a, b, j=0):
        value = base.plus(base.by_real(w, det),
                          base.scale(m, base.plus(base.scale(a, u), base.scale(b, v))))
        target = base.mul(base.mul(det, det), (y, y+address+stride*j))
        return base.quotient(base.minus(base.norm(value), target), m*m)

    const = evaluate(0, 0)
    poly = {zero: const, slot: base.minus(evaluate(0, 0, 1), const)}
    for a, b, j in (z, t):
        high, low = evaluate(a, b), evaluate(-a, -b)
        poly[a, b, j] = base.quotient(base.minus(high, low), 2)
        poly[2*a, 2*b, j] = base.minus(base.quotient(base.plus(high, low), 2), const)
    poly[1, 1, 0] = base.plus(const, base.minus(evaluate(1, 1),
                                               base.plus(evaluate(1, 0), evaluate(0, 1))))
    shifts = [{base.plus(e, shift): value for e, value in poly.items()}
              for shift in (zero, z, t)]
    support = set().union(*shifts) - {zero}
    order = sorted(support, key=lambda e: (e[2], e[0]+e[1], e[0]))
    columns, weights, start_at = [], [], {}
    target = base.scale(-1, const)+(0, 0, 0, 0)
    for e in order:
        start_at[e] = len(columns)
        coeffs = [row.get(e, (0, 0)) for row in shifts]
        weight = size**(3-e[0]-e[1])*(1 if e[2] else 2*q)
        columns.append(sum(coeffs, ()))
        weights.append(weight)
        if e != slot:
            columns.append(sum(((b, a+2*b) for a, b in coeffs), ()))
            weights.append(weight)

    def values(linear, j):
        result = ()
        for e in order:
            entry = (1, 0)
            for power, value in zip(e, (linear[:2], linear[2:], (j, 0))):
                for _ in range(power):
                    entry = base.mul(entry, value)
            result += entry[:1] if e == slot else entry
        return result

    def expand(row):
        assert len(row) == len(weights) == 23
        return tuple(a*b for a, b in zip(row, weights))

    bound = expand(values(limits, 2*q))
    radius = base.dot(bound, bound)
    matrix = fmpz_mat(columns)
    form, transform = matrix.hnf(transform=True)
    assert form == transform*matrix and abs(transform.det()) == 1
    assert form.rank() == 6 and not any(map(any, form.tolist()[6:]))
    residual, initial = target, (0,)*23
    for i, row in enumerate(base.rows(form)[:6]):
        assert not any(row[:i])
        amount, rem = divmod(residual[i], row[i])
        assert not rem
        residual = base.minus(residual, base.scale(amount, row))
        initial = base.plus(initial, base.scale(amount, base.rows(transform)[i]))
    assert not any(residual)
    kernel = fmpz_mat([expand(row) for row in base.rows(transform)[6:]])
    reduced, change = kernel.lll(transform=True)
    assert reduced == change*kernel and abs(change.det()) == 1
    basis = base.rows(reduced)
    aug = fmpz_mat(basis+[expand(initial)])
    gram = aug*aug.transpose()
    prevprev = previous = 1
    retained = 0
    for i in range(17):
        pivot = gram[i, i]
        assert pivot > 0
        assert i == 0 or 2*pivot*prevprev >= previous**2
        if pivot <= 4*radius*previous:
            retained = i+1
        for j in range(i+1, 18):
            assert j == 17 or 100*abs(gram[j, i]) <= 51*pivot
            for h in range(i+1, j+1):
                n = pivot*gram[j, h]-gram[j, i]*gram[h, i]
                assert n % previous == 0
                gram[j, h] = n//previous
        prevprev, previous = previous, pivot
    amounts = [0]*17
    out = expand(initial)
    for i in reversed(range(17)):
        num = gram[17, i]-sum(amounts[j]*gram[j, i] for j in range(i+1, 17))
        amounts[i] = int((2*num+gram[i, i])//(2*gram[i, i]))
        out = base.minus(out, base.scale(amounts[i], basis[i]))
    answer = tuple(a//b for a, b in zip(out, weights))
    assert expand(answer) == out and base.weighted_sum(columns, answer) == target
    indices = [start_at[e]+j for e in (z, t) for j in range(2)]
    locked = all(all(row[j] == 0 for j in indices) for row in basis[:retained])
    linear = tuple(answer[j] for j in indices)
    recovered = base.reconstruct(w, u, v, det, m, linear)

    # Reveal the signed slot and high coordinates only after the solve.
    eta = base.quotient(base.minus(point, w), m)
    expected = base.quotient(base.wedge(eta, v)+base.wedge(u, eta), m)
    actual = values(expected, x//stride)
    assert base.weighted_sum(columns, actual) == target
    assert all(abs(a) <= b for a, b in zip(expand(actual), bound))
    assert not locked or (linear == expected and recovered == point)
    print("slot, early rows, locked, recovered", x//stride, retained, locked, recovered == point)


rng = Random(802019)
plants = {}
while len(plants) < 2:
    point = base.plant(rng, k, d//2)
    assert base.draw_valid(point, k, d)
    plants.setdefault(base.coordinates(point)[0] > 0, point)
for point in plants.values():
    certificate(point)
~~~

## Why the independent check certifies recovery

The polynomial sampled at ordinary integers is
\[
 \frac{Q(bw+m(au+cv))-b^2\{y+\epsilon(x_0+y+Ri)\}}{m^2},
\]
where \(b=[u,v]/m,\ R=2^{K-2}\). Its six nonconstant
terms follow from the two central differences, the two
central second differences, the mixed difference and
the unit slot difference. The scalar samples recover
coefficients in the real quadratic ring, so substitution
of ring values for \(a,c\) is valid. In this basis
multiplication by \(\epsilon\) sends \((a,c)\) to
\((c,a+2c)\). All structure constants are nonnegative.
Evaluation on the four height bounds and \(2q\) thus
majorizes the magnitudes of every true moment, including
the mixed slot entries.

In fraction-free Gram elimination a pivot divided by
the preceding pivot gives the squared orthogonal spacing.
The entries below this pivot divided by it are the
projection coefficients on that orthogonal row. The
last augmented row gives the particular solution's
projections. Backward nearest-integer rounding works on
those coefficients after subtracting the contributions
of the later rows. If the rounded and true row choices
differ, the last index at which they differ has spacing
at most twice the norm bound, since otherwise the true
choice lies strictly within half a spacing. Vanishing
linear projection up to the last such index certifies
the recovered linear coordinates.

## Replay and outcome

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -c 'from pathlib import Path; exec(Path("quadratic_line_radius_strip_singular_grid_cmspinoddeiscrosscheck.md").read_text().split("~~~python")[1].split("~~~")[0])'
~~~

Both signed plants were recovered and certified. The
slots were \(0,-2\). Both matrices had rational rank
six and integer kernel rank 17. On each plant every
orthogonal spacing exceeded twice the radius, leaving
zero early rows. Both planted moment vectors satisfied
the six equations and every component bound. This
independently checks the cubic construction at two
fresh instances. The affine inputs and height support
are shared with the original implementation. The
experiment gives no population recovery rate or
production timing estimate.

One local low-priority run took **.17 M4 CPU seconds**
(.15 user, .02 system), .33 wall and 36,487,168 bytes
peak RSS. No production powers, accelerator or cloud.
