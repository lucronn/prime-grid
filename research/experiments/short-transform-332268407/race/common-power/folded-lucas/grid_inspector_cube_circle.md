# One circle sweep for the whole quartic cube

A single enumeration produces the normalized two-square points for
every label, including the extra points that certify compositeness.
The reduced implementation ran **1.15× to 13.79× faster** than
separate exhaustive circle searches. Ordinary FLINT primality checks
on the same inputs were much faster. At the prize size the shared
sweep still starts with **\(P(P+1)>2^{165179865}\) residue classes**.

The [direction calculation](grid_inspector_cube_directions.md) instead
reads 29 specific coordinates without a sweep. These recover 1,864
actual composite labels and give a lower bound on the linear rank
of the full projected sequence. The cost of computing its total
directly remains open.

[Replay](grid_inspector_cube_circle.py) · [Family](grid_inspector_union.md) ·
[Triangular count](grid_inspector_signedsmall.md)

## A normalized point is enough

Write \(P=2^{82589933}-1,\ Q=P^2,\ t_A=8(B/P)V_A\), and
\(Y_A=Qt_A^2\). Each candidate is
\[
 N_A=1+Y_A^2,\qquad Y_A\le QR,\qquad R=\max_A t_A^2<2^{1038594}.
\]
More generally the sweep accepts a prime \(P=3\bmod4\) and any
list of positive even scales t. At every prime divisor of
\(1+(Pt)^4\), the element Pt has order eight. Thus all prime
divisors are 1 modulo eight. The label lies strictly between
consecutive squares, and the two-square theorem gives
\(4\tau(N)\) signed ordered representations.

Choose \(y>0\) even, x odd, \(x^2+y^2=N\). Since \(N=1\bmod16\),
we have \(4\mid y\) and \(x=\pm1\bmod8\). Choose \(x=1\bmod8\).
There are no axis points, so the resulting list has \(\tau(N)/2\)
entries. It contains \((1,Y)\). Thus N is prime exactly when the
list contains just that point. This criterion uses the integer count.
Taking the parity alone can also mark composites with square factors.

## Share the low coordinates

Every target satisfies \(x^2+y^2=1\bmod Q^2\).
First work modulo Q. For \(u\bmod Q\) form
\[
   (x_0,y_0)=\left(\frac{1-u^2}{1+u^2},\frac{2u}{1+u^2}\right).
\]
The denominator is a unit. This parametrizes precisely the solutions
with \(1+x_0\) a unit, via \(u=y_0/(1+x_0)\). Negating the points at
\(P\mid u\) supplies the remaining chart once each. Indeed the
omitted points reduce to \((-1,0)\bmod P\). There are \(Q+P\)
classes in total.

For each class take the least \(x_*\ge-QR\) in that class with
\(x_*=1\bmod8\), and the least positive \(y_*\) in its class with
\(y_*=0\bmod4\). All representatives in the box are
\[
 x=x_*+8Q a,\qquad y=y_*+4Q b,\qquad 0\le a,b<R/4 .
\]
Here \(4\mid R\). The two intervals contain respectively
\(QR/4\) allowed x and \(QR/4\) allowed y before imposing the
classes. The lift condition is a single linear congruence
\[
 8x_*a+4y_*b=-(x_*^2+y_*^2-1)/(2Q)\pmod Q .
\]
The division is exact. At least one coefficient is a unit.
Interchanging a and b if needed gives \(b=ma+c\bmod Q\).

## Skip the empty intervals

To find \(0\le i<n\) with \(y=(mi+c)\bmod q<h\), reduce m and c
modulo q and reverse the interval if necessary so \(m\le q/2\).
The zero-slope case is immediate. List the initial run with
\(mi+c<h\). For each wrap \(1\le j\le\lfloor(m(n-1)+c)/q\rfloor\)
the first remainder in the new run is \((c-jq)\bmod m\).
Recurse on j modulo m to find only the runs whose first remainder
is below h. In each returned run add m until leaving the box.
The modulus at least halves on descent. The reduced replay also
covers boxes with more than one copy of the second digit period.

For each lift compute \(D=(x^2+y^2-1)/Q^2\) and retain it only if
\(D=t_A^4\). The small implementation uses a dictionary.
At full size the address can instead be decoded without constructing
a table of all labels. Divide D exactly by \((8B/P)^4\) if possible.
On the resulting word w, use
\[
 r_i^4=1+2^{2222+2i}\pmod{2^{2223+2i}}.
\]
In increasing i, read bit \(2222+2i\) of \(w-1\). If set, record
the variable and multiply w by \(r_i^{-4}\) modulo \(2^{2275}\).
Higher factors cannot affect this bit. Verify the resulting subset
by an exact product. The replay recovered 69 actual addresses, and
rejected a change above the low word in every case.

Multiple lifts in one low class are exceptional at the full parameters.
Two such lifts give a nonzero difference \((a,b)\) with both
magnitudes below \(R/4\), satisfying \(2x_* a+y_* b=0\bmod Q\).
Since \(R<P\), at least one of \(2a,b\) is a unit and
\(4a^2+b^2\) is also a unit. The class must be a scalar multiple of
\((b,-2a)\), with scalar squared equal to \(1/(4a^2+b^2)\bmod Q\).
There are at most two choices. Taking all difference pairs bounds
the number of classes with multiple lifts by \(2(R/2+1)^2\).
This does not locate the occupied classes without scanning them.

## Independent controls

The replay checks 2,000 modular strips by brute force, and checks
both charts on four complete small rings. It compares the resulting
point lists for 48 labels on those rings with individual integer
square-root scans and checks primality with FLINT. The timing panels
below add 26 labels. All normalized point lists and prime flags agreed.
Times in milliseconds are medians of three alternating CPU runs.
The short FLINT timings average 500 calls per panel per run.

| P | Scales | Primes | Lifts in box | Individual ordinates | Shared ms | Individual ms | FLINT ms |
|---:|---|---:|---:|---:|---:|---:|---:|
| 67 | Twice the subset products of 2, 3, 5 | 0 | 822,108 | 5,835,700 | 291.375 | 336.125 | 0.001226 |
| 127 | Twice the subset products of 3, 5 | 2 | 51,549 | 4,193,540 | 58.648 | 251.375 | 0.000862 |
| 79 | Every positive even scale through 28 | 1 | 39,254 | 6,334,615 | 26.941 | 371.487 | 0.001934 |

The individual baseline collects every point to check the shared
output. An individual search for a single extra point can stop sooner.
These timings give no improvement over the direct T4 forecast.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_circle.py
~~~
