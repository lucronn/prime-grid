# Carry with unreduced narrow inverse words

The [generator](gfn_dither_lazy.py) accepts the two packed benchmark
values of D and the multipliers 1 and 3. Its `sources(d)` returns replacements
for the carry header and its plan. The caller may leave each narrow
inverse word in \([0,2q)\) and must supply each wide word in \([0,q)\).
This removes the two centering comparisons per field inside the lift
and permits omission of the last inverse reduction on nine fields.
The output field words are canonical. The ordinary centered recovery
helper remains available to other consumers.

## Bounds

Put \(R=2^{32}\), \(H=R/2\), \(M_j=Q/q_j\), and take w to be the
centered residue of \(R^6/((n/2)M_j)\) in field j. The inverse word
represents \(x=(n/2)c/R^5\) modulo q. For
\(m=\operatorname{signed}_{32}(xw(2-q)\bmod R)\), the integer

\[
t=(xw-mq)/R
\]

is the difference of two signed high products because \(q(2-q)=1\)
modulo R. Both products have identical low words. Thus \(tM_j=c\)
modulo q. For an exclusive upper input bound X and \(e=(X-1)w\),

\[
\left\lceil\frac{\min(0,e)-(H-1)q}{R}\right\rceil
\le t \le
\left\lfloor\frac{\max(0,e)+Hq}{R}\right\rfloor .
\]

All eleven X are below H. The intervals give
\(\sum_j \max|t_j|/q_j<6.832\). Write \(c=\sum_j t_jM_j-hQ\).
The diagonal parity still fixes h modulo two. Under \(|c|<.95Q\),
the nearest integer of that parity to \(\sum_j t_j/q_j\) has
\(|h|\le7\). Including the appended weight \(-h\), the total
absolute mass is at most \(W=7,925,059,522\).

The high slope of Q is at least \(7864\cdot2^{30}\). The generator
checks the uncorrected top dot below \(7\cdot45700\cdot2^{30}\).
The [slope and reciprocal argument](gfn_dither.md) gives an error
before flooring of at most

\[
\frac{W+2^{24}}{7864\cdot2^{30}}+
\frac{7\cdot45700\cdot2^{30}}{2^{57}}<.003325.
\]

The parity decision has margin .05. The two fractional projection
errors together are bounded by \(W/2^{54}<4.4\cdot10^{-7}<2^{-19}\).
The original concentration proof therefore applies under its
protected-input and independent-table assumptions. Alternate
representatives can change the rounded digits at a near tie.
The exact modular result is the comparison criterion.

Check both endpoints of every signed addition in the paired products.
This uses the sign of the weight and of the opposite row constant.
Symmetric magnitude bounds alone can be too loose for these additions.
The absolute product sums bound all dense partial sums and the shared
input products in signed 64 bits. The paired sum uses unsigned wrap.
The generator also checks the exceptional high slope, low projections,
table offset and predecessor before using the integer correction.

For a quotient numerator in \([l,u]\) the same Montgomery interval
formula uses l and u in place of \(\min(0,e)\) and \(\max(0,e)\).
If its absolute bound reaches H, subtract or add q when necessary
in signed 64 bits before narrowing. All such bounds are below \(3q/2\).
Exclude \(-H\) as well to permit negating the predecessor at the wrap.
The final numerator is smaller than \(qR/2\) in magnitude, so one
addition of q on a negative result gives a canonical word.

## Checks

| Packed D | Multiplier | Quotient rows requiring centering, zero-based |
| ---: | ---: | --- |
| 3,256,033,660 | 1 | 0 |
| 3,256,033,660 | 3 | 0 and 1 |
| 3,536,515,844 | 1 | None |
| 3,536,515,844 | 3 | None |

The three required corrections have explicit failure controls.
Choose legal input words near the signed endpoints of each dot,
set the preceding coefficient and draw to zero, and choose the
diagonal parity from the CRT reconstruction in the guard. Before
recentering, the three quotients are 2,160,874,934, 2,173,922,001
and −2,160,292,627 in table order. Truncating each to signed 32
bits gives the wrong residue.

The [GMP and UBSan replay](gfn_dither_device_test.cpp) on temporary
sources passed 16,384 guarded coefficients and 432 repeated steps
across the two D values. It compares paired and dense results and
checks the arithmetic against independent big integers. Cases include
both representatives on the narrow fields, a lift of −7, simultaneous
maximum legal inverse words, parity damage, incorrect scaling and
the sign at the wrap. The final low-priority M4 run including both
compilations used 3.18 user and .23 system seconds, 3.91 wall seconds
and 175,325,184 bytes peak RSS. Device timing and applicability to
other D values require separate tests.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_lazy.py
~~~
