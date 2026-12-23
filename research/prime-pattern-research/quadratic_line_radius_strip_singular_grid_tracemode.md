# Carrying the full trace distribution to another height

## Protocol · 2026-12-19

The [all-trace field count](quadratic_line_radius_strip_singular_grid_alltheta.md)
has exact first nonconstant binomial moment \(n\).
Use the compatible multiplicative coordinate on signed
traces \(x=1\bmod4\). Write \([5]=Y=1+z\), so for a
power of two \(R\) the units one modulo four through
modulus \(4R\) give the ring modulo \(z^R\).
If \(4R\mid2^n\) the ordinary 2-adic unit root of
\(T^2-xT+2^n\) agrees with \(x\) at this precision.
Define \(F_n=1+\sum_x [x]\tau(2^{n+2}-x^2)/2\), taking
all \(x=1\bmod4,\ |x|<2^{n/2+1}\). The one accounts for
the formal zero parameter. Work modulo two throughout.

Test a single common scalar to unusually high precision.
For odd \(n\) predict order at least \(3n+4\) for
\(F_nF_{n+4}+F_{n+2}^2\), compared to the trivial
\(2n+5\) from the leading bit. Measure the first
failure of a single exact scalar. Test the original
additive coordinate as an adverse control. Generate
the words first at odd 9 through 19, then fresh 21
through 29. Use only complete divisor marks and
exhaustive small tables. Check at least one primary
word by independent direct field multiplicities.

### Stronger prediction after the first four determinants

At \(n=9,11,13,15\) the multiplicative orders were
\(31,37,43,49\), exactly \(3n+4\). The additive ones
were \(31,36,40,44\). A second researcher derived a
transfer with integral slopes. On the remaining heights
require exact multiplicative order \(3n+4\). Test the
following stronger law at every available size \(j\)
including submatrices crossing the split:
\[
 v_z\det(F_{n+2i+2h})_{0\le i,h<j}
    = n\binom{j+1}2+4\binom{j+1}3.
\]
Predict individual Smith orders \(j(n+2j-2)\) even
where their sum exceeds the truncation. Test all sizes
to five at common width 128, and use at least three
sizes on the fresh heights at width 512. Independently
check the universal leading principal minors over
\(\mathbb F_2\) at sizes through 64. Include the first
forbidden bit in the rank test. Compare the resulting
information cost with the near-diagonal lag required
for the full trace queries.

If a higher valuation survives, attempt an explanation
and quantify the transfer range for fixed-size cells.
Assess what would still be needed to extract a single
[all-trace answer](quadratic_line_radius_strip_singular_grid_allproof.md)
at 166,096,398 bits of precision. No assumption of a
speedup from the low coefficients alone.

## A transfer with exactly one root of each positive order

For arbitrary heights use \(F_n=\sum_{\alpha}[\alpha]\)
with one odd Frobenius root per parameter, including
the formal value one at zero. When \(4R\mid2^n\)
this is precisely the trace row in the protocol for
odd \(n\) modulo \(z^R\). Two derivations give a
[trace matrix](quadratic_line_radius_strip_singular_grid_tracewitt.md) and its
[explicit coefficients](quadratic_line_radius_strip_singular_grid_tracelift.md).
In its row-scaled form the entry in row \(i\), column
\(j\) for positive indices is
\[
 M_{ij}=z^{j-i} b_{2i-j}=z^i(e_{2i-j}+O(z)),\qquad
 F_n=\operatorname{tr}(M^n).
\]
Here \(e_j\) are the binary coefficients of the
Artin–Hasse series \(E(T)\), zero at negative indices.

### Leading determinants

Every leading principal minor of \((e_{2i-j})\) is one.
Indeed put \(S(T)=\sum_{r\ge0}T^{2^r}\), so
\(S^2+S=T,\ TE'=SE\) modulo two. A null column
combination at size \(h\) would give a nonzero
polynomial \(P\) of degree at most \(h\) with zero
constant term, such that \(EP\) has no even
coefficients through degree \(2h\). Thus
\[
          P+TP'=SP\bmod T^{2h+1}.
\]
Set \(A=P+TP'\). Squaring this congruence and adding
its product with \(P\) gives
\(A^2+AP+TP^2=0\bmod T^{2h+2}\). The left side has
degree at most \(2h+1\), hence is identically zero.
This would give a rational solution \(A/P\) of
\(U^2+U=T\), impossible because poles on the left
have even order and the pole of \(T\) at infinity
has order one. Two independent arguments used
staircase Schur functions and binary Catalan
determinants to reach the same conclusion.

In \(\det(I-tM)=1+\sum_{j\ge1}d_jt^j\), every
principal minor on a set of indices has order at least
their sum. The first \(j\) indices uniquely minimize
this and attain the bound, so
\(v_z(d_j)=j(j+1)/2\). All coefficients stabilize
at each finite precision by row divisibility.

Consequently over \(\mathbb F_2[[z]]\) there are
\(\lambda_i\) of **exact order \(i\)** for all \(i\ge1\)
with
\[
                F_n=\sum_{i\ge1}\lambda_i^n .               \tag{1}
\]
For an elementary justification take the first \(L\)
rows and columns. In the characteristic polynomial
substitute \(X=z^i u\) and divide by the least power
of \(z\) present. The terms from \(d_{i-1},d_i\)
alone survive, giving \(u^{L-i}(1+u)\) modulo \(z\).
The simple root one lifts uniquely, yielding all
\(L\) distinct roots. For each fixed \(i\) the equation
at a unit, after dividing by \(u^{L-i}\), stabilizes
to every finite precision as \(L\) grows. Higher terms
increase quadratically in order, so the lifted roots
converge. Traces of powers and the sums of root powers
therefore converge to the same series. In particular
a single scalar gives \(F_n=\lambda_1^n\bmod z^{2n}\),
failing exactly at degree \(2n\).

## How many previous heights suffice?

For \(A=(F_{n+2r+2s})_{r,s\ge0}\) every leading
minor has the exact order
\[
 v_z\det A_{0:j,0:j}
       = n\binom{j+1}2+4\binom{j+1}3.                       \tag{2}
\]
Here the interval ends at \(j-1\). Expand using (1)
and Cauchy–Binet. For an ordered selection
\(i_1<\cdots<i_j\) the term is
\(\prod_a\lambda_{i_a}^n\) times the square of the
Vandermonde in \(\lambda_{i_a}^2\), of total order
\(\sum_a (n+4(j-a))i_a\). The unique minimum occurs
at \(i_a=a\). Arbitrary row and column sets give
generalized Vandermondes divisible by the ordinary
ones, so no other minor has lower order. All sums
are finite at any fixed precision.

It follows that the successive Smith orders are
\[
                    d'_j=j(n+2j-2).                         \tag{3}
\]
In particular the conjectured two-by-two order is
**exactly \(3n+4\)**. The excess over the obvious
product order is \(n\), not an arbitrary number
of additional bits.

### Sharp linear recurrence length at a fixed precision

At width \(R\) let \(l\) be the number of positive
\(j\) with \(d'_j<R\). The sequence of entire words
\(F_n,F_{n+2},F_{n+4},\ldots\) modulo \(z^R\)
satisfies a monic constant-coefficient linear recurrence
of least length **\(l\)** over the truncated series ring.

For sufficiency, if \(l=0\) all words vanish. Otherwise
solve the first \(l\) equations expressing column \(l\)
as a combination of columns \(0,\ldots,l-1\), over
the fraction field before truncation. By (2), Cramer's
rule gives integral coefficients. In each later row
the residual is an \((l+1)\)-minor divided by the
initial \(l\)-minor, hence has order at least
\(d'_{l+1}\ge R\). This gives the claimed recurrence.
For necessity, a shorter one would generate every
column of the leading \(l\)-square from fewer columns.
All \(l\) Smith factors survive modulo \(z^R\), so
the image needs \(l\) generators. Equivalently reduce
the image modulo its own multiple by \(z\). This
argument works when the determinant itself is zero
after truncation. It concerns full words and a common
recurrence across the progression.

For example at \(n=332192845\) the corrected word
vanishes through width \(2^{28}\) and requires just
one generator at width \(2^{29}\). At width \(2^{30}\)
it requires three. At the [lag-21 root](quadratic_line_radius_strip_singular_grid_allproof.md),
\(R=2^{166096398}\), formula (3) gives
\[
                     2^{83048198}<l<2^{83048199}.
\]
The full height progression is therefore too expensive
to generate by this recurrence. The rank of a sequence
of entire rows is not a complexity bound on extracting
one fixed address of one row. The uncorrected word
differs by the known constant one. It can be restored
after any use of (1).

## Finite checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_tracemode.py) counted all
46,318 signed positions at odd heights 9 through 29
and found 9,801 ordinary marks. The field trace method
independently reproduced heights 9 and 11. The 64
universal leading minors from rational expansion all
passed. The first scalar tests and fresh extension gave

| Starting \(n\) | Multiplicative determinant order | Additive order |
| ---: | ---: | ---: |
| 9 | 31 | 31 |
| 11 | 37 | 36 |
| 13 | 43 | 40 |
| 15 | 49 | 44 |
| 17 | 55 | 48 |
| 19 | 61 | 52 |
| 21 | 67 | 56 |
| 23 | 73 | 60 |
| 25 | 79 | 64 |

At width 128 on the full range there were 91 pivot
checks and 36 truncation tests, including 11 matrices
whose determinants vanished on truncation despite
full generator count. At width 512 on fresh 21–29
there were 14 pivot and nine truncation checks.
All verified the exact loss of the final factor at its
predicted order. No assumption about prime density
entered these calculations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_tracemode.py
~~~

The pilot and extended study used .16 and .18 M4 CPU
seconds, .20 and .23 wall seconds and peak RSS 27,820,032
bytes. No production powers, accelerator, cloud or fitting.
The 28-answer schedule still requires individual acquisition
and decoding at 8.24–8.52 projected T4-days on average.
