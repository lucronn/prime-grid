# A short center for the sixth-power primitive sum

## Protocol · 2026-12-19

At \(A=p^6(p+3v^2)\), seek an odd primitive sum on
\(3\nmid u\) with all small divisors through \(Y=2^{24}\)
excluded. The [fifth-power construction](quadratic_line_radius_strip_odd_sieve.md)
uses a single CRT representative for \(v\). Here \(p\)
has only a seventh of the target bit length and that
representative can exceed \(\sqrt p\). Count solutions
for \(v\) in a shorter interval, including the conditions
for actual labels on the required step. Give existence
and the cost of finding a solution separate tests.

* Use \(p=1\bmod9P_{23}\), \(p=5\bmod16\), where \(P_j\)
  is the product of primes \(5\le q\le2^j\). Fix one
  residue of \(v\) at every \(q\le251\) and \(q>2^{23}\)
  in the wheel. Use all allowed classes in between.
  Require at least \(2^{10000000}\) different centers
  for each \(p\), and bound uniform rejection sampling
  on the remaining arithmetic progression in both directions.
  Verify the complete local sums and distinct-root exceptions.
* Check every \(p\bmod q\) at primes \(17\le q\le101\)
  and at \(257,263,269,271\) for the two large-prime
  tests. For every prime from 257 to 401 compute all
  nonzero finite Fourier coefficients of the middle test
  and check the autocorrelations by exact integers. Use
  small CRT products of two and three primes and check
  every nonzero character and all prefixes under changes
  of origin and unit stride. Use rational bounds for the
  target exponents, sieve depth, auxiliary search and
  rejection probability. One local thread, toy integers
  only and no production powers.

## The count

Let \(X=3^{209590328},\ T=X^{1/7}\). Choose
\[
 .97T<p<.98T,\qquad p=1\bmod9P_{23},\quad p=5\bmod16
\]
prime. Then \(p=13\bmod24\) and \(\log_2p>47456114\).
Choose \(v=1\bmod24\) with \(0<v<\sqrt p/32\).
Put
\[
 A=p^6(p+3v^2),\qquad N=A-3u^2,\quad
 u>0\text{ odd},\quad (u,3p)=1,\quad N>0 .
\]
Then \(3X/4<A<X\), using \(.97^7>.75\) and
\(1.01\cdot.98^7<1\). Also \(A=4\bmod9\) and
\(A=8\bmod16\). Every label in this sum is \(1\bmod9\).
By the [level-27 Hecke calculation](quadratic_line_radius_strip_primitive_hecke.md)
the sum of the marks is odd for **each** such choice of \(p,v\).

For every such prime \(p\), over \(2^{10830000}\) choices
of \(v\) in this short interval simultaneously achieve
the following conditions at each wheel prime \(q\mid P_{24}\).
Here \(C=2\bmod49\) and \(C=1\) at the other odd prime
powers of the [TF24 step](quadratic_line_radius_strip_square_budget.md).
Write \(\chi\) for the local quadratic character, zero at zero.
Require
\[
             \chi(3A)=-1,\qquad \chi(3(A-C))=1 .
\]
Thus all labels pass the full small-prime sieve. The second
condition gives two unit roots for \(u\) at each \(q\), both
lifting to \(q^2\). At three the required equation
\(u^2=(A-C)/3\) has two roots at every positive power, both
units. As in the [fourth-power case](quadratic_line_radius_strip_odd_sieve.md),
over \(2^{7086800}\) labels meet the full target step and
size cut. The extra condition \(3\nmid u\) discards none of
those labels. The bit here includes many other positions.

### Local choices

Freeze one \(v\bmod q\) at every \(q\le251\) and every
\(2^{23}<q\le2^{24}\) in the wheel. For \(q\le251\)
use \(v=0\bmod7\) and the nonzero choices of the
[fourth-power sieve](quadratic_line_radius_strip_odd_sieve.md)
at the other primes. At the largest primes put
\[
          F(t)=9t^2+3p,\qquad G(t)=F(t)-3C p^{-6}
                  \quad \text{in }\mathbb F_q[t].
\]
We need \(\chi(F(v))=-1,\ \chi(G(v))=1\).
The character sum for \(F\) is \(-1\), by counting points
on a difference of squares. For \(G\) it is \(-1\) or
\(q-1\), the latter if \(G=9t^2\). The product \(FG\)
has a simple root over the algebraic closure because
\(F\) has two simple roots disjoint from the roots of
\(G\). The standard Weil multiplicative-character bound
gives \(|\sum_t\chi(F(t)G(t))|\le3\sqrt q\), including
the repeated root case. Equivalently for \(G=9t^2\)
delete the zero input from the \(F\) sum directly.
Expanding \((1-\chi(F))(1+\chi(G))/4\) and removing the
at most four roots gives at least \((q-3\sqrt q)/4-2\)
choices. This exceeds \(3q/16\) for \(q>251\).

Let \(Q\) be the product of the remaining primes
\(251<q\le2^{23}\). Here \(p=C=1\bmod q\), so only
\[
         t\ne0,\qquad \chi(9t^2+3)=-1
\]
are required. Let \(H_q\) be this indicator, \(h_q\)
its number of ones, \(w=\omega(Q)\) and
\(\rho=\prod_{q\mid Q}h_q/q\). Then
\(q-3\le2h_q\le q+1\) by the same quadratic sum.
Using \((1-1/q)^4<1-3/q,\ 1+1/q<(1-1/q)^{-1}\)
and the [wheel product](quadratic_line_radius_strip_square_budget.md)
below 30 gives
\[
                  2^{-w-20}<\rho<2^{-w+5}.
\]

### Nonzero Fourier coefficients and intervals

For \(\psi(t)=\chi(9t^2+3)\) its unnormalized additive
Fourier transform has squared magnitude at most
\(q+3(q-1)\sqrt q\). Indeed, expand the square by the
difference \(h\) of the two inputs. The zero difference
costs at most \(q\). At any nonzero difference the product
of the two shifted quadratics has a simple root, since a
set of two roots cannot be invariant under nonzero
translation in odd characteristic. Apply the degree-four
Weil bound again. At a nonzero frequency \(H_q\) is
\(-\psi/2\) in the transform up to root and origin
corrections of total size at most two. Thus
\[
      |\widehat H_q(b)|\le
      (\sqrt{q+3(q-1)\sqrt q}+4)/2 < q^{3/4},
      \qquad b\ne0,\quad q>251.
\]
The relative coefficient is less than \(3q^{-1/4}\).

Write \(v=v_0+kD\), where \(D=24P_{24}/Q\) and the CRT
representative satisfies \(0<v_0<D\). Let \(L\) count the
consecutive \(k\)'s in the short interval. Since \(D\) is
a unit modulo \(Q\), each Fourier coefficient only changes
phase and frequency order. For a frequency of reduced
denominator \(b\mid Q,\ b>1\), the magnitude relative to
the constant coefficient is at most
\(\prod_{q\mid b}3q^{-1/4}\). This follows by the CRT
factorization into the prime components with nonzero
frequency precisely at \(q\mid b\).
The interval kernel at \(a/b\) is bounded by
\(1/(2\|a/b\|)\), where the norm denotes distance to
an integer. Summing over nonzero residues costs at most
\(b(1+\log b)\). Thus the number \(Z\) of admissible
parameters satisfies
\[
 \left|Z/\rho-L\right|
 \le(1+\log Q)\prod_{q\mid Q}(1+3q^{3/4})
 \le(1+\log Q)4^w Q^{3/4}.
\]
A prime-researcher independently audited the original
fourth-degree version and suggested this simplification
using only a quadratic at the varying primes.

### Finite constants and cost

The [quotient counts](cf_sieve.py) give \(w=564109\),
\(\log_2P_{23}<12349271\) and
\(\log_2(P_{24}/P_{23})<12328992\). The product through
251 uses 333 bits after excluding two and three. Therefore
\[
 \begin{aligned}
 \log_2D&<12329330,&\quad \log_2 L&>11398721,\\
 \log_2\big((1+\log Q)4^w Q^{3/4}\big)&<10390196.25 .
 \end{aligned}
\]
Here \(\log_2(\sqrt p/32)>23728052\), with a further
bit allowed for rounding the progression. The discrepancy
is less than \(2^{-1000000}\) of \(L\). Consequently
\(Z>2^{11398721-564109-21}>2^{10830000}\).
Two different \(v\)'s give different centers.

Uniform rejection sampling of \(k\) after fixing the
other residues needs between \(2^{564103}\) and
\(2^{564130}\) trials in expectation, even granting
free setup. The existence argument counts acceptable
choices collectively. It gives no fast deterministic
way to find one.

Under Dirichlet GRH, the [explicit bound](quadratic_line_radius_strip_grh.md)
at the two auxiliary endpoints gives relative error
at most \(200(144P_{23})\log^2T/\sqrt T<2^{-11000000}\).
Uniform draws from the indicated class meet a prime with
probability between the following endpoints. Put
\(e=1/(2\log^2(2^{23}))\), applying the same
[Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md)
to the shorter wheel.
\[
 \frac{7\cdot1.781\cdot23(1-e)(1-2^{-120})}{332192811},
 \qquad
 \frac{7\cdot1.782\cdot23(1+e)(1+10^{-7})}{332192810}.
\]
The upper endpoint allows the ratio of logarithms
\(\log T/\log(.97T)\), both errors and rounding.
This gives 800,993–804,602 independent trials for
half odds at the auxiliary prime alone. It has about
14.3 million digits. Under the same dense Euler model,
47,456,000 streamed rounds at that many bits and
320 GB/s take at least 1,759 seconds per trial,
over 44.65 T4-years before proof or center selection.
This cost is conditional on the specified implementation.
The full plan has no priced way to localize a useful
label in the odd set, or to apply the narrow-step
verification costs to outputs off that step.

## Checks

The [replay](quadratic_line_radius_strip_short_center.py)
verified 2,156 high-prime local tests including 42 singular
second polynomials. It checked 8,182 exact autocorrelations,
8,182 nonzero Fourier coefficients, 37,260 CRT frequencies
and 37,272 prefixes. The Fourier checks use floating point
with tolerance \(10^{-8}\), while the bounds above use
integer and rational arithmetic. The minimum toy local
fraction \(2/19\) occurred below the analytic cutoff.
The M4 replay took 1.12 CPU seconds, 1.73 wall seconds,
peak 46,252,032 bytes RSS. Preliminary quotient counts
used .06 CPU and .07 wall seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_short_center.py
~~~

The useful next step is an explicit construction of \(v\)
or an identity on a much smaller child class. The term
count, auxiliary search, primitive correction, interval
selection, proof and independent replay all enter a
discovery estimate.

