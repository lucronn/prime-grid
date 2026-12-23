# One complete Dirichlet logarithm for a panel address

## Protocol · 2026-12-20

Keep the [eleven full panels](prime_norm_window_wheel_concurrent.md),
524,288 ranks per panel and the shared prime denominator
between \(2^{63}\) and \(2^{64}\). Use the same fixed
passing wheel through \(2^{25}\), zero further strikes,
uniform long intercept and every previous setup, slot,
proof, execution and digit charge. Stop at the first
nonzero weighted sum with integer tag \(i+1\) in one
modulus greater than 524,288. Credit only a sole prime
in the first panel containing a prime. Debit every
cube and every pair of distinct squared primes. Use
the price with \(h=l(l-1)e_{pp}\), compare ten and
eleven panels and require net .50 with eleven.

Test the [formal logarithm](prime_norm_window_sampler_log.md)
at the **whole label**, with \(A=\mathbf 1-\delta\)
on integers coprime to the wheel. Use just the first
ten Dirichlet powers in \(\log(1+A)\). Predict that
after exact division the answer at every nonsquare
which is squarefree or has one doubled prime is its
prime indicator modulo \(10!/2\). Compare the 20-bit
divisors of that modulus with its full 21-bit value.
Test the order of division and reduction, degree nine,
the first omitted mixed profile, a second square, a
cube and summing over divisors instead of reading the
specified coefficient. Check every tiny coefficient by
direct ordered factorizations or independent products
of Dirichlet series, with Stirling and finite-difference
checks on larger profiles. Require a counterexample
to the modulus \(10!\) on one repeated factor.

Try proving the largest modulus for **any** rational
polynomial of degree at most ten in this single series
with integral outputs and unit prime code on this
abstract profile class. Test the signed Stirling relation
and the constraint from adjoining a repeated prime.
Predict at least four nonscalar Dirichlet products.
Try to attain four by building degrees 2, 3, 5, 10
or 2, 4, 8, 10. Require exact coefficient identities,
all denominator costs and the correct scaled modulus
before credit. Compare with a direct degree sweep,
including any intermediate increase of the bit width.

Test tiny passing affine panels, the zero and last
rank, cancellation, multiple-prime contamination and
shared-state conditional probabilities. Require exact
reference agreement, including cases with unreduced
weights. Price acquiring the 11 actual scalars and
the explicit expansion before any calendar claim.
Use symbolic physical exponents and one low-priority
M4 thread, no production labels, fitting, GPU or cloud.

### Arithmetic check before replay

Use modulus 604,800 in the coefficient implementation,
so the scaled integer ring fits signed 31 bits. Also
check 907,200 and 1,814,400. Test the degree 2, 4, 8,
10 circuit with common denominator 2,520 and whether
its scale is necessary by looking at orders 5, 7, 8
and 9. Use complete coefficient tables through 1,024
with no wheel and through 21,761 with wheel 30. Test
all passing labels \(161+360y\) for \(0\le y\le60\).
Check direct profile formulas at up to 120 distinct
prime factors and the first invalid shapes. Try a
transposed summation over a panel's small divisors,
using the fact that a nontrivial divisor with no
wheel factors cannot recur between two ranks when
the progression is primitive. Include a step with a
common divisor as a negative control.

### Circuit correction after the first formal check

The first integer circuit matched the leading terms but
gave 1,677 instead of \(-420\) at degree six. It used
the coefficient of degree four in the degree-eight
block twice. Keep the failure. Solve every coefficient
of the long division in descending order, allowing a
constant term in the degree-two final multiplier and
a cubic term in the first quartic. Search for small
integer choices or keep an extra common scale for
the four-product comparison. Recheck the formal
polynomial before running any coefficient tables.

## Result

One weighted sum per panel, with the **same 20-bit
output width** as the [seven-form scalar](prime_norm_window_wheel_concurrent.md),
gives a conditional discovery and proof floor of
**.50947669** on eleven full panels. Ten give
.47811074. The answer uses a single arithmetic
function evaluated at the complete label. Products
of different representation counts at the same rank
are unnecessary.

The function takes four Dirichlet products from the
series of ones off the wheel. Among rational
polynomials in that one series giving an integral
prime indicator on the specified profile class,
degree ten and four nonscalar products are minimal
for this address length. The largest possible modulus
at degree ten is \(10!/2=1814400\). Use its divisor
604,800 for a 20-bit output and a 31-bit working
modulus. The four-product implementation was slower
than nine direct powers in both miniature comparisons.
Acquiring a full-size sum at the required price
remains open.

### Complete coefficient and address

Set \(r=166096404,\ X=2^{2r}, T=2^r,\ Y=2^{25}\),
\(D=2^{110730965},\ P=\prod_{5\le p\le Y}p\) over
primes. Keep the [unwrapped panel law](prime_norm_window_wheel_twobands.md)
with a common prime \(2^{63}<q<2^{64}\), uniform
\(v<V=2^{r+240}\), rounded offsets \(a_j\) and
odd slope \(w\). Use the concurrent study's fixed
passing \(c\), so \(X+D(3+18c)=0\bmod P\). The
labels on panel \(j\) are
\[
       N_i=X+1+D(3+18(c+P(v+a_j+iw))),\qquad
       0\le i<l=2^{19}.
\]
They have no prime divisor through \(Y\) and are
17 modulo 72, hence nonsquares. Let \(\delta\) be
the Dirichlet identity at 1, \(B\) the indicator of
integers prime to \(6P\), and \(A=B-\delta\). All
series products below denote Dirichlet convolution.
The [short logarithm](prime_norm_window_sampler_log.md)
used a clipped divisor sum. Here use the coefficient
at \(N_i\) itself:
\[
    L_d(A)=\sum_{s=1}^d(-1)^{s-1}A^s/s,\qquad
    W=\sum_{i=0}^{l-1}(i+1)L_{10}(A)(N_i)\pmod M .
\]
Take \(M=604800\). In the implementation first
form the integer polynomial \(2520L_{10}\) and
aggregate the tagged values modulo \(2520M\).
If the resulting least residue is divisible by
2,520, divide exactly to get \(W\). Otherwise abort.
Continue on zero. For \(1\le W\le l\) nominate
rank \(W-1\) and stop, subject to the deterministic
proof and independent replay. Abort on larger residues.
Multiple-prime panels may cancel or give another
valid address. Only a singleton in the first
prime-bearing panel earns credit.

On a squarefree label or one with exactly one
doubled prime, \(A^s(N)\) counts ordered tuples of
\(s\) factors greater than one with product \(N\).
Permuting the factors gives orbit size \(s!\) or
\(s!/2\). A repeated entry requires two copies of
the one doubled prime. For \(s=2\) a repeated entry
would make the label square. Thus every displayed
term is integral on these labels, and every term
with \(s\ge11\) is divisible by \(10!/2\) **after**
division by \(s\). The coefficientwise finite
Euler logarithm \(\log B\) has coefficient \(1/e\)
at \(p^e\) off the wheel and zero at every other
integer greater than one. In the permitted nonsquare
profiles the only prime powers are primes. Hence
\(L_{10}(A)(N)\) is the prime indicator modulo
\(10!/2\) and every divisor of that integer.

This conclusion applies to the aggregate before
reduction to the address width. Division by
2,520 in the ring modulo \(M\) is invalid.
Reading \(\sum_{d\mid N}L_{10}(A)(d)\) would count
the prime divisors and possible half contributions
from squares, losing the desired cancellation.

### Sharp modulus for any polynomial in this series

Let \(C=\sum_{j=0}^d c_j A^j\), with rational
coefficients and \(d\ge2\). Require integer values,
a unit code at primes and zero modulo \(M\) on every
composite squarefree shape and every shape with
one doubled prime and at least one singleton.
These are universal exponent profiles, independent
of the finite sampled labels.

Let \(F_m\) be the value on \(m\) distinct primes.
For \(m\ge1\),
\[
      F_m=\sum_{j=1}^d c_j j!\,{m\brace j}.
\]
The braces denote Stirling numbers of the second
kind, obtained by assigning the primes to nonempty
ordered boxes. With \(m-1\) singleton primes and
one doubled prime the value is \((F_{m+1}+F_m)/2\).
Indeed for \(t\) boxes allowing empty ones, the
number of assignments is
\(t^{m-1}\binom{t+1}{2}=(t^{m+1}+t^m)/2\).
Inclusion-exclusion retains this identity for
nonempty boxes.

For the signed first-kind coefficients \(s(k,j)\)
of the falling factorial, inversion at \(k=d+1\)
gives
\[
       \sum_{j=1}^{d+1}s(d+1,j)F_j=0 .
\]
All \(F_j\) with \(j\ge2\) vanish modulo \(M\),
so \(M\mid d!\) since \(s(d+1,1)=(-1)^d d!\).
Moreover \(F_{j+1}+F_j=0\bmod 2M\) for \(j\ge2\).
Thus these \(F_j\) are all equal modulo \(2M\),
since \(F_j\) is a multiple of \(M\). The sum of
the signed coefficients is zero by evaluation at
one, so \(2M\mid d!(F_1-F_2)\). For even \(M\)
the difference is a unit modulo \(2M\). For odd
\(M\), \(M\mid d!\) already implies \(M\mid d!/2\).
The sharp upper bound in either case is **\(M\mid d!/2\)**,
attained by \(L_d\) using the same orbit argument.
On squarefree inputs alone the sharp bound is \(d!\).
In particular \(L_{10}\) on nine singles and one
doubled prime gives \(-10!/2\), disproving a full
factorial modulus on this larger class.

At degree nine the maximum 181,440 falls below
the address length. At ten the divisors greater
than 524,288 are precisely 604,800, 907,200 and
1,814,400. The first two fit 20 bits. Four
nonscalar products are necessary since three
can reach degree at most eight.

Even the common denominator has a lower bound in
this polynomial model. At \(j=p^a=8,9,5,7\)
respectively for primes \(2,3,5,7\), inversion gives
\[
       j!c_j=(-1)^{j-1}(j-1)!F_1+M k_j,\qquad k_j\in\mathbb Z.
\]
For each of the three admissible moduli,
\(\nu_p(M)>\nu_p((j-1)!)\). Since \(F_1\) is a unit,
\(\nu_p(c_j)=-a\). A single integer scale must thus
be divisible by \(8\cdot9\cdot5\cdot7=2520\).
This concerns clearing formal coefficients at once.
Alternatively one could divide orbit counts separately
using their own precisions.

### Four products with integer coefficients

Put \(U=A^2,\ Z=U^2\). The remaining two products
appear in
\[
\begin{split}
 Q={}&(4Z-2383U+3666A)(-7Z+350U+11448A)\\
    &-10842037Z-41968362U+16820372248A,\\
 C={}&Q(9U-10A+5823\delta)+67729879077Z\\
    &+168203686282U-97945027597584A.
\end{split}
\]
In ascending positive degrees \(C\) has coefficients
\[
 (2520,-1260,840,-630,504,-420,360,-315,280,-252),
\]
so \(C=2520L_{10}\). The replay verifies this identity
in integers before any modular reduction.

To derive the circuit, try \(9U-10A+K\delta\)
as final factor. Long division from degree ten
through degree five determines \(q_8,\ldots,q_3\)
of \(Q\), with \(q_8=-28,q_7=0\). At \(K=5823\),
\((q_6,q_5,q_4,q_3)=(18081,20130,-11676087,-25997484)\).
For the product \((aZ+uU+vA)(bZ+sU+tA)\)
one needs \(ab=-28\), \(as+bu=q_6\),
\(at+bv=q_5,\ ut+vs=q_3\). In particular
\[
  (q_6-2bu)(q_5-2bv)=q_6q_5+56q_3.
\]
Checking divisor pairs of this small integer gives
the displayed coefficients. No such pair passed
at \(K=-738\) in the same form. Restore \(q_4\)
by the free quartic and use \(q_2=6,\ q_1=16820372248\)
to match degree three. The remaining terms are linear
in \(Z,U,A\). In modular code reduce the constants
first and reduce intermediate sums before fixed-width
accumulators overflow. The selected scaled ring has
modulus 1,524,096,000. The largest option would
require modulus 4,572,288,000 and wider storage.

### Repeated factors and panel price

At a fixed rank and fixed short draws, the long
intercept is uniform and the progression is a unit
at all primes above \(Y\). A divisibility event for
any such supported index \(m\) has probability at
most \(1/m+1/V\). Bad shapes require a cube \(p^3\)
or \((p q')^2\) for distinct primes. The sum of
the reciprocal contributions per rank is at most
\[
       \sum_{n>Y} n^{-3}+
          \frac12\left(\sum_{n>Y} n^{-2}\right)^2
         \le Y^{-2}.
\]
The witnesses \(p\) and \(pq'\) are each below
\(2T\) since \(N<1.57X\). The union debit over
the original \(2^{23}\) slots is bounded by
\[
        2^{23}(Y^{-2}+4T/V)=2^{-27}+2^{-215}.
\]
This charges all higher powers as well. Retain even
the original composite-mark loss in the comparison.

Use the [prime means and pair bound](prime_norm_window_wheel_ordered.md)
for the 64-bit denominator. Set \(x=lp_-\),
\(h=l(l-1)e_{pp}\) and \(s=ld_p\). Given the
common denominator, intercept and slope, let
\(M_p\) be the conditional panel mean prime count,
\(B_0\) its nonempty probability and \(S\) its
singleton probability. Then \(S\le B_0\le M_p\),
\(\mathbb E M_p\ge x\) and
\(\mathbb E(M_p-S)\le h\), using \(j\le j(j-1)\)
for \(j\ge2\). Thus the ordered prime-pair debit
covers any contamination of the first prime-bearing
panel. All earlier words are zero on the good event.

For the [conditional geometric continuation](prime_norm_window_wheel_concurrent.md),
\(\|M_p-x\|_2\le s,\ \|S-x\|_2\le
r_0=(s+\sqrt{s^2+4xh})/2\) by expanding
\((S-x)^2=(S-x)(M_p-x)+(x-S)(M_p-S)\).
Weight by \(S/\mathbb E S\) and use convexity
and monotonicity of \(L_g(t)=\sum_{j<g}(1-t)_+^j\)
with constant first term 1. Cauchy on the covariance
with \(M_p\) gives
\[
 \mathbb E[S L_g(B_0)]\ge
 (x-h)L_g\!\left(lp_++\frac{r_0s}{x-h}\right).
\]
Here \(x=.0702759106663960,\ h=.00494000314055284\)
to the precision shown and the argument is below
.070754106. This uses conditional independence
across panels, allowing dependence within each panel.
The rates and proof budget assume Dirichlet GRH
and the stated hardware and execution conditions.

| Panels | Positions | Gross lower | Net lower |
|---:|---:|---:|---:|
| 10 | 5,242,880 | .48011289 | .47811074 |
| 11 | 5,767,168 | .51147883 | .50947669 |

The net numbers include the original .002002 execution
loss, \(13404080092/10^{17}\) false-mark allowance,
\(2^{-59}+2^{-259}\) sampling, guard and digit loss,
and the new repeated-factor bound. Each position
still has over \(2^{166096620}\) possible prime lifts
under GRH. The 20,794,572-byte seed allowance and
all \(2^{23}\) original slot charges persist. One
deterministic proof and independent replay are needed
on the selected rank. The calendar includes 75
reserve days, 9,400 setup seconds, .0010003 seconds
per original slot, 4,981,829.14 projected T4 seconds
and one CPU second for proof and replay. This leaves
20,077,978.73 seconds to obtain all sums, including
preparation, failures and transfer, or 1,825,270.79
seconds per panel and 3.48143 per requested rank.

### Acquisition and scope

A dense construction of these four series products
traverses indices up to at least \(X\). A smaller
explicit approach first writes the panel as
\(N_i=N_0+Ji,\ J=18DPw\). If \(\gcd(N_0,J)>1\)
the common divisor is proper since \(J<N_0\), so the
whole panel can be skipped for discovery. Otherwise
all divisors of its labels are units at \(J\).
For a Dirichlet product \(F*G\), use the two trivial
divisors separately. For each nontrivial smaller
divisor \(a\le\sqrt{N_{l-1}}\), the only possible
rank is
\[
                    i=-N_0 J^{-1}\bmod a ,
\]
because \(a>Y>l\). Check \(i<l\) and \(a^2<N_i\).
Writing \(b=N_i/a\), the two ordered contributions
are \((i+1)(F(a)G(b)+F(b)G(a))\). The nonsquare
condition makes this exact. A composite factor cannot
be reused across two ranks of a primitive panel.
The same argument applies to a prime factor.

Even testing only prime trial indices between \(T/2\)
and \(T\) costs over \(2^{r-29}\) visits for such an
explicit traversal. The elementary prime count bounds
\(\pi(t)>t/\log t,\ \pi(t)<1.25506t/\log t\)
at these heights give more than \(.37T/\log T\)
primes. At most one can divide \(w<2^{r+129}\).
At one bit per visit the traffic exceeds the full
Julian-year allowance \(80787456000000000000\) by
more than \(2^{166096308}\). This charge even grants
all the nested coefficients for free. A simultaneous
summation of many indices could change this price.
The coefficient description reduces the number of
formal series products from nine to four, 55.56%
fewer. At the same assumed cost per panel, the
eleven-word schedule gives zero calendar saving
over the seven-form policy. No physical speedup
has been established.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_factorial.py
~~~

The [replay](prime_norm_window_wheel_factorial.py)
checked 240 admissible profiles and 54 signed Stirling
columns. Degree nine failed 75 profiles and the
full \(10!\) modulus failed 28. Two doubled primes
failed 58 controls and one cube failed 38. Explicit
tuple recursion visited 70,987 tuples. The complete
coefficient tables matched both the nine-product and
ordered references. At 1,024 indices the four-product
code took 2.504 ms of CPU versus 1.236 ms for nine.
At 21,761 indices the corresponding times were
33.317 and 13.700 ms. This single timing includes
the Python linear combinations, whose cost can exceed
that of sparse multiplications.

All 61 miniature labels were admissible. Summing over
divisors changed 36 answers. The 837 small panels
included 442 with multiple primes and 24 with a
nontrivial common divisor. The remaining 813 passed
the transposed divisor identity. Of 1,995 conditional
mixtures, 798 exposed a failure from substituting
marginal probabilities. Two full-script attempts and
two short circuit searches together used 1.23 CPU
and 1.54 summed wall seconds, peak RSS 73,351,168 bytes.
The first attempt stopped on the formal coefficient
failure above. No production draws, training, GPU
or cloud. The physical end-to-end cost remains open.
The next test is an aggregate over the arithmetic
progression of complete coefficients without expanding
the smaller trial indices or the intermediate products.
