# One rationally weighted coefficient on a fully screened progression

## Protocol · 2026-12-19

Choose an arithmetic progression whose step slightly
exceeds the first label. Test a single coefficient of
\(E(q)^7/(1+\alpha q^M)\) over 48 binary coordinates.
Use distinct norm-one tags of order \(2^{24}+1\)
and the [pair decoder](quadratic_line_radius_code.md).
Recover an arbitrary singleton or pair and prove one
of them. Count every other state as a failure.

* Take \(X=2^{332192807},D=2^{110730945}\) and
  \(m=3D P_{25}\). Draw the start uniformly in the
  first \(2^{171000000}\) permitted positions above
  \(X\) and the stride uniformly in the first
  \(2^{166097000}\) multiples of \(m\) above \(2X\).
  Sample independently. Require all labels to pass
  the same wheel and the centered Riesel criterion
  to apply throughout. Under Dirichlet GRH use
  position-dependent prime rates for one common
  wheel product. Bound pairs by conditioning on
  the earlier index and enlarging its domain.
* Estimate the wheel product with a floor-quotient
  census for \(2^{29}\) through the \(2^{25}\)
  cutoff, with exact small primes. Set the length
  to the nearest integer reciprocal of the midpoint
  of the resulting rate bounds. Charge the probability
  of any false mark, using the prime-times-square
  classification. Require a strict half chance after
  the debit. Compare doubling the interval width of
  possible means, missing the optimum by 4,096 slots,
  omitting the diagonal gain, and independently
  rounding the two moment endpoints. Price the
  entire coefficient, proof and independent replay.
* Check the field, both ends of the actual address
  interval and all singleton/pair words through 16
  tags. In the smaller field of 8 bits use all 17
  tags and seek an ambiguity above two marks. On
  actual toy rows use \(D=2^a,\ a=7,8\), then fresh
  \(a=9,10\), wheel through five, \(X=8m\), eight
  starts, four strides and five terms. Check every
  direct norm count, prime and composite verdict,
  rational coefficient by recurrence, tag decoder,
  and the enlarged pair domain. Include a stride
  shorter than the start as a negative control.
  Use only small labels and one low-priority thread.
  No performance credit without pricing the input.

## The one-word target

Under Dirichlet GRH the probability of a recoverable
prime is at least **.500000062106778** provided one
specified weighted coefficient and the deterministic
proof and replay are computed correctly. The margin
is small. A second calculation with a different
wheel sieve and a larger error allowance still gives
**.5000000483933**. The coefficient price is open.
There is no measured discovery speedup.

Set
\[
 \begin{gathered}
 L=332192807,\quad U=332192831,\quad X=2^L,\quad
 a=110730945,\quad D=2^a,\quad Y=2^{25},\\
 P=\prod_{5\le p\le Y,\ p\ {\rm prime}}p,\quad m=3DP,\quad
 J=2^{171000000},\quad B=2^{166097000},\quad n=7460379 .
 \end{gathered}
\]
Let \(C\) be the first integer above \(X\) congruent
to \(-1\bmod D\) and \(1\bmod3P\), and \(T\) the first
multiple of \(m\) above \(2X\). Use independent uniform
\(0\le u<J,\ 0\le b<B\). Define
\[
              N_0=C+mu,\quad S=T+mb,\quad N_i=N_0+iS
                 \qquad(0\le i<n).
\]
The [wheel size](quadratic_line_radius_strip_ternary_line.md)
gives \(m<2^{159305108}\). Thus \(X<N_0<S\),
\(24\mid S\), \(N_i=7\bmod24\), every prime through
\(Y\) is excluded and there are \(J\) distinct possible
first labels. The 42,137,125 random bytes have no
rejection. The size bounds are
\[
 (1+2i)X<N_i<(1+2i)X(1+2^{-300})<2^U<D^3/4 .
\]
All labels have at least 100,000,000 decimal digits.
Every one admits the [centered Riesel proof](quadratic_line_radius_strip_singular_riesel_window.md).

Write \(E(q)=\prod_{h\ge1}(1+q^h)\) in characteristic
two, \(d=(N_0-7)/24,\ M=S/24,\ A=d+(n-1)M\).
For an element \(\alpha\) of order \(2^{24}+1\) in
the field of 48 binary coordinates, request
\[
 \boxed{\displaystyle W=[q^A]\frac{E(q)^7}{1+\alpha q^M}
       =\sum_{i=0}^{n-1}\alpha^{n-1-i}\,
                      \left(\frac{\tau(N_i)}2\bmod2\right).}
\]
The [Euler marker](quadratic_line_radius_strip_singular_riesel_window.md)
applies at every address. Since \(0\le d<M\), the
infinite geometric series contributes exactly \(n\)
terms. There is no wrap, subtraction of a shorter
prefix or second evaluation on a winning row.

### Reading the answer

Use the [norm-one argument](quadratic_line_radius_code.md)
with \(Q=2^{24}\) and conjugation \(\bar x=x^Q\).
The [replay](quadratic_line_radius_strip_singular_one_word.py)
uses modulus \(x^{48}+x^5+x^3+x^2+1\), verified by
the two proper-degree gcd checks at 16 and 24 and
the full Frobenius test. The element in hexadecimal
is **fed891dbe6c9** in ascending polynomial bit order.
Its order divides \(Q+1=97\cdot257\cdot673\), and
none of the three prime-factor reductions gives one.
The \(n\) tags are distinct and have norm one.

An empty set gives zero. A singleton is recognized by
\(W\bar W=1\), since for distinct norm-one tags
\(x,y\) the norm of \(x+y\) is \(x/y+y/x\).
Equality to one would give an element of order three,
impossible in this group. For a pair,
\(xy=W/\bar W\), so the roots are \(Wt,W(1+t)\)
where \(t^2+t=1/(W\bar W)\). Binary elimination
recovers a root. Walk the allowed powers to locate
the tags and check their count and sum. For a valid
nonempty result take the smaller index for the full
trace and gap test, then independent replay. Failure
to decode or verify ends the run. Charge every case
with three or more prime marks as a loss.

## A near-product pair bound at the actual addresses

Put \(V=\varphi(m)/m\),
\(x_i=1/(V\log((1+2i)X))\), \(\epsilon=2^{-120}\).
For each \(i\), and for distinct positions \(i<j\),
\[
 \left|\Pr(N_i\text{ prime})-x_i\right|<\epsilon,\qquad
 \Pr(N_i,N_j\text{ prime})\le x_i x_j+\epsilon .
\]
The argument adapts the [unwrapped stride calculation](quadratic_line_radius_strip_stride.md)
to separate short intervals. Conditional on \(b\)
the first label in a pair is in a fixed reduced
progression with \(J\) terms. At both endpoints apply
the [explicit cyclotomic bound](quadratic_line_radius_strip_grh.md)
assuming Dirichlet GRH. The modulus is below \(2^L\)
and the combined count error is below
\(2^{\lceil U/2\rceil+30}\). Use the first term minus
\(m\) and the final term as endpoints. Their distance
from \((1+2i)X\) is at most \(2^{-300}X\). The log
integral main term divided by the number of terms
therefore differs from \(x_i\) by less than \(2^{-290}\).

For the pair set \(h=u+ib\). Enlarge the injective
image to \(0\le h<J+iB,\ 0\le b<B\).
The first label is now \(C+iT+mh\). At fixed \(h\)
the later one is
\[
                 C+jT+mh+m(j-i)b .
\]
Its modulus has exactly the prime divisors of \(m\),
since \(j-i<n<Y\). Its class is reduced and its totient
ratio still equals \(V\). Even the enlarged endpoints,
including the predecessor used to count the class,
are within \(2^{-300}X\) of the respective reference
values. Apply the same estimate over \(B\) terms for
each \(h\) with prime first label and over \(J+iB\)
terms for the first label. The combined endpoint
error per term is at most \(2^{-554}\) on the shorter
progression, and \(iB/J<2^{-300}\). The stated bounds
include all these errors. This argument uses no
independence assumption between prime indicators.
Two other researchers separately checked the change
of variables, denominator and norm-one recovery.

## Resolving the small margin

Let \(K\) be the true prime count, \(\mu=\sum_i x_i\),
and suppose \(l\le x_i\le h\) for all \(i\). Then
\[
 \begin{aligned}
  [1\le K\le2]&\ge K-\binom K2,\\
  \Pr(1\le K\le2)&\ge
       \frac12+\frac12\sum_i x_i^2-\frac12(1-\mu)^2-n^2\epsilon\\
  &\ge\frac12+\frac{nl^2}2
      -\frac{\max\{|1-nl|,|1-nh|\}^2}2-n^2\epsilon .
 \end{aligned}
\]
It matters that the same \(x_i\) enters the two
moments. The diagonal term is the entire surplus.

By the [square-cofactor argument](quadratic_line_radius_strip_singular_riesel_window.md),
a composite mark must have \(N_i=pf^2\) with \(f>Y\).
For \(f\le2^{60}\), condition on \(b\) and count
primes after dividing the progression endpoints by
\(f^2\), in the reduced class obtained by multiplying
by \(f^{-2}\bmod m\). Primes dividing \(m\) cannot
divide \(f\). The endpoint errors summed over these
\(f\) cost less than \(\epsilon\). For larger \(f\)
sum \(1/f^2+1/J\) through \(2^{\lceil U/2\rceil}\).
The per-slot debit is at most
\[
 e=\frac{h L}{L-120}\left(\frac4{25Y}+\frac1{Y^2-1}\right)
                      +2^{-60}+2\epsilon .
\]
Subtract \(ne\) for even one false mark anywhere.
This covers the decoder's choices in the presence
of false marks.

### Two independently implemented wheel bounds

The first [quotient sieve](cf_sieve.py) counts primes
and sums their values at the floor quotients of
\(2^{29}\), using only bins through \(Y\).
Multiply the factors through 23,169 directly with
outward rounding. For every remaining bin \((a,b]\)
with count \(c\) and prime sum \(s\), use Cauchy and
a secant for the convex reciprocal function to get
\[
  \frac{c^2}s\le\sum_{a<p\le b}-\log(1-1/p)
       \le\frac{(a+b-1)c-s}{(a-1)(b-1)} .
\]
Skip empty bins. Bound the negative exponential by
alternating Taylor polynomials of degrees 19 and 18.
The result is
\(.03239948080246<V<.03240054817058\).
Use \(l=1/(V_{\rm hi} U\log2),\ h=1/(V_{\rm lo} L\log2)\)
with unrounded rationals and outward log bounds.
Rounding \(2/(l+h)\) to the nearest integer gives
7,460,379. The mean lies in
\((.999983458842,1.000016474534)\).
The diagonal gain is above \(6.70185\cdot10^{-8}\),
the squared mean penalty below \(1.36805\cdot10^{-10}\)
and the total debit including endpoint slack below
\(4.77493\cdot10^{-9}\).

| Sensitivity | Floor rounded down |
| --- | ---: |
| 7,460,379 positions | .500000062106778 |
| Double the mean interval width about its midpoint | .500000061697464 |
| Subtract 4,096 positions | .499999902277046 |
| Add 4,096 positions | .499999902372821 |
| Drop the diagonal | .499999995088271 |
| Use opposite rate bounds before combining the moments | .499967046420820 |

The [independent calculation](quadratic_line_radius_strip_singular_one_word_check.py)
starts with the harmonic sum on quotient keys of \(Y\)
and removes composites in order of least prime divisor.
On each interval of consecutive keys it bounds the
remaining log terms beyond \(1/p\) by \(1/(2pv)\)
and \(1/(2pu)\) for \(u<p\le v\).
The resulting interval is
\(.03240017066179<V<.03240017180909\).
Instead of GRH on small square cofactors it uses the
[interval Brun–Titchmarsh bound](quadratic_line_radius_strip_riesel.md)
with \(1/V<31\), giving total debit below
\(1.862\cdot10^{-8}\). At the original width it still
gives .5000000483933. Its own midpoint width
7,460,415 gives .5000000484057. Both calculations
use GRH for the prime moments and the same hypothetical
exact readout.

## Acquisition and expense

The [centered proof](quadratic_line_radius_strip_singular_riesel_window.md)
takes at most 553,654,713 squares on each path. Keep
75 days for construction of the wheel, CRT, sampling,
tag lookup, the gap test, certificates, checking,
retries and contingencies. Allow 1 ms per planned
position. At the [provisional price](quadratic_line_proth_density.md)
of 6.6899224 ms per T4 square these are the remaining
limits on the entire coefficient computation, including
preparation of its input series and field arithmetic.

| Linear work | Proof and replay in days | Available seconds | Available seconds per position |
| --- | ---: | ---: | ---: |
| Fused | 85.73859 | 17,640,725 | 2.36458 |
| 1 ms per linear operation | 110.08915 | 15,536,837 | 2.08258 |

Direct independent draws from the same screened
population give 5,171,056–5,171,226 tests for a
half chance under the first rate bounds. Charging
the full primary path per trial and one replay,
1 ms per trial and the reserve projects to
607,341–607,362 fused T4-years or 788,910–788,937
with separate linear work. The reference
[direct projection](quadratic_line_deep.md) remains
252,934–253,125 T4-years. Neither the square price nor
a full-scale coefficient evaluator has been verified.

An exact alternative to dense expansion is to use
the [grouped tally](quadratic_line_radius_strip_singular_root_tally.md)
on each requested Euler index. Take a prefix modulus
\(2^{a-2}\), fix the target modulo its square, and
apply the same one-line rectangle and quadratic
threshold test for equality. Here the largest Euler
index is below \(2^U/24<(2^{a-2})^3/2\). The literal
plan still has \(n\,2^{110730943}\) prefixes.
The [projection bounds](quadratic_line_radius_strip_singular_euler_section.md)
also rule out short fixed lists of independently
masked square products enforcing the dyadic class.
These limitations allow a different algorithm which
uses the actual draw and only the final target.

There is a fixed repeated section before any random
bits. Set \(h=(a-3)/2=55365471,\ R=4^h\), and let
\(\Lambda_1\) select coefficients \(4j+1\) into
positions \(j\). Since \(N_0=-1\bmod D\),
\(d=(R-1)/3\bmod R\) and \(R\mid M\). Consequently
\[
 W=[q^{\lfloor A/R\rfloor}]
        \frac{\Lambda_1^h E(q)^7}{1+\alpha q^{M/R}}.
\]
The identity moves the geometric factor past all
these sections without changing its field weight.
The next question is whether this one repeated
digit permits a shortcut to a selected output.

## Controls and reproduction

Across 191 full-field cases and all 154 small-field
cases through two marks, every decode agreed. In
the field of eight bits, tags \(1,47,54\) sum to
the same word as \(179,171\). This justifies charging
larger supports. The toy rows used first term
\(8m+D(2D^{-1}\bmod15)-1+mu\) and step \((17+b)m\)
for \(m=15D\). Every prime, mark, trace, replay,
rational recurrence and pair-domain check passed.

| Heights | Rows | Labels | Primes | False marks | Decodable rows | Short-step errors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7, 8 | 64 | 320 | 101 | 0 | 54 | 23 |
| 9, 10 | 64 | 320 | 99 | 2 | 55 | 24 |

All 40 enlarged pair domains contained the correct
image and upper-bounded its pair count. Using
\((5+b)m\) instead admits terms below the first
intended position and changed 47 answers. The checks
concern finite identities, with no extrapolation from
the miniature prime frequencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_one_word.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_one_word_check.py
~~~

The main M4 run used 1.07 CPU seconds, 1.16 wall seconds
and 48,119,808 bytes peak RSS. The independent calculation
and its saved replay used .46 and .17 CPU seconds,
.68 and .19 wall seconds respectively, at most 20,168,704
bytes RSS. No target powers, training, GPU or cloud.

