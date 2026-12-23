# Supplied center factors and the lower coefficients

## Protocol · 2026-12-19

In the [complete singular row](quadratic_line_radius_strip_singular_budget.md),
try to evaluate \(R(A,B)\) by supplying large powers of primes
in \(A\). For a prime above the largest parameter, \(A/q^2<B\).
For 43 there are at most three nonempty lower rows. Seek a
valuation making the top parity follow from these lower rows
and the CRT data. Charge every automatically composite position
against the resulting candidate supply.

* Test the full \(n=2^{18}\) support with a fixed power of 43,
  one factor above \(2^{19}\), and simultaneous powers at all
  allowable wheel primes. Use the actual digit endpoints,
  proof and independent replay. Varying the remaining center
  uniformly within one class, use Dirichlet GRH and the
  finite Selberg bounds to seek both zero and every singleton
  mark vector. A zero and a singleton at 1 would refute any
  deterministic prediction from the entire lower transcript.
  Bound selection using just these data, including conditioning
  on a zero transcript.
* On small rows of widths four and eight, use the least
  admissible dilation for the complete interval. Fix the
  first wheel prime five at the least valuation exceeding
  twice its largest parameter valuation. Compare all terms,
  reduced labels and lower sums by exact divisor counts.
  Seek zero and unit-vector examples for a single fixed
  class at each width. Check the cubic proof for every
  actual candidate. Use one low-priority thread, tiny powers
  and no fitting or production coefficients.

The square-quotient calculation left positive slack. Extend
the 43 test to **all** proper powers \(A/43^j\), including
odd \(j\). Charge the extra wheel divisors of their labels
and the extra prime in a mixed determinant. Bound selection
from all reply patterns by their highest nonzero index.

## Supplied factors on the complete support

Use the [same geometry](quadratic_line_radius_strip_singular_budget.md)
\[
 X=3^{209590328},\quad D=3^{69863447},\quad
 H=7\cdot3^{104795156},\quad B=3H^2,\quad
 n=2^{18},\quad Y=2n,\quad T=Y-1 .
\]
Take \(A\in BT^2+(X/2,X)\), with \(A=8\bmod16\),
\(A=1\bmod D\), \(A=2\bmod7\). Thus \(A<B(Y+1)^2\).
The row bit \(R(A,B)\) is the XOR of \(f(N_t)\) for
odd \(1\le t\le T,\ N_t=A-Bt^2\). Here
\(f(N)=\tau(N)/2\bmod2\) at \(N=13\bmod24\).
Every initial label has the required size and belongs
to the [cubic certificate class](quadratic_line_radius_strip_third.md).

A supplied \(q>Y\) gives \(R(A/q^2,B)=0\) whenever
\(q^2\mid A\). A recurrence passing this zero up to the
top would determine the entire row. A second construction
uses wheel primes to allow nonempty lower coefficients.
For any subset \(Q\) of primes \(5\le q\le Y,\ q\ne7\),
put \(r_q=\lfloor\log_q T\rfloor\) and force
\[
             q^{2r_q+1}\mid A\qquad(q\in Q).
\]
At all other wheel primes from five apart from seven
choose a fixed class with \(3A\) nonsquare. Write
\[
 m=16D\prod_{5\le q\le Y,\ q\ {\rm prime}}q,\quad
 M=mC,\quad C\le 2^{54590000}.
\]
Include the extra powers in \(C\). At each prime \(q>Y\)
of \(C\) any fixed class making every \(N_t\) a unit
is allowed, including \(A=0\bmod q\). Choose \(A\)
uniformly from one specified class modulo \(M\) in the
interval. The [rational replay](quadratic_line_radius_strip_singular_center.py)
gives \(\log_2 m<111505853\), so the number \(J\)
of choices exceeds \(2^{166096900}\). All 43,387 eligible
wheel primes together cost at most 1,552,208 extra bits
by summing \(2r_q\operatorname{bits}(q)\).

Let \(d_t=\prod_{q\in Q}q^{v_q(t)}\). At each \(q\in Q\)
the valuation of \(N_t\) is exactly \(2v_q(t)\). Thus
\[
 L_t=N_t/d_t^2,\qquad (L_t,M)=1,\qquad
 f(N_t)=f(L_t).
\]
Indeed the discarded divisor-count factors are odd.
Each \(L_t\) occupies a progression with \(J\) terms,
step \(M/d_t^2\) and the same prime support as \(M\).
Only \(d_t=1\) positions can be genuine prime discoveries.
With \(Q=\{43\}\) there are **256,048**. With every
allowed prime in \(Q\), only the **50** parameters
\(3^i7^j\le T\) remain. A prime \(L_t\) at any other
position certifies a mark on a known composite.

For each supplied odd \(d>1,\ d^2\mid A\), the lower
answer \(R(A/d^2,B)\) is the XOR over \(d\mid t\) of
the original marks. For \(d>Y\) the support is empty.
Otherwise scaling by \(d^2\) only removes even valuations
at the chosen primes. Even \(d\) gives zero since \(A/d^2\)
is not divisible by eight. These parities are independent
of the mark at \(t=1\) as functions of a formal input
vector. Below, both possible inputs for that position
are realized with **all other bits zero**.

## Zero and singleton vectors in each class

Assume Dirichlet GRH. Write \(U=332192831,\ L=332192771\),
\(\ell=83048000,\ \epsilon=2^{-120}\), and put
\[
 W=\prod_{q\mid C,\ q>Y}\frac q{q-1},\qquad
 x=\frac{M}{\varphi(M)U\log2}=Wx_0 .
\]
Here \(x_0\) uses the original wheel. For this vector
claim use \(W\le1.1\), which includes up to 47,662
distinct extra large primes by \((1+1/Y)^h\le(1-h/Y)^{-1}\).
The [wheel bounds](quadratic_line_radius_strip_singular_budget.md)
enclose \(x_0\) between
\(1.781\cdot19(1-\delta)/U\) and
\(1.782\cdot19(1+\delta)/U\), where
\(\delta=1/(2\log^2 Y)\).

All normalized labels lie in \((2^L,2^U)\), allowing
38 bits lost to \(d_t^2\). The [cyclotomic endpoint
inequality](quadratic_line_radius_strip_grh.md) gives
\[
 (1-\epsilon)x\le\Pr(L_t\text{ prime})
 \le(1+\epsilon)xU/L .
\]
The interval length divided by the step differs from
\(J\) by at most one. The two endpoint errors together
cost less than \(2^{166096416+29}/J\), below the stated
relative tolerance. An integral upper endpoint is divisible
by three. The lower is nonintegral.

For two positions the linear forms in the center index
have distinct excluded roots at every prime outside \(M\).
Indeed after clearing the two denominators the difference
is \(B(t^2-v^2)\), with prime factors at most \(Y\)
since \(t\pm v\) are even. The same
[Selberg bound](quadratic_line_radius_strip_singular_budget.md)
at \(z=2^\ell\) gives the joint prime cap
\(c_2=2(xU/\ell)^2+\epsilon\). The one-form cap is
\(xU/\ell+\epsilon\). Both survive restriction to a
single center class modulo any \(s^2\le2^{120}\) coprime
to \(M\), with the additional inverse wheel factor
\(\rho=(1+1/Y)^3\) in the main terms. Indeed \(s\)
then has at most three distinct prime divisors, and
the population has more than \(2^{166096900-121}\) terms.
The remainder \(z^2(1+\log z)^2\) divided by this count
is below \(\epsilon\).

For a composite mark \(L_v=p s^2\), one has \(s>Y\)
and \((s,M)=1\). Up to \(s=2^{60}\) the center
restriction has mass at most \((1+\epsilon)/s^2\).
The quotient \(L_v/s^2\) is a prime above \(z\), and
the two-form estimate with \(L_t\) still applies, since
outside \(Ms\) the roots are unchanged. Larger \(s\)
cost at most \(2^{-60}+2^{166096416}/J\) by counting
all square multiples. Thus, with \(u=\rho xU/\ell\),
the individual false mark and joint prime–false mark
caps are
\[
 b_1=\frac{(1+\epsilon)(u+\epsilon)}Y+2^{-60}+\epsilon,
 \qquad
 b_2=\frac{(1+\epsilon)(2u^2+\epsilon)}Y+2^{-60}+\epsilon .
\]
Let \(E_t\) mean \(L_t\) prime with every other mark
zero. A union bound now gives
\[
 \Pr(E_t)\ge(1-\epsilon)x-(n-1)(c_2+b_2),\qquad
 \Pr(\text{no marks})\ge1-n((1+\epsilon)xU/L+b_1).
\]
Use the upper endpoint in both error terms and concavity
in the remaining shared variable \(x\).

| Extra factor | No marks, lower | Each active singleton, lower | \(b_2\), upper |
| --- | ---: | ---: | ---: |
| \(W=1\) | .97320433 | \(1.4570\cdot10^{-8}\) | \(1.506\cdot10^{-18}\) |
| \(W\le1.1\) | .97052476 | \(6.3859\cdot10^{-9}\) | \(1.640\cdot10^{-18}\) |

In the first row the probability of a genuine singleton
with all other marks zero exceeds .00373062 at 43 and
\(7.2850\cdot10^{-7}\) with all wheel powers supplied.
These are lower bounds on disjoint events. Every active
singleton vector and zero occur, so no affine relation
between the active marks holds throughout the class.
Every primitive singleton gives the same all-zero
square-quotient answers as the empty vector. This rules
out even nonlinear prediction of the top bit from those
answers and the fixed data.

## All proper powers at 43

Use \(A=43^k\bmod43^{k+1}\) in place of the ordinary
wheel condition at 43, with no other supplied factors.
The budget covers \(1\le k\le10060327\). For comparison
the exact prescription at \(q=524309>Y\) permits
\(k\le2873148\), since that prime was absent in \(m\).

At 43 put \(w=v_{43}(t)\). The valuation removed from
\(N_t\) is \(\min(2w,k)\). Equality of \(2w,k\) cannot
cause an extra factor since \((3/43)=-1\) and
\(A/43^k=1\bmod43\). An odd valuation forces an
unmarked composite, since a marked label of class
\(13\bmod24\) must have its unique odd prime exponent
at a prime \(13\bmod24\). This makes 6,096, 142 and 3
positions inactive at \(k=1,3,5\) respectively. Otherwise
all are active. On active indices the previous proof
uses \(43^{\min(w,\lfloor k/2\rfloor)}\) for \(d_t\).
At every \(k\) there are the same 256,048 genuine
candidate positions. Also \(f(43^2n)=f(n)\) throughout
this label class, including the inactive terms.

Every nonempty proper lower row \(R(A/43^j,B)\) uses
one of two sets of marks. Even \(j\) selects multiples
of \(43^{j/2}\) in the original row. Odd \(j\) selects
multiples of \(43^{(j-1)/2}\) in the row at \(A/43\).
The latter row has at most 39,977 positions and uses
the same normalization with exponent \(k-1\). Its
active normalized labels \(Z_v\) need an extra sieve
calculation because a nonsquare wheel condition can flip.

Let \(h\) be the product of the wheel primes dividing
\(Z_v\). These are fixed by the center class. They
exclude \(2,3,7,43\), and each occurs exactly once
in the progression step. In a mark \(Z_v=p s^2\),
the cases \(p\le Y\) together cost at most
\(Y2^{166096416}/J<\epsilon\) per position. Otherwise
\(h\mid s\) and \(\gcd(s^2,\text{step})=h\) for
any possible \(s\). The divisibility restricts the
center index to one class modulo \(s^2/h\).
When \(h>1\) the sum of the weights \(h/s^2\) is at
most \(2/h\). For \(h=1\) the permitted \(s\) are 1
or greater than \(Y\), giving at most \(1+1/Y\).
For either case the tail above \(2^{60}\) is at most
\(2^{-59}\) by summing over multiples of \(h\), plus
the rounding term \(2^{166096416}/J\).

Pair a prime at an original position \(t\) with any
such mark at \(v\). The new determinant, up to wheel
units outside the sieve, is \(B(t^2-43v^2)\).
The difference is nonzero and has absolute value below
\((Y+1)^2\), allowing at most one prime above \(Y\).
Omit that prime as well as those of \(s\) in the
two-form estimate. Each remaining large prime still
has two distinct excluded roots. With
\(u'=(1+1/Y)^4 xU/\ell\), the one- and two-form caps are
\[
 b'_j=(1+\epsilon)(1+1/Y)(j!\,(u')^j+\epsilon)
      +2^{-59}+2\epsilon,\qquad j=1,2 .
\]
The [replay](quadratic_line_radius_strip_singular_center.py)
gives \(b'_1<4.089\cdot10^{-7},\
b'_2<3.343523\cdot10^{-13}\) at \(W=1\). Subtracting
39,977 such allowances from the empty and singleton
bounds proves, simultaneously with **every proper
43-power answer zero**,

* an empty top row with probability above .95685889,
* each prescribed primitive singleton prime with
  probability above \(1.2036\cdot10^{-9}\).

Consequently neither \(R(A,B)\) nor its primitive
43-screened variant is determined by this complete
lower sequence for any of the stated valuations.

## Selection and price

For the square-quotient answers, conditioning on a
zero transcript costs at most the reciprocal of the
empty-vector floor. The gain over the original wheel
probability is below 1.028 at \(W=1\) and 1.134 at
\(W\le1.1\). Even dropping the restriction on \(W\),
the marginal gain for a position selected from the
fixed class information alone is below 1.415. To see
this, split the new primes at \(2^{25}\), use the
[product estimate](quadratic_line_radius_strip_square_budget.md)
up to that bound and bound the logarithm of the rest
by \(a=54590000/(25\cdot2^{25})\). Then
\[
 W\le\frac{25}{19}
 \frac{1+1/(2\log^2(2^{25}))}{1-1/(2\log^2Y)}
 \frac1{1-a}<1.413796.
\]
The small endpoint ratio is included in the gain.

At 43 allow a classifier to choose one actual position
for a full test on **each independent row** using all
the lower bits. The zero transcript contributes at most
the one-position marginal. For any nonzero pattern
whose largest set index is \(j\), there are at most
\(2^{j-1}\) such patterns. For each one the chosen prime
must accompany a mark in the \(j\)-th lower row.
It is a distinct position since the chosen prime is
primitive. For odd \(j\) use \(b'_2\), and for even
\(j\) the smaller \(c_2+b_2\). The respective support
caps at \(j=1,\ldots,8\) are
\[
          39977,\ 6096,\ 930,\ 142,\ 22,\ 3,\ 1,\ 0 .
\]
Thus at most 57,537 joint allowances suffice. Total
success per draw is below \(1.214542\cdot10^{-7}\),
under 1.196 times the lower wheel rate. This bound
also applies after fixing internal randomness or the
history of earlier independent draws. Selectively
skipping tests can change the rate per executed test.

Use the [certificate price](quadratic_line_radius_strip_singular_budget.md)
of 6.6899224 ms per square and one to two squares per
product, fused linear work, one independent terminal
replay, 1 ms per selected slot and a 75-day setup,
CRT, verification and retry reserve. Grant the center
features, lower queries and selection for free. For
one test per independent draw the optimistic costs are

| Available data | Minimum median draws | Modeled T4-years at the two prices, rounded down |
| --- | ---: | ---: |
| Fixed class, unrestricted extra radical | 4,796,425 | 592,844–663,929 |
| 43, square quotients only | 5,950,589 | 735,500–823,691 |
| 43, all proper powers | 5,707,067 | 705,400–789,982 |

Literal evaluation of the lower rows incurs further
cost. No training or fitted model enters these ceilings.
The [direct project comparison](quadratic_line_deep.md)
is 252,934–253,125 T4-years. A remaining route would
need information about the varying cofactor, e.g. a
nonlocal Hecke relation involving other centers, and
a new proof of yield if the cofactor distribution changes.

## Miniature checks

For \((h,n)=(9,4),(11,8)\) take \(X=3^{3h-1}\),
the least \(B=147\cdot9^b\) with \(8nB\ge X\),
and the least \(D=3^a\) whose cube exceeds the top
endpoint. Use \(A=125\bmod625\) at five and the ordinary
wheel through \(2n\) elsewhere. Exhaust both populations.
Direct divisor counts on each original and normalized
label agreed. Every lower answer matched the projection,
and both trace paths with the centered check agreed with
FLINT primality on every actual candidate.

| Width | Centers | Candidates | Actual primes | Normalized primes | Empty | Singletons |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 308 | 924 | 141 | 200 | 143 | 123 |
| 8 | 174 | 1,044 | 149 | 207 | 47 | 72 |

Both populations included every singleton mask. At width
four, centers 26399600407000 and 26445068137000 give
empty and genuine singleton at 1 respectively. At width
eight the corresponding centers are 10280571410107000
and 10301850307747000. Separate tests of \(k=1,\ldots,10\)
at 43 passed 258 valuation and lower marker comparisons.
These are finite arithmetic controls. The target-size
probability bounds are conditional and await independent
review.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_center.py
~~~

Three M4 runs used .16, .24 and .18 CPU seconds, .18,
.35 and .20 elapsed seconds and 33,374,208 bytes peak RSS.
Totals were .58 CPU and .73 summed elapsed seconds.
No production powers, GPU or cloud.
