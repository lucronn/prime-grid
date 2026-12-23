# Sharing the long powers across a grid with two random inputs

At the \(2^{50}\) cutoff the [unwrapped grid](grid_order_new_theta36_rowjump.md)
has a **one-year discovery ceiling of 6.69%** in the
[explicit operand model](grid_order_new_theta36_chaincost.md#what-an-operation-can-share).
Even a budget of 10.50 T4-years falls short of 50%. This calculation
allows a different grouping at every multiply, addition and subtraction
chains for the exponents, and variable-width rational representatives.
The original [dense write estimate](grid_order_new_theta36_rowjump.md#how-many-tests-are-necessary)
of 731 tests per year uses a full-width output per square.

At the original cutoff, any extra filter would need the ability to
skip at least **2,123,436** distinct survivors for free to reach 50%
in a year while retaining this order and test model. Even a hypothetical
free screen through \(2^{560}\) leaves the one-year ceiling below 50%.
[Filter calculation](#how-many-tests-must-a-shortcut-avoid)

Individual GMP powers won every timing comparison on the reduced grids.
[Reproduction script](grid_order_new_theta36_rowpower.py) ·
[Independent column method](grid_order_new_theta36_rowalt.md)

## Computing a row and column correction

Write \(D+Z=2a+e,\ V=2b+f\), with \(e,f\) in \(\{0,1\}\). Every
surviving label \(n=1+q(D+Z+tV+i)\) is odd. Thus
\[
 s=(e+tf+i)/2\in\mathbb Z,\qquad 0\le s<2^{24},\qquad
 (n-1)/2=q(a+tb+s).
\]
For each group take M to be the product of its distinct labels. Compute
\(x=2^q\bmod M\), then \(y=x^a,\ z=x^b\bmod M\). Project to each
label and return \(y z^t x^s\bmod n\). This works with shared divisors,
duplicates and either parity of V. The last two exponents each have at
most 24 bits. The [odd digit method](grid_order_new_theta36_certfamily.md#one-sequence-of-squares-for-all-children)
computes y and z in the same squaring stream. For \(b=0\) use \(z=1\).

For each width the replay drew three distinct certified primes, repeated
the first in q, and screened through 3,001. It used the prize grid's
row and column ranges and the same rule for the slope. All 416 residues
agreed with separate Python powers. FLINT found 46 primes. These were
exactly the Euler passes and all 46 received
[order and discriminant proofs](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime).
Another 150 positions tested boundary indices, repeated cells and small
slopes, with 60 pairs of different labels sharing a divisor.

The table gives median CPU milliseconds for each complete input set
over three shuffled orders on one low-priority thread. The pooled
times include group products, projections and corrections.

| Maximum bits | Inputs | Primes | Individual GMP | Individual 4-bit window | Pooled GMP, 2 / 4 / 8 | Shared window, 2 / 4 / 8 |
|---:|---:|---:|---:|---:|---:|---:|
| 184 | 256 | 39 | 1.087 | 11.072 | 1.954 / 2.481 / 3.332 | 6.379 / 4.960 / 4.873 |
| 379 | 128 | 5 | 1.838 | 14.048 | 4.978 / 7.193 / 14.733 | 10.085 / 10.099 / 13.739 |
| 772 | 32 | 2 | 3.052 | 12.100 | 8.179 / 15.610 / 23.133 | 10.996 / 14.432 / 19.154 |

Pooled GMP computes y and z separately. The shared version uses the
Python window loop over GMP integers for these powers. Both use GMP
for x and the corrections. The individual window control applies that
loop to the whole exponent. Timings exclude candidate generation and
proofs. The [column experiment](grid_order_new_theta36_rowalt.md)
instead embeds row indices in a Chinese remainder word before the
shared chain. It checked 160 further residues and eight prime proofs.

## Scope of the transfer calculation

Use one fresh grid as specified in the [sampling rule](grid_order_new_theta36_rowjump.md#choosing-the-grid),
including repeated rows and a uniform order of surviving occurrences.
Allow free reuse of already tested labels. A search can precompute any
batches, stop early, and pay nothing for the successful test. Before
reaching a prime it must process the preceding survivors in that order
up to the cap K. Each completed test required here reaches a formal
power \(2^E\) with \(|E|\ge2^{c/2}\).

In the explicit model a gate uses common rational inputs, binary shift
and output for every label it serves. It charges the width of each
distinct input and the output, counting only the larger component of
each fraction. The shift has absolute value at most \(2^{20}\). Start
from 1 and 2. The model gives away the arithmetic itself, screen,
grid setup and proof. A fused calculation that keeps operands on chip,
a predictor that reorders the survivors, a test that rejects inputs
before reaching the threshold, or a different observation of primality
requires separate analysis.

| Screen | K | One year, fresh q | One year, any eligible fixed q | Years required for 50%, full | Years required for 50%, short |
|---:|---:|---:|---:|---:|---:|
| \(2^{40}\) | 3,244,000 | <5.405% | <16.011% | >13.050 | >1.243 |
| \(2^{46}\) | 2,821,000 | <6.176% | <18.322% | >11.393 | >1.085 |
| \(2^{50}\) | 2,596,000 | <6.689% | <19.858% | >10.506 | >1.001 |

The one-year columns use \(c=B=221000000\), sufficient for all full
Euler tests. The last column uses \(c=19200000\), so a formal exponent
reaching \(2^{9600000}\) on every completed test already exceeds
the one-year budget for 50%. The years columns use fresh q and give
necessary budgets. Their lower limits give no completion ETA.

## A weight for each surviving position

Use \(N=332192810,\ H=N+44,\ m=16384,\ L=9770,\ T=2^{24}\),
\(Y\) the cutoff and \(v=\prod_{p\le Y}(1-1/p)\). Each label satisfies
\(2^N<n<3\cdot2^N\). Let I indicate survival. The weights below
are analytical quantities. The algorithm never has to determine the
prime divisors of a surviving n.

First suppose n is squarefree. Sort the base-two logs of its prime
divisors as \(a_1\ge a_2\ge\cdots\), padding with zeros. Select
a subset of primes by the following rule, clipping an individual log
at B in the selected sum S.

* For \(a_1\ge N/2\), take just the largest prime.
* For \(a_1<N/2,\ a_2+a_3\le B\), take all except the largest.
* Otherwise take just the largest prime.

Every selected pair has product at most \(2^B\) and \(S\ge B/2\).
Put \(A=N-B,\ C=2B-N-2\) and define
\[
 h(u)=\max(0,\min(u-A,B-u)),\qquad
 f(u)=\frac{h(u)+(B-u)[C\le u\le A+2]/3}{B}.
\]
Then \(S\ge B(1-\sum_{p\mid n} f(\log_2p))\). In the first case
\(h(a_1)\) covers the deficit. In the second \(S\ge N-a_1\).
In the third \(a_1<A+2\) and \(a_3>C\), so all three leading logs
pay at least \((B-a_1)/3\) each in the extra band. An independent
enumeration checked the selection and pair condition on all 821,607
integer partitions of \(N'+1,N'+2\) with \(20\le N'\le42\) and
\(B'=\lfloor2N'/3\rfloor\).

For the full threshold let \(W=I(1-\sum_{p\mid n}f(\log_2 p))\).
At most three primes contribute since \(4C>N+2\). Each contributes
less than \(1/4\), including the overlap of the two terms. Thus
\(0\le W\le I\). For the short threshold simply use \(W=I\).

### Allowances for small orders and repeated positions

Write \(o_n\) for the order of 2 modulo n. As in the
[order estimate](grid_order_new_theta36_symbolic.md#mean-order-available-in-a-fixed-prefix),
for each even integer \(j\) between 8192 and \(B+1026\), a prime
\(p\ge 2^j\) with order at most \(2^{(j-1024)/2}\) must divide
\(\prod_{k\le 2^{(j-1024)/2}}(2^k-1)\). Its bit length bounds the
number of possible primes by \(2^{j-1024}\). Each has probability at
most \(2^{-j}+1/D\) of dividing a label by uniform Z. The union cost
over all positions and thresholds is below \(mL(B+1026)2^{-1023}\).
Outside that event each prime with \(u=\log_2p>8192\) contributes
at least \(\min(B,u-1026)\) to twice the log of its order.

For distinct primes \(p,r\mid n,\ pr\le2^B\), exclude
\(\gcd(p-1,r-1)>2^{160}\). The probability over the grid is at most
\[
 2mL\sum_{d>2^{160}}((1+B\log 2)/d)^2
 \le 2mL(1+B\log 2)^2\,2^{-160}.
\]
Indeed \(1/(pr)+1/D\le2/(pr)\), and the reciprocal sum over integers
\(1+jd\le2^B,\ j\ge1\), is at most \((1+B\log 2)/d\).

The log of an lcm is at least the sum of the logs minus the sum
of pairwise log-gcds. Apply this to the selected prime orders.
Charge \(\Delta\) bits for all logs below 8192, another 1026 per prime
with log from 8192 through \(B+1026\), and 320 for each pair of these
larger primes with product at most \(2^B\). Above \(B+1026\) a
single prime supplies the full B. Hence \(2\log_2 o_n\ge S-\Delta\).
The full normalized weight loses at most \(\Delta/B\). For the
short threshold use \(S\ge B/2\) and \(c\le B/2\), giving
\(\min(c,2\log_2 o_n)\ge c(1-2\Delta/B)\).

Use the [theta estimate](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
and put \(F=8192,\ d=1+0.05/(F\log2)^2\). For \(F\le x<y\),
partial summation bounds the prime reciprocal sum between log endpoints
x and y by \(J(x,y)=d(\log(y/x)+1/(x\log2))\), with natural logs
inside J. Let \(\mu=\sum_{p\nmid q} f(\log_2p)/p\). Integrate
the nested intervals \([A+t,B-t]\) for \(0\le t\le B-N/2\) to
sum h, and use the maximum band height. Then
\[
 \mu\le\frac dB\left(B\log(2B/N)+A\log(2A/N)
            +\frac{B-N/2}{A\log2}\right)
       +\frac{B-C}{3B}J(C,A+2)<0.086 .
\]
For \(z=J(F,B+1026)\), partial summation on \((Y,2^F]\) and the
single-position count below give
\[
 E[I\Delta/B]\le v\,[1.00016(F+2)+1026z+160z^2]/B
                   +2^{-600}<0.00016v .
\]
This uses only pairs of product at most \(2^B\) in the divisibility
probabilities. The larger sum \(z^2/2\) bounds their reciprocal total.

### Two positions sharing Z and V

For a screened position, prescribing extra prime divisors with product
\(P\le 2^{B+1026}\) coprime to q and the screen multiplies the ideal
probability v by \(1/P\). For two distinct row indices t and s,
prescribing primes p and r on the respective labels multiplies the
ideal joint survival by \(1/(pr)\), even if \(p=r\). Each must lie in
\((Y,2^{B+1026}]\) and be coprime to q. The errors below apply relative to the extra
factor. No assumption of independent rows is needed.

Use [inclusion and exclusion](grid_order_new_theta36_rowjump.md#effect-of-limiting-the-long-tests)
through orders 255 and 256. Extend the cutoff to \(2^{560}\) for
the last experiment. Within a small-prime residue box of modulus
\(M\le2^{560\cdot256}\), write \(Z=z_0+Mu,\ V=v_0+Mw\) with
U and J consecutive choices of u and w. One condition is a residue
of \(u+tw\) modulo P. At fixed w its count differs from \(U/P\)
by at most one. For two conditions put \(x=u+tw\). At fixed x the
allowable w form an interval, and the second condition fixes w modulo
r since \(0<|s-t|<T<r\). Sum its main term by reversing the count
over w. The total error from \(UJ/(pr)\) is at most
\[
 J/r+(U+tJ)/p+1 .
\]
This avoids requiring pr to fit in the shorter interval.
Since \(D>2^{221243946},\ R>2^{221243946-49}\), both coordinate
ranges exceed \(2^{B+1026+99000}\) after division by M and rounding.
Together with rounding the small-prime box itself, the relative
error is below \(16\cdot2^{-99000}\). The exclusion mass is below
\(2\log C_+(2^{560})<14\). The intersection masses sum to at most
\(e^{14}<2^{21}\). The Bonferroni error \(14^{256}/256!\) leaves
absolute error below \(2^{-709}\) times the extra factor.

Let \(G=1-\mu\), or 1 for the short threshold. The mean weight
is \(vG\) up to these errors. For different row indices, expansion
of \(W_xW_y\) gives \(G^2\) times the ideal joint survival.
For the same row use \(W_xW_y\le W_xI_y\), whose mean uses only
one extra prime and gives G times joint survival. For a whole row
the off-diagonal survival sum is at most \(L^2v^2\). For different
row indices the [averaged local factors](grid_order_new_theta36_rowjump.md#correlations-between-rows)
give at most \(v^2[(1-1/T)L^2+18]\) with denominator \(T^2\).
Thus, for \(Q=\sum W\), writing \(\ell=L/C_-(Y)\) with the
[primorial bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening),
\[
 M=E Q\ge M_0=mL(1-\bar\mu)/C_+(Y)-2^{-600},
\]
\[
 \operatorname{Var}Q\le \sigma^2=
 m(1+(m-1)/T)[\ell+\ell^2\bar\mu(1-\bar\mu)]
 +18m^2/C_-^2(Y)+2^{-600}.
\]
Here \(\bar\mu=0.086\) or zero. The slack covers the summed
finite-box errors over fewer than \(2^{56}\) pairs.

## From the cost of a power to the chance of a discovery

Discard the rare event \(V<L\). Every two different addresses then
give different labels. At fixed V any common prime divides their
fixed nonzero difference. The union probability of a common prime
above \(2^{160}\) is at most
\(\binom{mL}{2}H(2^{-160}+1/D)\).
The [small-part tail](grid_order_new_theta36_chaincost.md#why-most-draws-satisfy-both-conditions)
at 160 bits and threshold 20,000 applies to the raw positions
since \(Y>150000000\). Each surviving distinct label therefore has a
private divisor above \(2^{N-20000}\), except on the charged events.
The sum of these exceptions, the order exceptions and the setup
allowance \(2^{-41}\) is below \(\epsilon=2^{-40}\).

Assign a weight to one designated occurrence of each distinct
squarefree composite survivor. Subtract the indicated order loss
from W, flooring at zero. Give all other positions weight zero.
Let U be the total assigned weight and P the number of prime
occurrences. Then \(U\ge Q-P-D_0\) with
\[
 E D_0\le d_0=\binom m2\ell/T+
 mL(1/Y+2^{H/2+1-221243946})+\rho m\ell+2^{-600}.
\]
The first term covers repeated row occurrences by counting equal
pairs. The next sums \(1/p^2+1/D\) over \(Y<p<2^{H/2}\) for
nonsquarefree survivors. Finally \(\rho=0.00016\) for the full
weight and \(0.00032\) for the short one.

Let \(J_0=8\cdot320\cdot10^9\cdot365\cdot86400\) bits per year.
The [valuation minor argument](grid_order_new_theta36_chaincost.md#a-large-power-forces-expensive-discrepancies)
applies separately to each charged label with threshold \(cw/2\)
for assigned weight w. For up to 16 years the terminal column costs
less than 75 bits in the logarithm. For an inexact gate serving k
charged labels at cost s bits, \(2s+2^{20}+1\ge k(N-20000)\).
Sum the [gate charges](grid_order_new_theta36_chaincost.md#adding-charges-across-labels)
with \(k\le K\). At y years, the total weight of preceding tests
that can be completed satisfies
\[
 B_y=\frac{4yJ_0\log_2(2KH)}{(N-20000-2^{20}-1)c}
                      +\frac{150K}{c}
\]
as an upper bound. This argument allows reuse across different groups
and repeated positions. It imposes the stated cap on the number of
positions in the prefix.

### A random prefix with unequal costs

In the uniform order include the first position taking the weight
above \(B_y\), or the whole list if that never happens. The weight
is at most \(B_y+1\). A zero-weight position is included no more often
than any positive-weight one. Swap the two when only the zero-weight
one is included. The earlier prefix is identical, so the new position
is included even when it causes an overrun. The overrun can only move
earlier, keeping the displaced zero outside. This injection proves
the comparison. The replay exhausts 230 small distributions with
two free positions and three positive weights.

Let p be the probability of reaching a prime within the original
budget outside the exceptional events. Conditional on a grid, a
union bound over the P free prime positions gives
\(U\Pr(\text{hit}\mid\text{grid})\le(B_y+1)P\).
By Cauchy–Schwarz,
\[
 M_0p\le (B_y+2)E P + d_0+\sigma\sqrt p .
\]
Solve for \(\sqrt p\), then add \(\epsilon\). The
[prime mean and fixed-q alternative](grid_order_new_theta36_rowjump.md#how-many-tests-are-necessary)
give \(E P\le u=mL(1+2^{-52})/(N\log 2)\) for a good q and
\(E P\le 2mL(1+2^{-492})/(221243946\log 2)\) for any eligible
fixed q.

For a 50% chance some good q needs \(p\ge t=1/2-\epsilon\).
On this draw law \(\Pr(P>0)\le H_0=1-(1-u/m)^m\) and
\(\Pr(P=1)\ge2t-u\). On a grid with one prime occurrence the same
prefix argument bounds the conditional hit probability multiplied
by M by \(B_y+2+D_0+(M-Q)_+\). Using
\(E(M-Q)_+\le\sigma/2\) gives the necessary condition
\[
 B_y\ge M_0-\frac{M_0(H_0-t)+d_0+\sigma/2}{2t-u}-2 .
\]
For the full score at \(2^{50}\), \(M_0>2370139\), \(\sigma<6014\),
\(d_0<1682\) and \(B_1<223362\). Solving for y gives the years in
the table. The argument uses the uniform survivor order throughout.

## How many tests must a shortcut avoid?

Let a filter bypass at most j distinct labels before the first hit,
with arbitrary information and zero cost. The remaining order follows
the original shuffle. Each bypassed label accounts for at most one
unit of weight, so replace \(B_1\) by \(B_1+j\) in the necessary
condition. The filter needs an allowance of at least 2,708,766,
2,326,996 or **2,123,436** bypasses at depths 40, 46 and 50.
The last value is 81.80% of the 2,596,000-test cap. These numbers
describe the required capacity of a filter across random draws.

As a separate calculation, give away every exclusion by a prime up
to Y before starting the uniform search. Even remove the cap on
the number of tests. The following thresholds K only bound the
number of survivors. Grant immediate success whenever that number
exceeds K. For each other grid the original transfer bound applies.

| Free screen through | K | Probability above K, upper | Discovery in one T4-year, upper |
|---:|---:|---:|---:|
| \(2^{256}\) | 600,000 | 0.00006351 | 42.263% |
| \(2^{512}\) | 300,000 | 0.00012149 | 47.876% |
| \(2^{560}\) | 260,000 | 0.00029855 | 49.953% |

For the overflow probability apply Chebyshev to the survivor count
with \(\bar\mu=0\) in the variance bound and mean at most
\(m\ell+2^{-600}\). Let \(d=M_0-B_1-2>0\) for the full weights.
For the chance p of a hit outside the exceptions and overflow,
the single-prime calculation with t replaced by p gives
\[
 p\le\frac{M_0H_0+ud+\sigma/2+d_0}{M_0+2d}.
\]
This also holds when \(p\le u/2\), since \(H_0>u/2\).
The last column adds the overflow probability and \(\epsilon\).
These calculations use fresh q. The screens beyond the measured
range are mathematical assumptions granting the full exclusions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowpower.py
~~~
