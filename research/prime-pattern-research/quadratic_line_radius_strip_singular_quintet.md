# Five signed moments on larger quadratic rows

## Protocol · 2026-12-19

Exploratory arithmetic over wheel exponents 13 through
21 suggested two widths at \(Y=2^{17}\). With the
[signed twists](quadratic_line_radius_strip_singular_twist.md),
raise the exponent of the known ternary divisor by one,
allow prime collisions outside the wheel and price a
five-mark decoder. Use the first-prime sieve, a quadratic
depending on continuation probability, and separate
higher joint bounds for a vanishing first moment.
Fix six rows at \(n=1950000\) and then six at
\(n=2097000\). Acquire four additional moments only
on the first nonzero answer. Require a finite lower
bound above one half after all debits. Compare with
one fewer row, the two constant-width schedules,
and the previous three-mark decoding bound. Count
visits, input preparation, delivery, proof and replay.

* Check the center constraints, all positions in the
  larger witness cover, the two added Jacobi sums and
  the corresponding trace tests on all admissible
  inputs at ternary heights 2 through 4. Use trial
  primality as control.
* Verify a 21-bit field, every subset of at most five
  of eight tags, and both signed endpoints. Include
  zero-sum triples, quadruples and quintuples, and
  search for two different marked sets with the same
  five moments inside the larger interval. Compare
  odd-square representations with divisor marks on
  identical small rows at exponents 7 and 9, followed
  by fresh 11 and 13. Reject any mismatch through five
  marks. No target-size powers, GPU or model fitting.

## Twelve first answers and four more at the first hit

Under Dirichlet GRH the schedule gives a lower success
probability of **.500221582434** conditional on exact
weighted answers within budget. A single row can have
more marks than the decoder handles. The calculation
charges both early stops on such rows and missed stops
when a sum of distinct tags vanishes. The largest dense
mask occupies **5.772 TB**. Acquiring the weighted
coefficients at these sizes remains open.

### Centers, candidates and proof

Retain \(X_0=3^{209590328},\ B=3^{209590315}\), and set
\[
 a=69863448,\quad D=3^a,\quad Y=2^{17},\qquad
 m=2^{48}D\prod_{5\le p\le Y,\ p\ {\rm prime}}p .
\]
Choose each center independently with replacement,
uniformly in one class modulo \(m\) in
\[
              B(2n-1)^2+(X_0/2,X_0).
\]
Take \(A=0\bmod2^{48},\ A=1\bmod D\) and the
following residues. The final line counts positions
still lacking a noncube witness at the larger width.

| \(p\) | 7 | 19 | 37 | 61 | 127 | 271 | 331 | 397 | 547 | 631 | 919 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(A\bmod p\) | 1 | 5 | 8 | 35 | 11 | 28 | 268 | 15 | 6 | 1 | 2 |
| Remaining | 299,571 | 63,068 | 15,341 | 4,022 | 1,136 | 329 | 106 | 24 | 7 | 2 | 0 |

At the other wheel primes from five take the least
residue with \(3A\) nonsquare. The table also obeys
this rule's nonsquare condition. For \(v=2i+1\),
\(0\le i<n\), all labels \(N_v=A-Bv^2\) are wheel
units, since \(3B\) is a square. All are \(1\bmod D\)
and \(5\bmod8\), hence \(13\bmod24\). The new witnesses
have \(p=(1+3b^2)/4\) for \(b=29,35\).
The [cubic proof](quadratic_line_radius_strip_singular_witness.md)
applies to every prime candidate. For the decoded label
choose a noncube witness \(p\), initialize \(V_0=2\),
\(V_1=p^{-1}-2\bmod N_v\) and use the trace recurrence
\(V_{j+1}=V_1V_j-V_{j-1}\). Require
\(V_{(N_v-1)/3}=-1\bmod N_v\). Also write
\((N_v-1)/(4D)=Dc+r,\ |r|<D/2\) and require \(c=0\)
or \(r^2-c\) negative or nonsquare. The cited proof
of this deterministic test is independent of GRH.

At both widths \(8nB>X_0\) gives exactly \(n\) positive
positions. The last exceeds \(X_0/2>10^{99999999}\),
and \(A<11032664X_0<D^3=3^{16}X_0\).
Use the bit endpoints \(L=332192809,\ U=332192837\),
so every label lies between \(2^L\) and \(2^U\).
The dyadic count of 12,249 primes from five bounds
the product's binary logarithm by 194,013 and
\(\log_2m<110925007\). The count of centers is
between \(2^{221267801}\) and \(2^{222000000}\),
and the last labels at any one width are distinct.
Use 222,000,128 random bits per center, rejecting
the incomplete last multiple of the population
with probability below \(2^{-128}\).

### Five moments

Give \(v\) the unique sign \(t=\pm v\equiv1\bmod4\),
so \(j=(t-1)/4\) runs from \(-n/2\) to \(n/2-1\).
In binary polynomial coordinates take \(\alpha\)
modulo \(z^{21}+z^2+1\). The [replay](quadratic_line_radius_strip_singular_quintet.py)
checks \(\alpha^P=1\) for \(P=2^{21}-1=7^2\cdot127\cdot337\)
and \(\alpha^{P/p}\ne1\) for every prime factor \(p\).
Its powers exhaust the nonzero words, proving the
field property and injectivity of \(x_v=\alpha^j\)
on each row.

With \(F(q)=\sum_{v>0,\ v\ {\rm odd}}q^{v^2}\),
the [divisor marker](quadratic_line_radius_strip_other_forms.md)
at these labels is \(f(N)=\tau(N)/2\bmod2=[q^N]F(q)^5\).
Acquire
\[
 S_u=[q^A]F(q)^5
       \sum_{j\in\mathbb Z}\alpha^{uj}q^{B(4j+1)^2}
     =\sum_{f(N_v)=1} x_v^u .
\]
Use \(S_1\) on each row up to the first nonzero word,
and then \(S_3,S_5,S_7,S_9\) on that row alone. Recover
all even sums through ten by \(S_{2i}=S_i^2\).
Try the leading Hankel matrices
\((S_{i+j+1})_{0\le i,j<k}\) for \(k=5,4,\ldots,1\).
With \(r\le5\) distinct nonzero marks the matrix factors
as a Vandermonde matrix times the diagonal of the tags
times its transpose. Hence it is singular for \(k>r\)
and invertible for \(k=r\). Solve at the first invertible
size for
\[
    \sum_{j=0}^{k-1} c_j S_{i+j+1}=S_{i+k+1},\qquad
                       0\le i<k .
\]
The polynomial \(T^k+\sum c_j T^j\) has precisely the
marked roots when \(1\le r\le5\), by the same
Vandermonde factorization. Scan the tags and verify
the root count and all five moments. Select one root
for the full proof. A failed decode or proof ends the
attempt. Additional marks can defeat this procedure.

### Prime-weighted pair sieve

Put \(\mathcal H=221267000,\ \epsilon=2^{-120}\),
\(V=\varphi(m)/m,\ x=1/(VU\log2)\).
The [finite product](quadratic_line_radius_strip_square_budget.md)
gives \(1/V<22\) and
\[
 \frac{1.781\cdot17(1-\delta)}U<x<
 \frac{1.782\cdot17(1+\delta)}U,\qquad
             \delta=\frac1{2\log^2Y}.
\]
By the [explicit GRH bound](quadratic_line_radius_strip_grh.md)
each marginal is at least \((1-\epsilon)x\).
Apply the same bound to the first prime in a pair
while sieving the second, as in the
[dyadic window](quadratic_line_radius_strip_singular_riesel_window.md).
For any two different positions the gap is
\(4B(j-i)(j+i+1)\). Each small factor is below
\(2n<Y^2\) and therefore has at most one prime
divisor above \(Y\). Omit these at most two primes
from the sieve. Each costs at most \(R=1+1/Y\)
in the inverse wheel factor.

At any active prime \(p>Y\) the second label's zero
class puts the first in a specified nonzero class.
With \(z=2^\ell,\ \ell=27585000\), apply the
[Selberg square](quadratic_line_cells.md) with local
mass \(1/(p-1)\), squarefree support through \(z\),
and absolute weights at most one. Its main-term
multiplier is the reciprocal of
\[
 G(z)=\sum_{d\le z}\prod_{p\mid d}\frac1{p-2},
\]
on that support. Group \(\sum_{r\le z}1/r\) by the
radical on active primes. Each active factor sums
to \(1/(p-1)\le1/(p-2)\) over positive powers and
all inactive factors cost at most \(R^2/V\).
Thus \(G(z)\ge V\log z/R^2\).

Each lcm of two supported divisors requires one
reduced class modulo \(m[d,e]\), of log size below
the lower label endpoint's log. Use the cyclotomic
GRH error at both translated endpoints, at most
\(2^{\lceil U/2\rceil+29}\) together since
\(U\log2<2^{28}\). There are at most \(z^2\) terms.
The inequality \(2\ell+\lceil U/2\rceil+500<\mathcal H\)
absorbs their combined error and the population
rounding. The first-label main term per center is
at most \(xU/L\) up to that rounding. We get
\[
     \Pr(\text{both prime})\le \rho x^2+\epsilon,
   \qquad \rho=R^2U^2/(L\ell)<12.042702 .
\]
The fixed denominator estimate underlying the
three-moment calculation at the smaller widths
can use the same proof without omitting primes
when all gaps are wheel-smooth.

### Vanishing first words and false marks

For a specified set of \(j=3,4,5\) positions, omit
all primes above \(Y\) dividing a gap, at most
\(j(j-1)\) primes. Every remaining active prime has
exactly \(j\) forbidden center classes. The
[ordinary sieve](quadratic_line_radius_strip_singular_budget.md)
at \(\ell_0=110630000\) gives
\[
 c_j=j!\left(\frac{xU}{\ell_0}R^{j(j-1)}\right)^j
          +\epsilon
\]
as an upper bound on their joint prime probability.
The \(j\)-fold harmonic sum uses
\((1-1/p)^{-j}-1\le j/(p-j)\) on active primes,
and the endpoint error is absorbed by
\(2\ell_0+8\cdot27+120<\mathcal H\).
If a set of \(j\) tags sums to zero, any \(j-1\)
determine the last, so there are at most
\(\binom n{j-1}/j\) such sets. Singletons and pairs
always have nonzero sums. Charge
\(Z_n=\sum_{j=3}^5\binom n{j-1}c_j/j\)
for any missed stop through five marks.

Every marked composite is \(p f^2\) with \(f>Y\).
The [progression tail](quadratic_line_radius_strip_singular_budget.md)
uses interval Brun–Titchmarsh through \(f=2^{60}\),
48 classes modulo 210 and direct progression counts
above that cutoff. Together with random rejection set
\[
 d_n=Z_n+2^{-128}
   +n\left[\frac{44(1+\epsilon)\,48}{(\mathcal H-120)\log2}
            \left(\frac1{Y^2}+\frac1{210Y}\right)
          +2^{-60}+\epsilon\right].
\]

| Width | Zero-sum debit cap | Total row debit cap |
| ---: | ---: | ---: |
| 1,950,000 | \(1.440\cdot10^{-7}\) | \(1.122\cdot10^{-6}\) |
| 2,097,000 | \(1.743\cdot10^{-7}\) | \(1.226\cdot10^{-6}\) |

### The continuation probability changes the quadratic

Work first with ideal prime marks. Let \(K\) count them
on the current row and \(v\le1/2\) be a lower bound
on success on the remaining independent draws. With
\(s=v/(1-v)\), put
\[
 Q(K)=a_v K-b_v K(K-1),\qquad
 a_v=(5+s)/9,\quad b_v=(2+s)/18 .
\]
At \(K=0\) it vanishes. At \(K=1,\ldots,5\) the
values are
\[
   (5+s)/9,\quad (8+s)/9,\quad 1,\quad
   (8-2s)/9,\quad (5-5s)/9 .
\]
All lie in \([0,1]\). At \(K=6\), \(Q(6)=-s\),
and the quadratic decreases thereafter. Thus
\(v+(1-v)Q(K)\) pays at most the continuation value
on empty rows, at most one on decodable hits, and at
most zero on **every** row with six or more primes.
Missed zero sums through five and composite marks
are covered by the debits. This also accounts for a
false early stop losing the entire continuation.

Starting at \(v=0\), iterate **backward** over the
widths, rounding down on a \(10^{-16}\) grid,
\[
 v\gets v+(1-v)\min_x
   \left[a_v n(1-\epsilon)x
        -b_v n(n-1)(\rho x^2+\epsilon)\right]-d_n.
\]
Minimize at the two endpoints of the same \(x\)
by concavity, and use the upper endpoint in \(Z_n\).
All inputs to the recurrence are below one half.
No independence within a row is required.

| Initial narrower rows | Subsequent wider rows | Lower bound |
| ---: | ---: | ---: |
| 12 | 0 | .498489003578 |
| 0 | 12 | .499048075867 |
| 5 | 6 | .471016193798 |
| 6 | 6 | **.500221582434** |

The old \(K-\binom K2\) bound has negative mean
guarantees of −.01332 and −.02987 at these widths.
The exploratory width search selected a certificate
using mathematical inequalities. All reported floors
use rational bounds, independent of the toy labels.
The estimates are conditional and await independent
review. The other schedules' lower bounds leave their
true success probabilities unresolved.

## Price and finite checks

Use the [polar conversion](quadratic_line_radius_strip_singular_twist.md)
with signed weights \(x_v^u\). The choice \(2^{48}\mid A\)
still removes the terminal unit since
\(J=\lfloor(A-B-5)/(8B)\rfloor<2^{41}\). Share masks
by truncating at the smaller width. Each of the five
possible masks has 21 binary planes. Dense conversion
uses at most \(21(J+1)(1+\operatorname{bits}(J)/2)\)
summed truncated product widths per mask, plus a shared
reciprocal below \(3(J+1)\), splits, joins, dot products,
temporary space and delivery of the underlying vector
for each center. The count measures operand lengths.

| Width | \(J\) cap | Packed bytes per mask | Summed product widths in bits |
| ---: | ---: | ---: | ---: |
| 1,950,000 | 1,901,249,224,290 | 4,990,779,213,764 | 858,414,024,767,387 |
| 2,097,000 | 2,198,703,650,790 | 5,771,597,083,327 | 992,714,698,332,137 |

One direct decoder can tabulate \(P\) powers of
\(\alpha\) and \(P+1\) inverse lookups in 16,777,212
bytes using four-byte entries, then scan at most
10,485,000 field products for the roots after solving
systems of order at most five. The capped plan takes
333,000,192 random bytes and at most 32,670,000
position visits including four rescue answers.
Charge 1 ms per visit and reserve 75 days for the
wheel, CRT, randomness, setup, field tables, decoding,
gap checks, output, verification overhead and retries.
For the [two trace paths](quadratic_line_radius_strip_third.md)
take bit caps \(b=221461890\) on \((N-1)/(4D)\) and
\(f=332192834\) on \((N-1)/12\). At product-to-square
price \(r\) use
\[
  2b+a-1+r(a-1)+\min\{2f,\ a+b+1+r(a+b-2)\}
\]
square equivalents including the independent replay.
Assume 6.6899224 ms per full square and fused linear
operations including the scale through 919.

| Price \(r\) | Proof and replay days | Remaining seconds | Equal seconds per field word | Equal seconds per binary plane |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 90.2289 | 17,227,554 | 1,076,722 | 51,272 |
| 1.5 | 99.2623 | 16,447,063 | 1,027,941 | 48,949 |
| 2 | 101.9671 | 16,213,372 | 1,013,335 | 48,254 |

The acquisition allowance covers every discarded row,
feature and mask construction, arithmetic, transforms,
storage and extraction through delivery of 16 field
words or 336 binary planes. Hardware throughput,
the reserve and acquisition prices remain unmeasured
at the target height. The [direct project model](quadratic_line_deep.md)
remains 252,934–253,125 T4-years. A decisive test is
a direct scalar algorithm for the first geometric twist
that prices every intermediate without expanding a
multi-terabyte mask. The larger widths make explicit
conversion substantially costlier.

The replay verified all 219 subsets through five
of eight tags including empty, both endpoint tests,
and zero-sum sets of sizes three through five. For a
counterexample use the 15 nonzero field words from
1 through 15 multiplied by \(\alpha^{65}\). Their
first five and last ten have identical moments
\((340,5510,780618,1681503,1332514)\). Indeed each
requested power is a product of at most three binary
linear functions on a four-dimensional binary space,
so its full sum vanishes. The first trial at scale
one hit the 151 omitted addresses. Checking successive
powers gave the first wholly included space at 65.
The two new Jacobi sums passed, and both ladders and
an independent quadratic-ring calculation agreed on
1,226 noncube pairs, including 312 prime cases. All
trace-plus-gap verdicts matched trial primality.

For \(B=3^h,\ n=4,6\) take the first four or all
available \(A=1792\bmod2304,\ A=1\bmod35\) in
\([B(2n-1)^2+13,B(2n+1)^2)\). Every label passes
five and seven. Compare the five weighted
\(x^2+4y^2\) odd-representation counts with direct
divisor parity on the same positions. Initial
\(h=7,9\) gave 10 centers, 50 labels, 19 marks
and nine nonzero first words. Fresh \(h=11,13\)
gave 16 centers, 80 labels, 26 marks and 15 nonzero
first words. All 130 field answers agreed and every
set decoded. These checks test arithmetic identities
and supply no target-rate estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_quintet.py
~~~

Four exploratory and two replay runs on the M4 used
.15, .22, .06, .31, .30 and .82 CPU seconds and
.17, .47, .08, .34, .32 and .98 elapsed seconds,
total **1.86 CPU seconds and 2.36 summed wall seconds**,
peak RSS 34,275,328 bytes. No target powers, cloud,
accelerator or training.
