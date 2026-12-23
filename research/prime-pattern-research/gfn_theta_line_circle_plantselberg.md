# Weighted norm lines with small residue imbalance

## Protocol before the arithmetic checks · December 21, 2026

Use the [affine norm lines](gfn_theta_line_circle_plantlines.md)
from the 112-million-bit shift. Choose a probability law on
the parameter before the ordinary content and divisibility
filters. Assume an absolute error at most \(2^{-h}\) against
the uniform residue probability \(1/q\) in every class modulo
q. Let the law use the whole line, with arbitrarily many
separated peaks. Estimate the prime probability per accepted
draw. Charge the same deterministic test and independent
replay. Permit free line selection, free ranking and free
screens when giving a necessary budget.

Try a Selberg square on the split prime roots. Control the
absolute coefficient sum by counting ideals after the actual
wheel. A scalar pilot suggests an upper bound \(.033D/G\)
at every \(D\ge2^{188}\). Require the inverse prime rate to
exceed \(2+\sqrt2\) for \(h\ge373\), and with up to \(2^b\)
extra primes for \(h\ge16(b+8)-11,\ 25\le b\le512\).
Check the same content and screen overlaps as on the
unweighted lines. Include arbitrary sizes of screen primes.

As a concrete fragmented selector use
\(\{j\sqrt2+\theta\}<2^{-r}\). At \(r\ge2\) predict all
hits are isolated. Try to certify imbalance at most
\(64\cdot2^r/\sqrt T\) for a line of T terms whenever
\(2^{-r}\sqrt T\ge32\). Check every small modulus, the
exact weighted square, its expansion and the predicted
coefficient bound by rational arithmetic on two distinct
lines with shifts three and four. Hold out the second
line. Count primes by division on the same screened levels
for every law. Demand a failure of charging just one class
per split modulus and compare the ideal count bound with
literal small counts. Reject any inequality on a counterexample.
One low-priority M4 thread, target below one CPU second,
no large candidates, training, GPU or cloud.

### Refinement before the longer rotation check

The first replay passed all small classes, but its
\(64\cdot2^r/\sqrt T\) upper bound exceeded one there.
Use a rational approximation with denominator through
\(2\lceil\sqrt T\rceil\) and keep the actual block
length in the error. Try replacing 64 by 16. Check
all moduli on a separate 65,536-term line at \(r=2\)
with a different offset. Require discrepancy at most
one quarter. Compute large moduli at once by their
maximum possible class size.

### Acquisition protocol before inverse sampling

Rejection on the whole line costs about \(2^r\)
proposals per rotation hit. Try an exact sampler by
inverting a Pell approximation on a padded arc of
a rational grid. Seek at least one acceptance per
four raw proposals when \(2^{-r}\sqrt T\ge32\),
including \(r=1000000\) by a symbolic bound.
Exhaust the proposal sets for all offsets at
\(r=2,3,4,5\) for lengths 97 and 257, then test
509 and 65,536 separately. Require a counterexample
when dropping the arc padding and count the cost
of the inversion and remaining screen failures.
Use the same CPU budget.

## The weighted ceiling

On any one of the [affine norm lines](gfn_theta_line_circle_plantlines.md#what-choosing-the-line-can-achieve)
let \(w_j\ge0,\ \sum_{j<T}w_j=1\) before further screening.
Use \(Y=2^{25}\) and the actual 112M-shift supply with
no prior exclusions. Allow arbitrary weights, including a
rule informed by every prime label. Require
\[
 \max_a\left|\sum_{j\equiv a\bmod q}w_j-\frac1q\right|
       \le\epsilon=2^{-h} \quad(q\ge1).                         \tag{1}
\]
Large q give \(\max w_j\le\epsilon\) and \(T\ge2^h\).
One can instead assume that length and check (1) only on
the least common multiples in the square below and the
actual moduli in the denominator truncations. In particular
an arbitrary screen can require moduli above \(D^2\).

Take \(h\ge373,\ z=\lfloor(h+3)/2\rfloor,\ D=2^z\).
Remove common coordinate content at will. In the extended
case allow any fixed menu of at most \(2^b\) additional
primes or the chosen zero lines at those primes, with
integer \(25\le b\le512\) and \(h\ge16(b+8)-11\).
Put \(s=1\) without the menu and \(s=.991\cdot25/(b+8)\)
with it. For a fresh draw proportional to the retained
weights, the prime probability is bounded above by
\[
 \boxed{p_*=\frac{1+8(.033)^2/C}{sC},\qquad
 C=.0224\cdot.808\cdot.99998\cdot(z+1.5).}                       \tag{2}
\]
Thus at \(h=373\) without a menu two draws succeed
with probability below .499174. At \(b=80,\ h=1397\)
the bound is .481536. At all 488 minimum menu thresholds
the bound is below .5. The line, weights and menu may
change after a failure if the same ceiling holds at the
next draw conditional on the history.

### The Selberg square

Use the parent notation. The radial and fixed-divisor
cases cannot give primes. The three-term step argument
and the estimates \(|s_{\rm step}|<N_0\) and
\(|s_{\rm step}\Delta^2|/g_0^4<2^{578966843}\)
from the [line proof](gfn_theta_line_circle_plantlines.md#missing-roots-and-common-content-share-a-budget)
still hold at \(T\ge2^{373}\), since the step coordinates
are bounded by the coordinate ranges divided by \(T-1\).
The upper bound on T from the same ranges implies D
is smaller than every level.

At each split prime \(p>Y\) with \(r_p>0\) roots of
the norm polynomial in j, put
\(\rho(p)=r_p,\ g(p)=r_p/p,\ u(p)=r_p/(p-r_p)\),
extended multiplicatively. Take only squarefree products
of these primes. Let
\[
 G=\sum_{d\le D}u(d),\qquad
 \lambda_d=\frac{\operatorname{mobius}(d)}{g(d)G}
               \sum_{d\mid m,\ m\le D}u(m).
\]
Here \(\lambda_1=1\). For prime levels the sum of
\(\lambda_d\) over divisors of the level is one.
Its square majorizes the prime indicator. The ideal
mean of the square under uniform residue frequencies is
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
  =\sum_c\frac{1}{u(c)}
          \left(\sum_{c\mid d}\lambda_d g(d)\right)^2
  =1/G.
\]
Indeed \(1/g((d,e))=\sum_{c\mid(d,e)}1/u(c)\);
Möbius inversion gives the inner sum
\(\operatorname{mobius}(c)u(c)/G\).
For the actual weighted mean, (1) charges at most
\(\epsilon\rho([d,e])\) for each pair before applying
the coefficients, by the Chinese remainder theorem.
Since \(\rho([d,e])\le\rho(d)\rho(e)\), the total
error is at most
\[
 \epsilon\left(\sum_d|\lambda_d|\rho(d)\right)^2.
\]
Summing the exact absolute coefficients first gives
\[
 G\sum_d|\lambda_d|\rho(d)
 =\sum_{m\le D}u(m)\prod_{p\mid m}(1+p)
 \le\sum_{m\le D}\rho(m)\prod_{p\mid m}(1+3/(p-2)).             \tag{3}
\]
The identity uses \(\rho(d)/g(d)=d\). Counting another
copy of all moduli in this error would be redundant.

### A finite bound for the absolute coefficients

Let \(A_Y(x)\) count integral ideals of
\(\mathbb Z[\sqrt2]\) of norm at most x avoiding all
prime ideals over rational primes through Y. Let
\(V_R=\prod(1-1/N\mathfrak p)\) and
\(C_R=\prod(1+1/\sqrt{N\mathfrak p})\)
over the prime ideals through underlying prime R.
Use \(\ell=L(1,\chi_8)\). The [ideal counting estimate](gfn_theta_line_circle_plantcells.md#a-square-supported-on-small-ideals)
for all ideals has main term \(\ell x\) with error at
most \(5\sqrt x\), also valid for \(0<x<1\).

Apply exact inclusion-exclusion through R equal to 64
and the upper Bonferroni truncation of order six on
the remaining prime ideals through Y. This is valid
by first imposing the small exclusions as an indicator.
For a specified product of prime ideals the count of
its multiples is the unrestricted count at x divided
by the product norm in the argument. Define H and J
as the sums of the reciprocal and inverse square root
of the remaining prime ideal norms. Then
\[
 A_Y(x)\le \ell x(V_Y+V_{64}H^7/7!)
      +5\sqrt x\,C_{64}\sum_{j=0}^6 J^j/j! .
\]
The last omitted elementary symmetric sum controls the
main term. The error uses every absolute coefficient.
At small primes the checker counts one ideal of norm
two, two ideals of norm p at split p, and one of norm
\(p^2\) at inert p. This gives \(V_{64}<.213,\ C_{64}<41\).
The [wheel lower bound](gfn_theta_line_circle_plantcells.md#finite-lower-bound-on-g)
gives \(V_Y>.0224\cdot.999986/(.69315\cdot.624)\);
hence \(H\le\log(V_{64}/V_Y)<1.42\). Also
\(J\le2\sum_{3\le n\le Y,\ n\ {\rm odd}}1/\sqrt n
<2\sqrt Y<11586\) by integration. The
[Rosser–Schoenfeld upper product estimate](quadratic_line_radius_strip_square_budget.md#one-wheel-parameter-for-the-whole-calculation)
and the [real character product](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
give
\[
 \ell V_Y<
 \frac{1}{1.781(25\cdot.69314)(1-1/(2(25\cdot.69314)^2))}
 <.0325.
\]

Expand the last product of (3) over \(k\mid m\). For
each k bound the remaining sum over \(m/k\) by
\(A_Y(D/k)\), since at most two ideal orientations
per split prime are available. The bulk coefficient
is thereby multiplied by at most
\(\prod_{p>Y}(1+6/[p(p-2)])\le\exp(6/(Y-2))\).
The square-root coefficient is multiplied by at most
\(\prod_{p>Y}(1+6/[\sqrt p(p-2)])\le\exp(13/\sqrt Y)\).
Both follow by summing over integers. Use
\(e^t\le1/(1-t)\) here and \(\sqrt D\ge2^{94}\).
The [rational calculation](gfn_theta_line_circle_plantselberg.py)
bounds the right side of (3) divided by D by
.032841882, proving the claimed .033.

### The screened denominator

The weighted prime numerator is at most
\(G^{-1}(1+8(.033)^2/G)\) because
\(\epsilon D^2\le8\). Write B for the product of
the common-content survival factors on the line.
The [ideal harmonic lower bound and missing-root
charge](gfn_theta_line_circle_plantlines.md#large-sieve-over-the-parameter)
give
\[
 GB\ge .0224\cdot.808\cdot.999986(1-1/Y)(z+1.5).
\]
The same proof uses only \(z\ge188\) and the step
bounds verified above.

For the common-content filter the order-nine lower
truncation costs at most \(.4^{10}/10!+2^{216-h}\)
in weighted mass, by (1). This is below \(10^{-9}B\),
since \(B>.6\). With the optional menu combine the
overlapping zero residues first. The [order-15
bound](gfn_theta_line_circle_plantlines.md#uniform-bound-after-all-those-screens)
now costs at most
\[
 3.45^{16}/16!+2^{15(b+2)-h}
 \le3.45^{16}/16!+2^{-112}<.000020.
\]
The product is at least \(B\cdot25e^{-.0082}/(b+8)\).
After subtraction the mass exceeds \(sB\). Oversized
primes may remove prime labels, which only lowers the
numerator. Thus G times the retained mass exceeds sC
and \(G>C\), proving (2).

## A fragmented rule on an explicit line

At the first rank in the [full supply](gfn_theta_line_circle_plant.md#generating-the-point-first)
set \(y=2\). Take x through the interval
\([\sqrt{N_0+8},\sqrt{N_{\rm last}+8}]\) with step
\(L=6\cdot2^{112000000}P\) and residues
\[
 x=3\bmod P,\qquad x=1\bmod3,\qquad
 x=3+2^{112000000-1}\bmod2^{112000000+1}.
\]
Then \(x^2-8=N_0\bmod L\), with x odd, so all points
are primitive. The level range exceeds \(2^{332192808-27}\).
Rationalizing the endpoints costs less than
\(2^{166096420}\) and \(L<2^{160403000}\), so one
may take the first \(T=2^{5600000}\) terms. They
are distinct levels with at least 100 million digits
and no prime factors through Y.

Keep an index j precisely when
\(\{j\sqrt2+\theta\}<\beta=2^{-r}\), \(r\ge2\).
No two consecutive indices qualify, since
\(\|\sqrt2\|>1/4\). For the uniform distribution
on hits, where \(\beta\sqrt T\ge32\), the error in
(1) is at most
\[
                      16/(\beta\sqrt T).                       \tag{4}
\]
Indeed, within any index class modulo q, let n be
the number of terms before applying the filter.
For \(q>\sqrt T\), \(n\le\sqrt T+1\). Otherwise
put \(M=2\lceil\sqrt T\rceil\) and approximate
\(q\sqrt2\) by a reduced \(a/v\) with \(1\le v\le M\),
error at most \(1/(vM)\), by the pigeonhole principle.
The difference of squares gives
\(|vq\sqrt2-a|\ge1/(4vq)\), implying
\(v\ge M/(4q)\). Break the progression into blocks
of length v, starting the rational rotation at the
actual first point of each block. Its equally spaced
grid differs from the true rotation by at most \(1/M\)
in circular distance. Enlarging and shrinking the
target arc by \(1/M\) on both ends gives block count
error at most \(1+2v/M\).

The total error about \(\beta n\) is at most
\[
 n/v+2n/M+v\le 5\sqrt T+5\le6\sqrt T.
\]
This also covers the large q case. The count on
the whole line is at least \(\beta T-6\sqrt T\).
Since \(|n-T/q|\le1\), the discrepancy for a single
residue after normalizing by the hits is at most
\((12\sqrt T+1)/(\beta T-6\sqrt T)\), proving (4).

### Exact acquisition by a rational grid

Use an integer offset \(0\le c<2^r\) with
\(\theta=c/2^r\). Put \(K=2^r\). Find the first
\[
 (1+\sqrt2)^m=A+V\sqrt2,\qquad V\ge T .
\]
Then \(V<3T\), \(A^2-2V^2=\sigma=\pm1\) and
\(|\sqrt2-A/V|<1/V^2\). In particular A is invertible
modulo V with inverse \(\sigma A\). Draw u uniformly
from the consecutive integers in
\[
            -1-Vc/K\le u\le 1+V(1-c)/K .
\]
Take \(j=\sigma A u\bmod V\). Reject if \(j\ge T\).
With \(k=(Aj-u)/V\), check
\[
        Kk-c \le K j\sqrt2 < Kk-c+1
\]
by signed integer comparisons and squaring.
For a true hit choose \(k=\lfloor j\sqrt2+\theta\rfloor\).
Then \(u=Aj-kV\) lies within the padded interval
because the approximation moves the rotation by
less than \(1/V\). Its width is less than V, so
each hit occurs exactly once. The test also implies
membership in the target arc. The acceptance is at
least
\[
 \frac{\beta T-6\sqrt T}{3\beta T+3}>\frac14
 \quad\text{if }\beta\sqrt T\ge32 .
\]
This replaces roughly \(2^r\) uniform line proposals
per mask hit by fewer than four. At the physical
length and \(r=1000000\), raw rejection requires
more than \(2^{999999}\) proposals on average by
the two-sided count. This is a reduction in expected
proposals for a specified distribution. The test
ceilings below still apply to that distribution.

The setup can binary-search the power m up to
\(\lceil\log_2 T\rceil+1\) using repeated squaring,
because the denominators at least double. This uses
\(O((\log\log T)^2)\) large ring operations. Per
proposal charge a uniform draw, multiplication and
reduction by V, an exact quotient, the comparisons
and squares. Also charge line construction, any
additional sieve, all rejects, rebuilding N and
the original proof and audit. The short recurrence
in the checker is for its small grids only.

For this primitive line \(B=1\). With \(b=80\)
the acceptance after any allowed screen exceeds
\(.991\cdot25/(4\cdot88)\). Cap at 355 proposals
per required attempt without extra primes, or
1,261 with them. The chance of shortage per attempt
is below \(2^{-128}\) by \((1-p)^a\le e^{-pa}\).
Use the range bit length plus 192 fair bits per
draw and abort on the last incomplete period.
There are fewer than \(2^{25}\) draws even at
the largest below-listed quota. The union of all
shortage and incomplete-period risks is below
\(2^{-112}\).

## Necessary proof budgets

Use the [same generic tariff](gfn_theta_line_circle_cofactor.md)
of 7,390,834.534344016 seconds per deterministic
base-three attempt and another equal independent
replay, with 75 days of reserves. Grant the new
selection and raw generation zero incremental
seconds and ignore all failure debits to give a
necessary budget. For the actual campaign every
extra cost above that allowance increases it.
Equation (4) permits \(h=2800000-r-4\). The inverse
prime ceilings and trial counts use (2) and
\(\lceil\log(.5)/\log(1-p_*)\rceil\).

| r | Extra menu | Inverse prime ceiling, rounded | Necessary trials for 50% | T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 2 | None | 25,338.355 | 17,563 | 4,113.718970 |
| 2 | \(2^{80}\) | 7,133.611 | 4,945 | 1,158.565531 |
| 1,000,000 | \(2^{80}\) | 4,585.896 | 3,179 | 744.965835 |

These bounds allow an unusually favorable line.
They supply no positive lower bound on its number
of primes. For the two minimum h cases following
(2) three tests and one replay already require
1.142144 T4-years. Sharper selection must introduce
substantial bias on at least one of the relevant
residue classes, or violate a different hypothesis
of the bound.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantselberg.py
~~~

The [checker](gfn_theta_line_circle_plantselberg.py)
compared 768 small ideal coefficients to the divisor
identity. The split-root squares used 16 and 20
denominators, giving 118 and 191 distinct expanded
moduli. The direct weighted sums agreed with the
expanded squares and all prime indicators were
majorized. Charging only a single residue in each
modulus failed 12 and 4 times.

Both toy lines use \(y=2\) and the same x congruences
at smaller shifts, with wider level ranges. The
shift-three line at step 240 used x from 823 to
28,663, and the shift-four transfer at step 3,360
used x from 42,283 to 196,843. Compare all slots
and the two rules \((r,c)=(2,0),(3,2)\). The common
screen removes factors 7, 17, 23, 31 and 41 outside
the wheel. Trial division gives the following counts
in the same order on each line.

| Step | Before extra screen | After extra screen | Primes |
| ---: | ---: | ---: | ---: |
| 240 | 117 / 31 / 15 | 58 / 17 / 7 | 23 / 8 / 3 |
| 3,360 | 47 / 13 / 6 | 34 / 9 / 3 | 13 / 4 / 0 |

The small samples test arithmetic only. No learned
ranking or empirical prime-rate extrapolation was
used. The rotation replay covered 505,701 small
classes. At length 65,536 and \((r,c)=(2,3)\)
there were 16,385 isolated hits. The largest error
through modulus 256 was .004925 rounded up. All
higher moduli had error below .015625 by the
maximum possible class size. The 184 inverse grids
exhausted 44,520 proposals and recovered all
34,175 hits without duplicates. Removing the
padding missed two.

The final run used .26 CPU / .28 elapsed seconds
on the M4, peak 24,969,216 bytes. The scalar pilot
and three runs totaled .62 CPU / .69 elapsed.
Independent review of the whole weighted argument
is pending. There is no measured campaign saving,
0% and 1.0000×. Retain the [matched projection](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 / 113,828.111210 T4-years.
