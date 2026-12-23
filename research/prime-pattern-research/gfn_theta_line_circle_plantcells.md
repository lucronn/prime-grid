# Prime incidence in a selected real norm residue class

## Protocol before the replay · December 21, 2026

On the [planted 112M-shift records](gfn_theta_line_circle_plant.md),
allow the rule to choose a rank, both coordinate residues
modulo the entire progression step times an additional m,
and a sector cut by two rays and two norm levels. Sample
uniformly inside that cell, with or without removing common
content. Give the rule every label in advance to choose its
cells. Predict that at most one in 120,000 records can be
prime in any complete step class, and at most one in 100,000
with a million extra modulus bits and a sector of at least
\(2^{-100000}\) times the reference square. Try to exclude
a one-year campaign even at a combined 5,691,000 bits of
extra modulus and area loss. Count fresh uniform draws and
charge proof and independent replay at the same tariff.

Use a Selberg square on prime ideals in the real quadratic
ring. Check the exact mean, bound each lattice error, and
compress the harmonic ideal sum to its squarefree support.
Verify by enumerating prime ideals, integer points, common
content and prime labels on a small complete shift-three
panel, then on disjoint larger shift-four cells. Compare
matched rows only. Require examples where dropping a split
orientation or an inert prime square gives an incorrect
local count. Reject a universal inequality on one admissible
counterexample. Check the hypotheses of the prime-element
theorem separately. One low-priority local thread, aim under
one CPU second, no training, GPU, cloud or physical labels.

## The finite experiment

Use the [actual levels and cone](gfn_theta_line_circle_plant.md).
At any rank \(k=3i-2\), let
\[
 X=2^{166096418},\quad L=6Fk<2^{160403000},\quad
 N_j=N_0+jL,\quad 0\le j<W .
\]
Here \(F=2^{112000000}\prod_{5\le p\le Y}p,\ Y=2^{25}\),
and every prime dividing k is already in the wheel.
Choose **both** coordinate residues \(\alpha=(x,y)\bmod Q\)
where \(Q=Lm,\ 1\le m\le 2^b\). Require their norm to be
\(N_0\bmod L\). A nonunit class modulo Q cannot contain
a prime norm because \(Q<N_0\). In \(0<2y<x\) choose a
region between two rays and two norm levels inside
\([N_0,N_{W-1}]\), of ordinary xy area \(A\ge 2^{-u}X^2\).
Boundaries can be open or closed. For the full region
take \(u=60\). Indeed the range of levels exceeds
\(2^{332192808-27}\) since the start endpoints cost at
most two steps, and its area is the range times
\(\ell/2\), where
\(\ell=L(1,\chi_8)=\log(1+\sqrt2)/\sqrt2>.623\).

Sample uniformly among records in the cell or among its
primitive records. One prime level supplies one record.
The following bounds apply even to an oracle choosing
the cell with the highest actual prime rate. The final
row simultaneously bounds every \(b+u\le5691000\).

| Extra bits b | Area loss u | Prime fraction below | Draws needed for 50% | T4-years at the proof tariff |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 60 | 1/127,522 | 88,392 | 20,701.970904 |
| 1,000,000 | 100,000 | 1/102,638 | 71,143 | 16,662.230718 |
| 5,000,000 | 100,000 | 1/13,127 | 9,099 | 2,131.438204 |
| 5,600,000 | 91,000 | 1/47 | 33 | 8.168187 |
| Any | Combined cap | 1/47 | 33 | 8.168187 |

These are necessary budgets derived from upper bounds,
with zero generation, acquisition, training, inference
or retry cost. The cells may change after every failure.
At each attempt the draw must be fresh and uniform
conditional on the chosen cell and previous history.
Nonnegative mixtures of these laws are included. If the
cap is \(1/T\), induction gives failure probability at
least \((1-1/T)^n\) in n attempts, regardless of the
dependence among actual labels. Use the unadjusted 50%
threshold, a 75-day reserve, 7,390,834.534344016 seconds
per full test and one equal independent replay, under the
[generic price](gfn_theta_line_circle_cofactor.md).
Extra costs or reliability debits only tighten this
obstruction. The nominal raw model gives the first two
upper multiples 58.7801 and 73.0310 to four decimals.
These are ceilings relative to a modeled rate. The theorem
requires no positive lower bound on actual prime incidence.
It allows arbitrary weighting by the two *residues*.
Selection using further information inside a cell,
including selection of a single lift, needs its own bound.

## Counting ideal multiples

Write \(O=\mathbb Z[\sqrt2]\), \(H=X/Q,\ B=A/Q^2\).
For an integral ideal J of norm h prime to Q, the selected
class satisfying \(x+y\sqrt2\in J\) is one translate of
QJ by the Chinese remainder theorem. Its population differs
from \(B/h\) by at most
\[
                    1024(H/\sqrt h+1).                         \tag{1}
\]
Indeed O is norm Euclidean by nearest-integer rounding
of both coefficients, giving absolute remainder norm
ratio at most \(1/2\). Multiply a generator by a power
of \(1+\sqrt2\) to put the absolute embedding ratio in
\([(1+\sqrt2)^{-1},1+\sqrt2]\). Each absolute embedding is
then below \(2\sqrt h\). For the resulting generator
\(a+c\sqrt2\) the vectors \((a,c),(2c,a)\) have lengths
at most \(\sqrt{6h},\sqrt{12h}\). A centered fundamental
tile of QJ has radius at most \(r=4Q\sqrt h\).
The difference between the area and the union of the
counted tiles is confined to the boundary tube of radius r.
The four monotone arcs each have length below \(3X\),
since \(x<\sqrt2 X,\ y<X/\sqrt2\). Cover their tube by
at most \(12X/r+4\) disks of radius \(2r\) by sampling at
arclength r beginning at one endpoint. Divide by the
tile area \(Q^2h\) to get (1).

For the primitive denominator discard common primes.
Any such p is above Y and coprime to Q for a unit class.
For \(p\le 2H\) apply the same tile bound with modulus
pQ, adding at most
\[
            B/Y+1024H(3+\log(2H))
\]
over all p. For \(p>2H\), each admissible x has fewer
than \(2^{28}\) distinct prime divisors and each allows
at most one y because \(pQ>2X\). There are at most
\(2H+1\) choices of x. Together with (1) at \(J=O\),
this leaves at least \(B(1-1/Y)-2^{42}H\) records.

## A square supported on small ideals

Set \(z=5693418-b-u-256,\ D=2^z\). The table always has
\(z\ge2162,\ H\ge2^{z+u+256}\). Use the squarefree
integral ideals I prime to Q of norm \(n_I\le D\), with
\[
 \phi(I)=\prod_{\mathfrak p\mid I}(n_{\mathfrak p}-1),\quad
 G=\sum_I1/\phi(I),\qquad
 \lambda_I=\frac{\mu(I)n_I}{G}\sum_{I\mid J}\frac1{\phi(J)}.
\]
All sums here use that support. Then \(\lambda_O=1\)
and \(|\lambda_I|\le1\). Indeed for each \(J=IK\) retain
every \((I'K)\) with \(I'\mid I\) in G. Together these
terms contribute \(n_I/\phi(J)\), with no overlap across K.
The square of the sum of \(\lambda_I\) over ideals dividing
the point majorizes the prime indicator, since each prime
norm exceeds D. Its mean term is
\[
 \sum_{I,J}\frac{\lambda_I\lambda_J}{n_{[I,J]}}
 =\sum_C\phi(C)\left(\sum_{C\mid I}\frac{\lambda_I}{n_I}\right)^2
 =1/G .
\]
Use \(\sum_{C\mid(I,J)}\phi(C)=n_{(I,J)}\) and Möbius
inversion, giving the inner sum \(\mu(C)/(G\phi(C))\).
The two primes above a split rational prime are distinct
in this calculation. An inert rational prime supplies one
ideal of squared norm.

The number \(a(t)\) of ideals of norm at most t is
\(\sum_{dm\le t}\chi_8(d)\) by the three splitting types.
It differs from \(\ell t\) by at most \(5\sqrt t\).
For \(d\le\sqrt t\) round the m count at cost \(\sqrt t\),
then extend the harmonic character sum at cost at most
\(2\sqrt t\) by partial summation. For larger d sum
first over \(m\le\sqrt t\) and bound each character interval
by two. In particular \(a(t)\le6t\). Partial summation gives
\(\sum_{n_I\le t}n_I^{-1/2}\le12\sqrt t\) and
\(\sum_I n_I^{-3/2}\le18\) on unrestricted ideals.
Writing C for the gcd of a pair and dropping all
coprimality conditions gives
\[
 \sum_{I,J} n_{[I,J]}^{-1/2}
 \le\sum_{n_C\le D}n_C^{-1/2}(12\sqrt{D/n_C})^2
 \le2592D .
\]
Thus (1) costs at most \(1024(2592HD+36D^2)<2^{22}HD\)
in the square. Since \(B\ge2^{-u}H^2\), this is below
\(2^{-200}B\). The same relative margin covers the
primitive denominator error.

## Finite lower bound on G

Every ideal coprime to Q of norm at most D has a radical
in the support. Summing reciprocal norms of *all* ideals
with a fixed radical I gives exactly \(1/\phi(I)\).
The coprime harmonic sum therefore lies below G.
Strip the primes dividing Q from the unrestricted harmonic
sum and bound their geometric series without a cutoff.
Writing \(V_Q=\prod_{\mathfrak p\mid Q}(1-1/n_{\mathfrak p})\),
partial summation using \(a(t)\ge\ell t-5\sqrt t\) gives
\[
 G\ge V_Q\sum_{n_J\le D}1/n_J
 \ge V_Q(\ell\log D-10)
 >V_Q\ell(\log 2)(z-25).
\]
For L the [wheel product](gfn_theta_line_circle_cofactor.md#bounding-the-number-of-surviving-composites)
gives \((\log 2)\prod_{p\le Y}(1-1/p)>.0224\).
The [real character product](gfn_theta_line_circle_plant.md)
gives \(\ell\prod_{p\le Y}(1-\chi_8(p)/p)>.999986\).
Together they give a lower bound for \(V_L\ell\log 2\).
Every new rational prime of m exceeds Y. At most \(b/25\)
occur, each costing at most \(2/Y\) in relative loss by
the union bound. Hence we can take
\[
 T=\left\lfloor.0224\,(z-25)\cdot.99998
                \left(1-\frac{2b}{25Y}\right)\right\rfloor .
\]
The smaller decimal absorbs the factor \(1-1/Y\) and both
\(2^{-200}\) errors in the ratio of the numerator and
denominator. For the last row use \(b=5691000\) in the
new-prime loss and \(z=2162\) throughout. The
[checker](gfn_theta_line_circle_plantcells.py) uses
rational arithmetic including both logarithm cutoffs.

## Fixed moduli and the size restriction

For any **fixed** Q and unit coordinate class, every
fixed open subcone inside \(0<2y<x\) contains arbitrarily
large prime norms in that class. Dilate an open box
strictly inside the cone. The embeddings are positive,
the box has area proportional to the square of its scale,
and the main term dominates the error by
[Mitsui's theorem as stated by Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816v3#page=2).
An inert prime element with positive embeddings has the
form \(p(3+2\sqrt2)^j\). Its slope is zero, negative,
or at least \(2/3\), outside the cone. The ramified prime
has bounded norm. Thus no extra unit class or fixed open
angle can be discarded universally on unbounded dilates.

For the actual progression \(N(QO)=Q^2>2^{320805838}\)
already at the smallest rank. Both embeddings fit
\(X'=2^{166096420}\). Even replacing the required
constant greater than one by one in
[Kai, Theorem 3.1.1](https://arxiv.org/pdf/2209.11816v3#page=10)
would require \(\log_2 N(QO)<\sqrt{2\log_2 X'/\log 2}<21892\).
The fixed-power formulation in Theorem 1.2.1 has
exponent-dependent implicit constants with no usable
positivity guarantee here. The finite upper bound above
uses neither theorem and gives no lower bound for the
number of prime levels.

## Reproduction

Run the following command on one M4 core.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantcells.py
~~~

The shift-three panel used step 48, norm 41 modulo 48,
and \(256^2\le N<512^2\). Every one of 1,047 trial-division
primes among 4,096 levels occurred exactly once in 3,403
records. There were 293 common-content records. A second
view of the same panel used \(Q=336,\ x>3y\), retaining
1,455 unit records with 617 primes. The shift-four transfer
used step 480, norm 401 modulo 480, \(1024^2\le N<1536^2\).
Its 2,731 levels gave 2,725 records and 698 primes, each
once. In 149 records common content included a prime above
the large-divisor cutoff. The square and its expansion
agreed in all 3,107 occupied cells. All 183,719 translated
ideal counts passed the discrepancy test. Dropping a split
orientation missed 74 local zeros and omitting inert squares
missed seven on complete residues at primes through 37.
These are exhaustive arithmetic controls, with overlapping
views kept together and no fitted rankings. The prime
labels and ideal membership used separate computations.
The finite proof has no independent target-scale replay.

The final M4 run used .55 CPU / .58 wall seconds, peak
22,396,928 bytes. Including the pilot, 1.25 CPU / 1.45
wall seconds. No measured time saving, 0% and 1.0000×.
Keep the [matched estimate](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 / 113,828.111210 T4-years. A finer
selector must explain how it acquires information about
the remaining lifts and survives equal ordinary sieving.
