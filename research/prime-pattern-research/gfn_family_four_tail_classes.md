# Does avoiding common late divisor classes improve discovery odds?

## Protocol before the finite checks · December 24, 2026

In the fourth-power grid, two positive inputs $a,b<2^{40}$
are related at a progression prime $q$ when $a^D=b^D\bmod q$,
where $D=4N$ and $N=2^{21}$. If one is struck by q the other
must be too. A list might benefit from avoiding such pairs,
even when their individual chances look identical.

Compare two explicit models on a fixed intended list, chosen
with all earlier information. In the first, keep every actual
class equality at each later q and the actual quadratic sign
of every row. Choose one uniformly random compatible class at
that q. Use independent draws across q and independent terminal
thinning by row. In the second use independent strikes by row
at the same individual rates. The [earlier dependence study](gfn_prime_dependence.md)
bounded a different joint law with small pairwise strike
probabilities. Here a coincident pair can be struck together
with the full marginal probability.

* Bound the absolute change in the chance of at least one
  winner and in the **entire distribution** of binary outcomes
  by replacing each q once. Charge a pair only if both rows
  pass every other gate. Bound the exceptional primes for a
  fixed pair by the size of $a^D-b^D$. Use no list-size factor
  beyond the sum of marginal probabilities. Test total means
  .75 and 2 at depths 40, 64, 80 and 84.4375 bits. Use exact
  rational bounds and permit unequal end depths. Retire this
  source of ranking gain if the full-law bound is below
  $10^{-9}$ at 84.4375 bits and mean two, even giving all
  overlap information for free. Test the size and distinctness
  assumptions from the public supply records.
* Independently enumerate small laws at $N=2,4$ using the first
  three primes $2Dk+1$ with $k\ge3$. For each power use the
  first eight odd positive integers coprime to three, replacing
  the last with a larger representative congruent to the first
  compatible one modulo the first q if needed to force an
  alias. Use all nonempty subsets. Check actual root cosets by
  direct enumeration. Compare exact no-winner probabilities
  and total variation with the replacement inequalities.
  Test a broken independence assumption and a duplicate.
  No fit, prime labels, deep screens, device allocation or
  change to the marginal probability model. Single low-priority
  M4 thread with standard-library arithmetic.

### Refinement before enumeration

Use independent fair terminal coins in the two exact tests.
Compare the entire winning mask by total variation, half
the sum of absolute mass differences. Use the same marginal
probability for every row under both models. For each pair
let A be the product of $k/(k-1)$ at shared classes and C the
sum of $1/(k-1)^2$ at distinct jointly eligible classes.
Check the pair charges $A-1$ for loss and $AC$ for gain
weighted by the product of final marginals. Test twice the
sum of both charges as the full distribution bound.
For the large case, distinct exceptional k give the telescoping
bound $A\le (K+m-1)/(K-1)$ at m exceptional primes. This works
even if $m\ge K$. Use the [published sorted census](gfn_family_four_even_census.md#what-the-two-cpu-searches-found)
and its independently checked endpoints and digest.

### Follow-up after the four fixed depths

At mean two the total variation bound fell from a vacuous
one through 40 bits to about $1.02\cdot10^{-11}$ at 84.4375.
Find the first sixteenth-bit cut from 40 through 85 that
certifies less than $10^{-9}$ at both means. Check adjacent
cuts and monotonicity. This locates the range where a real
collision-aware strategy would need a different explanation.
Replace the algebraic duplicate and reused-draw checks with
explicit strike masks on the first finite prime.

## A bound on the full outcome distribution

In this model, shared divisors beyond the 84.4375-bit cut
alter the probability of **any event determined by the binary
outcomes** by less than $1.019\cdot10^{-11}$ at mean at most
two. This covers any ordering on a frozen list and any rule
that sees prior binary results. The forecast still depends on
assumptions about the individual prime rates and independence
between different q. Actual residue targets are deterministic.

For $P=(4z^4)^N+1$, $D=4N$, a prime $q=1+2Dk$ hits a nonzero
residue exactly when $z^D=-4^{-N}$ modulo q. The nonzero
D-th powers form a group of size $2k$. The target lies in
this group since $-1$ is a D-th power and 2 is a square.
Raising a power to k gives the Legendre sign of z. Thus
the compatible sign selects k classes, each of size D.
A uniform choice among them strikes each eligible row with
probability $a=1/k$. A pair in the same class is struck
together with probability a. Distinct classes are mutually
exclusive. At $N=2,q=2753$, the compatible inputs 29 and 35
both give 2540 and $k=172$. The [independent audit](gfn_family_four_tail_classes_audit.md)
therefore finds a local joint probability greater than
$169/k^2$, a bound used for a different model.

Start with independent strikes, then restore each q in turn.
Condition on the results of all other gates, including independent
row-specific terminal coins. Only rows still alive and active
at q can change. Write $p_i$ for the final marginal survival
of row i, including every gate. For pair i,j define

$$
A_{ij}=\prod_{\text{same class}}\frac{k}{k-1},\qquad
C_{ij}=\sum_{\text{distinct classes}}\frac1{(k-1)^2}.
$$

Both expressions include only gates active and compatible for
both rows. Write $A_{ij}^{<q}$ for the same product on gates
already replaced. At a common active compatible gate the
chance the pair survived everything else is bounded by

$$
\frac{p_i p_j}{(1-a)^2}A_{ij}^{<q}.
$$

Indeed previously restored shared classes multiply the
joint-to-independent survival ratio by $1/(1-a)$, while
distinct classes multiply it by $(1-2a)/(1-a)^2\le1$.

At a single gate couple the rows in each occupied class by
one shared Bernoulli strike, independent between classes.
The probability of any change is at most $2a(1-a)$ per
same-class pair by the union bound on disagreements. Then
replace independent class strikes by a common draw over k
slots. For h occupied classes the new law has gained mass only
on singleton strikes. Total variation for that replacement is

$$
ha[1-(1-a)^{h-1}]\le h(h-1)a^2.
$$

There are at least $\binom h2$ distinct-class row pairs.
Charge $2a^2$ per such pair. Marginalizing the conditioning
and summing over gates telescopes the shared charges since
$A^{<q}a/(1-a)$ is the increment of A at a shared gate.
For distinct charges use $A^{<q}\le A$. Thus

$$
d_{\rm TV}\le 2\sum_{i<j} p_i p_j
\left(A_{ij}-1 + A_{ij}C_{ij}\right).
$$

For the event of at least one winner the loss is bounded
by the first term without the 2 and the gain by the second
without the 2. Conditional on all other gates, no winner
requires striking all the remaining rows. For r compatible
rows in one class the probability increase is
$a-a^r\le\binom r2 a(1-a)$. For r rows spanning multiple
classes the decrease is $a^r\le a^2$ and there is at least
one distinct-class pair. Empty, singleton or ineligible
cases have zero difference. The independent audit gives a
second proof via two extremal laws and a tighter gain bound
when k can accommodate the entire list.

## How many primes can make the same pair coincide?

Use the [published census](gfn_family_four_even_census.md#what-the-two-cpu-searches-found)
of 4,093,353 distinct z from 589,415,146,570 through
640,079,089,663. Both original calculations obtained the same
ordered bytes with SHA-256
~~~
ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c
~~~
The proof only needs $0<z_i<2^{40}$ and distinctness. A
common-class q divides $z_i^D-z_j^D$. With $D=2^{23}$ split
this difference into $z_i-z_j$ and the 23 sums
$z_i^{2^s}+z_j^{2^s}$ for $s=0,\ldots,22$. Above $2^b$
for $b\ge40$ the difference factor is too small. There are
at most

$$
m=\min\left(\left\lfloor 40D/b\right\rfloor,
\sum_{s=0}^{22}\left\lfloor(40\cdot2^s+1)/b\right\rfloor\right)
$$

distinct common primes for any pair. Let K be the smallest
integer with $1+2^{24}K>2^b$. Even filling every consecutive
integer starting there, the product telescopes to

$$
A_{ij}\le\prod_{k=K}^{K+m-1}\frac{k}{k-1}
=1+\frac{m}{K-1},\qquad C_{ij}\le\frac1{K-2}.
$$

At the target cut, K is 1,561,350,342,796,650,841 and m is
3,973,864. Use $\sum_{i<j}p_ip_j\le\lambda^2/2$ at
$\lambda=\sum_i p_i$ on **each** intended list. As a
scenario, capping each rate at
$1.781072417990198\cdot84.4375/332192639$ gives sums
below .700527 for 1,547,383 tests and 1.853132 even for
all 4,093,353 records. The [height model](gfn_family_join_height.md)
uses a related rate as a conditional floor. The stated caps
here specify scenarios and require their own calibration.

| Depth | Full-law bound at mean .75 | Full-law bound at mean 2 |
| ---: | ---: | ---: |
| 40 | 1 | 1 |
| 64 | $2.683\cdot10^{-6}$ | $1.908\cdot10^{-5}$ |
| 80 | $3.275\cdot10^{-11}$ | $2.329\cdot10^{-10}$ |
| 84.4375 | $1.432\cdot10^{-12}$ | $1.019\cdot10^{-11}$ |

Values round upward. For at least one winner at .75 the
loss is below $7.159\cdot10^{-13}$ and gain below
$1.802\cdot10^{-19}$. At equal independent success, even
selecting between two intended lists with both overlap
patterns supplied free can change this chance by less than
$7.159\cdot10^{-13}$. A ranking using prior binary failures
and stopping at success has one fixed all-failure trajectory
conditional on its own random seed. Access to realized future
strike classes or to correlated terminal information would
change the model.

Exact arithmetic checked all 721 sixteenth-bit cuts. At
mean .75 the first full-law bound below $10^{-9}$ occurs at
75.1875 bits, falling from $1.02313\cdot10^{-9}$ to
$9.78933\cdot10^{-10}$. At mean two it occurs at 77.9375,
falling from $1.04333\cdot10^{-9}$ to $9.98292\cdot10^{-10}$.
The bound was nonincreasing at both means. At the earlier
40-bit census it gives no useful constraint on dependence.

## Exact checks and cost

The [mask enumeration](gfn_family_four_tail_classes.py) formed
every compatible power class directly from all nonzero residues.
Multiplication by $4^N$ identified the actual root class and
its sign. Each shared draw struck the corresponding row mask.
The enumeration used every combination of classes and all 256
independent fair terminal masks. It reconstructed the independent
law from the resulting single-row probabilities and projected
both laws onto every nonempty sublist. All 510 full-distribution
and one-winner checks passed.

| N | q | Inputs z | Losses / ties / gains | Largest actual TV |
| ---: | --- | --- | ---: | ---: |
| 2 | 97, 113, 193 | 1,5,7,11,13,17,19,23 | 78 / 19 / 158 | .06884528 |
| 4 | 97, 193, 257 | 1,5,7,11,13,17,19,98 | 84 / 23 / 148 | .11652798 |

A duplicated input produced only joint strikes or no strike.
Reusing a draw changed the survival of a single row, invalidating
any bound based only on distinct pairs. The [second enumeration](gfn_family_four_tail_classes_audit.py)
checked 512 combinations of sublists and gate subsets with
unequal terminal probabilities and a separate sign calculation.
These are exact finite laws. They contain no observed prime labels
and supply no estimate of the true frequency of primes.

~~~sh
nice -n 19 python3 -B gfn_family_four_tail_classes.py
nice -n 19 python3 -B gfn_family_four_tail_classes_audit.py
~~~

Low-priority M4 thread. Initial census .09 CPU / .14 wall
seconds, final .14 / .23, independent .04 / .05, peak
18,661,376 bytes. No GPU or cloud work. Retire ranking by
late common-class avoidance under these assumptions. With
zero tests removed, full proof, retry, independent replay
and screening costs give 0% credited saving and 1× speed.
The next direct test is to measure class multiplicities
on released shallow screens, where the uniform size bound
is vacuous. Use the actual shared-power join to charge
the cost of building the feature.
