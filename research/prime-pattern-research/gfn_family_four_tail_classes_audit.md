# Independent audit of the shared-residue model

## Protocol · December 24, 2026

Fix distinct positive $z<2^{40}$ and a finite tail of progression
primes above $2^{84.4375}$. Hold quadratic compatibility, the intended
list and row-specific gate cutoffs fixed. At each prime draw uniformly
from the compatible classes of $z^D$ and strike the whole class. Use
independent draws across primes and independent terminal coins for the
rows. The control strikes each compatible row independently with the
same probability.

I predict that for $\lambda\le 0.75$ the drop in the probability of
at least one survivor is less than $10^{-12}$, and for $\lambda\le2$
it is less than $6\cdot10^{-12}$. Here $\lambda$ is the expected
number of surviving rows. Test upper and lower comparisons by exact
enumeration at degree eight, including unequal terminal probabilities
and all subsets of a six-row list. Seek a collision contradicting the
old $169/k^2$ local bound at $k>169$. Reject on a single violated
inequality or failed threshold. Use one low-priority host thread and
less than one CPU second. No search labels or deep screens enter.

## What changes when the actual classes coincide

For $P=(4z^4)^N+1$, set $D=4N=2^{23}$ and $q=2Dk+1$ prime.
The image of $z\mapsto z^D$ on the nonzero residues has order $2k$.
In that image, raising to k separates the two signs. The target
$-4^{-N}$ belongs to the image because 2 has a square root modulo q
and $-1$ is a D-th power. Thus the compatible classes are the k values
with the same k-th power as this target. If two compatible inputs have
equal D-th powers, their strike probability together is $1/k$.

The [earlier calculation](gfn_prime_dependence.md) randomizes different
coordinates. Its pair bound need not transfer. Already at $N=2$ and
$D=8$, the prime $2753=16\cdot172+1$ has compatible inputs 29 and 35
with eighth powers both 2540. A uniform draw strikes both with probability
$1/172>169/172^2$. This is a reduced-degree example. The bound below
allows coincidences at every eligible large prime without presuming
any particular large example.

## Two comparisons

Let $p_i$ denote each row's unconditional probability of surviving all
the gates on this fixed list, including its final independent coin.
Write $W$ for the chance of at least one survivor and
$W_0=1-\prod_i(1-p_i)$. Use two alternate laws, independently at
each q. Each compatible row has the same strike probability $a=1/k$
in all laws. A row past its own cutoff is inactive at this gate.

* **Lower law.** Give each occupied compatible class an independent
  strike coin of probability a. All rows of a class share its coin.
* **Upper law.** Draw one of k slots uniformly, assigning each eligible
  row its own slot and leaving the spare slots empty. This requires at
  most k active compatible rows, which holds for the whole inventory.

Condition on every other gate and let R be its surviving rows. The
conditional chance of no winner is the chance this gate strikes all
of R. Empty R, a singleton or an inactive or incompatible member gives
identical answers across all laws. Otherwise let $m=|R|\ge2$ and h be
the number of occupied classes in R. In the lower law the all-strike
probability is $a^h$. In the proposed law it is a if $h=1$ and zero
otherwise. In the upper law it is zero. Replacing one gate at a time
proves the two comparisons.

Start each comparison separately from independent row strikes.
In the lower comparison the increase in all-strike probability at q is

$$
a^h-a^m\le(m-h)a(1-a)
\le \sum_{\text{classes }c} \binom{|R\cap c|}{2}a(1-a).
$$

For a compatible pair $(i,j)$ in the same class, the chance both survive
every gate except q equals $p_ip_j/(1-a)^2$ times the product of
$k'/(k'-1)$ over earlier replaced gates where they shared a class.
This follows by dividing their joint survival by the product of the
two marginals at each gate. The remaining charge $a/(1-a)$ equals
$k/(k-1)-1$, so the product telescopes. In the upper comparison the
decrease in all-strike probability is $a^m\le\binom m2 a^2$. At each
earlier replaced gate compatible with both, the joint-to-product ratio
is $(1-2a)/(1-a)^2=1-1/(k-1)^2$. Now the charge is exactly one minus
that ratio. This product telescopes too.

Let $J_{ij}$ contain gates active and compatible for both rows and
$C_{ij}\subseteq J_{ij}$ those where their classes agree. The result is

$$
W_0-\sum_{i<j}p_ip_j
\left(\prod_{q\in C_{ij}}\frac{k}{k-1}-1\right)
\;\le W\le\;
W_0+\sum_{i<j}p_ip_j
\left(1-\prod_{q\in J_{ij}}\left(1-\frac1{(k-1)^2}\right)\right).
$$

Both outside bounds are attained by their respective comparison laws for
any two-row list. For the actual coset law, two rows sharing all joint
classes attain the lower bound. Two rows sharing none attain the upper.

## Uniform numerical envelope

Compute K as the least positive integer satisfying
$(1+2^{24}K)^{16}>2^{1351}$. This gives
**1,561,350,342,796,650,841**. Each collision prime divides
$|z_i^D-z_j^D|$, which is nonzero by distinctness and positivity.
Its direct size bound permits at most 3,973,877 such primes.
Split the difference into the initial difference and the sums
$z_i^{2^j}+z_j^{2^j}$ for $0\le j\le22$. The initial difference is
too small. Each sum is below $2^{40\cdot2^j+1}$, so counting separately
gives at most

$$
M=\sum_{j=0}^{22}\left\lfloor\frac{16(40\cdot2^j+1)}{1351}\right\rfloor
=3,973,864 .
$$

Bernoulli's inequality gives $(1-1/K)^{-M}-1\le M/(K-M)$.
For the other side sum $1/(k-1)^2$ over all integers starting at K
and bound it by the integral $1/(K-2)$. Since
$\sum_{i<j}p_ip_j\le\lambda^2/2$, the following absolute probability
errors hold, rounded up.

| Cap on $\lambda$ | Maximum loss from $W_0$ | Maximum gain over $W_0$ |
| ---: | ---: | ---: |
| 0.75 | $7.15823\cdot10^{-13}$ | $1.80133\cdot10^{-19}$ |
| 2 | $5.09030\cdot10^{-12}$ | $1.28095\cdot10^{-18}$ |

The bound applies conditionally to any frozen intended list satisfying
the cap, including a prefix. A mixture of such probabilities with
nonnegative weights summing to at most one pays this debit once. An
average bound on $\lambda$ alone cannot replace a per-list cap in this
argument, since the estimate uses its second moment. The assumed
independent tail draws and terminal coins still require calibration.
The result changes no screen, ranking, full-test, proof or replay price.
It gives no evidence of a change in actual prime frequency.

## Independent enumeration

The [integer and rational audit](gfn_family_four_tail_classes_audit.py) uses
the rows 5, 13, 19, 20, 23 and 29, with terminal survival probabilities
$1/2,2/3,4/5,1,3/4,5/6$, at the three reduced primes 97, 113 and
193. It verifies compatibility both from the sign of $\sqrt2 z$ and
the power test at every nonzero residue. Enumerating strike masks for
all four laws gives 512 exact comparisons from all gate and row subsets.
There were 145 losses, 125 ties and 242 gains against row independence.
Every inequality passed, including equality for both comparison laws
on each of the 120 two-row cases. These counts describe overlapping
fixtures, with no statistical sampling or extrapolation.

Run the script with Python 3, assertions enabled and priority 19.
One M4 thread took 0.03 user and 0.01 system seconds, 0.05 wall seconds
and 17,891,328 bytes peak RSS. The only preliminary search inspected
small degree-eight residues through q = 2753. No GPU or cloud run.
