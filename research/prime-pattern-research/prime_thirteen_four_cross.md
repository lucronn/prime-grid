# Can related fourth-power rows expose one another through shifted divisibility?

Give a selector every shifted divisibility flag for **all** 4,093,353
published rows, including those outside its eligible list. Each row
can use every offset of the original 536-million-cell grid. Under
the shared-coordinate model below, even adding complete information
at the primes responsible for dyadic zeros gives **less than 0.1%
relative gain in expected further screen passes** at either proposed
quota. For just the 224 possible shifted sites of the moving 13 by
13 square, the flags alone are worth **less than 0.001 of a slot**
when the prior survival probabilities are equal.

The [single-row bound](prime_thirteen_four_joint.md) gives a selector
one candidate's observations. The [adaptive ranking study](gfn_family_four_gate_density.md)
permits joint replies subject to posterior probability caps. Here
several products can share the same prime coordinates, including
identities such as $(xy)(uv)=(xv)(uy)$. A reply may even reveal a
definite exclusion. We bound the frequency of informative replies
directly, with no restriction on the strength of each update.

## Information and comparator

Use the [public 40-bit census](gfn_family_four_even_census.md) of
$M=4093353$ distinct seeds z for $P_z=(4z^4)^N+1$, $N=2^{21}$.
Fix an eligible sublist after the proposed screen, with at least K
rows. No later outcomes are needed for the calculation. Use the
[nominal comparison](gfn_family_four_marginal.md) at 84.375 bits
with $K=1548532$. The [85-bit nominal quota](gfn_family_four_roots.md#would-the-lower-price-eliminate-tests)
is $K=1537119$, equal to the original quota less 11,413 primary
jobs. The quotas set the scale of the comparison.

Fix any finite extension of the screen. Give each row at most H
noncentral shifts per prime, predeclared independently of the
unseen residues and nonzero modulo q. Reveal every binary flag
$q\mid P_z+h$ at once. Any adaptive processing within these menus
is allowed. One can include rows already removed, since the model
uses fresh coordinates beyond the cut. A second comparison also
reveals every coordinate at primes of power-of-two order for three.
The outcome scored on each row is passing the extension. Compare
the expected number of passes selected to that of the K highest
prior pass probabilities. Selection sees the observations and
independent policy randomness. Feedback from primality tests,
terminal prime probabilities and actual device timing are outside
this comparison.

## One prime with shared coordinates

At $q=1+2^{24}t$ use the [primitive odd-part model](gfn_family_four_even.md#arithmetic-and-inventory).
Fix the contribution of two and use the same coordinate everywhere
each odd seed prime occurs. The vector $v_i$ of odd valuations of
row i is primitive. At fixed public signs the remaining coordinates
are uniform modulo $n=t$. Alternatively use uniform exponent
coordinates modulo $n=2t$ before fixing signs. Write $n=dt$ with
$d=1,2$ respectively. Coordinates of different odd primes and of
different q are independent. This is an assumption about fresh
residues conditional on the prior history.

Indeed the power $4N$ on z retains a generator exponent modulo
$(q-1)/(4N)=2t$. At fixed signs one can subtract the fixed parity
and divide the congruence by two. Thus each possible output imposes
one affine equation with coefficients $v_i$ modulo n. Outputs
incompatible with this power image have zero probability. A center
hit $C_i$ has probability zero or $1/n$. Primes outside the stated
progression cannot strike a center and their information is assumed
independent of the late progression coordinates.

Let $\Delta_{ij}$ be the gcd of the two-row minors of $v_i,v_j$.
The [two-row argument](gfn_family_four_twist.md#inventory-and-independence-checks)
gives $1\le\Delta_{ij}\le256$. All entries are at most 16 since
$5^{17}$ exceeds the largest z. Equal primitive vectors would give
equal odd parts, impossible for two different z in this strip of
ratio below two. For distinct rows the Smith factors are therefore
$1,\Delta_{ij}$. Conditional on a possible $C_i$, the chance of any
particular output of row j is at most
$g_{ij}/n$, $g_{ij}=\gcd(n,\Delta_{ij})$.

Write Y for the complete array of flags at q. Define
$E_i(n)=\sum_{j\ne i}(g_{ij}-1)$. Unconditionally the probability
of a nonblank array is at most $HM/n$. Conditional on $C_i$ the
row i flags are blank, so that probability is at most
$H(M-1+E_i(n))/n$. The two laws overlap at the all-blank record.
Their total variation distance is bounded by the **larger** of
the two nonblank probabilities.

There is a second coupling. For any odd prime with coefficient
one in $v_i$, resample just that coordinate to the unique value
forcing $C_i$. All other coordinates keep their product law since
there was exactly one completion for each assignment. If the
chosen prime occurs in $r_i$ rows, only those rows can change.
For a difference to appear one of those rows must have a flag
in at least one copy. Union bounding over both copies gives
$H(2r_i+E_i(n))/n$. Take $b_i=\min(M,2r_i)$ for the least
incidence over available coefficient-one primes, and $b_i=M$
if none is used. For an active center, the mixture formula for
the unconditional law now gives

$$
\operatorname{TV}(Y\mid C_i^c,Y)
=\frac{\operatorname{TV}(Y\mid C_i,Y)}{n-1}
\le\frac{H(b_i+E_i(n))}{n(n-1)}.
$$

Here the notation compares a conditional distribution to the
unconditional one. Inactive centers contribute zero. Independence
across primes lets us sum these distances for the transcript
conditional on the whole row passing, using a product coupling.

## Counting the excess from multiplicative relations

Expand $g-1=\sum_{e\mid g,e>1}\varphi(e)$. For $e\mid\Delta_{ij}$,
primitivity gives $v_j=\lambda v_i\bmod e$ with $\lambda$ a unit.
To see this, take an integer linear combination of the coordinates
of $v_i$ equal to one and apply it to the minor congruences.
Primitivity of $v_j$ rules out any common factor of $\lambda$ and e.

For $2\le e\le16$, each multiplier fixes the e-free odd kernel c
of row j. It is at least five since $v_j$ is primitive and three
is excluded. Thus $z_j=2^a c m^e$ with $0\le a\le6$ and m
coprime to six. With L and R the census endpoints, the interval
for m has length at most

$$
 W_{e,a}=1+\left\lfloor(R/(5\cdot2^a))^{1/e}\right\rfloor
             -\left\lfloor(L/(5\cdot2^a))^{1/e}\right\rfloor .
$$

This follows by maximizing the real interval length at $c=5$
then rounding out. In an interval of integer span W the two
residue classes allow at most
$2\lfloor W/6\rfloor+\min(2,1+\lfloor(W\bmod6)/2\rfloor)$
choices. Let $J_e$ sum this count over a, multiply by
$\varphi(e)$ and subtract one for row i itself.
Put $Q=\sum_{e=2}^{16}\varphi(e)J_e$.

For $17\le e\le256$ a residue vector fixes the whole vector.
Take a positive entry a of $v_i$ and $g=\gcd(a,e)$. Its image
is a positive multiple of g up to 16. Each value allows at most
g multipliers, so at most 16 vectors occur, including i. Keep
the restriction $e\mid dt$. For $b=e/\gcd(e,d)$ the telescoping
bound over multiples of b gives

$$
\sum_{t\ge T,\ b\mid t}\frac1{t(t-1)}
\le\sum_{t\ge T,\ b\mid t}\frac1{t(t-b)}
\le\frac1{b(T-b)}.
$$

Since $\varphi(e)/b\le d$, all these large classes together cost
at most $15\cdot240d/(T-256)$ before the overall $H/d^2$ factor.

## Progression sum and expected passes

Take $T=X/2^{24}$ for the actual inclusive cutoff X, and
$B=\lfloor T/40\rfloor$. By [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
the first h positions from T contain at most $4h/\log h$
progression primes for $h\ge B$. The interval has length
$2^{24}h$ and the modulus has totient $2^{23}$. For all h use
$4(h+B)/\log B$. Summing by parts against $1/[t(t-1)]$ yields

$$
 S=\frac{4(1+B/T)}{(T-1)\log B},\qquad
 \rho_i=\frac H{d^2}\left[(b_i+Q)S+\frac{15\cdot240d}{T-256}\right].
$$

The verifier rounds S upward using
$\log B\ge\lfloor\log_2 B\rfloor(56/81)$ from the first two
terms of the positive series for $2\operatorname{atanh}(1/3)$.
The distance for row i is at most $\rho_i$. For full information
at all [exceptional primes](gfn_family_four_dyadic_cap.md), replace
the local distances there by the center probabilities. Adding
the earlier finite-order upper bound divided by d to every
$\rho_i$ is conservative at either cutoff.

Let $s_i$ be row i's prior pass probability and $I_i$ its selection
indicator. The expected improvement over a selection independent
of the residues with the same marginal selection probabilities is
at most $\sum_i s_i\rho_i$ by the definition of total variation.
The best prior K have expected passes $S_K$ at least as large
as that independent selection, for any policy with at most K
expected picks. Splitting each $s_i$ at the K-th prior $\tau$ gives

$$
\sum_i s_i\rho_i
\le (S_K-K\tau)\max_i\rho_i+\tau\sum_i\rho_i
\le S_K\max\left(\max_i\rho_i,\frac{\sum_i\rho_i}{K}\right).
$$

We can sum over the entire census even if fewer rows are eligible.
For equal positive priors, matching the expected passes of K
uninformed choices with $K-r$ selections requires
$r\le\sum_i\rho_i$. A slot here is one equal-rate opportunity
for a further screen pass. Converting this quantity into a
probability of discovering a prime would require a terminal law.

## Physical inventory and reproduction

The small-minor calculation gave $Q=20052$. Using the
coefficient-one coupling improved 4,092,489 individual bounds,
giving $\sum b_i=1242678180362$. At the 84.375-bit cutoff with
the full $2^{30}$ offsets per row, the following upper limits
are rounded upward. The joint column adds complete exceptional
prime information. The slots column uses the grid alone.

| Shared coordinates | Grid gain, ppm | Equal-rate slots | Joint gain, ppm |
| --- | ---: | ---: | ---: |
| Fixed signs | 321.103 | 113.165 | 323.453 |
| Uniform units | 80.923 | 30.937 | 82.097 |

The 224-site slot bound scales linearly from the full grid.
At fixed signs it is below $113.165\cdot224/2^{30}<0.000024$.
The larger relative bounds permit heterogeneous priors that
concentrate pass probability on rows with expensive couplings.
All prices here grant the entire array of flags for free.

The [verifier](prime_thirteen_four_cross.py) uses exact rational
inequalities. It first takes $b_i=M$ throughout. With the optional
[40-bit census](gfn_family_four_even_census.md#replay) it verifies
the public digest, then counts incidence and exponent-one rows for
each odd seed prime up to 431. It checks both laws at both depths
with 24 moving-line offsets, 224 admissible moving-square offsets
and all $2^{30}$ signed offsets up to $2^{29}$ in magnitude.
The first two footprints use the [published geometry](prime_thirteen_four_images.md).
A four-row synthetic example compares exact conditional flag laws
at moduli 4, 5 and 6, including a nonunit minor. All 12 comparisons
passed. The full census replay used 1.57 CPU seconds, 1.81 wall
seconds and 323,534,848 peak resident bytes on one M4 thread.
Use the [offline environment](gfn_family_four_flags.md#reproduction)
for the second invocation.

~~~sh
python3 -B prime_thirteen_four_cross.py
probe prime_thirteen_four_cross.py live.bin
~~~
