# Zero tests on trace polynomials and quadratic factors

## Protocol · 2026-12-17

The [signed product](trace_norm.md) can split integers
using its two nonzero signs. Study the weaker answer
that reports only the primary components on which
a complete product vanishes. Distinguish this gcd from
the single bit asking if the whole product is a unit.
Use proofs and tiny arithmetic grids. Preserve the
unseen ranking sets and avoid large target powers.

1. For odd primes \(p\) compare the responses
   \(p=\pm1\bmod m\) and each sign separately.
   Characterize agreement for odd prime indices,
   those indices plus every dyadic level, and all prime
   powers. Test complete real trace products against
   predictions on odd inputs through 255, at odd
   powers \(3,5,7,9,11,25,27,49\) and dyadic powers
   8 through 64, skipping ramification. Include prime
   powers as moduli. Compare all distinct prime pairs
   from 5 through 4096 by their signatures. Verify the
   equal-support factoring argument with exact exponents
   and small bases. Challenge the efficiency of sampling
   indices for the remaining pairs by constructing large
   families with common smooth parts. Test the first
   differing base for fixed small-prime prefixes up to
   31 on the pair grid. Charge all index search costs.
2. Try replacing the high-degree polynomials by a single
   product of quadratics. Use \(s=112000000\),
   \(K=2^{220192807}\), \(J=\prod_{3\le\ell\le41}\ell\)
   over odd primes, \(C=33554527,\ B=2^{25}\).
   Take the least \(k_0\ge K\) with \(2^s k_0-1=C\bmod J\).
   Use a uniform full block below \(2K\) of the form
   \(N_i=2^s(k_0+J(Bb+i))-1,\ 0\le i<B\).
   Sieve through \(B\) and use the first seven million
   survivors. For \(k=4,5,6\) take
   \[
     f_k(X)=(X^2+1)(X^2+2)
        \prod_{\ell\in L_k}(X^2+(\ell/N_i)\ell)
   \]
   where \(L_k\) consists of the first \(k\) odd primes.
   Pass if \(\prod_{x\bmod N_i}f_k(x)\) is a unit.
   Prove the exact local residue and the common sign
   test, including repeated factors. Count the matching
   classes and bound their reciprocal prime sum by
   Brun–Titchmarsh. Use a weighted Selberg sieve on
   cofactors to bound the expected number of false
   passes per raw block without a model for factors.
   Try the positive-part weight
   \(1-10^{-4}-\log p/\log W\) for \(W\) full starts.
   Check the loss on repeated primes and short progressions.
3. In random order among passing positions allow one
   through five proof proposals, charging a full path
   per proposal and one independent replay. Test the
   risk bound \(\mathbb E F/(4c-2)\) at \(c\) proposals
   and \(F\) false passes, with arbitrary dependence.
   Use the [TF25 prime model and reserves](word_sigma.md)
   and include timing and common-rate sensitivities.
   Require at least 50% after losses and an actual
   evaluator within the resulting allowance for a speed
   claim. Also try fixing two more signs by varying the
   start class uniformly among units at 19 and 23.
4. For every odd \(3\le n\le511\) with \(n=7\bmod8\)
   and no common factor with the tested constants,
   compare the complete, paired and factored products
   for \(k=0,1,2,4,5,6\). Include deliberately matched
   triples and repeated prime factors outside that grid.
   On the [40 reused positions](torsion_controls.py)
   compare all positions in fixed order, TF97,
   half-interval gcd, and the factored version with
   \(k=6\). A small prime dividing a constant receives
   an explicit trial check. Charge setup, failures,
   Lucas proofs and independent replay. Test short
   menus of probes as a possible alternative to the
   complete scan and bound their coverage at target size.
   The grids are arithmetic controls with exact labels,
   not training or selection on a holdout.

### Refinements before evaluation

The first weight bound suggests trying a pair of prime
divisors on a squarefree false pass. Split small and large
primes at \(W^{1/10}\). With at least two small factors
use all unordered small pairs. With one use it and each
other factor. With none keep the single-factor bound
over the large range. Also check seven and twelve fixed
odd signs, using a short direct progression sum before
Brun–Titchmarsh when the modulus exceeds \(B\).

For a specific obstruction, give a proposed shortcut
the entire TF25 residue of the start in advance. Allow
up to \(2^{128}\) test arguments per survivor from
integer arithmetic in the block index to multiplication
and addition depth 512 with constants of at most
\(2^{30}\) bits. The local all-unit branch can depend
on the sieve, index and coins. Test the fate of all
TF1024-rough inputs. Use a conditional two-moment sieve
and a uniform random sample of at most five surviving
positions. Seek a bound below 0.1% without assuming
independence or a prime prior. Keep cross-position gcd
feedback and unrestricted modular outputs outside this
test. Check a small specialization and pairwise sieve
calculation on exact residue grids.

## Information in the vanishing part

For \(m=\ell^j>2\) put
\[
 U_m(n)=\prod_{p^e\parallel n,\ p=\pm1\bmod m}p^e.
\]
Outside ramification this is the gcd with the complete
product of the primitive real trace polynomial. Its
roots are the inverse pairs of primitive \(m\)-th
roots. A root lies in the prime field precisely when
Frobenius fixes its pair. Every such root lifts since
the roots are simple, so the product captures the full
primary component. For odd \(\ell\) the polynomial is
\(\Psi_\ell(D_{\ell^{j-1}}(X))\). For \(\ell=2,j\ge3\)
it is \(D_{2^{j-2}}\). At 4 use \(X\).

For an odd prime \(p\), the complete list of odd
prime-index responses is the odd support of \(p^2-1\).
Adding the dyadic tower gives \(v_2(p^2-1)-1\).
For each odd \(\ell\), adding its powers gives the
valuation of \(p^2-1\), because the two neighbors
share only 2. Thus every distinct pair separates.
For example 11 and 19 have the same support and
dyadic level but separate at 9. For 89 and 199 the
first separation is at 25. If a query base divides
the input, trial division takes precedence.

A pair with matching prime support already admits a
different split. More generally, if all prime divisors
of \(n\) have identical support, every common prime
\(\ell\) divides \(n^2-1\) by multiplying signs. Thus
\[
 E=(n^2-1)^{\mathrm{bitlength}(n)}
\]
is divisible by every \(p-1\). Take a random base and
check gcds of \(a^{E/2^j}-1\) with \(n\) through the
odd part of \(E\). Conditional on a unit base the two
local orders on distinct primes are independent. Each
two-part has maximal point mass \(1/2\) by cyclicity.
Different two-parts split the primes regardless of
multiplicity. Prime powers can be handled by exact
integer roots. This is a polynomial-time reduction in
this case. The displayed exponent itself has order
\((\log n)^2\) bits, unattractive at the target.

### A separating prime can be exponentially large

The prime-researcher agent supplied the following
asymptotic obstruction. There are arbitrarily large
semiprimes \(n=pr\) on which even separate positive
and negative responses agree at every conductor with
prime factors at most \(n^{0.2569}\), allowing arbitrary
powers and products. Both neighbors of both primes
have a private larger prime factor. This statement
concerns the index of a separating query. The
semiprimes need not belong to the target progression.

Take uniform primes \(X<p\le2X\), \(L=\log X\),
\(a=0.499,\ b=0.514\), and let \(A_p\) be the
\(X^b\)-smooth part of \(p^2-1\), including powers.
By Bombieri–Vinogradov through \(X^a\), partial
summation of \(\sum_{\ell\le t}\log\ell/(\ell-1)
=\log t+O(1)\) over primes, and interval
Brun–Titchmarsh in the remaining band,
\[
 \mathbb E(\log A_p/L)
 \le 2a+4(b-a)/(1-b)+o(1)
 <1.12146+o(1).
\]
The factor four charges two signs and the sieve
constant. Higher powers up to \(\sqrt X\) contribute
\(O(1)\) before division by \(L\) by Brun–Titchmarsh
and the convergent sum of \(\log\ell/\ell^2\).
For larger powers use at most four root classes per
power. For \(\ell\le X^{1/4}\) the sum of the trivial
counts \(O(X/\ell^j+1)\) from the first power above
\(\sqrt X\), weighted by \(\log\ell\), is
\(O(X^{3/4}\log X)\) in total. For larger odd bases,
\(\ell^j\mid p^2-1\) implies \(\ell^j\le2X+1\).
Summing from \(j=2\) gives the same error bound.
These tails contribute \(o(1)\) to the unscaled mean.

Let \(u_\pm\) sum \(\log\ell/L\) over distinct odd
prime divisors of \(p\pm1\) through \(X^a\). In the
expansion of \(u_+u_-\), keep only pairs with
\(\ell_1\ell_2\le X^a\), calling the result \(V\).
Each ordered pair specifies one reduced residue class,
with at most two orders per modulus. The same mean
theorem gives \(\mathbb E V=a^2/2+o(1)\) by integration
over the triangle of normalized logarithms. The
excluded diagonal has total weight \(O(1/L^2)\).
Since both \(u_\pm\le1+o(1)\), \(V\) is at most
either one up to \(o(1)\).

The remaining log mass
\(R=\log((p^2-1)/A_p)/L\) has mean at least
\(0.87854-o(1)\). With at most one prime above \(X^b\),
\(R\le1-V+o(1)\) by using the side containing the
large prime. But \(1-\mathbb E V=0.8754995+o(1)\)
and \(R\le2+o(1)\) always. Thus a positive fraction
have two large prime divisors, necessarily one on
each side. For these primes \(A_p\le4X^{2-2b}\).

Since \(\sum_{A\le4X^{2-2b}}1/A=O(\log X)\), some
common value \(A\) occurs for
\(\gg X/(A\log^2 X)\) such primes. Retain the largest
residue class modulo \(A\) among the at most
\(2^{\omega(A)+1}=X^{o(1)}\) roots of unity squared
to one. This leaves at least \(X^{1-o(1)}/A\)
members. For any one member \(p\), the number sharing
a given large prime \(\ell\mid p^2-1\) is at most
\(2(X/(A\ell)+1)\) by CRT. This is negligible since
\(A\le4X^{0.972}\). Choose \(r\) sharing neither.
Now \(\gcd(p^2-1,r^2-1)=A\) and \(p=r\bmod A\).
Every smooth conductor producing either sign divides
\(A\), giving the same sign for both. Finally
\(X^b>(4X^2)^{0.2569}\) for all sufficiently large \(X\).

There are fewer than \(3\log_2 n\) prime divisors
of \(n(p^2-1)(r^2-1)\). In the previous uniform
bit-length sampler with \(D\) bins, the chance of
drawing any informative prime base, even granting
all exponents for free, is below
\(6\log_2 n/(DX^b)\). This obstruction explains
why the signed sampling proof fails for vanishing
alone. It allows other ways of computing an index
from the numerical input.

### Small arithmetic checks

The [trace and support checks](zero_queries.py) matched
1,295 literal products, including 198 repeated inputs,
215 complete zeros and 99 nontrivial splits. Of
157,641 prime pairs, 47 had equal support and nine
also agreed through every dyadic level. All 47 split
with a base at most seven on the known-exponent ladder.
Five pairs agreed on odd prime orientations, and none
of these agreed with every oriented dyadic response.
With all powers of bases through 31 there were still
1,200 pairs with equal unsigned responses. The largest
first separating index on the grid was 1,559 for
79 and 3,119. These examples measure index search
on a small population, without an asymptotic fit.

## A fixed polynomial with a one-bit answer

For \(N=7\bmod8\) coprime to the tested constants,
write \(f_k=\prod_a(X^2-a)\) as in the protocol.
The constants for \(k=6\) in the fixed family are
\[
 a=-1,-2,3,5,-7,-11,13,17 .
\]
Only one bit is requested, whether the complete
product is a unit. The following formula is local
at each \(p^e\parallel N\):
\[
 \prod_{x\bmod N}f_k(x)=
 \begin{cases}
 (\prod_a(-4a))^N & (a/p)=-1\ \text{for every }a,\\
 0 & \text{otherwise}
 \end{cases}\pmod{p^e}.
\]
Indeed \(\prod_{x\bmod p}(x^2-a)=-(\alpha^p-\alpha)^2\)
for \(\alpha^2=a\), so the nonsquare case gives
\(-4a\). Use the [block lift](trace_norm.md) and
Euler's theorem, or the lifted roots on the zero
components. A normalized answer is an idempotent.

The first two nonsquares force \(p=7\bmod8\).
The rest require \((\ell/p)=(\ell/N)\). Reciprocity
turns each into half the unit classes at \(\ell\).
For \(A_k=8\prod_{\ell\in L_k}\ell\), this leaves
\(h_k=\prod_{\ell\in L_k}(\ell-1)/2\) classes,
a fraction \(2^{-k-2}\) of the units. For six odd
primes the modulus is 2,042,040 and 1,440 classes
remain. Every target prime passes. Every passing
composite has odd total multiplicity at least three
because all its factors are seven modulo eight.

Within the multiquadratic field generated by these
square roots, degree \(2(k+2)\) is minimal for
imposing exactly this set of local signs by absence
of a root, outside finitely many bad primes. The
independent square classes give Galois group
\(G=\mathbb F_2^{k+2}\). Each irreducible orbit
\(G/H\) has a fixed point for an element precisely
on \(H\). These subspaces must cover all elements
except the designated one, since all signs occur
by Dirichlet's theorem. Enlarge each to a hyperplane
still missing that element. The complementary affine
equations have a unique joint solution and require
rank \(k+2\). Each orbit costs at least two degrees.
This bound concerns that field and exact predicate.

## Supply and conditional price

There are at least \(K/(JB)-2>2^{220000000}\)
full disjoint blocks, writing their actual count as
\(W\). The common congruences are compatible, all
positions have exactly 100 million digits, and
\(N=2\bmod5,\ 4(N+1)<2^{3s}\) permits the known
[Lucas proof and independent Fibonacci replay](inverse_block.md).
The [TF25 variance calculation](word_sigma.md)
applies with the safe prime removed from the stride.
The sample modulo the trial primes above 41 differs
from uniform by less than \(2^{-128}\) in total
variation. The mean survivor count in the ideal law
exceeds 7,169,074 and the chance of fewer than seven
million is below 0.000250787. Surviving positions
are pairwise coprime since their differences have
no eligible prime factor. This analysis uses all
raw offsets for false passes, including those beyond
the eventual survivor cutoff.

### Controlling false passes

Write \(V=\varphi(2J)/(2J)>0.14509,\ L=\log W\).
Call a prime allowed if above \(B\) and in the
\(h_k\) classes. Let \(T\) bound their reciprocal sum
up to \(W\). For \(B>A_k\), partial summation of
Brun–Titchmarsh gives
\[
 T\le2^{-k-1}
 \left(\frac1{\log(W/A_k)}
       +\log\frac{\log(W/A_k)}{\log(B/A_k)}\right).
\]
For \(k=7,12\) use the seven-sign classes through
\(Y=e^t A_k\) with \(t=6,1\) respectively.
The short sum is bounded by
\(h_7(1/B+\log(Y/B)/A_7)\) by a decreasing integral
on each progression. Use the displayed bound above
\(Y\), replacing the lower endpoint accordingly.
The small and large ranges at \(W^{1/10}\) use the
same partial summation with the corresponding endpoints.
All logarithmic inequalities are rounded outward in
[the pricing script](zero_price.py).

Fix a raw slot. For any product \(d\) of allowed
primes with \(d<W^{1-\delta}\), \(\delta=10^{-4}\),
put \(w_d=1-\delta-\log d/L\) and
\(z^2=W^{1-\delta}/d\). Give larger \(d\) weight zero.
Among starts with \(d\mid N\) sieve \(N/d\) against
all primes through \(z\) outside \(2J\) and the
allowed set. The [Selberg square](cf_sieve.md)
has divisor coefficients bounded by one. Each pair
of terms of lcm \(a\) counts \(W/(da)+O^*(1)\)
starts because the stride is a unit at \(da\).
Grouping the harmonic sum by radicals gives a
denominator at least
\[
 V\log z\prod_{p\ \mathrm{allowed},\ p\le z}(1-1/p)
 \ge V\log z\exp(-TB/(B-1)).
\]
Consequently the weighted probability of a pass
with \(d\mid N\) is at most \(H/d\), with
\[
 H=\frac{2\exp(TB/(B-1))}{VL}+W^{-\delta}.
\]
The positive weight cancels the short-interval
denominator even near the upper boundary.

For a repeated factor \(p\le2^{60}\), use \(d=p^2\)
with the fixed \(z=2^{100000000}\) instead. Sum
\(1/p^2\le1/B\) over the full tail and charge
\(2^{60}z^2/W<2^{-128}\) for endpoints. Above
\(2^{60}\) use the elementary tail \(1/(2^{60}-1)\)
and at most \(2^{166096405}/W\) for endpoints.
After multiplying by \(B\), this charges below
\(1.15\cdot10^{-7}\) per block at \(k=6\).

On squarefree false passes the weights for single
prime divisors sum to at least
\(D=3(1-\delta)-332192809/220000000>1.4897\).
This gives the first bound \(BHT/D\) before the repeat
charge. A stronger version from the independent
review uses \(\alpha=1/10\), with \(T_s,T_l\) the
reciprocal bounds below and above \(W^\alpha\).

* With two or more small primes sum over small
  unordered pairs. Each gets weight at least
  \(1-\delta-2\alpha\).
* With just one small prime \(p\), sum \(w_{pr}\)
  over all remaining prime factors \(r\). The total
  is at least \(2(1-\delta)-332192809/220000000-\alpha\).
  Indeed with \(j\ge2\) other primes the loss from
  repeating \(p\) is at most \((j-1)\alpha\).
* With none use the original single-prime bound
  on the large range.

The resulting expected false count before repeats
is at most
\[
 BH\left(\frac{T_s^2}{2(1-\delta-2\alpha)}
 +\frac{T_sT_l}{2(1-\delta)-332192809/220000000-\alpha}
 +\frac{T_l}{D}\right).
\]
At six signs this lowers the total bound from
0.325792 to **0.093838**. This is an unconditional
average over the uniform starts and needs no model
of prime incidence or independence of candidates.
With the two extra random signs at 19 and 23,
choose the common class independently uniformly
among units at those primes and use the first
\(k=6\) classes for the cofactor sieve. Every
single or pair term must match the two new signs
at its first prime, costing a further factor \(1/4\)
after averaging the class choice. This factor
applies once per term. The repeat allowance stays
unchanged. The result is below 0.023460.

### Discovery scenarios

Use the same 20-moment prime hypothesis as
[the word-sized divisor study](word_sigma.md).
The odd terms use the rate
\(1.7810724\cdot25/332192809\) with the stated loss
\(j^2/(2(B-j))\) for \(j>1\). The even terms use
the upper rate at the lower bit length. Keeping the
earlier tiny extra factor \(Q/(Q-1)\) in the upper
rate only weakens the result. This gives a modeled
at-least-one bound 0.6086971 before losses.

Given \(F\) passing composites and at least one prime,
choose up to \(c\) proposals uniformly without replacement,
stopping at the first proof. The failure probability
is at most
\[
 \max(0,1-c/(F+1))\le F/(4c-2).
\]
For \(F\ge c\), cross-multiplication leaves
\((F-2c+2)(F-2c+1)\ge0\) on integers. Subtract
the expected false count divided by \(4c-2\),
the shortage bound and \(4\cdot2^{-128}\) for random
draws. No independence between prime and false counts
is required. For instance rejection-sample a uniform
block and any extra residue classes, cap each at
128 attempts, and draw each of at most five proposal
indices with 132 attempts. The failure allowance
covers this schedule.

| Odd signs | Degree | Expected false count below | Proposals | Conditional chance | Seconds per survivor |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 fixed | 12 | 1.327443 | 4 | 51.36% | 0.926 |
| 5 fixed | 14 | 0.313840 | 2 | 55.61% | 1.982 |
| 6 fixed | 16 | 0.093838 | 1 | 56.15% | 2.510 |
| 7 fixed | 18 | 0.031532 | 1 | 59.27% | 2.510 |
| 6 fixed plus 2 random | 20 | 0.023460 | 1 | 59.67% | 2.510 |
| 12 fixed | 28 | 0.000739 | 1 | 60.81% | 2.510 |

Time assumes 365.25 days, 76 days reserved, one ms
per raw slot and 42.771 days per Lucas proof path or
independent Fibonacci replay at the historical T4
product rate. Charge \(c\) paths plus one replay.
At \(c=1\), 203.32 days remain for all selection.
Doubling or tripling product cost leaves 1.454 or
0.398 seconds per survivor. This must include the
initial draw, trial sieve, all polynomial or alternative
evaluation, discards, selection, recovery, logging
and retries beyond reserves. The bitmap costs 4 MiB,
the start about 27.53 MB and one candidate about
41.53 MB. Streaming or recording passing positions
avoids storing all inputs. At six signs, equal mixtures
of independent rates offset by ±25%, ±50%, ±100%
give 55.07%, 51.77%, 37.63% after losses. These
are model sensitivities. The table assumes that
the bit can be computed at the quoted price.

## Why truncating the product fails

The literal product requires a half scan even after
reflection on a prime. For a more general bound, give
each local algorithm the complete residue of \(b\)
modulo the odd TF25 primorial \(P\), the chosen
progression, survivor list and any independent coins.
Work conditionally on enough survivors. There remain
\(V_0>2^{170676284}\) equally likely starts in a
progression. In a given slot, on the path where
every gcd is one, allow at most \(2^{128}\) arguments
computed by binary addition, subtraction and
multiplication in \(b\) to depth \(d\), from signed
constants of up to \(2^{30}\) bits. The argument
menus may differ by slot. Only the local answer
feeds back, with no disclosure of the actual
modular residues or of other slots' gcd results.
Retain every all-unit slot, then sample up to five
retained positions uniformly without replacement.

Write \(N_i=A_i+Gb\) with \(G=2^s JB\). For any
prime \(p\mid N_i\), substitute \(b=-A_i/G\) over
the rationals. Since \((p,G)=1\), reduction modulo
\(p\) agrees with the original computation. The
numerator and denominator have log height at most
\(2^{d+31}\) by the elementary recurrence
\(h'\le2h+1\). Every \(a\) is a nonsquare in the
rationals. Clearing denominators of \(f_k\) therefore
gives a nonzero integer with log magnitude below
\(2^{d+38}\) even at degree 28. Each possible prime
divisor above \(2^w\) occurs in that slot on at most
\(2^{-w}+1/V_0\) of the starts. Taking the union
over slots, probes and divisors gives loss at most
\(2^{d+38+128+23+1-w}\) at the two parameter choices
below. A product gcd cannot reveal the first nonunit
until one of its individual factors does.

Thus with this small exception all positions having
no factor through \(2^w\) survive. In the ideal
independent residue law at the additional primes the
survival density has the [Mertens lower bound](summatory_product.md)
\[
 \rho\ge\frac{25}{w}
 \frac{1-1/(2\log^2 B)}{1+1/(2\log^2(2^w))}.
\]
Each additional prime kills at most one of the chosen
slots, so both joint survival and joint failure
probabilities at any subset are bounded above by
the independent products. For failure, adding one
prime to a previous marginal \(u\) gives at most
\((1-j/p)u^j+(j/p)u^{j-1}\le(u+(1-u)/p)^j\)
by induction for a subset of size \(j\). Expanding
positive exponential moments in each set of indicators
bounds the centered MGFs in either direction by
\(\exp(\mu(e^\lambda-1-\lambda))\) with
\(\mu=7000000\rho\). At \(\lambda=4/\sqrt\mu\)
the sixteenth term of cosh gives
\[
 \mathbb E(Z-\mu)^{16}\le
 16!\,\mu^8\,4^{-16}\exp\left(
   8/(1-4/(3\sqrt\mu))\right),
\]
where \(Z\) counts rough survivors. For at most 16
slots the sum of excluded densities is below
\(16\log(1/\rho)<96\). Bonferroni at orders 1023
and 1024 transfers joint moments to actual starts
with error at most \(96^{1024}/1024!+2^{-1100}\)
per subset. Indeed the number of residue cells used
is at most \(1025(16\cdot2^w)^{1024}\), far below
the remaining interval length. After multiplying by
\(14000000^{16}\) the error remains below \(2^{-200}\).
The lower mean suffices since the resulting bound
for \(Z<L_0\) decreases with the mean above \(L_0\).

For any fixed survivor, interval Brun–Titchmarsh
bounds its prime probability by
\(4/(0.062\log V_0)<5.454\cdot10^{-7}\).
The slope after conditioning has only the TF25 primes
as divisors and every survivor is in a primitive class.
On a list of at least \(L_0\) survivors, five uniform
proposals hit a prime with probability at most five
times the true prime count divided by \(L_0\).
Average this inequality and add both exceptional events.

| Depth \(d\) | Roughness bits \(w\) | \(L_0\) | Variance shortage bound | 16th moment shortage bound | Five-proposal upper bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 1,024 | 160,000 | 0.001515 | \(4.13\cdot10^{-16}\) | 0.01193% |
| 8,192 | 8,448 | 19,400 | 0.012614 | \(1.01\cdot10^{-8}\) | 0.09839% |

The initial two-moment check missed the desired cutoff.
The higher-moment bound uses the same experiment and
the previous analytic transfer. These upper bounds
use no prime-density model. They apply to the stated
probe and selection algorithm. A different aggregate
or ranking using more information remains open.

## Measurements and reproduction

~~~sh
/usr/bin/time -l nice -n 15 python3 -B zero_queries.py
/usr/bin/time -l nice -n 15 python3 -B zero_quadratics.py
/usr/bin/time -l nice -n 15 python3 -B zero_price.py
/usr/bin/time -l nice -n 15 python3 -B zero_probes.py
~~~

The [quadratic grid](zero_quadratics.py) matched 220
inputs and 290 local components including 13 repeated
inputs. Three composites survived on the mixed grid.
All 18 deliberately matched triples and powers passed,
with 35 direct local products. For example
\(103\cdot727\cdot1543\) passes the six-sign rule
with signs chosen from that input. The
[probe checks](zero_probes.py) matched the exact
720 single and 495 pair survivors in a 1,001-start
period and 5,376 rational specializations, including
677 nonunit gcds.

| Method on the 40 positions | Composites kept | Proof paths | Total ms |
| --- | ---: | ---: | ---: |
| Uniform order | 29 | 17 | 0.487 |
| TF17 | 7 | 8 | 0.464 |
| TF97 | 2 | 7 | 0.471 |
| Paired quadratic product | 0 | 6 | 89.08 |
| Factor-assisted signs | 0 | 6 | 0.597 |

All kept the 11 primes, with six successful first proofs
and six independent replays in nine reused blocks.
Each method screened the whole list, testing only
through the first hit per block in common fixed order.
The quadratic methods share 22 exits by trial through
17. The literal version needed 226,371 paired probes.
Full-list enrichment was \(40/11\) versus uniform and
\(13/11\) versus TF97 in this census. Labels came
from independent trial division. The per-input signs
on this small grid vary with \(N\). The target uses
one common sign vector per block. These deterministic
controls provide no estimate of out-of-sample lift.

Apple M4, Python 3.14.6 and NumPy, one low-priority
core. The four final runs used 0.83, 0.41, 0.39 and
0.19 wall seconds with 0.76, 0.32, 0.32 and 0.18
CPU seconds. Including the first pricing assertion
with a rounded-up minimum weight, the preliminary
single-factor price and the failed variance target
gives 2.51 wall and 2.20 CPU seconds, peak RSS below
37 MiB plus development and independent derivations.
No GPU, Colab or large candidate powers. The probe
bounds rule out the tested shortcut. Keep the
[TF28 baseline](jacobi_order.md) of approximately
325,000 T4-years for a modeled 50% including replay
before operating overhead.

## Follow-up protocol · A single trit

Try compiling the six odd signs and the two binary
signs into a single complete Jacobi sum modulo three.
For each subset of the constants \(a\), take its
product \(u\) as a forbidden residue. For odd subset
size also forbid \(4u\). Use the sum of \((x/N)\)
over \(x\bmod N\) with all \(x-u\) units. The intended
local response is minus the product of the eight
differences \(1-(a/p)\) in characteristic three.
Check the precise contribution at even prime powers
and whether any new false positives need to be charged.
Try the shorter alternative of multiplying eight
separate three-point sums. Seek lower bounds on the
number of shifts and an evaluation by deleting only
the explicitly specified points. Test both versions
on all admissible \(N=7\bmod8\) through 1023 for
\(k=0,1,2\), including reduction collisions. For the
actual constant vector test the full class table,
CRT mixtures of matching and mismatched primes and
a complete sum at a small representative prime.
Check whether the previous height bound applies
directly to the new summand. Require an affordable
evaluator before changing the price.

### Compiling local signs

Let \(A\) be the eight fixed constants in the
degree-16 polynomial. For a set of integer shifts
\(U\), define
\[
 T_U(N)=\sum_{x\bmod N}(x/N)
              \prod_{u\in U}[(x-u,N)=1]\pmod3.
\]
It is a complete Jacobi sum for the polynomial
\(X\prod_u(X-u)^2\). For the nonzero reductions
\(U_p\) of the shifts, with duplicates merged, CRT
gives a product of local factors
\[
 p^{e-1}\begin{cases}
  -\sum_{u\in U_p}(u/p)& e\text{ odd},\\
  p-1-|U_p|&e\text{ even}.
 \end{cases}
\]
This follows by summing first over the \(p^{e-1}\)
lifts of each residue and then over the prime field.

Use every subset product \(u=\prod_{a\in S} a\)
including 1, and add \(4u\) when \(|S|\) is odd.
All 384 shifts lie in \([-2042040,680680]\).
They are distinct because the eight square classes
are independent, with two different representatives
for each odd subset. On all target factors they
remain distinct nonzero residues. At odd \(e\) the
local factor reduces to
\[
 -p^{e-1}\prod_{a\in A}(1-(a/p))\pmod3 .
\]
It detects the prescribed signs since \(2=-1\bmod3\).
For one unweighted shift sum in these square classes
384 is minimal. Over \(\mathbb F_3\) the Walsh matrix
is invertible. A function supported on one sign
vector has all 256 Fourier coefficients nonzero,
half \(+1\) and half \(-1\) at this nontrivial vector.
A shift contributes one copy of a single character,
requiring 128 single and 128 double representatives.
The argument concerns a single answer on the whole
sign group away from collisions.

Alternatively multiply the eight trits for
\(U_a=\{1,a,4a\}\), one per constant. Each odd-level
factor is \(p^{e-1}((a/p)-1)\bmod3\). There is a
shorter version with **17 shifts across eight sums**.
Keep the triple for \(-1\). For each other \(a\)
use just \(\{1,-a\}\). After the first test every
odd-exponent factor has \((-1/p)=-1\), so
\(1+(-a/p)\ne0\bmod3\) precisely for the desired
sign. At even exponent the large sum or any triple
requires \(p\ne1\bmod3\), while a pair gives
\(p^{e-1}(p-3)\ne0\bmod3\). Thus all versions
have exactly the same nonzero support on TF25 inputs.

These trits permit extra even powers and charge them
as follows. Write \(N=w^2 u\) with \(u\) squarefree.
Every prime of \(u\) must be allowed. For \(w>1\)
the earlier repeated-factor calculation applies
verbatim after summing over **all integers**
\(w>B\) instead of primes, since both reciprocal-square
bounds already used that larger set. For fixed small
\(w\), sieve \(N/w^2\). The step is coprime to
\(w\), and counts for \(w^2 d\mid N\) remain valid
even when \(w,d\) have common factors. Consequently
the same 0.093838 bound and conditional 56.15%
price apply. None of the sums is a proof of primality.

### Counterexamples and evaluation

Run the additional check below.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B zero_trit.py
~~~

All 256 sign assignments and 255 CRT cases agreed
with the formulas. Among 35 nonzero CRT cases, 27
contained extra squares. Direct prime sums at 12,823
and 2,273 yielded 2 and 0. On the separate 281-input
grid, 137 cases had collisions. The single-sum rule
disagreed with the quadratic unit test 11 times,
including five lost primes. The two decompositions
disagreed nine times each. All 144 clean squarefree
cases agreed. Collision control is essential before
using the rule on a smaller population.

The tempting deletion of just the 384 specified
points fails. For
\(N=12823\cdot2939\cdot3251\) the global signs match,
but this shortcut returns 2 and the true sum is 0.
For every fixed-sign target the Jacobi sum over all
residues vanishes and deleting just those points
returns the same 2. The missing terms lie in whole
residue classes above the unknown factors. The
earlier height argument bounds gcd tests against
shifts **unless** the specialized argument equals a
shift rationally. In that case its difference vanishes
identically modulo every prime in the tested slot.
This is a known deletion. The bound does not control
algorithms that combine the actual Jacobi signs.
A fast evaluator of the complete sum remains open.

The final trit check used 1.10 wall and 1.05 CPU
seconds. Including two preliminary runs to target
the bad-factor example and add the 17-shift form,
the trit checks used 2.83 wall and 2.69 CPU seconds,
peak RSS below 37 MiB on the same machine.
