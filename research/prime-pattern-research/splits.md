# Additive splits as primality witnesses

## Protocol · 2026-12-16

For an odd \(N\) take ratios \(A/(wN-A)\) with positive
endpoints coprime to \(N\), first \(w=1\), then also
\(w=2\). Each is \(-1\bmod N\). Seek a product with
odd total exponent whose rational valuations are all
divisible by \(2^{s-1}\) for \(N=1+k2^s\) in the
[plus interval](digit_sieve.md). This is a sufficient
condition by the [signed-order argument](relations.md).
The aim is to produce such a product from the splits
directly, avoiding a prior run of the full primality test.

* Test completeness by expressing a general modular
  multiplication as a product of splits. Use Euclidean
  convergents and compare one or two permitted totals.
  Seek a guaranteed halving of the remaining multiplier.
  For prime inputs try randomizing the pivot with short
  products of small primes and use multiplicative character
  sums to prove sufficient mixing. Account for the expense
  of obtaining and using the randomizers.
* For every ordered unit pair on \(N=19,31,35,49,55,61,85\)
  replay the two deterministic constructions by exact
  rational multiplication. Check every factor exit by
  division. Count splits, recursion lengths and factors.
  For the primes compare all directly enumerated good
  fractions \(k/j\) with the predicted halving pivots.
  Reject on a single unverified equality or exit.
* For every odd upper-half multiplier at \(s=5,6,7,9,10,11\)
  sieve through 23. As a direct generator use all
  \(A=1,\ldots,2s\) and \(A=2^j,\ 0\le j<2s\),
  all with \(w=1\). Search all signed combinations by
  exact elimination modulo \(2^{s-1}\). Use the same
  trial information for the uniform and through-97
  comparators. Charge the generator for factoring the
  split endpoints. Count unique selected primes, misses,
  false selections and times through verification.
  Independently label by complete trial division and
  Proth or failed strong tests. Also translate every
  positive Proth transcript into a split witness with
  both totals allowed. Verify it by prime valuations.
  This last control uses known labels and has no
  predictive credit.
* Test the scalability of a fixed symbolic dictionary
  by a [private prime divisor bound](specialize.md).
  Require an exceptional fraction below \(2^{-1000}\)
  over raw inputs before rejecting a random-block route.
  Separately check whether an invariant subset could
  compress the ordinary Gauss product without paying for
  all unit tests. Use the independently reported dyadic
  coset controls at \(p=41,97,113,193,641,769\).

All small tests are exact censuses without fitting. Keep
the binary and degree-eight confirmation data reserved.
Retain the same TF26 target pricing, one independent
replay and overhead sensitivity as in [the traffic study](literal_paths.md).

## Every modular product has a split proof or a factor

Write \([x]\) for the positive residue of a unit modulo
\(N\), and \(E(c,i)=ci/[ci]\) for \(1\le c,i<N\)
coprime to \(N\). Let \(w=1\) when using only strict
splits of \(N\), and \(w=2\) when splits of \(2N\)
are also allowed. For \(c=1\) use the empty product.
For \(c>1\) apply Euclid with
\[
 r_{-1}=N,\quad r_0=i,\quad q_{-1}=0,\quad q_0=1,
 \qquad
 r_{\ell+1}=r_{\ell-1}-a_{\ell+1}r_\ell,\quad
 q_{\ell+1}=a_{\ell+1}q_\ell+q_{\ell-1},
\]
using the ordinary division quotients. Stop at the
first \(t\) with \(c r_t<wN\), which exists since the
final positive remainder is one. Set \(j=q_t,\ b=r_t\).
The identities
\[
 q_\ell r_{\ell-1}+q_{\ell-1}r_\ell=N,\qquad
 q_\ell i=(-1)^\ell r_\ell\bmod N
\]
show that a nonunit \(q_\ell\) or \(r_\ell\) exposes
a proper factor by gcd. In the unit case the first
\(t\) strict splits telescope to
\[
 A=\prod_{\ell=1}^t
   \frac{q_\ell r_{\ell-1}}{q_{\ell-1}r_\ell}
 =\frac{ji}{b}.
\]
Put \(z=[cb]\), \(y=[ci]\). The ratio \(B=cb/z\) is
one when \(cb<N\). If \(N<cb<2N\), use the two splits
\[
 B=\frac{cb}{2N-cb}\frac{N-z}{z}.
\]
The first reduces to a strict split whenever \(cb\)
is even. Let \(C=1\) for even \(t\) and \(C=z/(N-z)\)
for odd \(t\). Since \([jy]=[(-1)^t z]\), one has the
exact rational identity
\[
 E(c,i)=A B C/E(j,y).
 \tag{1}
\]
All endpoints are units. If \(t>0\) the preceding
remainder was at least \(wN/c\), and the split identity
gives \(j<c/w\). Otherwise \(j=1\). Thus strict splits
alone always suffice at prime inputs. The number per
level is \(O(\log c)\) since the denominators grow
at least as fast as Fibonacci numbers. The strict
construction costs \(O(c\log c)\) rows in this bound.
Allowing the second total guarantees \(j\le c/2\)
and costs **\(O(\log^2 c)\)** rows.

On a prime \(N=1+k2^s\) take a quadratic nonresidue
\(a\). Use (1) along the binary chain for
\(a^{(N-1)/2}\), doubling existing row exponents at
squares. The product is exactly \(a^{(N-1)/2}/(N-1)\).
Append the split \((N-1)/1\). The result is a rational
\(2^{s-1}\)-st power with odd total split exponent, since
every product in (1) has positive sign modulo \(N\).
Conversely the [order theorem](relations.md) proves
primality from any such signed valuation witness.
Thus either choice of permitted totals gives a complete
criterion, including the requirement to check all units.

## Strict splits also have polynomial size

There is a separate construction for **prime** \(p=N\).
Write \(L=\log p\) in natural units. It uses an expected
\(O_\epsilon(L^{5+\epsilon})\) strict splits per product
for any fixed \(\epsilon>0\). The proof below includes
explicit mixing estimates at the target, where the
algorithm's sampling costs are prohibitive.

For \(2\le c<p\) put \(J=\lfloor c/2\rfloor\) and
\(K=\lfloor p/c\rfloor\). Use the good set
\[
 G=\{r/j\bmod p:1\le j\le J,\ 1\le r\le K,\
                   \gcd(j,r)=1\}.
\]
All fractions are distinct since the cross-products are
below \(p\). At least \((2-\zeta(2))JK>p/18\) survive
by summing the counts with a common divisor. Here
\(J\ge c/3,\ K>p/(2c)\). For \(i=r/j\bmod p\), the
rational \(((ji-r)/p)/j\) is reduced and approximates
\(i/p\) to error \(r/(pj)<1/(2j^2)\). Legendre's
continued fraction criterion gives a convergent. Its
remainder is \(r<p/c\), so the first strict pivot has
denominator at most \(j\le c/2\).

### Mixing by factored multipliers

For fixed \(B>1\), sample uniformly a product from
\(\mathcal A_B\) of
\(h=\lfloor\log(p-1)/(B\log L)\rfloor\) distinct primes
through \(L^B\). Their products are distinct integers
below \(p\). The elementary bound
\(\pi(x)\ge x/(2\log x)\) for \(x\ge2^{27}\)
follows by using the middle binomial coefficient with
top index \(2\lfloor x/2\rfloor\). Its log is at least
\((x-2)\log 2-\log(x+1)\), and each prime contributes
at most \(\log x\) by the prime-power floor formula.
Consequently
\[
 |\mathcal A_B|\ge(\pi(L^B)/h)^h
 \ge\exp\{(L/(B\log L)-2)((B-1)\log L-\log2)\}.
\]
This is at least \(p^{1-1/B-o(1)}\). At the target
\(2^{27}<L<L+1<2^{28}\) gives the lower exponents
0.967 for \(B=32\) and 0.65 for \(B=3\).

Take two independent products \(t_1,t_2\) and set
\(\tau=t_1t_2\). For every fixed \(i\), multiplicative
Fourier inversion and Parseval give
\[
 \left|\Pr([\tau i]\in G)-\frac{|G|}{p-1}\right|
 \le \max_{\chi\ne1}\frac{|\sum_{x\in G}\chi(x)|}{p-1}
               \frac{p-1}{|\mathcal A_B|}.
 \tag{2}
\]
Indeed the two independent samples supply the square
of each normalized Fourier coefficient in absolute
value. Their sum is \((p-1)/|\mathcal A_B|\).

For a nonprincipal character the first factor on the
right is at most \(100(1+L)p^{-1/20}\). Here are
details of the short-sum estimate. For \(S(H)=\sum_{n\le H}\chi(n)\)
use
\[
 |S(H)|\le (2+L)Hp^{-1/20}
       +6(1+L)^{1/4}H^{1/2}p^{1/5}.
\]
For \(H>p^{9/16}\), completion using the prime Gauss
sum and the harmonic bound gives
\(\sqrt p(1+L)\), sufficient. For smaller \(H\) take
\(X=\lfloor Hp^{-3/10}\rfloor,\ Y=\lfloor p^{1/4}\rfloor\).
If \(X=0\) use the trivial bound. Otherwise average
shifts by \(xy,\ x\le X,\ y\le Y\), losing at most
\(2XY\) at the endpoints. Since \(XH<p\), two fractions
\(n/x\) equal modulo \(p\) are equal as rationals.
Their multiplicities \(V\) have
\(\sum V^2\le2HX(1+\log X)\) by counting reduced
ratios as in the [earlier shift proof](regulator.md).
For \(T(v)=\sum_{y\le Y}\chi(v+y)\),
\[
 \sum_{v\bmod p}|T(v)|^4\le3pY^2+3\sqrt p\,Y^4 .
\]
There are at most \(3Y^2\) quadruples with no singleton.
For the rest use Weil's multiplicative character sum
bound on the product of four linear factors, two with
exponent one and two with exponent
\(\operatorname{ord}(\chi)-1\). A singleton prevents
a perfect power of that order, and there are at most
four distinct roots. Hölder bounds the averaged sum
by \((HX)^{1/2}(\sum V^2)^{1/4}(\sum|T|^4)^{1/4}/(XY)\).
Rounding \(X,Y\) down costs a constant below the six
used above.

Möbius-expand coprimality in \(G\). Apply the estimate
to the longer side of the rectangle after division
by each common divisor, and the trivial bound to the
shorter one. Writing \(U=\max(J,K)\ge\sqrt{p/6}\),
the resulting bound divided by \(JK\) is at most
\[
 (2+L)\zeta(2)p^{-1/20}
 +6(1+L)^{1/4}\zeta(3/2)U^{-1/2}p^{1/5}.
\]
This proves the stated Fourier bound. In particular
\(B=32\) makes the error in (2) below \(2^{-5000000}\)
at target size. For \(c\le L^{32}\), completion alone
on the longer side gives a bound
\((1+L)^{34}p^{-1/2}\) on the first factor, since
\(J\le L^{32}/2\) and the shorter-side harmonic sum
costs at most \(1+\log J\). Here \(B=3\) gives the
same error target, and \(B=2+\epsilon\) suffices
asymptotically.

### Constructing the rows

Test the strict pivot on \([\tau i]\), redrawing until
the denominator halves. The success chance exceeds
\(1/20\) at both levels with fresh draws, and unsuccessful
draws require no proof rows. Use the exact identity
\[
 E(c,i)=E(c,[\tau i])\, E(\tau,i)/E(\tau,[ci]).
\]
Here \(E(\tau,x)=\tau x/[\tau x]\) even for \(\tau>p\).
The last two ratios telescope by multiplying in the
prime factors of \(\tau\) one at a time. In the first
ratio only its next recursive call needs another pivot.
There are \(O(L)\) halving levels with \(O(L/\log L)\)
prime factors per accepted randomization. For each such
factor the second construction takes \(O(\log L)\)
halving levels, each using \(O(L/\log L)\) primes
through \(L^{2+\epsilon}\). Each innermost multiplier
uses \(O(L^{2+\epsilon}\log L)\) deterministic strict
rows. Multiplying these bounds yields the claimed count.
For the asymptotic estimate one may take \(0<\epsilon\le1\).

This is a proof size result. Even at one top-level
randomization the stated construction draws at least
741,498 prime choices in the two sets, before retries.
Sampling uniformly requires, for example, rejection
sampling with exact primality checks and duplicate removal.
Literal fixed-width writes of the two running products
per accepted draw would exceed 61 TB per top-level
pivot at 100 million digits. This calculation omits
the nested pivots, endpoint verification and setup.
The deterministic two-total construction avoids those
costs. Both still use the residues of the original
multiplication. Neither construction supplies a promising
untested input by itself.

## An implicit Gauss product

For another approach take a subset \(S\) of
\(1,\ldots,(p-1)/2\) invariant under multiplication by
\(g\) followed by centering up to sign. At a prime where
\((g/p)=-1\), its order \(n\) is a multiple of \(D=2^m\).
The product of the chosen representatives can be canceled
in a modular multiplication proof if they are all units.
Can a short collection of arithmetic progressions give
such a subset?

More generally take weights in \(\mathbb F_p\) invariant
under multiplication by \(g\). In
\(\mathbb F_p[X]/(X^p-1)\) let \(F\) be their generating
polynomial and \(Y=F-F(1)\). If \(Y\ne0\), the order
\(j\) of \(Y\) at one is a positive multiple of \(n\).
Comparing the first nonzero terms of
\(Y(X^g)=Y(X)\) gives \(g^j=1\). Suppose \(B\) has
order \(h\le n\) at one and \(BY\) has at most \(n+h\)
nonzero coefficients after cyclic reduction. Its order
is at least \(n+h\) unless the product already vanishes.
A nonzero polynomial of degree below \(p\) with \(t\)
terms has order at most \(t-1\) at one by the falling
factorial Vandermonde determinant. Hence \(BY=0\).
Then \(j\ge p-h\) forces \(j=p-1\), since \(n\mid p-1\).
The weights are constant off zero, as
\((X-1)^{p-1}=\sum_{i=0}^{p-1}X^i\).

For a union of \(T\) disjoint intervals with common
nonzero step \(b\) on the half-set, take the symmetric
indicator of \(\pm S\). With \(B=X^b-1\), \(BY\)
has at most \(4T+2\) terms. Thus any nonempty proper
invariant subset needs \(4T+2>n+1\), at least \(D/4\)
intervals. For the whole half-set, requiring that
every representative be a unit already tests primality.
The [digit rank study](orbit_rank.md) considers general
complex weights and representations.

## Controls and cost

Run [python3 -B splits.py](splits.py),
[python3 -B split_check.py](split_check.py) and
[python3 -B specialize.py](specialize.py).
The two deterministic versions each received 12,860
unit pairs. Strict splits completed 11,082 exact products
with 1,778 proper factor exits, maximum depth seven and
28 rows. Allowing both totals gave 11,784 products and
1,076 proper factors, maximum depth four and 20 rows.
All 1,671 good fractions had a halving pivot. The 204
proper invariant subsets had minimum run counts 3, 10,
6, 20, 49 and 83 at the six primes in protocol order,
independently reproduced from the dyadic cosets.

The fixed dictionary selected **zero** of 139 primes in
311 TF23 survivors out of 952 raw inputs. The valuation
solver eliminates odd pivots, dividing by two when all
remaining coordinates are even. An independent dual
solver found an explicit vector \(x\) satisfying
\(M x=2^{s-2}\mathbf1\bmod 2^{s-1}\) for every valuation
matrix \(M\), ruling out any odd annihilating combination.
The fixed method took 0.08813 s versus 0.00141 s for
testing all survivors and 0.00203 s after deeper trial
division, which kept 236. Empty selection gives zero
recall and undefined precision. Translating the 139 known
positive proofs took 0.20869 s with verification. There
were 110,633 generated rows and 29,444 after merging and
reducing weights modulo \(2^{s-1}\).

The [private-prime proof](specialize.md) rules out these
fixed templates on almost the entire target interval.
Independent reviews checked the Euclidean identity,
mixing constants, sign specialization and interpolation.
The three final runs took 1.05 CPU seconds combined on
the Apple M4, with under 21.5 MiB peak RSS. No target
throughput gain is supported. The model remains 4,972,340
TF26 tests and one replay, about 355,449 T4-years before
the 75-day overhead allowance.
