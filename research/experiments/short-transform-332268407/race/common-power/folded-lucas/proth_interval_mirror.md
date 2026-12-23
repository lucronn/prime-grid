# A common ternary series for the 7,398,429 surviving candidates

A single unweighted power series over three symbols can identify a label
with **at most 44 coefficient reads** when there are one to three matches.
The same series handles zero matches. It uses a common multiplier and
one substitution for every label. The difficult operation is extracting
those coefficients at the required distance. Ordinary powering would
take 2,457,705,141,048,360 full-width squarings across this mask.

[Replay](proth_interval_mirror.py) · [Grid and archive](grid_run_projection.md) · [Previous trit screen](proth_interval_trits.md) · [Time and probability model](proth_interval_budget.md)

The [diagonal extension](grid_proth_diagonal.md) gives a refined mask of
7,382,624 labels. Follow-up tests cover [splitting the index into two
axes](grid_proth_split.md), [recurrence jumps](proth_interval_recurrence.md)
and [shared modular powers](proth_interval_paths.md).

## The two blocks

Keep the [Proth interval](proth_binary_interval.md) and use only the
indices in the saved mask. Write \(K=2^{23},\,N=6K-1,\,A_i=6i+5\),
\(Y=2^{186964201}L^2\), \(L=\operatorname{lcm}_{1\le j\le N,(j,6)=1}j\),
\(n_i=1+Y/A_i\) and \(E=Y/2\). Put \(B=3^E,\ q=3^s,\ s=28\).
For every prime label \(n\mid B+1\). For every composite label
\(\gcd(B+1,n)=1\). In fact any common prime divisor has the order of 3
divisible by \(2^{186964201}\). Its cofactor in \(n\) would also be one
modulo that power of two, contradicting the size of \(n\) unless the
cofactor equals one.

For a common integer \(0<T<\min n_i/2,\ T\equiv1\bmod3\), use the formal
binomial series with 3-adic exponents
\[
 \beta_i=-T/n_i,\quad G(X)=\sum_i (1+X)^{\beta_i},\quad
 H(X)=G(X+X^B+X^{B+1}),\quad J=(q-1)B .
\]
By Frobenius, each summand of \(H\) has exponent
\(\alpha_i=(B+1)\beta_i\) on \(1+X\). Writing \([z]_a\) for the least
nonnegative residue, set \(h=[T/B]_n\). The low block
\([\beta]_B=(Bh-T)/n\) is an integer between zero and \(B-1\) since \(B>n\).
The next block of \(\alpha\), consisting of \(s\) base-three digits
starting at position \(E\), equals
\[
 \left[\frac{\alpha-[\alpha]_B}{B}\right]_q=[-(T+h)/n]_q .
\]
It consists entirely of twos exactly when \(T+h-n=0\bmod q\). At a
prime \(h=n-T\). A composite has \(T+h-n\ne0\) because \(B+1\) is a unit
and \(0<T<n\). Taking \(q>\max n_i\) makes the screen exact.
The short choice above allows false matches with the bound below.

In the original \(G\) the two blocks of \(s\) trits at offsets 0 and
\(E\) must add to \(q-1\). This is a digit-by-digit complement. One
can also read the match count modulo three by summing along a diagonal,
\[
 [X^J]H=\sum_{i=0}^{q-1}[X^{J-i(B-1)}]G .
\]
Indeed for a monomial of degree \(m\), taking \(r\) factors of
\(X^{B-1}(1+X)\) after extracting \(X^m\) requires
\(m=J-r(B-1)-u,\ 0\le u\le r<q\). Then \(m\bmod B=r-u\).
Lucas's theorem gives \(\binom mr=0\bmod3\) unless \(u=0\).
The surviving coefficient is one. This holds for \(q\le B\).
For \(q=B\) the finite sum stops before the constant term.

## Recovering a candidate without assigning weights

For \(0\le d<3^{16}\), Lucas's theorem gives
\[
 C(d)=[X^{J+d}]H=\sum_{\text{matches }i}\binom{a_i}d\bmod3,
 \qquad a_i=[-TA_i/(Y+A_i)]_{3^{16}} .
\]
Each tag starts with trit 1. Recover \(A_i=-a_iY/(T+a_i)\bmod3^{16}\),
then solve \(6i=A_i-5\bmod3^{16}\). The result is unique since
\(K<3^{15}\). A common first \(r+1\) trits means equal indices modulo
\(3^r\), by subtracting the two fractional expressions.

* \(C(0)=1\) gives a singleton under the promise. Read each other trit
  with \(C(3^k)\), \(1\le k\le15\).
* For two matches use \(C(3^k)\) and \(C(2\cdot3^k)\). They give the sum
  of the trits and the count of twos. At the first differing place \(p\)
  assign the two values in increasing order. Each later pair is recovered
  from its sum and \(C(p+3^k)\), its dot product with that first pair.
  This takes 31 reads including the count.
* If \(C(0)=0\), look for a place where the sum or count of twos is
  nonzero. Three identical trits give two zeros. Every nonconstant triple
  gives the exact multiplicities and has a singleton value. If the
  singleton is 2, \(C(2p+3^k)\) gives its trit at any other position.
  Otherwise, with singleton \(v\) and repeated value \(w\), use
  \((C(p+3^k)-wC(3^k))/(v-w)\). All earlier sums are already zero.
  Three labels cannot agree through \(k=14\) since \(2\cdot3^{14}>K-1\).
  First difference at \(i\le14\) costs at most
  \(1+2i+(i-1)+2(15-i)=30+i\le44\) reads. With no differing place the
  list is empty under the promise.

For more than three matches the decoder can be ambiguous. Each proposed
answer requires the individual Proth proof
\(3^{(n-1)/2}\equiv-1\bmod n\), followed by independent verification.

## Shared multiplier and error

Let \(R=2^{332192813}\). Choose a uniformly random prime
\(P\in[2^{159},2^{160})\), and \(U\) uniform modulo \(P\) in standard
representatives. Set \(w=\lfloor RU/P\rfloor\), \(T=1+3w\).
The replay checks \(6NR<Y<366000000R\), so \(T<n/2\) throughout.
A given composite can pass only if
\[
 0<\|aT/n\|<1/q,\qquad a=[(1+B^{-1})/q]_n .
\]
Here \(a\) is a unit and the norm denotes distance to the nearest integer.
This follows by reducing the nonzero integer \((T+h-n)/q\) modulo \(n\).
For a uniform integer \(w\) in \([0,R)\), the residues of \(aT\) are
distinct even up to sign since the sum of any two allowed \(T\)'s is
below \(n\). The probability is at most \(n/(qR)\).

The short draw differs from uniform \(w\) by less than \(10^{-35}\)
at each Fourier frequency. Write \(e(x)=\exp(2\pi i x)\),
\(H_m(x)=m^{-1}\sum_{r<m} e(rx/m)\) starting at \(r=0\).
For \(|\theta|\le1/2\), Fourier expansion of the remainder \([RU]_P\)
as in the [binary estimate](proth_binary_compact.md) gives
\[
 \mathbb E_{U\bmod P} e(\theta w)
   =\sum_{|j|\le(P-1)/2}H_P(-\theta-j)H_P(R(\theta+j)).
\]
The uniform target is \(H_R(R\theta)\). If \(|R\theta|\le P/2\),
the \(j=0\) product differs from this target by at most
\(\pi/P+\pi/R\). To see this, put \(C(x)=\int_0^1 e(xt)\,dt\).
Then \(C(x)=H_P(x)C(x/P)\) and \(|1-C(y)|\le\pi|y|\).
For \(|x|\le P/2\), \(|H_P(x)|\le\min(1,1/(2|x|))\) gives
\(|H_P(x)-C(x)|\le\pi/(2P)\). Finally
\(C(-\theta)C(R\theta)=H_R(R\theta)|C(\theta)|^2\),
and \(1-|C(\theta)|^2\le2\pi|\theta|\).
Outside this central case the uniform target has magnitude at most \(1/P\).

For all remaining terms use the nearest nonzero multiple \(k\) of \(P\)
to \(x=R(\theta+j)\). For fixed \(j\), it lies within \(2^{159}\) of
\(x\) and satisfies \(|k|<2^{332192813+161}\).
At most \(\lfloor(332192813+161)/159\rfloor\) allowed primes
divide it. The sum of \(\min(1,1/(2|x-k|))\) over possible integers
is below 115 by harmonic comparison. The first factors have a common
majorant summing below 115 as well. The prime population exceeds
\(3\cdot10^{45}\) by the [prime-count estimates](proth_interval_trits.md).
Together these bounds give the claimed error.

The Fourier absolute sum of the indicator of one interval on
\(\mathbb Z/n\) is bounded by \(3+\log n\). Include the zero residue
in the interval since it is unreachable. Multiplication by \(3a\)
permutes frequencies. The mask gives \(\sum_i1/A_i<2.485\) by rounding
each summand up to a multiple of \(2^{-60}\). Summing the uniform bound
and Fourier errors gives **less than 0.0000398** probability of even
one false hit at 28 trits, or **less than \(1.57\cdot10^{-17}\)** at 54.
These probabilities apply to a fresh shared draw.

Under the [shared-residue model and GRH](proth_interval_budget.md),
the probability of at least one prime exceeds 0.6334. The joint bound on
four labels gives probability at most
\(\binom{7398429}{4}(1.37276\cdot10^{-7})^4\) of four or more.
After subtracting this and the 28-trit error, the model gives a lower
estimate of **58.90%** for one usable output if the coefficients can be
read. That estimate assumes the model for the fixed family and applies
before timing. With the T4 planning rates, one proof and recheck leave
28,714,999 seconds for the entire screen, about 7.55 days per read if
44 are needed. The T4 rate extrapolates from Mersenne arithmetic.

## Which computations did work?

* Polynomial substitution on all 316 basis inputs in four small rings
  reproduced the finite diagonal, including \(q=B\). Literal 3-adic
  division on 844 scaled label and seed combinations included 400
  prime cases and 14 short false passes. All 400 prime cases passed.
* With \(Y=176168960\), \(T=1\), the actual \(3^{88084480}\) was
  materialized at 139,610,598 bits. The four inputs were 35,233,793,
  16,015,361, 10,362,881 and 7,659,521. The latter three are prime.
  Even though the count was zero modulo three, 17 reads recovered
  16,015,361. Direct modular powers and independent trial division agreed.
* For the full saved list use the illustrative \(P=2^{159}+299\),
  \(U=314159265358979323846264338327950288419716939937\).
  At the early offset \(k=28\) in place of \(E\), the exact residues
  of \(Y,T\) modulo \(3^{56}\) were 481926373056317095033264247 and
  517789309531283822801567020. Shared four-digit arithmetic in radix
  \(3^{14}\) and independent GMP inversion at all labels agreed. At
  14 trits the matches were indices 3,806,275, 5,622,051, 8,373,910.
  The decoder returned 5,622,051 after 31 reads. No match lasted
  15 trits. These early checks supply no primality information.
  The decoder also passed 2,006 synthetic controls.

## A limit on computing the substitution by raw coefficient sums

Fix the actual low blocks for the illustrative draw. Allow each second
block \(b_i\) of \(G\) to vary freely in \([0,q)\), keeping all other
trits fixed. Any fixed affine linear reconstruction of \(C(0)\) from
ordinary coefficients of \(G\) valid on these controls requires at least
**1,860,638,713,920 distinct coefficients**.

Indeed, vary only one label. A raw coefficient is a constant plus a
multiple of \(\binom{b_i}r\), where \(r\) is the block of its index
starting at \(E\). The required row for \(\ell=[\beta_i]_q\) is
\[
  [b_i=q-1-\ell]=\binom{b_i+\ell}{q-1}
   =\sum_r\binom{\ell}{q-1-r}\binom{b_i}r \pmod 3 .
\]
The triangular binomial basis forces every nonconstant index with
nonzero coefficient to occur. By Lucas, \(q-1-r\) can have any trits
bounded coordinatewise by those of \(\ell\). The last trit of \(\ell\)
is 1, so \(r=0\) never contributes. Three surviving labels
1,024,306, 5,857,048 and 6,789,481 each give \(3^{21}2^6\) required
indices. Counting their union by taking coordinatewise minima on
intersections proves the bound.

This limits linear reconstruction from raw coefficients on variable
blocks. The actual distant blocks are correlated by a common power.
An efficient method for the composed series would need to exploit more
structure. The full prize-size coefficient has yet to be evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_mirror.py
~~~
