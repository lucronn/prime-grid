# Odd binomial sums as an exact Proth test

For the [4,798,678 screened candidates](proth_eta_band34.md), testing
equality of the odd binomial sums at a single power-of-two spacing
suffices for primality. The comparison works modulo every prime
divisor of a composite. A randomized variant returns 80 residues
with probability of any false pass below \(2^{-96}\).
Computing either version cheaply remains open.

On smaller inputs the complete test kept 218 primes and rejected
1,456 composites. A single selected equality can pass on composites.
With previously supplied prime divisors, the first equality failed
on all 4,298 sampled records at each of three small spacings.
[Replay](grid_proth_oddchannels.py)

## Two ways of folding the row

Let \(N=1+k2^m\), k positive odd, \(D=2^r\) with \(3\le r<m\).
Put \(n=N-1\), \(B(X)=(1+X)^n\) and
\[
 a_j=\sum_{\substack{0\le i\le n\\i\equiv j\bmod 2D}}\binom ni,
 \qquad S_j=a_j-a_{j+D},\quad 0\le j<D.
\]
These are coefficients modulo \(X^{2D}-1\) and \(X^D+1\), respectively.
Reflection in the middle of the row gives \(S_{D-j}=-S_j\)
for \(0<j<D\). At a prime N each odd \(a_j=1/(2D)\bmod N\)
because \(\binom ni=(-1)^i\bmod N\) and each odd class contains
\(n/(2D)\) terms.

For a prime divisor q of N we have the following implications.

1. If \(D>2k\) and \(S_j=0\bmod q\) for every odd \(j<D/2\),
   then \(q=\pm1\bmod D\).
2. If \(D>2k+2\) and all the odd \(a_j\) agree modulo q,
   then \(q=1\bmod 2D\).

For the first statement take all D primitive \(2D\)-th roots x in
an algebraic closure of \(\mathbf F_q\). The vanishing odd
coefficients give \(B(x)=B(-x)\). Consequently
\[
 u=(1-x)/(1+x),\qquad u^{k2^m}=1 .
\]
These D values of u are distinct. If \(q\ne\pm1\bmod D\) or
\(q=1+D\bmod 2D\), some power \(q^d\) equals \(1+D\bmod 2D\).
For \(q=1\bmod4\) start from q. For \(q=3\bmod4\) start from
\(q^2\), since \(1+v_2(q+1)\le r\) in this case. Squaring increases
the valuation of the difference from one by one each time.
Frobenius then sends \(x\) to \(-x\) and \(u\) to \(u^{-1}\).
As \(q^d+1=2\bmod4\), we get \(u^{2k}=1\), impossible for D
distinct values. This also excludes \(q=1+D\bmod 2D\).

Under the second hypothesis \(B(x)=B(-x)\) for every \(2D\)-th root
other than \(1,-1\), since the sum of the odd monomials vanishes
there. Suppose \(q=-1\bmod D\). At every D-th root other than
\(1,-1\) we have \(x^q=x^{-1}\), so \(u^q=-u\). Thus
\(u^{q-1}=-1\). As \(v_2(q-1)=1\), the order of u has 2-part
exactly four and odd part dividing k. Hence \(u^{2k}=-1\), impossible
at \(D-2>2k\) distinct values. The strict bound matters for this
local statement. With \(N=49\), \(D=8=2k+2\), the odd sums all
agree modulo \(q=7\).

## Applying the first implication at prize size

Write \(M=332192807\), \(h=2+3t\), \(0\le t<2^{26}\),
\(N=1+h2^M\), \(v=v_2(h)\), \(k=h/2^v\), \(m=M+v\).
Take **\(r=83,065,263\)**. The [short certificate descent](suffix.md#divisor-exclusion)
excludes every proper divisor greater than one congruent to either
sign of one modulo \(D=2^r\). To apply it take \(b=28-v\),
\(L=1218\) and verify for \(0\le v\le27\)
\[
 k<2^b,\quad 3r\le m,\quad 4r-m\ge6+(2L+1)b,\quad
 L(4r-m-1-2b)\ge m-3r+b+2 .
\]
Since \(M=2\bmod3\), the only cube exceptions would have
\(h=2c^3\). The replay checks the saved mask against every such
index. Thus every prime divisor of a composite violates the
necessary condition for all the paired equalities to hold.
It follows that N is prime if and only if the \(D/4\) odd
coefficients \(S_j\) with \(1\le j<D/2\) all vanish modulo N.

## A randomized check of these equalities

Index the coefficients by \(j=2i+1\), \(0\le i<2^{r-2}\).
Write i in w = 408 bit words \(i_b\) with the last word padded by
zeros, using \(s=\lceil(r-2)/408\rceil=203592\) words. Form
\[
 F(Z)=\sum_i S_{2i+1}\prod_{b=0}^{s-1} Z_b^{i_b}.
\]
This polynomial has degree at most \(s(2^{408}-1)\) and is
nonzero modulo each prime divisor q of a composite because its
monomials are distinct.

For each word choose a random polynomial \(Z_b(T)\) of degree
below 16 with independent uniform coefficients in \([0,2^{34})\).
The draws can be shared across all candidates and require
**13,844,256 bytes** in total. Evaluate F modulo N and each of
\[
 T^{16}-3,\qquad (T^{16}-1)^2-3,\qquad (T^{16}-1)^2-2.
\]
Require every coefficient of the three remainders to vanish.
Every genuine prime passes.

For a composite label, \(N=17\bmod24\) implies \((3/N)=-1\).
Choose a prime divisor q with \((3/q)=-1\). At least one of the
three polynomials is irreducible over this field.

* For \(q=1\bmod4\), use the first polynomial.
* For \(q=7\bmod24\), \(1+\sqrt3\) has nonsquare norm \(-2\)
  over the quadratic field, giving the second polynomial.
* For \(q=19\bmod24\), 2 is a nonsquare and \(1+\sqrt2\) has
  nonsquare norm \(-1\), giving the third.

Indeed, over any of these starting fields with \(-1\) square,
adjoining a square root of a nonsquare a gives a new nonsquare
because its norm is \(-a\). Iterating four times proves the
degree-16 claim over the starting field. In the last two cases the
sixteenth power of the final root already generates the quadratic
field, giving degree 32 over \(\mathbf F_q\).

The chosen extension contains \(2^{544}\) distinct possible values
of each random word since \(q>2^{34}\). Schwartz–Zippel and the union
bound give error at most
\[
 4798678\,s(2^{408}-1)/2^{544}<2^{-96}.
\]
This bounds error over the random choices for fixed candidates.
The [existing probability model](proth_eta_one.md#cost-of-the-missing-step)
allocates **7.037 seconds per label** for 3,840,000 selected labels
at just over 50% modeled odds. A passing candidate still needs a
Proth proof and independent verification.

## What one equality catches

The small replay takes \(3\le r\le7\), every positive odd \(k<D/2\),
and \(r+1\le m\le r+27\). Modular polynomial powers and FLINT
primality agreed on all 1,674 inputs. Direct integer binomial
summation agreed with the folded coefficients on all 106 rows with
\(n<3500\). For 36 rows with \(n\le512\) an independent walk count
also verified the integer formula below.

At \(N=33,D=8\), the values of \(S_1,S_3\) are 14 and 0 modulo N.
At \(N=197633=257\cdot769,D=32\), they are 0 and 65,792.
The latter spacing is below the theorem's threshold. These cases
exclude an unrestricted rule based on either selected equality.
Whether the first equality alone suffices on the full selected
population remains open.

The replay takes every 113th record starting at zero in the
[31-to-34-bit archive](proth_eta_band34.md). The 4,298 records
cover 4,295 distinct labels. For each known prime divisor q and
\(D=4,8,16\), reduce n modulo \(q^f-1\) where f is the order of q
modulo \(2D\). This works since every root of \(X^D+1\) lies in
\(\mathbf F_{q^f}\) and differs from \(-1\). In all 12,894 checks
\(S_1\ne0\bmod q\).

For \(D=4\) an independent calculation uses the Pell numbers
\(P_j=[\sqrt2](1+\sqrt2)^j\). The exact formula is
\[
 S_1=(-1)^{n/8}2^{n/4}P_{n/2}.
\]
Indeed at \(\zeta=e^{\pi i/4}\) we have
\(B(\zeta)-B(-\zeta)=2\sqrt2 S_1\) and
\((1\pm\zeta)^2=\zeta(\sqrt2\pm2)\). The known q also gives the
period divisor \(q^2-1\) for powering \(1+\sqrt2\). These checks
validate the predictor on supplied factors. The sample provides
no evidence of a fast way to compute the first equality on the
unresolved candidates.

## Why direct evaluation still misses the budget

For odd \(1\le j<D/2\), \(|S_j|\) counts walks of length n from D
to \(D+2j\) on the path with vertices \(1,\ldots,2D-1\) and steps
of size one. Reflection at the absorbing boundaries 0 and \(2D\)
gives the count
\[
 \sum_{\ell\in\mathbb Z}
 \left[\binom n{n/2+j+2D\ell}-\binom n{n/2+j+D+2D\ell}\right]
 =(-1)^{n/(2D)} S_j .
\]
This formula also follows by the walk recurrence, since the image
sum has zero boundary values and starts with one walk at D.
Each pair of steps can return to D in two ways. Taking \(n/2-j\)
such loops and then walking straight to \(D+2j\) gives
\(|S_j|\ge2^{n/2-j}\).

At prize size \(n/2-j>2^{M-1}\). For an exact rational formula with
inputs of at most \(M+28\) bits, let H bound the base-two log of
absolute numerators and denominators. Each layer of binary additions,
subtractions, products or quotients increases this bound to at most
\(2H+1\). Thus even computing one exact coefficient requires
**at least 332,192,778 layers**. This bound concerns exact identities,
including evaluating them by reduction. Methods exploiting the
specific modular answer may escape it.

An explicit folded vector has \(2^{83065263}\) entries. Even charging
the direct binary powering method only one \(M\)-bit dense write per
square for M squares per input, the 3,840,000-input plan takes over
5,248 years at 320 GB/s. The small random output gives no demonstrated
reduction in that calculation.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_proth_oddchannels.py
~~~
