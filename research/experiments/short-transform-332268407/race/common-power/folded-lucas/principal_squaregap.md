# Two fixed theta products and a square-divisor exclusion

Let \(m=332192807,\ n=1+k2^m,\ k=2+3t,\ 0\le t<2^{26}\).
All these numbers are \(17\bmod24\), so in particular they are nonsquares.
Put \(\Theta(q)=\sum_{a\in\mathbf Z}q^{a^2}\).
For **every** such n, including the unsieved inputs, primality is equivalent to
\[
 [q^n]\Theta(q)^4=16\bmod32,\qquad
 [q^n]\Theta(q)^3\Theta(q^3)=0\bmod 2^{42863596}.
\]
The second congruence uses about 12.9% as many bits as n. The
[finite certificate](principal_squaregap.py) verifies the bound once for
all k. It gives no shortcut yet for extracting the two coefficients at
the required indices. A selected prime still needs an independent
[Proth check](proth_eta.md).

## What the two coefficients measure

Let \(\chi=\chi_{-3}\chi_{-4}\), where the factors are the quadratic
characters of conductors 3 and 4. Write
\(\sigma(n)=\sum_{d\mid n}d,\ S(n)=\sum_{d\mid n}\chi(d)d\).
At these n the two coefficients are \(8\sigma(n)\) and \(-12 S(n)\).
The first is Jacobi's four-square formula. For the second, use
weight-two Eisenstein series \(E_{\alpha,\beta}\) whose coefficient
at index \(j\ge1\) is \(\sum_{d\mid j}\alpha(j/d)\beta(d)d\).
The identity is
\[
 \Theta(q)^3\Theta(q^3)
 =-E_{1,\chi}+6E_{\chi,1}
   +3E_{\chi_{-3},\chi_{-4}}-2E_{\chi_{-4},\chi_{-3}} .
\]
Both sides are holomorphic modular forms on \(\Gamma_0(12)\)
of weight two and character \(\chi\), by the theta transformation
law and Eisenstein construction. The only nonzero constant term
among the four Eisenstein series is \(-1\) in the first, since
\(\sum_{a=1}^{12}\chi(a)a^2=48\). Both sides begin \(1,6,12,10,18\).
The index is 24, giving vanishing bound \(2\cdot24/12=4\) for
a nonzero difference. At \(n=5\bmod12\), the four positive-index
coefficients reduce respectively to \(S,-S,-S,S\).

Every prime passes both congruences. Conversely, complementary
divisors are equal modulo four since n is 1 modulo four. Each pair
therefore sums to 2 modulo four, so \(\sigma(n)\equiv\tau(n)\bmod4\).
The first test forces exactly one prime p to have odd exponent, of
the form \(4a+1\). Write \(n=p r^2\), allowing p to divide r.
Since \(\chi(n)=-1\), we have \(\chi(p)=-1\). The local factor of
S at p is \((1-p)\sum_{i=0}^{2a}p^{2i}\), and the other local factors
are odd. Thus the second test forces \(p=1\bmod2^s\) for
\(s=42863594\). The following certificate rules out \(r>1\).

## A finite exclusion for the whole progression

Put \(C=\lceil2(m+28)/31\rceil=21431796\), so \(s=2C+2\).
Suppose that \(n=p r^2\) with \(p,r>1\) integral and \(p=1\bmod2^s\).
Then \(r^2=1\bmod2^s\). Of \(r-1,r+1\) one has valuation one,
so we can choose \(X=\pm r=1\bmod2^{s-1}\). Set \(Y=p,\ F=X^2Y-1\).
Both \(|X|,Y>2^{2C}\), and \(X^2Y<2^{15.5C}\). Thus
\[
 2<w=\log_2|X|/C<6.75,\qquad \log_2 Y/C\le15.5-2w.
\]
The code covers this range by 95 adjacent closed intervals of width
0.05. For each interval and its listed integer T keep monomials \(X^iY^j\)
with \(iw+j(15.5-2w)<T-0.01\) at both endpoints. The maximum
over the interval occurs at an endpoint. Write \(J=\max j\).

For each \(a,b\ge0\) with \(4a+31b<2T\), require zero coefficient of
\((X-1)^a F^b\). The integer matrix entries are
\(\binom{i-2j}{a}\binom jb\) from the expansion of
\(X^{i-2j}(1+F)^j\), using generalized binomials. Negative powers
converge at odd X in the 2-adic integers. An independent check clears
the denominators first by multiplication by \(X^{2J}\). This unit
acts by an invertible triangular row transformation on the retained
coefficients.

The matrix has full row rank R modulo the test prime. Choose any
invertible R-column minor there. The integer Cramer basis is obtained
by taking each remaining column in turn with the chosen R columns,
using their signed R-row minors as coefficients. This gives exact
integer kernel elements whose reductions span the modular kernel.
If the entry magnitudes are bounded by \(2^e\), each lift has sum of
absolute coefficients bounded by \(L=2^{\ell}\), where
\[
 e=\max(\max i+2J,\max a+2J)+J,\qquad
 \ell=R(e+\operatorname{bitlength}R)+\operatorname{bitlength}(\#\text{columns}).
\]
This follows by the binomial bound and determinant expansion.
At a proposed hit every such polynomial has valuation at least
\[
 V=\min_{4a+31b\ge2T}(2Ca+mb)
\]
because \(2^{2C}\mid X-1,\ 2^m\mid F\). If W is the maximum
endpoint monomial weight, its absolute value is at most
\(2^{\ell+\lceil CW\rceil}\). The smallest verified difference
\(V-\ell-\lceil CW\rceil\) is **887,434**. Hence every lift vanishes.

Make rows from the coefficients in Y of every lift multiplied by
\(Y^a,\ 0\le a<J\), with \(2J\) columns. At \(X=2\bmod1000003\)
these rows have rank \(2J\), verified directly with a modular kernel
basis. Changing bases preserves the row span of all the shifts.
Thus some square minor D(X) from the integer lifts is nonzero.
At a hit the vector \((1,Y,\ldots,Y^{2J-1})\) kills the rows,
so \(D(X)=0\). The coefficient sum in absolute value of D is
at most \((2J)!L^{2J}\), bounded above by \(2^{10656166}<2^{2C}\).
Remove any initial power of X from D. An integer root other than
zero must divide its remaining nonzero constant coefficient,
contradicting \(|X|>2^{2C}\).

## Verification and cost

The replay repeats the test with the cleared matrix at
\(X=3\bmod1000033\). Both primes are checked, and both runs also
verify the specialized polynomial gcd. The largest matrix was
879 by 881, the minimum nullity two and the largest lift bound
183,721 bits. Both runs together took about four CPU seconds.

Direct multiplication matched the four-series identity at indices
0 through 4096. For 274 small inputs at \(m=5,7,9,11,13\), both
theta products agreed with direct divisor enumeration. The combined
test agreed with base-three Proth and FLINT on 81 primes and 193
composites. Twelve composites passed the first congruence alone.
At these reduced sizes the test used \(s=m\), since \(k<2^m\)
and a nontrivial r would give \(r\ge2^{m-1}-1,\ p>2^m\), hence
\(p r^2>n\). The specific prize precision is justified by the
95-interval computation above.

At \(m=9\) the dense products through 260609 took roughly 32 ms
versus 0.083 ms for all 170 Proth tests. At the prize exponent the
first theta factor alone has over \(2^{166096403}\) occupied positions
through n. The ratio of bit lengths does not estimate search speed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_squaregap.py
~~~
