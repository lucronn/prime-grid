# A fourth-root certificate for the screened sixth cyclotomic family

A supplied residue now suffices for independent verification with at
most **89,166,710 modular products** and one gcd across the range of
sizes in the [screened family](grid_parallel_pelldiskmiddenserectsign.md).
This includes the squarings. The earlier certificate uses 112,635,348
squarings in its main power alone. The job of generating the residue
still requires a long power by the method here. The estimate concerns
operation counts for verification. Full-size timing and primality
remain open.

[Replay](grid_parallel_pelldiskmiddenserectsignspecial.py) ·
[Related descent for generalized Fermat numbers](grid_parallel_pelldiskmiddensequarter.md#excluding-divisors-at-the-fourth-root)

## An obstruction to splitting

Let F be an even positive integer, \(a=v_2(F)\), and
\[
              N=F^4-F^2+1,\qquad 2^a>4F^{3/5}.
\]
Then no divisor d with \(1<d<N\) satisfies \(d=1\bmod F\).

In a putative split \(N=(1+Fu)(1+Fw)\) take \(1\le u\le w\).
Both factors have this form since \(N=1\bmod F\), and \(u<F\)
since \(\sqrt N<F^2\). For some positive integer t,
\[
       u+w=tF,\qquad uw=F^2-1-t,\qquad u^2+F^2=t(uF+1)+1.
\]
The quadratic in u has discriminant \((t^2-4)F^2+4(t+1)\),
negative at \(t=1\) and equal to 12 at \(t=2\). Hence \(t\ge3\).

For any positive solution \(x<y\) of \(x^2+y^2=txy+t+1\),
the other root \(tx-y\) is nonnegative. Indeed \(y\ge tx+1\)
would give \(x^2+y(y-tx)\ge t+2\). Also \(y/x+x/y>t\), so
\(y>(t-1)x\). Thus \(0\le tx-y<x\), and descent from \((u,F)\)
reaches \((0,\lambda)\) with \(t=\lambda^2-1\), \(\lambda\ge2\).
Reversing gives
\[
 U_0(t)=0,\quad U_1(t)=1,\quad U_{i+1}(t)=tU_i(t)-U_{i-1}(t),
 \qquad F=\lambda U_j(t),\quad j\ge2.
\]
From \(U_{i+1}>(t-1)U_i\ge\lambda U_i\) for \(i\ge1\),
we have \(F>\lambda^j\).

For even c and odd m, \(U_m(c)\) is odd. For even m we use
\[
            v_2(U_m(c))=v_2(c)+v_2(m)-1.
\]
Indeed \(U_{2r}(c)=U_r(c)V_r(c)\), where
\(V_0=2,V_1=c,V_{r+1}=cV_r-V_{r-1}\).
The identities \(V_{2r}=V_r^2-2\) and
\(V_{2r+1}=V_rV_{r+1}-c\) show that even-indexed V have valuation
one and odd-indexed V have valuation \(v_2(c)\) by induction.
These identities follow by writing \(c=z+z^{-1}\),
\(V_r=z^r+z^{-r}\) and \(U_r=(z^r-z^{-r})/(z-z^{-1})\),
or by polynomial continuation at a repeated root.

* For odd \(\lambda\), t is even and j must be even. One of
  \(\lambda\pm1\) has valuation one, so
  \(2^a\le j(\lambda+1)<2j\lambda<4F^{3/5}\).
  For the last inequality, \(j\le2\lambda^{3j/5-1}\) at \(j=2\)
  and the right side grows by at least \(2^{3/5}>3/2\) per step.
* For even \(\lambda\), the sequence U modulo two repeats \(0,1,1\).
  If \(3\nmid j\), then \(2^a\le\lambda<F^{1/2}\).
  For \(j=3k\), the same formulas give
  \[
     U_{3k}(t)=\lambda^2(\lambda^2-2)U_k(t^3-3t).
  \]
  The argument \(t^3-3t\) is two modulo four. Thus
  \(a=3v_2(\lambda)+1+v_2(k)\).
  When \(k=1\), \(F=\lambda^3(\lambda^2-2)\ge\lambda^5/2\),
  so \(2^a\le2\lambda^3<4F^{3/5}\).
  For \(k\ge2\), \(2^a\le2k\lambda^3<4F^{3/5}\) since
  \(k\le2\lambda^{9k/5-3}\) by the same growth comparison.

Each case violates the hypothesis. The exponent \(3/5\) is sharp
for a bound using only the relative size of the power of two. With
\(\lambda=2^r\), \(F=\lambda^3(\lambda^2-2)\) really does split
with \(u=\lambda(\lambda^2-1)\), \(w=(\lambda^2-1)F-u\).
Here \(2^a=2\lambda^3\) and F grows like \(\lambda^5\).

## One supplied residue

Write \(F=B^h\), \(R=\prod_{p\mid B}p\) over distinct primes,
and \(Z=W^{F/R}\bmod N\). Check
\[
       Z^{R/2}=-1\bmod N,\qquad
       \gcd\left(N,\prod_{\substack{p\mid R\\p>2}}
                          (Z^{R/p}-1)\right)=1.
\]
At every prime divisor of N these conditions give Z order R.
Since \(W^F=1\) there and every prime dividing F occurs in R,
W has order F. Each such prime divisor is one modulo F, proving
primality by the obstruction above. Conversely, when N is prime
the cyclic multiplicative group has order \(F^2(F^2-1)\), so
a witness exists. The example \(F=16\), \(N=65281=97\cdot673\)
has a passing residue \(W=8\) but violates the size condition.
The replay checks that the full verifier rejects this example.

One way to produce W is \(g^{F(F^2-1)}\bmod N\).
For \(g=257\), the comparison at two then gives exactly the
[original sign](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality).
A failed odd-order check can require another g to produce this
certificate at a prime. At a prime a uniform nonzero g succeeds with
probability \(\prod_{p\mid R}(1-1/p)\). This construction still
spends about three quarters of the power length before verification.

## Bounds and replay

For the actual grid take \(h=D/2=139968\) and \(B=Av^6\).
Then \(a\ge56,407,104\) and \(\log_2 F<84,476,520\), giving
\(5a>10+3\log_2 F\) throughout. The odd part of B is below
\(2^{201}\). A six-bit window for the odd part of \(F/R\) needs
at most 4,688,928 windows, with 62 products to prepare the powers
through 63. Use at most one extra product per window and finish
with trailing squarings. Including those within windows, the
squaring count is below 84,476,520.

Also \(R\le2\cdot61487\cdot21523\cdot v<2^{60}\) and R has at
most nine prime factors. The column s contributes at most five,
since the product of the six smallest primes exceeds 12,000.
The row prime and three fixed primes account for the rest.
The final powers and product cost under 1,200 more products by
binary powering. This gives the stated upper bound. It excludes
constructing N, handling the exponents and the gcd. Keeping the
63 powers would occupy about 2.66 GB at the largest size, plus
scratch storage.

The replay exhausts the possible smaller factors \(1+Fu\) for
every even F through 4,096. All 23 splits fell outside the 11
values satisfying the bound. It then checks 820 distinct reduced
inputs against FLINT. All 25 primes received certificates and ten
worked on the first base, 257. For each composite the first-base
attempt failed. An independent direct calculation checked the
order conditions with uncompressed exponents. On the 4,559-bit
control, bases 257 and eleven both yielded certificates, and a
Pocklington test at eleven confirmed primality separately.
