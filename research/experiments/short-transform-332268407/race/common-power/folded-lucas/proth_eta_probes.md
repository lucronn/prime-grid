# A randomized follow-up to the signed two-square test

For the 5,826,647 [clean Proth labels](proth_eta.md), one ternary
coefficient per label followed by at most 30,000 further ternary
coefficients would give a **54.28% modeled chance** within a year
at the time limits below. The difficult part is obtaining the
coefficients. The direct implementation enumerates possible
coordinates and would exceed the budget exponentially. No measured
end-to-end speedup follows from the projection. [Replay](proth_eta_probes.py)

## A new weight for each representation

Let \(n=1+2^m(2+3t)\), \(m=332192807\). For each positive
representation \(n=x^2+y^2\) with \(x\) odd, choose signs so that
\(x=y=1\bmod3\). Then \(4\mid y\). Compute
\[
 C_*(n)=\sum (-1)^{y/4}\pmod3.
\]
This is half the [signed Euler coefficient](proth_eta_signed.md).
On squarefree inputs it is nonzero exactly when every prime factor
is 1 modulo 8. Retain nonzero results.

For a fresh independent uniform \(s\bmod n\), put \(a=2s\) and
\(Q=a^2+1\). Reject if \(1<\gcd(n,Q)<n\). Count the trial as passing
if \(n\mid Q\). Otherwise require a nonzero value of
\[
 C_a(n)=\sum_{x,y}\left(\frac{x+ay}{Q}\right)\pmod3 .                \tag{1}
\]
Use the Jacobi symbol, with value 1 for denominator 1. At a prime
there is one summand and it is a unit, since
\((x+ay)(x-ay)=n\bmod Q\). Every prime passes.

**Each independent probe passes a squarefree composite with \(r\)
distinct prime factors with probability at most \(2^{1-r}\)** after
the first stage. This is a finite probability over the probe itself.
It requires no distribution hypothesis about the prime factors.

## Why the odd prime factors must agree

Suppose \(\gcd(n,Q)=1\). Write \(\chi(d)=(d/Q)\) and
\(\delta=[\chi(n)=-1]\). On the Gaussian integers of norm coprime
to 3 define \(\psi(z)=i^j\) when \(z=(1+i)^j\bmod3\).
The residue \(1+i\) generates the group of order 8. Then
\(\psi(-z)=\psi(z)\) and \(\psi(z)/\psi(\bar z)=(N(z)/3)\).

For each ideal of norm \(n\) choose its generator \(z=b+ic\)
with \(b=1\bmod4\) and \(c\) even. The convention is multiplicative.
The weight \(w(z)=\chi(b+ac)\psi(z)^\delta\) is multiplicative as
\(a^2=-1\bmod Q\). It is unchanged under a simultaneous sign change.
For a split prime \(p=\pi\bar\pi\) dividing \(n\),
\[
 w(\pi)/w(\bar\pi)=\chi(p)(p/3)^\delta .
\]
At total norm \(n\) the ratio equals one. Each conjugate pair of
generators therefore contributes \(2i^\delta\) times the summand in
(1), by using the representative with both coordinates 1 modulo 3.

At \(p^e\parallel n\) the sum over split ideals has absolute value
\(e+1\) when the ratio is 1. At ratio \(-1\), it vanishes for odd
\(e\) and has absolute value one for even \(e\). Inert primes allow
only even exponents and then contribute one in absolute value. This
also gives the exact integer magnitude of (1) before reduction by
multiplying the local magnitudes and dividing by two.

At a squarefree first-stage survivor all primes split. Thus (1)
passes exactly when the signs \(\chi(p)\) are either all positive
or the vector \(((p/3))_{p\mid n}\). These patterns are distinct
because \(n=2\bmod3\). Reciprocity gives \(\chi(p)=(Q/p)\).
The signs use independent uniform residues \(a\bmod p\) by CRT.
For each \(p=1\bmod8\), the numbers of positive, negative and zero
signs are \((p-3)/2,(p-1)/2,2\). Indeed the equation
\(b^2-a^2=1\) has \(p-1\) solutions, one per nonzero \(b-a\).
Including the case \(n\mid Q\), the pass probability is exactly
\[
 \frac{ \prod_{p\mid n}(p-3)+
        \prod_{p\mid n}(p-2-(p/3))}{2^r n} +\frac{2^r}{n}.
\]
The numerator over the common denominator is at most
\(2\prod(p-1)+4^r\le2n\), since
\(n-\prod(p-1)\ge17^{r-1}\ge4^r/2\) for \(r\ge2\).

## A divisor version

On a squarefree first-stage survivor, for coprime \(Q\) the
absolute value before reduction in (1) obeys
\[
 2|C_a(n)|=\sum_{d\mid n}(d/Q)(d/3)^\delta .
\]
Expanding the product over the primes proves it by the ratio test
above. Passage is also equivalent to \(3^\delta Q\) being a square
modulo \(n\), by reciprocity at every \(p=1\bmod8\). The replay
verified both statements on 32,092 coprime probes. The
[five-bit calculation](proth_eta_lambert.md) instead uses a common
random seed and removes the first-stage requirement.

## Two separate masks for a small fixed probe

For a prime \(Q=a^2+1\) and fixed \(n\bmod Q\ne0\), the Jacobi
weight in (1) separates as \(f(x)g(y)\) on the circle modulo \(Q\).
Group pairs by \(x^2=h\), \(y^2=n-h\). In each group take one
\((x_0,y_0)\), set \(f(x)=\chi(x+a y_0)\) and
\(g(y)=\chi(x_0+a y_0)\chi(x_0+a y)\). Flipping the sign of
either coordinate multiplies the weight by \(\chi(n)\), proving
the formula, including singleton groups. Thus one coefficient at
\((n-17)/24\) of
\[
 \left(\sum_j f(1-6j)q^{j(3j-1)/2}\right)
 \left(\sum_i g(4+12i)q^{6i^2+4i}\right)
\]
suffices, with both indices over the integers. Each mask is periodic
with period \(Q\). These small fixed probes illustrate separation.
The probability bound above uses uniform random shifts of full width.

## Conditional budget

Use the [batch model](proth_eta.md) for prime probabilities between
\(l=1.49\cdot10^{-7}\) and \(h=1.51\cdot10^{-7}\) and its joint bounds
through 12 labels. For \(C=5826647,\ Z=2^{28}\), Bonferroni through
order 12 gives a probability above 0.58028 of at least one clean prime.
The replay deducts from \(1-(1-l)^C\) the remainder
\((Ch)^{13}/13!\) and the sum of
\((Ch)^j\binom j2/(j!(Z-1))\) through \(j=12\).

Charge all repeated large prime factors as possible losses at the
batch model's rate \(C/(7Z)\). For squarefree survivors assume the
[rough-factor model](proth_rough.md) for the number of factors and
their classes modulo 8 conditional on the product. The first stage
then has mean at most \(Ch H_{1/4}((m+28)/28-1)<49.314\), including
primes. This uses the upper integral bound there. Markov's
inequality charges at most \(49.314/1500\) for exceeding the cap.
The probability a squarefree composite passes 20 fresh probes
anywhere within the cap is at most \(1500/2^{20}\). Subtracting
all three losses gives **more than 0.5428**. Independence between
labels for composite passage is unnecessary.

| Operation | Allowed time | Maximum seconds |
|---|---:|---:|
| First coefficient on each clean label | 4 seconds | 23,306,588 |
| Up to 1,500 labels, 20 probes each | 90 seconds per probe | 2,700,000 |
| One Proth proof and one independent check | 2,256,001 seconds each | 4,512,002 |
| Setup | 1,000 seconds | 1,000 |
| Total | | 30,519,590 |

These limits include all per-call overhead. The proof-slot duration
comes from the [previous projection](proth_root_budget.md). The
event counted above leaves at least one prime and no composite in
the final list. A real discovery also requires prize eligibility
and publication. The remaining margin in a 365-day year is 1,016,410
seconds. Even the first-stage direct loop ranges over more than
\(2^{166096401}\) possible even coordinates per prize-size input.

## Checks

The replay compared 88,315 coprime probes to independent factorizations
on the first 10,000 inputs \(24k+17\). All 67,916 shifts on four
squarefree composites matched the exact probability. The two masks
matched 4,070 coefficients at \(Q=5,17,37\).

A separate test took \(m=15,\ 0\le t<2048\) and removed factors
through 13. It generated the decisions before checking primality.
Among 1,177 survivors all **329 primes** passed. The first stage
left 145 composites. After 1, 2, 5 and 20 probes, the counts were
71, 30, 9 and 5. All five final composites had repeated prime factors.
This small sample checks the algorithm and its exceptions. The
prize-size model is an extrapolation. The replay used about 0.86
CPU seconds in one low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_probes.py
~~~
