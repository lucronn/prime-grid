# Fourth-root order certificates from products of archived Mersenne primes

Of **2,565** formulas at the first eligible exponent sum, **939** survive
trial division through 4,096. All 2,565 represent different 100,000,001-digit
integers. Producing a witness and checking it still costs about 333 million
main modular squarings per attempt. No prize-size witness was produced.
[Replay](grid_inspector_transfer.py) · [Archived input check](grid_knownresidual.py)

## Inputs and scale

Choose any nonempty subset of the 43 [GIMPS primes](https://www.mersenne.org/primes/)
\(P_p=2^p-1\) with \(61\le p\le82589933\). Put
\[
 S=\sum p,\qquad Q=\prod P_p,\qquad F=16Q,\qquad
 N=1+QF^3=1+(8Q)^4.
\]
The replay checks the source digest and uses the published primality
results. Unique factorization makes the labels distinct. Since
\(2^S(1-43/2^{61})<Q<2^S\), interval arithmetic proves the first
qualifying sum for 100,000,001 digits is \(S_0=83,048,200\).
Split the 43 inputs into groups of 21 and 22, sort the subset sums on
one side, and count matching intervals by binary search on that side.

| S range | Distinct formulas |
|---|---:|
| At least 83,048,200 | 8,736,348,376,324 |
| 83,048,200 through 83,100,000 | 132,079,685 |
| Exactly 83,048,200 | 2,565 |

Each prime dividing N is 1 modulo 8 because \(8Q\) has order 8 there.
Testing the 133 such primes through 4,096 eliminated 1,626 exact-sum
formulas. Independently taking a gcd against the product of *all* primes
through the cutoff agreed for every label. The remaining 939 have unknown
primality. The counts alone give no estimate of a search speedup.

## Why a single prime divisor 1 modulo F suffices

The proof adapts the [positive-sign descent](grid_reuse_proven.md) to
squarefree products without a large power of two. More generally, take
odd squarefree \(Q>1\), \(Q<2^S\), with every prime factor congruent to
\(1\) or \(-1\) modulo \(2^c\). Require
\(c\ge12+\lfloor\log_2(S+1)\rfloor\). The archive obeys this with \(c=61\)
since the sum of all 43 exponents is 580,224,705. For the proof allow
\(D=16v\) with v any positive odd integer, \(F=DQ,\ N=1+QF^3\).

Suppose a proper divisor greater than 1 is 1 modulo F. Its complement is
also 1 modulo F. Writing \(N=(1+aF)(1+bF)\), \(1\le a\le b\), gives
\(a+b=mF,\ ab+m=QF\). Since \(b\ge mF/2\), \(am<2Q\), hence \(m<F\).
The integer \(r=am-Q=(a^2-m)/F\) satisfies \(0\le r<Q\) and
\[
 Q^2+r^2-LQr=m^3,\qquad L=Dm^2-2\ge14 .
\]
For any positive solution \(w>x>0\) of the same equation,
\(w/x+x/w>L\) implies \(Lx-w<x\). Replace the pair by \((x,Lx-w)\),
which preserves the equation. Descend until the pair is \((x,-y)\)
with \(x>0,\ y\ge0\). Then
\[
 (x-y)^2+Dm^2xy=m^3,\qquad m\mid x-y .
\]
If \(y>0\), both \(x,y\le xy\le m/D<m\), so \(x=y,\ m=Dx^2\).
If \(y=0\), then \(x=d^3,\ m=d^2\).

Set \(U_0=0,\ U_1=1,\ U_{i+1}=LU_i-U_{i-1}\). Reversing the
descent gives \(Q=xU_j+yU_{j-1}\) with \(j\ge1\).
Since \(U_j\ge2^{j-1}\), we have \(j\le S\). Also
\(\nu_2(U_i)=\nu_2(i)\) for positive i. Indeed odd indices give odd
terms and \(U_{2i}=U_i V_i\), where \(V_0=2,\ V_1=L\) with the same
recurrence. Each \(V_i\) is 2 modulo 4 because \(L\equiv2\bmod4\).

* For \(y=0\), squarefreeness forces \(d=1\), so \(Q=U_j\), \(j>1\).
  The recurrence gives \(U_j^2-1=U_{j-1}U_{j+1}\). Since Q is odd,
  j is odd. Of the adjacent even indices one has valuation exactly 1.
  Thus \(\nu_2(Q^2-1)\le1+\lfloor\log_2(S+1)\rfloor\).
* For \(x=y\), x is odd since it divides Q. Here \(j=1\) would give
  \(m=DQ^2>2Q\), impossible. For \(j>1\), the same recurrence gives
  \[
   (Q/x)^2-1=(U_j+U_{j-1})^2-1=(L+2)U_jU_{j-1}.
  \]
  Since \(L+2=D^3x^4\) has valuation 12 and only one index is even,
  the valuation is at most \(12+\lfloor\log_2(S+1)\rfloor\).

Both conclusions are impossible. Every divisor \(h>1\) of Q is
\(1\) or \(-1\) modulo \(2^c\), giving \(\nu_2(h^2-1)\ge c+1\).
This excludes all the proposed splits.

## A witness and the cost of finding it

For a supplied y, check the two conditions
\[
 y^{F/2}=-1\bmod N,\qquad
 \prod_{\ell\mid F,\ \ell\ \mathrm{odd\ prime}}
       (y^{F/\ell}-1)\ne0\bmod N .
\]
The first forces \(y^F=1\) and the full power of two in the order at
each prime divisor of N. If an odd component is deficient at a prime
\(p\mid N\), then \(z=y^{F/\ell}=1\bmod p\) for some odd prime \(\ell\).
The sum \(1+z+\cdots+z^{\ell-1}\) is \(\ell\bmod p\), a unit since
\(\gcd(N,F)=1\). Thus \(z-1\) contains the full power of p dividing N.
The second condition ensures some prime divisor sees order F, hence is
1 modulo F and must equal N by the descent. Conversely a prime N has a
cyclic unit group containing a witness.

For \(v=1\) the archive gives \(N=17\bmod24\). At a prime N, \(3w^2\)
is a quadratic nonresidue for each unit w. Try
\(y=(3w^2)^{QF^2}\bmod N\). This guarantees the sign at prime N.
A missing odd component requires a new seed. For uniform w at prime N,
the failure probability is at most \(\sum_{p}1/P_p\) by cyclicity.

Start the verifier at \(y^8\) and split a tree of prime factors. Each
child raises its parent's value to the product of the sibling's factors.
The leaf for \(\ell\) is \(z_\ell=y^{F/(2\ell)}\). Use \(z_\ell^2-1\)
in the product and the smallest leaf's \(z_\ell^\ell\) for the sign.
Raising a unit to \(P_p\) uses p squarings and a division. Merging
the two least weights repeatedly minimizes the sum of tree depths
weighted by p. Among survivors the least such sum is **83,908,753** at

~~~text
61 89 107 521 3217 4253 4423 11213 86243 132049 216091 82589933
~~~

Computing \(y^8\) takes three additional squarings and the sign
another 61. Allow one square per leaf, multiplications and inversions. Production uses \(QF^2=256Q^3\), another **249,144,608**
main squarings for this schedule. The short verifier alone does not
resolve the cost of discovery.

## Reduced checks

On 648 inputs obtained by varying the subset and v, FLINT proved
seven primes. Six received certificates using \(w=1\). The seventh
used \(w=2\) after \(w=1\) missed the factor 31 in the order.
Direct and tree checks agreed on these seeds and rejected deliberate
loss of each required order component. The remaining 641 inputs
failed the base-three certificate and FLINT classified them composite.
A separate \(v=1\) control with factors 14,680,063, 18,874,367 and
109,051,903, all \(-1\bmod2^{21}\), gave a 311-bit prime certified by
both methods and FLINT. A one-thread replay took 5.14 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_transfer.py
~~~
