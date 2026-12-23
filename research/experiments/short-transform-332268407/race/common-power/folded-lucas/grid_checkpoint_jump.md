# Can one formula jump 165,480 squarings?

A fixed ratio of quadratic polynomials can correctly make at most
**126 of 2,007** nonoverlapping jumps on each of two 100-million-digit
composite controls. A separate bound applies on every successful prime
orbit when the starting step can vary. On smaller primes, 16 fitted
formulas got **zero of 6,840** held-out predictions right.

These tests address an accelerator that reuses one rational function
of the current residue. The coefficients can depend on the candidate
and jump length. Separate formulas for different steps, extra state,
bit operations and a direct prediction of the final decision fall
outside the single-function bound.

[Replay](grid_checkpoint_jump.py) · [Discovery model](grid_census.md) · [Last eleven squares](grid_return_checkpoint.md)

## Fixed stride on full-size controls

Use \(z_{i+1}=F(z_i)\) in two cases.

* For \(n=2^{332192879}-1\), \(F(X)=X^2-2,\ z_0=4\). The prime
  \(q=664385759\) divides n by direct powering. Modulo q, compute
  \(z_i=(2+\sqrt3)^{2^i}+(2-\sqrt3)^{2^i}\). Both terms are units
  and \(\sqrt3=3^{(q+1)/4}\bmod q\).
* For [Proth grid](grid_return_supply.md) row 684, column 2,949,
  \(n=1+2^{332192810}d,\ d=232089685543093909409984868630701932240285\).
  Put \(F(X)=X^2,\ z_0=3^{2^{360}-1}\). The prime \(q=524453\)
  divides n. This label survived through 524,288.

For stride k take every complete jump \((x_i,y_i)=(z_{ik},z_{(i+1)k})\)
up to the endpoint of each test. Compute the powers modulo q by
reducing the exponent \(2^k\) modulo \(q-1\). In both cases straight
iteration confirmed the first two jumps. All inputs in each list are
distinct. Exact evaluation modulo n with unit denominators must give
the same answers after reduction modulo q.

| k | Complete jumps | W | H | Rank on both controls | Maximum correct at degree 2 | Minimum degree for first 2s jumps |
|---:|---:|---:|---:|---:|---:|---:|
| 110,000 | 3,019 | 67 | 45 | 3,015 | 159 | 1,509 for 3,018 jumps |
| 165,480 | 2,007 | 59 | 34 | 2,006 | 126 | 1,003 for 2,006 jumps |

For the first WH pairs, the matrix with columns \(x_i^a y_i^b\),
\(0\le a<W,\ 0\le b<H\), has full rank over the field modulo q.
Consequently every subset of its rows is independent. On rows where
\(y_i=P(x_i)/Q(x_i)\), multiply each row by \(Q(x_i)^{H-1}\).
Every column now evaluates a polynomial of degree at most
\(W-1+(H-1)r\), where \(r=\max(\deg P,\deg Q)\). There are at most
\(W+(H-1)r\) such rows. Add the remaining jumps outside the matrix.
Even free selection among quadratic ratios would require at least
20 distinct formulas in the first case and 17 in the second.

For a second check the replay interpolates the first 2s outputs and
uses polynomial division to obtain a reduced fraction \(A/B\) of
degrees \(s-1,s\) modulo q. It verifies every value and denominator.
A lower-degree fit P/Q would force \(AQ-BP\) to have 2s roots despite
degree at most \(2s-1\), so it would be identically zero. Coprimality
would then force \(B\mid Q\), a contradiction. This is a minimum in
the small field and a necessary degree for a full-modulus fit.

## Arbitrary starts on a prime

For a Mersenne prime with odd exponent p, the [Lucas argument](grid_census_seedfast.md)
gives \(z_i=t_i+t_i^{-1}\) with \(t_i\) of order \(2^{p-i}\) through
step \(p-2\). At a prime on the Proth grid the order of \(z_i\) itself
is \(2^{m-i}\) through step \(m-1\). Thus all the starting residues
are distinct. Fix a rational function R of degree \(r<2^k\).
Call i a success when \(R(z_i)=z_{i+k}\) with nonzero denominator.

Two successes at distance g force
\(R(F^g(z_i))=F^g(R(z_i))\), with superscript denoting iteration.
After clearing denominators this has degree at most \(2r\,2^g\).
If it is an identity, R cannot score any success.

To prove the last claim set \(L=2^g\). Constants fixed by \(F^g\)
cannot be targets since the underlying orders strictly decrease.
For the squaring map, the identity \(R(X^L)=R(X)^L\) forces
\(R=cX^a\) for an integer a with \(|a|=r\). Any zero or pole away
from zero and infinity would generate L times as many by pullback.
Also \(c^{L-1}=1\), so a match between powers of two order forces
\(c=1\). The order of \(z_i\) exceeds \(|2^k-a|>0\).

For the trace map write \(D_j(t+t^{-1})=t^j+t^{-j}\) and
\(G(t)=R(t+t^{-1})\). Then \(G(t^L)=D_L(G(t))\). The same pole
argument excludes a finite nonzero pole of G, so R is a polynomial.
Over formal Laurent series at infinity take the dominant solution W
to \(W+W^{-1}=G\). It exists recursively by the leading term, and
uniqueness gives \(W(t^L)=W(t)^L\). If W starts with \(ct^r\),
the first lower relative term would occur L times farther down on
the left than on the right. Its coefficient on the right is nonzero
because L is invertible. Thus \(W=ct^r\), and symmetry under inversion
gives \(c=c^{-1}\). Since \(c^{L-1}=1\), \(c=1\). Hence \(R=D_r\).
Matching the desired trace would force \(2^{p-i}\mid 2^k\pm r\),
impossible for \(i+k\le p-2\).

Among T consecutive possible starts let S be the number of successes.
For any positive integer h, each gap g between consecutive successes
falls short of \(h+1\) by at most \(\max(h+1-g,0)\). Summing the
gap bounds with the root counts gives
\[
 S\le\left\lfloor
 \frac{T+h+2r(2^{h+2}-2h-4)}{h+1}
 \right\rfloor.
\]
At \(k=165480,\ T=332027326,\ r=2,\ h=20\), this is 16,609,732,
or 5.003% of starts. This example uses the first T starts if a
prime occurs in the target range. Sparse starts a full stride apart
need the separate check above.

## Direct predictions

I fitted degrees 1, 2, 4 and 8 at strides 32 and 128 on each of
\(2^{521}-1\) and \(1+223\cdot2^{512}\). Every fit matched its
first \(2r+1\) transitions and failed every remaining one. Windows
within an orbit overlap, so the 6,840 scores are deterministic checks.
For a 128-step jump on 32 later inputs the degree-eight prediction
took 41.5 and 42.3 microseconds per answer, respectively. Iteration
took 113.2 and 112.2 microseconds and got all answers right.
The replay also tests the gap bound on every normalized fractional
linear description at the small primes 31 and 17.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_checkpoint_jump.py
~~~
