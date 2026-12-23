# Reading 33 families at one power of a prime

A single power-series coefficient can encode one round of strong
probable-prime tests over **268,435,456 neighboring numbers** and an
exact Proth condition on the **8,388,608 original centers**. It gives
the total number of passes and their locations if there are at most
five. A second version retains a **33 MiB bitmap** of all passes, so
independent rounds can be intersected. These formulas specify the
desired answers. Direct evaluation still costs large modular powers at
the individual labels. The prize-size coefficient has yet to be computed.

[Single-digit replay](grid_companion_digit.py) · [Bitmap replay](grid_companion_bitmap.py) · [Error bounds](grid_companion_ratio.md) · [Divisor screen](grid_companion_projection.md)

## The underlying tests

Put \(Y=2^{186964201}L^2,\ A=6j+5,\ n=Y/A+u\) as in the
[grid calculation](grid_proth_neighborhood.md). Each center has \(u=1\).
The neighbors have \(u=\pm3^a,\ 1\le a\le16\).
Take one common prime \(p\) between \(2^{208}\) and \(2^{256}\).
If it divides \(n\), exclude this composite. For all other inputs each
target tests \(p^t=\sigma\bmod n\) with \(\sigma=1\) or \(-1\).

* At a center take \(t=Y/2,\ \sigma=-1\). A pass proves primality
  by the [order argument](proth_binary_interval.md). A prime passes
  when its Jacobi sign for \(p\) is negative. A miss is inconclusive.
  Keep this output separate from the neighbors across rounds.
* At a neighbor put \(s=v_2(n-1)=v_2(u-1)\le6\) and \(w=A(n-1)/2^s\).
  Test \(t=w,\ \sigma=1\), plus \(t=2^i w,\ \sigma=-1\)
  for \(0\le i<s\). A prime passes exactly once by Fermat and the
  uniqueness of the nontrivial square root of unity in a prime field.
  At most one target passes at any label since every term following
  a return of either sign is positive one. A composite can pass.
* For comparison the [Euler variant](grid_companion_euler.md)
  uses \(t=A(n-1)/2,\ \sigma=(p/n)\) on every input.
  It accepts 41,041 at base three. The strong test rejects it.
  The weighted strong test still accepts the composite 147,187
  at base three.

The strong version has 95 targets across the 32 neighbors of a center,
plus the one center target. A conventional implementation generates
the successive powers at each neighbor by repeated squaring after
one odd-part power. Counting separate full powers for all 95 targets
would overstate its cost.

## One common shift for all targets

Set \(E=Y/2\). Choose \(K\) coprime to six below 50,331,647 with
\(D=p^K-1>100pY\). The replay rounds up the sum of the bit lengths of
\(Y,p\) plus seven divided by \(\log_2p\), then advances to the next
eligible integer. This gives \(K<1,600,000\), and \(K\mid L\).
Choose the smallest multiple \(C\) of \(K\) at least
\(50331647(3^{16}-1)/2\). Define
\[
 e=E+C,\quad B=p^e,\quad z=p\left\lceil\frac{4D}{3pY}\right\rceil,\quad
 \gamma_A=-\frac{zA}{D},\quad y_A=\frac{zA(B-1)}D .
\]
Then \(e\ge t,\ D\mid B-1,\ p\mid z\). All targets at one label and
all 33 positions there share the same \(\gamma_A\), which is linear
in the index \(j\). The large powers below are symbolic. At the
illustrative prime \(p=2^{255}-19\) the actual full-size calculation gave
\(K=1302719,\ C=1083306158027478\), a 504-bit \(z\) and a
332,193,345-bit \(D\).

Write \(b=\sigma p^{e-t},\ \beta=b/n\). The bounds
\[
 1.3B<y_A n<1.5B,\qquad |b|<B/100
\]
follow from \(An=Y+Au,\ |Au|<2^{52},\ zY/D\in[4/3,4/3+1/100)\)
and \(t\ge Y/64-2^{52}\). For a \(p\)-adic integer \(v\),
let \([v]_B\) be its least residue. Set \(h=[-b/B]_n\). Then
\(1\le h<n\), \([\beta]_B=(Bh+b)/n\), and
\([\gamma_A]_B=y_A\). Therefore
\[
 [[\beta]_B+y_A\ge B]=[h=n-1]=[p^t\equiv\sigma\bmod n].
\]
Indeed \(B<b+y_A n<2B\). This one carry is the whole test. The
notation with the outer brackets denotes a zero-or-one indicator.

## Getting the count and up to five labels

For \(W=1+X\), use the binomial expansion with \(p\)-adic exponents.
By Lucas's theorem, the coefficient at \(B\) in \(W^v\) modulo \(p\)
is digit \(e\) in base \(p\). Since
\(\gamma_A-y_A=B\gamma_A=0\bmod pB\), we have
\[
 [X^B]\,W^\beta(W^{\gamma_A}-1)
 =[p^t\equiv\sigma\bmod n]\pmod p .
\]
The shifted series has a compact description using
\(W^\beta=(1+X^{p^{e-t}})^{\sigma/n}\bmod p\).
This extends the [sparse center test](proth_interval_fastcarry.md).

Index the 33 positions by \(i=33j+k\), where \(k\) is the zero-based
position in \(1,3,-3,9,-9,\ldots,3^{16},-3^{16}\). Put
\(M=276824064,\ f=276824071\) prime, \(R=5f\), and
\[
 w_i=1+(M+1)\sum_{l=1}^5 R^{l-1}[(i+1)^l]_f.
\]
Sum \(w_i W^{\beta}(W^{\gamma_A}-1)\) over all targets.
Since at most one target passes per position, the integer answer is
at most \(M(1+(M+1)R^5)<2^{208}\le p\).
The remainder modulo \(M+1\) is the exact pass count. If the count
is at most five, divide out that radix and read the five base-\(R\)
digits. Their reductions modulo \(f\) are the power sums of the
labels \(i+1\). Newton's identities recover the polynomial with those
roots. Check the recovered integer sum. For larger counts a subset
read can split the list, or the following version can return all bits.

## Recovering all positions without subset reads

Take \(r=\lceil M/208\rceil=1330885\) and work modulo \(p^r\).
Define the shift operator on \(p\)-adic integers by
\[
 F(v)=(v-[v]_B)/B .
\]
The carry argument gives the exact identity
\[
 F(\beta+\gamma_A)-F(\beta)-\gamma_A=[p^t\equiv\sigma\bmod n].
\]
For \(P(X)=(1+X)^B-1-X^B\) put
\[
 K_r(X)=\sum_{a=0}^{r-1}(-P(X))^a X^{(r-1-a)B}.
\]
It is common to every target. All coefficients of \(P\) are divisible
by \(p\), so \(K_r(X)(W^B-1)=X^{rB}\bmod p^r\).
The digit shift obeys
\[
 F(v)=[X^{rB}]\,K_r(X)W^v\bmod p^r.
\]
To prove this for ordinary nonnegative integers, the expression on
the right vanishes for \(0\le v<B\) by degree. Increasing \(v\) by
\(B\) adds exactly one by the product identity. Extend by continuity
of both sides to all \(p\)-adic integers.

Thus, with the sums over every target at every eligible position,
\[
 \left[X^{rB}\right]K_r(X)
    \sum 2^i W^\beta(W^{\gamma_A}-1)
       -\sum 2^i\gamma_A
 \equiv \sum_{i\ \mathrm{passing}} 2^i\pmod {p^r}.
\]
The coefficient index \(rB\) has one nonzero base-\(p\) digit since
\(r<p\). The output fits in 34,603,008 bytes. The arithmetic modulus
requires at most 42,588,320 bytes. These sizes describe the final
values only. The kernel degree depends on \(p^e\).

Intersect the neighbor bits of successive independent rounds. For
the centers, take the union of proven hits and keep unresolved centers
available. The [conditional error calculation](grid_companion_ratio.md)
bounds the chance of any surviving composite neighbor after 50 rounds.
A separate primality proof is still required. The
[CM construction](grid_proth_companions.md) covers positive offsets
at considerable cost.

## Checks and remaining work

The first replay prepared the full-size parameters and ran 801 synthetic
decoder checks. Eleven small cases used direct base-three digit extraction.
At \(p=2^{255}-19\), three illustrative intervals with
\(Y=2^m\operatorname{lcm}(5,11,\ldots,47)^2\) gave the following
results. Each has 264 numbers. Two modular digit calculations per
target agreed with independent direct powers and squaring chains.

| \(m\) | Euler passes | Strong neighbors and certified centers | Prime count by FLINT |
|---|---:|---|---:|
| 337 | 6 | 6, count only | 6 |
| 413 | 5 | 21, 51, 193, 194, 214 | 5 |
| 783 | 3 | 0, 230 | 3 |

At \(m=783\) the center at index 99 was prime and had positive Jacobi
sign. The negative-return condition correctly left it unresolved.

The bitmap replay tested 1,140 literal rational coefficients at primes
2, 3, 5 and 7. It multiplied the actual truncated polynomials to recover
the bits for \(7,11,13,15\) at bases 2 and 3, and for
\(7,9,11,13,15,17\) at base 2. These tiny examples use an odd multiplier
of one and choose a separate displacement per target to keep
\(B<y_An+b<2B\) at those small sizes.

Evaluating a label directly still asks for \(p^{-t}\bmod n\) through the residue
\(h\). The large endpoint has yet to be reached without these powers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_digit.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_bitmap.py
~~~
