# A faster calculation of the full neighboring-address score

For \(M=2^p-1\) with a prime exponent above 11, the exact
[degree-22 field sum](grid_inspector_mersenne_neighbors.md) can be
computed in **\(O(M^{5/9}\operatorname{poly}(p))\)** bit operations
using \(O(\sqrt M\operatorname{poly}(p))\) bits of space. The
direct evaluation visits nearly \(M/2\) squares. Moving a periodic
weight between coordinates lets many different counts share three
tables of rational approximations.

At p = 23 the grouped calculation took **23.23 ms**, versus 657.42 ms
to construct the signed-square row and read the same field value.
Lucas–Lehmer took **1.03 microseconds** for the prime decision.
At \(p=334424399\) a single initial loop still has at least
\(2^{130053932}\) odd indices. This eliminates the explicit method
from the [one-year schedule](grid_inspector_mersenne_budget.md).
[Offline replay](grid_inspector_mersenne_neighbortriple.py)

## Move the weight before summing

Let \(h=\lceil p/4\rceil,\ K=2^h\). In the
[weighted cumulative method](grid_inspector_mersenne_neighborsum.md)
the same K-periodic function W is used at both endpoints. Define
\(V(k)=W((-k)^{-1}\bmod K)\) for odd k and zero otherwise. The screen
equals \(G(M)+G(M-1)\), where
\[
 G(X)=\bigoplus_{\substack{ijk\le X\\i,k\ {\rm odd}\\j=3\bmod4}}
                 \mu^2(i) V(k).
\]
Only terms with \(ijk=M\) survive differencing. On that boundary
\(ij=-1/k\bmod K\), so the replacement gives the same answer.
The individual cumulative sums can change. This step removes
the i-dependent multiplier in the earlier tables.

For a positive integer i, \(\mu^2(i)\) is the parity of the
squarefree t with \(t^2\mid i\). Writing \(i=t^2a\) gives
\[
 G(X)=\bigoplus_{\substack{t\le\sqrt X\\t\ {\rm odd\ squarefree}}}
       D(\lfloor X/t^2\rfloor),\qquad
 D(Y)=\bigoplus_{\substack{ajk\le Y\\a,k\ {\rm odd}\\j=3\bmod4}}V(k).
\]
The small squarefree sieve is shared across both endpoints. This
transformation includes contributions from repeated prime powers.

## Three restricted hyperbolas

At \(U=\lfloor Y^{1/3}\rfloor\) at least one of a, j and k is at most U.
Take the first such coordinate in that order. With its value s fixed,
put \(N=\lfloor Y/s\rfloor\). Each remaining calculation has the form
\[
 Q(N;A,B)=\bigoplus_{\substack{xy\le N\\x>A,\ y>B\\y=-1\bmod b}} w(x).
\]

| Small coordinate | x | y | w | b | A | B | Output multiplier |
|---|---|---|---|---:|---:|---:|---|
| a odd | k | j | V | 4 | 0 | 0 | 1 |
| j equal to 3 modulo 4 | k | a | V | 2 | 0 | U | 1 |
| k odd | j | a | \([x=3\bmod4]\) | 2 | U | U | \(V(s)\) |

In the final row, compute the scalar parity and use it to select or
discard \(V(s)\). The same three choices of w and b work for *every*
Y and s.

## Reuse across sizes and boundaries

Use the [phase table construction](grid_inspector_mersenne_neighborblocks.md)
with dyadic scale H equal to the largest power of two at most
\(\min(M^{1/9},N^{1/6})\). It satisfies \(H^2\le K\).
The implementation uses a direct split for H at most four, changing
the work by a bounded factor. Take
\[
 T=\max(\lfloor\sqrt N/H\rfloor,\ 2^{\lceil\operatorname{bitlength}(N)/3\rceil}).
\]
First count all allowed positive y on
\(A<x\le\lfloor N/(B+1)\rfloor\) with \(x<TH^2\).
Remove the contribution from \(y\le B\) using the prefix of w
and \(\lfloor(B+1)/b\rfloor\bmod2\). The part \(x\ge TH^2\)
can be summed by y with the lower restriction imposed directly.

For \(x<T\) read individual weights. In each band
\(TD\le x<2TD\), D a power of two below \(H^2\), use aligned
blocks of length D. The two cuts on x leave at most two partially
covered blocks in each band. Direct evaluation of these fragments
costs \(O(H^2)=O(N^{1/3})\) in total. On a full block at \(J+r\),
approximate the quotient by \(\lfloor(c-ar)/q\rfloor\) using the
continued-fraction slope of \(N/J^2\) with \(q\le D\).
The [same error estimate](grid_inspector_mersenne_neighborblocks.md#a-linear-approximation-and-its-table)
holds since \(T^3\ge N\).

For both b values the parity of the count up to height v is
\(\lfloor(v+1)/b\rfloor\bmod2\). The selected residues of
\((-ar)\bmod 2bq\) form the cyclic interval
\([(b-1)q-c,(2b-1)q-c)\). For each of the at most three
correction heights, impose
\(s_0+d-a\ell=-1\bmod b\) on the resulting interval of progression
indices. The congruence is empty or has step \(b/\gcd(a,b)\).
Thus all correction strides are at most \(4H^2\).

For each D, the numerator bound
\(a\le4M^{2/9}q/D^2+1\) gives \(O(M^{2/9})\) choices of slope
over \(1\le q\le D\). Each has at most \(K/D\) aligned starting
residues with D records apiece. The keys contain the slope,
block size, starting residue and one of three tables. They are
independent of the current N, t, cutoff and intercept.
Sorted phase lists and the progression doubling tables together
cost \(O(K M^{2/9}\operatorname{poly}(p))\), with exponent
\(1/4+2/9=17/36\). Direct preparation of W takes \(O(K^2)\)
operations up to polynomial factors, and its storage is linear in K.

## Total work

Ignoring polynomial factors in p, each restricted hyperbola costs
\(O(N^{1/3}+M^{-1/9}\sqrt N)\). Hence
\[
 \sum_{s\le Y^{1/3}}\left((Y/s)^{1/3}+M^{-1/9}\sqrt{Y/s}\right)
       =O(Y^{5/9}+M^{-1/9}Y^{2/3}).
\]
Taking \(Y=\lfloor X/t^2\rfloor\), the sums of \(t^{-10/9}\)
and \(t^{-4/3}\) both converge. This gives exponent \(5/9\)
including all the smaller setup costs. The list of squarefree
indices through \(\sqrt M\) dominates the storage bound up to
polynomial factors.

There is a direct lower bound for this implementation. At the first
endpoint with \(t=a=1\), \(N=M\) and \(H=2^{\lfloor(p-1)/9\rfloor}\).
The initial k range below T has at least
\(2^{(p-1)/2-\lfloor(p-1)/9\rfloor-1}\) odd positions for the
prize-size exponents. The exponent is 130,053,932 at the inspector.
Accelerating the remaining individual loops cannot bring this method
near 13.28 seconds. The unsolved operation is combining the counts
over many different small coordinates without iterating over them.

## Validation

The replay checked 480 weighted rectangles with both y congruences
and 227 cumulative values against literal triple counts. A separate
implementation of the clipped hyperbola comparison passed 1,800
cases. Full field outputs agreed with the signed-square row at every
odd exponent from 9 through 23, with prime decisions independently
checked by FLINT and Lucas–Lehmer. At p = 23 the replay also forced
scale eight so that actual cached phases are exercised at this
small size. The field score was **282020056826970** in both versions.

| p | Three-coordinate calculation, ms | Signed-square row and moments, ms |
|---:|---:|---:|
| 13 | 0.268 | 0.655 |
| 15 | 0.754 | 2.614 |
| 17 | 1.626 | 10.122 |
| 19 | 3.763 | 40.466 |
| 21 | 10.443 | 163.334 |
| 23 | 23.227 | 657.424 |

The times are single low-priority CPU runs including the score table
and excluding random weight generation. Lucas–Lehmer was averaged
over 10,000 calls. The full replay used 1.31 CPU seconds.
The small cases use the [general depth](grid_inspector_mersenne_dyadic.md)
where needed and the original reduced degree cap.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighbortriple.py
~~~
