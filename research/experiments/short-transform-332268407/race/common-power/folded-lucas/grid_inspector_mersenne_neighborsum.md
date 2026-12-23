# Computing the neighboring score without enumerating squares

The [degree-22 screen](grid_inspector_mersenne_neighbors.md) has an
exact evaluation by two weighted cumulative sums. For \(M=2^p-1\)
with p prime above 11, this first implementation takes
\(O(M^{2/3}\operatorname{poly}(p))\) bit operations. The
[phase tables](grid_inspector_mersenne_neighborblocks.md) reduce that
to exponent \(5/8\) for the same sums. When only the difference at M
is needed, the [three-coordinate calculation](grid_inspector_mersenne_neighbortriple.md)
achieves \(5/9\). All three costs remain exponential in p.
[Replay](grid_inspector_mersenne_neighborsum.py)

## Periodic weight of a column

Use \(h=\lceil p/4\rceil,\ K=2^h\). Let \(f(r)\) be the field
weight of an address in the [neighbor formula](grid_inspector_mersenne_neighbors.md#one-field-sum),
periodic modulo K. Its sum over a full period is zero. The first term
telescopes over all upper words, and the common odd correction occurs
\(K/2\) times. The [subgroup identity](grid_inspector_mersenne_subset.md#full-density-versus-vanishing-density)
shows that the complete score equals
\[
     \bigoplus_{d\mid M} b(d) W(d),\qquad
     W(d)=\bigoplus_{s=0}^{d-1} f((-d)^{-1}s\bmod K).
\]
Here b marks positive powers of primes congruent to three modulo four.
Indeed the step of a d-point grid is \(M/d=-1/d\bmod K\). At a Mersenne
input every contributing prime is seven modulo eight. Extend W to
all positive odd d by the displayed formula. Changing d by K adds
one full turn of the weight at a unit stride, so W also has period K.
Precomputing all K address weights and directly tabulating W costs
\(O(K^2\operatorname{poly}(p))\) time. This respects the original
M-fold before projecting to the smaller grid.

## From a single score to two cumulative counts

On positive odd integers set \(\lambda(n)=[n=3\bmod4]\).
The XOR of b over the divisors of n is \(\lambda(n)\), because each
prime in class three contributes its exponent modulo two. Convolution
with the squarefree indicator \(\mu^2\) inverts this sum. Indeed the
number of squarefree divisors is even for every \(n>1\) and one at 1.
Consequently define
\[
 H(X)=\bigoplus_{\substack{ijk\le X\\i,k\ \mathrm{odd}\\j=3\bmod4}}
                   \mu^2(i) W(ij).
\]
The required answer is \(H(M)+H(M-1)\) in characteristic two. The
program uses aggregate counts and the same W at both limits.

For every odd multiplier a modulo K, tabulate the XORs of \(W(av)\)
over \(v\le u\) with v odd and with v equal to three modulo four.
Both prefix tables have period \(2K\) in u, by cancellation of two
complete periods. Setup takes \(O(K^2)\) field additions. Sieve odd
squarefree indices through \(\lfloor\sqrt M\rfloor\) by removing
multiples of odd squares.

## Two ranges for i

Set \(A=\lceil M^{1/3}\rceil\). At each squarefree \(i\le A\), put
\(N=\lfloor X/i\rfloor,\ J=\lfloor\sqrt N\rfloor\). Sum over
\(j\le J\) with weight \(W(ij)\) times the parity of the number
of odd k up to \(N/j\). For every odd \(k\le J\), look up the XOR
for \(J<j\le N/k\) in the class-three table. This counts the full
hyperbola once using \(O(\sqrt{MA})\) operations over i.

For \(i>A\) there are \(O((M/A)\log M)\) allowed pairs j,k with
\(jk\le X/(A+1)\). Put \(a=j\bmod K,\ u=\lfloor X/(jk)\rfloor\).
Their contributions have the form
\[
 S_a(u)+S_a(A),\qquad
 S_a(z)=\bigoplus_{\substack{i\le z\\i\ {\rm odd}}}\mu^2(i)W(ai).
\]
Precompute every lower value for \(O(KA)\) work.

## Sharing the squarefree prefix queries

Group upper limits by \(U\le u<2U\) for powers of two U. For odd i,
\(\mu^2(i)=\bigoplus_{t^2\mid i}\mu^2(t)\), since the right side
counts squarefree choices from the prime squares dividing i. Hence
\[
 S_a(u)=\bigoplus_{\substack{t^2\le u\\t\ {\rm odd\ squarefree}}}
              \bigoplus_{\substack{v\le u/t^2\\v\ {\rm odd}}} W(at^2v).
\]
Use \(B=\lfloor U/\max(1,\lfloor\sqrt{X/K}\rfloor)\rfloor\).

* For \(t\le B\) read the odd prefix at multiplier \(at^2\bmod K\)
  once per t and query.
* For \(t>B\), put an event at every \(t^2v<2U\) with odd positive v.
  Cancel equal events in pairs. Sweep upward in u, starting before
  position one. On event i, update the running value for every a
  by \(W(ai)\). Each query reads only its own a.

The group has \(O((X/U)\log X)\) queries and \(O(U/(B+1))\)
events before cancellation by summing \(2U/t^2\). Small-t work and
the K updates per large event together cost at most
\(O(\sqrt{XK}\operatorname{poly}(p))\) for \(X=M,M-1\).
Sorting, the number of groups and bit widths are polynomial factors.
The leading terms \(\sqrt{MA}\) and \(M/A\) are both of order
\(M^{2/3}\). The replay stores the queries, so its space is bounded
by \(O(M^{2/3}\operatorname{poly}(p))\) bits as well.

## Reduced checks

The replay checked **1,155** independent cumulative values against
literal triple sums with arbitrary 51-bit weights. For the eight
odd exponents from 9 through 23, the **entire field result** matched
the original signed-square row and its explicit moments. The prime
decisions matched both FLINT and Lucas–Lehmer. The small examples
use the [general precision](grid_inspector_mersenne_dyadic.md) when
needed and the reduced degree caps from the original experiment.

| p | Upper queries at both endpoints | Cumulative method, ms | Full row and moments, ms |
|---:|---:|---:|---:|
| 13 | 548 | 0.328 | 0.683 |
| 17 | 4,920 | 2.551 | 10.702 |
| 19 | 13,960 | 6.567 | 39.674 |
| 21 | 39,272 | 30.735 | 165.325 |
| 23 | 108,334 | 47.359 | 709.130 |

These timings use one low-priority CPU thread. The full replay
took 1.07 CPU seconds. Even the faster cumulative method at p = 23
costs thousands of times more than the ordinary prime decision.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighborsum.py
~~~
