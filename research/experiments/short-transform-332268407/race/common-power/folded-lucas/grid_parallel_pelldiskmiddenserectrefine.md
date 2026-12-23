# A 32-block coefficient with individual refinement

The [256-block selector](grid_parallel_pelldiskmiddenserectpack.md)
can use **32 norm blocks** if each proposal gets an individual
linear coefficient check. On the [8,881,216 surviving labels](grid_parallel_pelldiskmiddenserectsparse.md)
the expected number of composite proposals is at most **0.002068**
before refinement. The bound allows arbitrary correlation between labels.

The packed index shrinks eightfold to **10,632,880,160 bits**.
A single query still needs extraction at this implicit index. The
bounds below count coefficient queries. Wall-clock speedup at prize
size remains unverified.

[Replay](grid_parallel_pelldiskmiddenserectrefine.py) ·
[Binary levels](grid_parallel_pelldiskmiddenserecttrit.md#binary-levels) ·
[Individual proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)

## Two shared projections

Write \(n=1+12k,\ k=U^2\) as in the rectangle. The positive solutions
of \(x^2+3y^2=n\) other than \((1,2U)\) have \(x=|6m-1|,\ y=2v\)
with \(m\ne0,\ v\ge1\) and \(m(3m-1)+v^2=k\).
Group these solutions by
\[
 g=\min(v_2(y),L),\qquad L=55{,}380{,}000,\qquad 1\le g\le L .
\]
The input from the [binary-level theorem](grid_parallel_pelldiskmiddenserecttrit.md#binary-levels)
is that the vector of **parities** of the group counts is nonzero for
every composite in this rectangle. For a prime there are no extra solutions.

For r output bits draw a shared tape of \(L+r-1\) independent uniform
bits \(b_0,\ldots,b_{L+r-2}\). Group g gets the r-bit weight
\(w_g=(b_{g-1},\ldots,b_{g+r-2})\). XOR the weights over all
extra solutions to get \(C_{k,r}\). For a fixed nonzero parity vector,
let h be its last nonzero position. Output bit j contains
\(b_{h-1+j}\) and otherwise only earlier bits. Thus the map has rank
r and the output is uniform. Reversing one axis turns this window
matrix into a Toeplitz matrix.

Use independent tapes of 55,380,031 bits for \(r=32\) and 55,380,159
bits for \(r=160\), plus the independent 256-bit tag seed. They fit in
13,845,056 bytes combined. The long tape for refinement can be sampled
when first needed. A composite's coarse zero probability is \(2^{-32}\).
For N surviving labels let P count primes and F count composites with a
coarse zero. Then
\[
 \mathbb E F=(N-P)2^{-32}\le\lambda
 =8{,}881{,}216/2^{32}=0.0020678192377\ldots .
\]
All primes have both outputs zero. Conditional on the entire coarse
tape, each of its F false positives survives the independent check
with probability \(2^{-160}\).

## Sharing the binary series across bit planes

Put \(E(q)=\prod_{j\ge1}(1-q^j)\), \(J(q)=\sum_{v\ge1} q^{v^2}\)
and \(S f(q)=f(q^4)\). Over characteristic two the two factors are
\[
 A=E(q)^2-1=\sum_{m\ne0} q^{m(3m-1)},\qquad
 B_r=w_1 J+\sum_{g=2}^L(w_g+w_{g-1})S^{g-1}J.
\]
Each \(S^h J\) selects v divisible by \(2^h\), so the weights telescope
to \(w_{\min(1+v_2(v),L)}\). Thus \(C_{k,r}=[q^k]A B_r\).
For individual probes use the two tapes as a single 192-bit vector
of binary coefficients with the same unweighted A.

For bit plane \(0\le j<r\) define
\(Q_j=\sum_{h=0}^{L-1}b_{h+j}S^h J\).
Compute \(Q_{r-1}\) by the long sum. In descending j put
\[
 H_j=S Q_j+b_{L+j-1}S^LJ,\qquad
 (B_r)_j=Q_j+H_j,\qquad
 Q_{j-1}=H_j+b_{j-1}J\quad(j>0).
\]
The boundary term removes the final shifted entry. This reuses the
long sum across every plane of a given tape. These are series identities,
so all operations may be truncated at the requested degree.

## One packed read

Truncate A and \(B_{32}\) separately at \(K=\max k\), and call
their product G. Map the 32-bit weights to \(\mathbb F_{2^{32}}\).
Use the same radix as the [original packing](grid_parallel_pelldiskmiddenserectpack.md),
\[
 e=332277505,\quad R=2^e>2K,\quad W=\sum_{j=0}^{31}R^j.
\]
Since \(\deg G<R\) and \(e=1\bmod32\), unique radix digits and
Frobenius give
\[
 [q^{kW}]G^W=\prod_{j=0}^{31}C_{k,32}^{2^j}=C_{k,32}^{2^{32}-1}.
\]
For a mask M use the previous tags \(t_\ell\) at the original
addresses \(\ell=i+8192j\), with \(k_\ell=k_0\,16^i81^j\).
Request the word
\[
 [q^{R^{32}-1}]\left(\frac1{1-q^W}+G^W\right)
 \sum_{\ell\in M}t_\ell q^{(R-1-k_\ell)W}.
\]
This is one vector coefficient in eight 32-bit lanes. Equivalently
embed the 32-bit field in \(\mathbb F_{2^{256}}\) and use the original
tags as 256-bit field elements. Each norm is zero or one, so the two
implementations give the identical XOR of tags at coarse zeros.

## How to find the first prime

Fix the sorted list of surviving addresses. Use a balanced binary tree
of **ranks in this list**. Keep the original grid addresses in the tags.
Each word contains a parity bit, the power sums of orders one, three
and five in the 32-bit address field, and a 159-bit projection of the
sum of \(\rho^\ell\) for an independent uniform 256-bit field seed
\(\rho\). Use the [same decoder](grid_parallel_pelldiskmiddenserectpack.md#reading-the-256-bits).

1. Read the root. At each node attempt a list of at most three addresses
   from the low 97 bits. Require distinct in-range addresses and an exact
   match of the entire regenerated tag word. The zero word decodes to an
   empty list. A failed decode causes a split.
2. For a split, read only the left half. XOR it with the parent word to
   obtain the right half. Visit the left first, then the right if the
   left finishes without a proof.
3. Check each decoded address against the active list interval by binary
   search, including exact membership in the sparse mask. In increasing
   address order obtain the individual 32- and 160-bit coefficients
   together. A nonzero coarse result or an address outside the active
   mask signals an inconsistent decode and stops the replay with an error.
4. A nonzero 160-bit result certifies a composite. For a double zero,
   let \(z=5^{(n-1)/6}\bmod n\) and stop with a proven prime exactly if
   \(z^2-z+1=0\bmod n\). After each certified composite XOR its tag
   out of the node word. The residual decodes to the remaining entries
   of the short list, so no packed reread is needed. When the list is
   exhausted resume the pending right branches.

The order test is exact on this rectangle. A spurious double zero costs
an extra order test. It cannot produce a false prime.

## Accounting for the adaptive search

Condition on the coarse tape. Consider the ideal deterministic traversal
that sees the true coarse sets at each visited node and uses exact prime
outcomes. This traversal is independent of \(\rho\) and the second tape.
At depth 22 every interval contains at most
\(\lceil8{,}881{,}216/2^{22}\rceil=3\) addresses. Sets of size at most
three decode exactly for every seed. Only depths 0 through 21 can
produce a wrong decode.

At any one depth, every nonempty coarse set visited before reaching the
first prime either contains a false positive or contains that first prime.
These sets are disjoint. Thus at most \(F+1\) nonempty nodes per depth
need coverage. Empty nodes decode correctly. For a fixed ideal node a
wrong proposed list derived from its low bits differs from its true set
by a nonempty symmetric difference D. The polynomial
\(\sum_{\ell\in D}\rho^\ell\) has degree below \(2^{26}\). The kernel of the
159-bit projection has size \(2^{97}\), so the probability of an accidental
match is below \(2^{-133}\). The constant case is one and projects to one.

The first erroneous decode must occur at an ideal node. Deriving a right
word by XOR uses the same seed, and the union bound allows this dependence.
Re-decoding a peeled short list adds no risk because the regenerated tags
sum exactly to that list's word. Covering every potential first error
and every individual refinement gives
\[
 \Pr[\text{wrong decode or a composite surviving both reads}]
 \le 22(1+\lambda)2^{-133}+\lambda 2^{-160}
 <0.689\,2^{-128}.
\]
The replay also checks the conservative version with \(1+\lambda\)
in the second term. This covers one complete search stopping at a
proof or exhaustion, including all its adaptive branches.

## Expected effort

When \(P\le3\), each split contains at least \(4-P\) coarse false
positives. At each depth those sets are disjoint, even if a checksum
collision causes an early exit. The following expected packed reads
include the root and use \(1+22\lambda/(4-P)\), rounded up.

| True primes P | Expected packed reads at most |
|---:|---:|
| 0 | 1.011374 |
| 1 | 1.015165 |
| 2 | 1.022747 |
| 3 | 1.045493 |

For arbitrary P, the ideal bound is \(1+22(1+\lambda)<23.046\).
An exceptional checksum collision can cost at most N additional reads
and contributes less than \(2^{-104}\) to the expectation.
The search examines at most F coarse false positives and one successful
prime or inconsistent proposal. Thus the expected number of individual
192-bit probes is at most \(1+\lambda\). With no prime it is at most
\(\lambda+2^{-128}\). The expected number of order tests is at most
\(\mathbf1_{P>0}+\lambda 2^{-160}\). These bounds make no assumption
about prime density. They leave the cost of extracting each packed and
individual coefficient open.

## Bounded replay

* For five levels and three bits, all 3,968 combinations of a nonzero
  parity vector and a tape gave exactly 16 copies of each output per
  vector. At 32 and 160 bits the folded construction matched direct
  multiplication at all 16,385 degrees through \(2^{14}\).
* Two reduced panels with \(U=6\cdot4^i9^j\) or
  \(U=36\cdot4^i9^j\) contained 21 labels and six primes. Signed Euler
  enumeration and direct norm solutions agreed on the capped parity
  vectors with \(L=5\). The replay evaluated each 32-block diagonal norm,
  multiplied the eight tag lanes, and simulated packed reads by prefix
  XOR of these words.
* All 268 mask runs returned the first FLINT prime or correctly exhausted
  the mask. The controls include all-zero coarse and refinement tapes to
  force correlated false positives and extra order checks. They exercised
  238 tag removals and 47 derived right branches. Two corrupted proposals
  triggered the exact mask and coarse membership checks.

The replay uses a fixed pseudorandom seed and small panels. It evaluates
the diagonal formula directly. No full-size tape or index is allocated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectrefine.py
~~~
