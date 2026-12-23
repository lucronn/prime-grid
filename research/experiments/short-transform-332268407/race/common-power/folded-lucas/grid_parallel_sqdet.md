# Can a single determinant replace the orbit search?

The signed determinant gives one bit of primality on the
[balanced grid](grid_parallel_sqgenerate.md). Direct cycle elimination
requires \((N-1)/12\) quotient steps at a prime, more than
\(10^{100{,}000{,}000}\) steps at the target size. A linear recurrence
for a nonzero projection of the prime block over the field with 13
elements has the same minimum order. These costs rule out the two
explicit approaches tested here. [Replay](grid_parallel_sqdet.py)

## Constructing the bit

Use the prescribed twelfth root L and \(M=(N-1)/12=3U^4\).
Every nonzero residue x has twelve distinct lifts under multiplication
by L, since \(L^j-1\) is a unit for \(1\le j<12\). On one representative
per class write \(5x=L^{e_x}T(x)\), where T is a permutation. Assign the
matrix \(P_z e_{[x]}=z^{e_x}e_{[T(x)]}\) for \(z^{12}=1\). A cycle of
length d and total rotation c modulo twelve has polynomial \(X^d-z^c\),
as follows by expanding the determinant within the cycle.

At a prime, 5 generates all units and \(5^M=L\), so there is exactly
one cycle, with rotation one. At a composite, units and nonzero
nonunits supply at least two disjoint cycles. Thus
\[
 \det(I-P_{-1})=\prod_{\text{cycles}}(1-(-1)^c)
 \equiv 2[N\text{ prime}]\pmod4 .
\]
A field version uses \(z=-1\) when \(2^{4v+2}>3^{4r+2}\), and
\(z=2\) otherwise, both modulo seven. At a composite the cycle of 1 has
\(5^d=L^c\). On the first half c must be divisible by four, since
otherwise the subgroup contains minus one. On the second half c must be
divisible by three, since otherwise the subgroup contains \(L^4\).
Both implications use the [oriented cycle test](grid_parallel_sqsmallroot.md).
This cycle alone forces a zero factor. At a prime the result is \(1-z\).

The replay eliminated cycles by marking their lifts. A separate dense
FLINT calculation verified both the integer determinant and the polynomial
at \(z=2\bmod 13\) for \(N=13,37,481,169,2257,2917\), using synthetic
twelfth roots for the first five. The primality checks below use the
prescribed roots of actual labels.

| N | Classes | Cycles | Length and rotation from 1 | Signed result mod 4 | CPU seconds for cycles |
|---:|---:|---:|---:|---:|---:|
| 2,917 | 243 | 1 | 243, 1 | 2 | 0.00015 |
| 746,497 | 62,208 | 1 | 62,208, 1 | 2 | 0.03561 |
| 3,779,137 | 314,928 | 9 | 51,768, 0 | 0 | 0.17323 |

## Can projections cancel work across labels?

Take \(z=2\) modulo thirteen. Its order is twelve. At a prime the
polynomial \(X^M-2\) is irreducible. Each root has order \(12M\),
since M has only factors two and three, and raising the root to M
gives order twelve. The degree is the order of 13 modulo \(12M\).
For \(q=2,3\), lifting the exponent gives
\(v_q(13^k-1)=v_q(12)+v_q(k)\) for every positive k, using
\(13=1\bmod4\) at two. The least k is M. At composite labels the
cycle factorization gives at least two nonconstant factors.

In fact, no other surviving block can supply a root of order \(N_i-1\)
for **any** target i, even across opposite halves. In a block j, the
matrix order divides the order of 5 modulo \(N_j\), since a return
of 5 to one resets every lift. Thus a root with this order implies
\[
 A_i B_i\mid\lambda(N_j),\qquad
 A_i=2^{4v_i+2},\quad B_i=3^{4r_i+2}.
\]
All prime factors of the screened \(N_j\) exceed 256, while
\(N_j-1<256(N_i-1)\). If j is prime, the opposite strict monotonicity
of \(A_j,B_j\) forces \(i=j\). For composite j, some prime \(p\mid N_j\)
must have \(A_i\mid p-1\), and some prime \(q\mid N_j\) must have
\(B_i\mid q-1\), by the prime-power formula for the Carmichael exponent.
One prime carrying both would have size at least \(N_i\), leaving
insufficient room for another factor. For distinct primes \(pq>N_i\)
so there is room for exactly those two, \(N_j=pq\). If \(j\ge i\)
then \(B_i\mid N_j-1\), forcing \(B_i\mid p-1\). If \(j<i\)
then \(A_i\mid N_j-1\), forcing \(A_i\mid q-1\). Both cases give
the same contradiction.

A direct factorization check covered 856 ordered pairs at reduced
odd heights 7 through 31, with seven prime and 57 composite source
blocks surviving the factor cutoff 256. Only prime self-pairs passed.

Consequently any nonzero scalar sequence \(a^T P_2^k b\) at a prime
has minimal recurrence polynomial \(X^M-2\) by irreducibility.
In a direct sum with one block per surviving label this factor is
coprime to the polynomials of all other blocks. Every prime block
whose scalar contribution is nonzero contributes its full M to the
required recurrence order. This applies to fixed linear projections
of successive powers. It leaves open direct arithmetic evaluation
of a specially chosen coefficient or determinant.
