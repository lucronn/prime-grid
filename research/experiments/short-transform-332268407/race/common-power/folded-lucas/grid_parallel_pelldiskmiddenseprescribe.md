# Screening polynomial checkpoints on the 6,688 archived bases

A shared power-residue table ruled out **26,728 of 26,752 proposed
checkpoints** without building the 100-million-digit labels. The
polynomial \(B^2-9\) fails on every base. Just 24 bases retain
one unverified proposal each. These exclusions apply to the proposed
witnesses. The primality status of the labels remains open.

The same calculation gives a corrected exponent. On five smaller
primes all 20 direct proposals failed verification, while the
corrected powers passed all 20 checks with multiplier one. The best
available correction shortened the producer exponent by at most ten
bits, with four bits saved at \(B=1088^2\). This still requires most
of the ordinary powering work.

[Single-threaded replay](grid_parallel_pelldiskmiddenseprescribe.py)
· [Fourth-root verifier and archives](grid_parallel_pelldiskmiddensequarter.md)
· [Earlier Frobenius predictions](grid_heritage_frobenius.md)

## Required order and a constructive correction

Use the verifier's notation
\[
 L=2^{22},\quad D=4L,\quad F=B^L,\quad N=B^D+1,\quad a=v_2(B),
 \quad R=\operatorname{rad}(B),\quad A=2W/R ,
\]
where W is the product of the prescribed odd prime powers. The
verifier enforces \(y^{FA/2}=-1\bmod N\), and acceptance proves
primality. At such a prime y must have order with two-adic valuation
exactly \(aL\), and \(y^{FA}=1\). Since \(A\mid F^3\) is odd,
\[
            y^{(N-1)/2^r}=1\bmod N\qquad(1\le r\le3aL).
\]
Test these equations at the four proposed values \(P(B)\) below,
stopping on the first failure. If N is prime and r is that first
level, then \(P(B)^{(N-1)/2^r}=-1\). Consequently
\[
                v_2(\operatorname{ord}_N P(B))=4aL-r+1 .
\]

This also constrains a larger family. For any rational h supported
on primes dividing B, the symbol at every tested level is one, as
shown below. Thus \(hP(B)\) has the same two-adic order valuation.
The factors \(\pm B^u\) have orders dividing \(2D=2^{25}\).
Since \(aL>25\), a checkpoint of the form
\[
                     y=\pm B^u (hP(B))^t\bmod N
\]
can be accepted only if **\(v_2(t)=3aL-r+1\)**. The zero exponent
cannot work. For every rejection recorded here this forces at least
12,582,902 trailing zero bits in t. This is a restriction on the
exponent in the indicated representation.

For a constructive use, take a uniform unit v and set
\[
       g=P(B)v^{2^r},\qquad y=g^{F^3/(A2^{r-1})}\bmod N .
\]
At a prime \(z=y^{F/R}\) now gives \(z^W=-1\). For each odd
power \(w_p\mid W\) in the verifier, \(z^{W/w_p}\) is the fixed
value for \(v=1\) multiplied by \(v^{(N-1)/w_p}\). This is uniform
on the \(w_p\) roots of minus one, so all the odd-part checks
succeed with probability at least \(1-5\cdot2^{-130}\). For a fixed v
the odd-part tests can still miss. The producer exponent saves
\(r-1\) binary squares, excluding the cost of preparing g and other
multiplications.

For \(B=1183744=1088^2\), the first failing levels for
\(B-3,B+3,B^2-9,B^2+9\) are respectively 1, 1, 5, 1. In particular
the third choice gives \(g=1401249857527\) at \(v=1\) and exponent
\(F^3/(16\cdot17^{31})\). It still takes 253,859,183 binary
squarings in that power.

## A single table for four polynomials

Put \(m=2^r\), \(s=2D/m\), \(U=B^s\). For \(m\ge4\) take
\(\zeta\) primitive of order m and \(\pi=1-U\zeta\), of norm N.
At prime N the reduction modulo \(\pi\) sends \(\zeta\) to \(U^{-1}\).
All four proposed values y divide \(B^4-3^4\). Since \(4\mid s\)
at all tested levels,
\[
                  U\equiv 3^s\bmod p\quad(p\mid y).
\]
This removes B from the calculation at p. A single table indexed
by p and m suffices, including the two quadratics.

Use the Hilbert symbol product formula on \(y,\pi\). At two,
\(\pi\) is a local m-th power by Hensel's lemma since \(v_2(U)>2r\).
Every odd prime dividing B sees \(\pi=1\) in the residue field.
This proves the assertion for h, including powers of two. For
\(m=2\) the same assertion follows by quadratic reciprocity.
At the other odd primes outside y and N the two elements are units.
The product of the tame power symbols of \(\pi\) at the primes of y
thus determines \(y^{(N-1)/m}\bmod N\). All proposed y are smaller
than N and coprime to it on the archive by the trial screen.
[Hilbert product formula](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

For an odd prime \(p\mid y\) let \(f=\operatorname{ord}_m p\).
Let S represent the cosets of \(\langle p\rangle\) in
\((\mathbb Z/m)^\times\). In
\(\mathbf F_p[X]/(X^{m/2}+1)\) compute
\[
  V=\left[\prod_{b\in S}
       (1-3^s X^b)^{b^{-1}\bmod m}\right]^{(p^f-1)/m}.
\]
At any primitive root x the values \(x^b\) represent the Frobenius
orbits over p. Raising each symbol to \(b^{-1}\) transports its
value back to the embedding \(\zeta\mapsto x\). Hence V is the
same monomial \(X^{j_p}\) at every root, and the reduced polynomial
has one coefficient equal to \(1\) or \(-1\). The replay checks
this shape. The desired symbol at N is \(U^{-\sum_p v_p(y) j_p}\).
A nonzero exponent modulo m rules out this proposal. For \(m=2\)
one Jacobi symbol suffices, using \(N=3^D+1\bmod y\).

## Replay

| Polynomial | Initial | After 2 | After 16 | After 128 | After 1,024 | After 2,048 |
|---|---:|---:|---:|---:|---:|---:|
| \(B-3\) | 6,688 | 3,374 | 417 | 58 | 5 | |
| \(B+3\) | 6,688 | 3,352 | 423 | 50 | 9 | |
| \(B^2-9\) | 6,688 | 3,326 | 411 | 46 | 1 | 0 |
| \(B^2+9\) | 6,688 | 3,350 | 392 | 49 | 10 | |

Only the remaining \(B^2-9\) case, \(B=1024240\), went to 2,048.
Its exponent index was 1,024 there. The cache used 23,425 distinct
table entries and reused entries 52,032 times. The replay prints
every unresolved base. On the five independently proved primes
from the verifier controls, 420 symbol predictions agreed with
direct powers. The reduced checks used the actual B in the local
calculation to include ten additional shifts per base.
