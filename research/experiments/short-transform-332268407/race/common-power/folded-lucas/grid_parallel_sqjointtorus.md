# A two-list grid with an exact shared prime product

Two lists with 2,187 and 6,561 entries describe **14,348,907 distinct
integers above 100 million digits**. Generation, trial division through
8,030,000 and verification of the 3,456 exclusions took 1.90 CPU seconds.
The remaining 14,345,451 positions have unknown primality.

A single long modular power chain with one checkpoint suffices for an exact
prime product over any subset. Its bit length gives the prime count.
For sparse results the lowest digits also give every prime address. The
explicit product implementation is prohibitively expensive at prize size.
[Single-threaded replay](grid_parallel_sqjointtorus.py)

## Building the grid

Use the first fifteen primes greater than three that are three modulo eight
and their representations \(p=x^2+2y^2\) given in the replay. Their product is
\(L=570293769463013709294469083763\). For each prime take one of
\((x+y\sqrt{-2})^2,p,(x-y\sqrt{-2})^2\). The resulting products are
precisely the solutions of
\[
 v^2+2j^2=L^2,\qquad v>0
\]
after choosing the sign. Indeed the ring is norm Euclidean by rounding
both coordinates, and the exponents at a conjugate pair of primes above
p must add to two. Its only units are \(\pm1\). The norm equation forces
\(3\mid j\) because \(3\nmid L\) and 2 is a nonsquare modulo three.

Generate the two lists from seven and eight primes separately. Combine
\((j,v),(b,w)\) by taking address \(vb+jw\), with real part \(vw-2jb\).
Taking the absolute value of the real part gives the same set as
normalizing the sign, since conjugating both entries negates the address.
The \(3^{15}\) addresses are distinct since the positive real coordinate
is determined by the imaginary coordinate.

Write \(B=8000000,\ M=B\#/6\), where \(B\#\) multiplies all primes through B.
Put \(a=154558997,\ D=2^a,\ F=DM,\ T=2+(FL)^2\). Each address gives
\[
 N_j=T-(1+Fj)^2=1+F^2(L^2-j^2)-2Fj=(1-Fj)^2+(Fv)^2 .
\]
Opposite values of \(1+Fj\) are impossible since \(F>2\). Each label
is 17 modulo 24 and one modulo every prime from five through B. The
11,537,313 bits of M and 99 bits of L imply
\(2^{166096407}<FL<2^{166096409}\). Since \(|j|<L/\sqrt 2\), all labels
satisfy \(2^{332192812}<N_j<2^{332192818}\). Arb puts this range inside
100,000,001 through 100,000,004 decimal digits.

## Trial factors including the exceptional direction

For trial primes \(q>B\) let \(f=F\bmod q\). At \(q=1\bmod4\) use the
[earlier two-list lookup](grid_parallel_sqjointalign.md) for both address
roots and both signs of the real component. At \(q=3\bmod4\), a hit forces
\(1-fj=v=0\bmod q\), hence \((fL)^2=2\bmod q\). Only in this case query
the pair \((f^{-1},0)\). Thus even a nonprimitive pair is covered.
On a smaller grid 2,142 residue problems agreed with direct evaluation,
including 42 hits at primes three modulo four.

Of the next 1,877 primes through 8,030,000, 475 required lookups, all
one modulo four. Each of the 3,456 hits was at a different address.
The replay rechecked them from the original sum of squares and a direct
reduction of M. The first hit in lexicographic order was
\((q,j)=(8000017,-400614814768562384630094872088)\).
The SHA-256 of excluded j values in increasing order, each a signed
little-endian 16-byte integer, was
\(\mathtt{69c15abb635da5d94e04e384521765ac24d24a50b9886d0bbfc899cee57b63df}\).

On one low-priority run, common setup took 0.104 seconds, all two-list
lookups 1.757 seconds and independent hit checks 0.034 seconds. A chunked
NumPy scan of every pair agreed on the first eight active primes, taking
0.735 seconds versus 0.060 seconds for the lookups. Including the same
setup on both sides gives **5.12×** for this sample. These timings include
input generation and exclude interpreter and library startup.

If every label were going to receive an equally costly power test,
the added screen pays for itself above 0.55 ms per test. It removes
**0.02409%** of the work, so even a free screen improves that full
enumeration by at most 1.000241×. Extending the primorial instead
would change the candidate set.

## A shared proof without coprimality assumptions

No proper divisor greater than one of a label is one modulo D.
Otherwise its complement is also one modulo D, giving
\[
 N_j=(1+cD)(1+dD),\qquad
 c+d+Dcd=DM^2(L^2-j^2)-2Mj
\]
with positive integers c,d. As \((ML+1)^2<D\), we have
\(cd\le M^2L^2\) and \(c+d\le cd+1\). Consequently
\(|c+d+2Mj|\le(ML+1)^2<D\), and this multiple of D vanishes.
Then \(cd=M^2(L^2-j^2)\), so the discriminant of c,d would be
\(-4M^2v^2<0\).

For a selected subset put \(Q=\prod_j N_j\). Save the intermediate
residue R in the power chain
\[
 R=3^F\bmod Q,\qquad S=R^{F/2}\bmod Q.
\]
Writing \(A=L^2-j^2\), take \(Z_j=S^A+R^j\) for nonnegative j and
\(Z_j=S^A R^{-j}+1\) for negative j. Then
\[
 \boxed{\gcd(Q,\prod_j Z_j)=\prod_{N_j\ {\rm prime}} N_j.}
\]
Indeed, at a prime label three is a quadratic nonresidue by reciprocity,
and \(S^A R^{-j}=3^{(N_j-1)/2}=-1\bmod N_j\). Conversely any prime q
dividing both Q and any witness \(Z_j\) is coprime to six. The same
minus-one condition modulo q forces \(D\mid\operatorname{ord}_q(3)\)
since \(D\mid N_j-1\). Thus \(q=1\bmod D\), and the exclusion above
shows that every label containing q equals q. It occurs only once.
This also proves that a local test \(Z_j=0\bmod N_j\) is exact.

## Reading off locations

For the prime product G, its prime count k is exactly
\[
 k=\left\lfloor\frac{\lfloor\log_2 G\rfloor}{332192812}\right\rfloor
\]
since \(6\cdot3^{15}<332192812\). Write
\(P(X)=\prod_{\rm prime}(1-2jX+(L^2-j^2)X^2)\), so that \(P(F)=G\).
The first two coefficients after the constant are
\(-2\sum j\) and \(kL^2-(\sum j)^2+6\sum_{r<s}j_rj_s\).
These already suffice for one or two addresses.

For up to 1,640,000 prime addresses the first k coefficients are
recoverable as balanced digits in base F. The two reciprocal roots
per factor are \(j\pm iv\) of magnitude at most L. Thus the i-th
coefficient for \(i\le k\) is bounded by
\(\binom{2k}{i}L^i<2^{101k}<F/2\).
Newton's identities recover the power sums of the reciprocal roots.
The contribution to the i-th sum at j is \(H_i(j)\) with
\[
 H_0=2,\quad H_1=2X,\quad
 H_i=2XH_{i-1}+(X^2-L^2)H_{i-2}.
\]
Its degree is i with positive leading coefficient. Subtract the known
lower moments to get \(\sum j^i\). Newton's identities again give the
monic polynomial of the addresses for integer root extraction. If a
reduced test exceeds its digit bound the replay first splits the
batch using a gcd with a partial product. This is an exact decoder.
The quadratic moment loop was exercised only on small outputs.

## Measured cost of sharing

For the first one through four generators use \(M=1,5,35\) and
\(a=64,96,128\) in all nine combinations per row. The three timed
methods are individual Euler tests, shared R,S followed by local
witnesses, and shared R,S followed by the product gcd. Both shared
timings include forming Q. All times are CPU milliseconds for nine
batches, excluding common label generation, decoding and FLINT checks.

| Batch size | Labels | Prime | Shared a factor | Individual | Local | Product gcd |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 27 | 2 | 4 | 0.29 | 0.43 | 0.50 |
| 9 | 81 | 7 | 21 | 0.91 | 2.68 | 6.00 |
| 27 | 243 | 6 | 148 | 2.55 | 12.87 | 95.48 |
| 81 | 729 | 13 | 496 | 6.38 | 66.38 | 1,718.57 |

FLINT agreed on all 1,080 labels, including 669 sharing a factor with
another label in their batch. The decoder recovered every prime address
and all 27 addresses of a separate planted product.

One dense residue for the full target grid takes at least 595.82 decimal
TB. In a model writing a complete residue per squaring, even just the
\(2a-1\) trailing binary squarings in the two powers require over
18,238 device-years at 320 GB/s. This cost applies to that explicit
representation. The target experiment ran only the size and trial screens.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointtorus.py
~~~
