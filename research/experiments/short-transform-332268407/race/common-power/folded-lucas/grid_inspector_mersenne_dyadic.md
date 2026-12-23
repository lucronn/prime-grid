# How many dyadic prefixes does the exact Mersenne decision need?

For a prime exponent \(p\ge13\), put \(M=2^p-1\),
\(h=\lceil p/4\rceil\), \(K=2^h\), \(L=K/8\).
The [quarter-length criterion](principal_mersenne_run_units.md)
reads L thresholds. Here a single XOR of chosen prefixes of the
[subset row](grid_inspector_mersenne_subset.md) gives the prime bit.
At \(h=18\) it uses 16,306 of the 32,768 available orbit prefixes.
The inverse giving this XOR still takes an exponential table.

A packing bound also excludes a very short list of arbitrary dyadic
prefixes for the same formal identity. At **334,424,399** it needs at
least **3,583,587 odd endpoints**, even granting all even endpoints.
Streaming just those odd numerators at fixed width would require
37.45 TB per candidate. The bound applies to a linear identity on
formal subgroup columns. An algorithm using more arithmetic properties
of actual Mersenne inputs or generating compressed weights in place
has different costs. [Replay](grid_inspector_mersenne_dyadic.py) ·
[Combining the readings as moments](grid_inspector_mersenne_moments.md)

## One linear functional

Write \(R=\sum_{r=0}^{M-1}R_r X^r\) for the binary row after folding
modulo \(X^M-1\). The [subgroup formula](grid_inspector_mersenne_subset.md#full-density-versus-vanishing-density)
represents R as the XOR of equally spaced grids with d points for
each \(d=q^i\), \(q=7\bmod8\) prime, \(1\le i\le v_q(M)\).
Every divisor is \(1\) or \(-1\bmod8\). There are an odd number of
grids since \(M=7\bmod8\).

Combine addresses with equal low h bits. The resulting bin j is
also the XOR over \(j/K\le r/M<(j+1)/K\). Indeed multiplying addresses
by K permutes each subgroup, and \([Kr]_M\bmod K=\lfloor Kr/M\rfloor\)
since \(M=-1\bmod K\). Thus the first a bins give the prefix
\(P(a)\) whose contribution from one grid is \(\lceil ad/K\rceil\bmod2\).
Extend it by \(P(a+K)=P(a)+1\) over the binary field.

The [quarter-length classification](../../cofactor/reuse/transfer/quarter.md#divisor-classification)
excludes every proper \(1<d<M\) congruent to \(\pm1\bmod K\).
A composite M here cannot be a prime power. At a prime the only
column has \(d=M\). Hence the desired bit is the XOR of the column
indicators \([d=\pm1\bmod K]\). For the other small odd exponents
the replay uses \(h=\max(3,\lfloor p/3\rfloor+1)\) from the
[general pair bound](grid_inspector_mersenne_cutoff.md#bound-on-every-nontrivial-pair).
At \(p=11,h=3\) a composite would pass.

For \(a_i=9^i\bmod 2K\) define
\[
 b_i=\lfloor a_i/K\rfloor,\quad w_i=b_i+b_{i+1}\pmod2,\qquad
 W(Z)=\sum_{i=0}^{L-1}w_i Z^i .
\]
Successive squaring gives \(9^L=1+K\bmod2K\), so \(w_i\) has period L
and odd weight. The orbit modulo K covers every residue one modulo
eight. A column \(d=\pm9^k\bmod K\) therefore contributes
\(w_{i+k}\) to \(P(a_i)+P(a_{i+1})\). For odd products the ceiling
differs from the floor by one. Changing the sign or lift of d toggles
a constant that vanishes on differencing.

Since \(Z^L+1=(Z+1)^L\), odd weight makes W a unit. Let
\(U=W^{-1}\bmod (Z^L+1)\). The explicit answer is
\[
    \bigoplus_{i=0}^{L-1}U_{-i\bmod L}\big(P(a_i)+P(a_{i+1})\big).
\]
For the column with shift k this is coefficient k of UW, as required.
Fold endpoints back to one turn and cancel duplicates before reading.

## Lower bound with arbitrary prefix choices

Take the formal problem of realizing \([d=\pm1\bmod K]\) by XOR of
prefix contributions and a constant for all \(d=\pm1\bmod8\) modulo
\(2K\). Restrict to \(d=8j-1\), \(j\bmod 2L\). This leaves target
\([j=0\bmod L]\). We first use s odd endpoints alone, \(h\ge4\).
The target is nonconstant so \(s>0\). For endpoint a write
\[
 F_a(j)=\operatorname{bit}_h(a(8j-1)),\qquad
 u=a^{-1}\bmod K,\qquad r=(-a)\bmod8 .
\]
Switching to the ceiling changes only a constant. In the cyclic
polynomial representation with coefficient j equal to \(F_a(j)\),
\[
 (1+X^u)F_a(X)=(1+X^L)X^{(1+ru)/8}\pmod{X^{2L}+1}.
\]
Indeed the shift subtracts eight from the product modulo \(2K\).
It crosses a bit boundary exactly at residue r modulo K.

Multiply the claimed identity by all s shift factors, killing any
constant sequence. Cancel \(1+X^L\), leaving modulus \(X^L+1\).
Put \(X=Y^{8b}\) for any integer \(1\le b\le K/2\), and let
\(v_i\) be a least absolute residue of \(bu_i\bmod K\). This gives
\[
 \sum_i Y^{b+r_i v_i}\prod_{j\ne i}(1+Y^{8v_j})
       =\prod_j(1+Y^{8v_j})\pmod{Y^K+1}.
\]
All \(v_i\ne0\). The unique lowest exponent on the right,
\(8\sum_{v_i<0}v_i\), is below every exponent on the left because
\(0<r_i<8\). All exponents lie within a span of
\(b+8\sum_i |v_i|\). A span below K would preclude cancellation
around the period. Thus \(b+8\sum_i |v_i|\ge K\).

On the unit torus the K points \(b(1,u_1,\ldots,u_s)/K\) now have
pairwise distance at least one in the norm
\(|x_0|+8\sum_{i=1}^s|x_i|\), using least absolute coordinates.
Each open ball of radius one half has volume
\(1/(8^s(s+1)!)\) by scaling the ordinary cross-polytope.
Disjointness gives \(K\le8^s(s+1)!\).

When **all even endpoints are free**, take the XOR at d and
\(d+K/2\). For \(h\ge5\) these stay in the restricted class.
The target becomes \([d=-1\bmod K/2]\). Even endpoints give
constants. Odd endpoints give
\(\operatorname{bit}_{h-1}(ad)+\lfloor a/2\rfloor\bmod2\).
Applying the preceding proof at half the modulus yields
\[
                      2^{h-1}\le8^s(s+1)! .
\]
The restriction on h matters. At \(K=16\) the restricted target
already equals \(1+\lceil 2d/16\rceil\bmod2\).

## Cost and tests

| Exponent | h | Lower bound on odd endpoints | Microseconds each at 13.28 s total | Fixed-width TB |
|---:|---:|---:|---:|---:|
| 332,192,831 | 83,048,208 | 3,561,063 | 3.729 | 36.97 |
| 332,237,683 | 83,059,421 | 3,561,515 | 3.729 | 36.98 |
| 334,424,399 | 83,606,100 | 3,583,587 | 3.706 | 37.45 |
| 500,000,117 | 125,000,030 | 5,235,141 | 2.537 | 81.80 |

The table charges \(h-1\) bits per odd numerator and uses the
[uniform screening budget](grid_inspector_mersenne_budget.md).
It excludes prefix evaluation, setup and storage of answers from the
byte count. The explicit inverse uses \(2^{83606097}\) positions at
the inspector exponent. These counts do not establish a lower bound
on the runtime of all primality decisions.

The mask matched all **4,092** formal columns for h from 3 to 12.
On the actual row it agreed with Lucas–Lehmer and FLINT for all
11 odd exponents from 3 through 23. There were 9,488 individual
bin comparisons between the two projections and 40 further
precision checks. At p = 23, 64 bins suffice, but building the row
itself took 800.56 ms. Projection and readout with the cached mask
took 492 microseconds. The full replay took 1.24 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_dyadic.py
~~~
