# Cancellations on a diagonal two pixels from center

The [Prime Grid](<../../../../../../Explore Prime Grid.html>)
shows **1,700 primes** among the 16,383 labels \(n_k=32768k-1\).
Combining periodic strips with a nine-bit XOR reproduced every
pixel. Eight bits miss one composite, **260,112,383**. The method
requires information about divisors. A 997-bit example with a
midpoint from the current list already defeats nine bits.

[Overlay](<../../../../../figures/Prime Grid diagonal checks.png>) ·
[Replay](grid_record_fold.py) · [New factor scan](grid_record_extension.md)

## Drawing the periodic strips

With \(C=16383\) the lower-half coordinates are
\((C+k-2,C+k)\) and the upper-half coordinates are
\((C+2-k,C-k)\). The replay used the viewer's own numberAt and
primeProgression functions. It verified both coordinates for each
label and compared the prime pixels to FLINT and an independent
calculation.

Set \(H=32768\). For each odd \(d\ge3\) through
\(\lfloor\sqrt{H C-1}\rfloor\), draw a strip with a mark at
every position
\[
      k=H^{-1}\pmod d,\qquad Hk-1>d^2 .
\]
This visits each nontrivial unordered factor pair \(d\,e=n_k,\ d<e\)
exactly once. Squares are impossible modulo four. On a given strip
\(e=-d^{-1}\bmod H\) is fixed. At every mark use bitwise XOR
to combine \(d\) and this representative of \(e\) with the current
pixel value. Initialize all pixels to zero. The result is the low
15 bits of the XOR of all divisors other than \(1,n_k\).
The 72,310 marks took about 0.010 CPU seconds in a five-run median,
excluding the viewer and independent checks.

| Low bits retained | Composites with zero XOR | Primes with zero XOR |
|---:|---:|---:|
| 2 | 517 | 1,700 |
| 4 | 132 | 1,700 |
| 5 | 38 | 1,700 |
| 6 | 5 | 1,700 |
| 7 | 2 | 1,700 |
| 8 | 1 | 1,700 |
| 9 | 0 | 1,700 |

## Why the last false matches are squares times a prime

This is the negative-residue version of the [earlier positive-residue
test](proth_eta_xor.md). Suppose \(n=-1\bmod 2^t,\ t\ge3\).
Complementary divisors have opposite residues modulo four. Each
proper pair therefore contributes a one in bit 1, counting from zero.
If that bit cancels, the total divisor count is \(2\bmod4\), including
the outer pair. The factorization of the divisor count forces
\[
 n=q^{4c+1}u^2=q r^2,\qquad q\text{ prime},\quad q\nmid u,\quad
 r=q^{2c}u .
\]
Here \(q=-1\bmod8\). Let \(j=v_2(q+1)\). Pair each divisor of
the form \(x=q^{2i}d,\ d\mid u^2,\ 0\le i\le2c\), with \(qx\).
Modulo \(2^j\), \(qx=-x\), so the XOR of the pair has every bit
from 1 through \(j-1\) set. For odd \(x\), negation flips exactly
the bits above bit 0. Since \(qx=-x+2^j\bmod 2^{j+1}\), the pair
has bit \(j\) clear. There are an odd number of these pairs.
Removing \(1,n\) flips bits 1 through \(t-1\).
Thus the first nonzero bit of the proper-divisor XOR is \(j\) if
\(j<t\). If \(j\ge t\), all its low \(t\) bits vanish.

For a composite passing nine bits on the diagonal, \(q\ge511\)
and \(r^2=1\bmod512\), so \(r=\pm1\bmod256\). The size bound
\(r^2\le(32768C-1)/511\) leaves just
\(255,257,511,513,767,769,1023\). Each forces
\(q=-r^{-2}\bmod32768\). Only 511 and 1,023 fit the corresponding
size limits, and both are composite. At step 7,938 the input is
\(16127\cdot127^2\), with \(v_2(16127+1)=8\), proving that nine bits
are necessary on this diagonal.

For the [shifted prize family](grid_record_neighbor.md), the
[signed divisor exclusion](grid_record_radix.md) rules out a
proper \(q=-1\bmod2^{91230000}\). The same proof therefore makes
**91,230,000 bits sufficient** for an exact XOR criterion. Its
evaluation cost is unresolved. Direct strip enumeration goes out
to the square root of the largest input, over \(2^{166096400}\)
possible integers.

The midpoint **474,071,229** still passes the extended trial screen.
Keep that midpoint and its prime endpoints. In a smaller control
replace the two exponents by \(p=257,\ s=425\), retaining their
residues modulo 24. The resulting 997-bit candidate is \(257^2 q\)
with \(q\) a 981-bit prime verified by FLINT. This composite
has \(v_2(q+1)=9\), so the ninth bit of precision still leaves zero.
The tenth bit rejects it. The factorization applies to the scaled
input only.

## How much information does folding lose?

Consider a second overlay that identifies opposite divisor residues.
It toggles a pixel at the class of every positive divisor, including
the two outer divisors, modulo \(2^t\) up to sign. There are
\(M=2^{t-2}\) classes, cyclic with generator 5. Write the class of
each \(q\) as \(5^{b_q}\). In the binary polynomial ring modulo
\(X^M-1=(X-1)^M\) the overlay is
\[
  F(X)=\prod_{q^e\parallel n}(1+X^{b_q}+\cdots+X^{eb_q}).
\]
For \(u_q=v_2(q-1)\) when \(q=1\bmod4\) and
\(u_q=v_2(q+1)\) otherwise, the first possible nonzero degree in
\(X-1\) is
\[
             J=\sum_{q^e\parallel n}
                  (2^{v_2(e+1)}-1)\,2^{u_q-2}.
\]
In fact the folded picture vanishes exactly when \(J\ge M\).
To see this choose a positive lift of the logarithm with
\(v_2(b_q)=u_q-2\), using a higher power of two as modulus if
necessary. The identity \(v_2(5^b-1)=2+v_2(b)\) for positive \(b\)
gives the stated valuation. In characteristic two the order of
vanishing of \(X^k-1\) at 1 is \(2^{v_2(k)}\). The order for
\(k=(e+1)b_q\) minus the order for \(k=b_q\) gives the summand
above by the geometric sum identity. This also covers
even exponents, which contribute zero.

Suppose \(n=-1\bmod2^{t+1}\) and there is no nontrivial proper
divisor equal to \(\pm1\bmod2^t\). In the composite case the
prime-factor classes with multiplicity sum to zero in additive
coordinates modulo \(M\), with no proper nonempty zero subsum.
Their sum of reciprocal orders is at most one. Indeed, a list of
length at least two has an even number of elements of maximal
order, by reducing the sum in their subgroup modulo twice that
subgroup. Merge two of them. Their sum has at most half that
order, so this operation preserves or increases the weight and
preserves minimality. The final singleton zero has weight one.
Consequently
\[
             J\le\sum_{q^e\parallel n}e\,2^{u_q-2}\le M .
\]
At equality the overlay can lose a composite. One more bit doubles
the available degree while leaving \(J\) fixed, so the overlay at
\(t+1\) vanishes exactly at primes under these hypotheses.

The replay checked the predicted transition with direct residue
toggles for all 14,683 composites. At step 10,239,
\(335511551=8191\cdot40961\) has \(J=4096\). Modulo \(2^{14}\)
the two proper divisors coincide after folding, even though neither
is \(\pm1\) there. Modulo \(2^{15}\) they separate. Keeping the
signed divisor XOR uses only nine bits on the same data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_fold.py
~~~
