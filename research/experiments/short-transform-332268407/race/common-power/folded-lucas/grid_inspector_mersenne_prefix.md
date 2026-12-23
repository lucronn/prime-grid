# One coefficient for the entire reflected parity

Let \(p\ge3\) be odd, \(M=2^p-1\), \(N=2^{p-3}\), and work over
\(\mathbf F_2\). With the [inverse series](grid_inspector_mersenne_bins.md#sharing-one-inverse-across-all-exponents-and-levels)
\(Q=XB^8\) of \(\Delta(q)=qE(q)^{24}\), set
\[
 E(q)=\prod_{i\ge1}(1+q^i),\qquad D(X)=1/E(Q(X)),\qquad U=1+XU^4.
\]
The unit \(D\) is the unique cube root of \(B\). The complete parity is
\[
 \boxed{\displaystyle
 \frac{\tau(M)}2\bmod2
   =[X^{5N-2}]B^5U
   =[X^{(N-1)/3}]D .}
\]
For \(p\ge5\), put \(m=(2^{p-5}-1)/3\) and write
\(H_s(q)=\sum_{a\in\mathbf Z} q^{8a^2+sa}\) for \(s=1,3\). Then
\[
 \boxed{\displaystyle
 \frac{\tau(M)}2\bmod2
    =[X^m]D^7H_3(Q)=[q^m]E(q)H_3(q).}
\]

At the first eligible prime exponent this replaces
[83,048,206 entries](grid_inspector_mersenne_fixed.md) by one.
The smallest dense table above has \((2^{332192826}+2)/3\) entries.
The direct square test still visits more than \(2^{166096411}\)
positions. These identities reduce the number of requested entries.
The prize search needs a way to extract the remaining one cheaply.
[Replay](grid_inspector_mersenne_prefix.py)

## Changing the sign of the second coordinate

The [reflection](grid_inspector_mersenne_fixed.md#an-involution-across-the-list)
gives positive pairs with \(t^2+6v^2=M\). Both coordinates are odd.
Sign t to be one modulo three. Of the two signs for v, exactly one gives
\(z=t-3v=0\bmod4\), and the other gives \(z=2\bmod4\).
With \(u=t+2v\), both choices give \(3u^2+2z^2=5M\).

Each branch separately gives a bijection on taking absolute values.
For the inverse, sign z to be one modulo three, then sign u to be z
modulo five. The norm guarantees a nonzero z modulo three and
\(u^2=z^2\bmod5\). The latter residues are nonzero since otherwise
\(5\mid M\), impossible at odd p. Now
\(t=(3u+2z)/5,\ v=(u-z)/5\) have the required norm and signs.
The norm and parity conditions exclude zero coordinates.

The second sign thus gives the whole count with \(z=2w\), w odd.
Its parity is \([q^{5M}]\Delta(q^3)\Delta(q)^8\). Use
\(\Delta(q^3)=X^3U(X)^8\) at \(X=\Delta(q)\). After multiplication
by \(q^5\) the series becomes \((X^2B^5U)^8\).
Extraction at \(5\cdot2^p\) removes the eighth power and then uses
\(p-3\) even sections. These commute with substitution of \(\Delta\)
by parity and Frobenius. The final coefficient at five is preserved
since \(\Delta(q)=q+O(q^9)\). This proves the first lookup for every
odd exponent, including those outside the range of the high-level sieve.

## Reducing the index by a factor approaching sixty

Since \(Q=XD^{24}=XB^8\), Frobenius gives \(D^3=B\).
The change of variable \(X=qE(q)^{24}\) preserves the logarithmic
differential \(dX/X=dq/q\) in characteristic two. In particular
\[
 [X^a]D^b V(Q)=[q^a]E(q)^{-24a-b}V(q)
 \qquad(a\ge0).
\]
One can also verify the change of variable by taking constant terms
of Laurent monomials in \(X(q)\). For a negative exponent \(h\),
remove its power of two by Frobenius. The remaining odd power of
\(qE^{24}\) has no constant term.

At \(a=(N-1)/3,\ b=1,\ V=1\) the exponent of E is \(7-2^p\).
The factor \(E^{-2^p}\) is one through the requested degree.
The [seventh-power identity](grid_inspector_mersenne_cubic.md#from-the-merged-product-to-level-three)
gives the second lookup.

Write \(S_{d,c}f=\sum_{n\ge0} f_{dn+c}X^n\). For all indices,
\[
 S_{4,0}D=D H_1(Q),\qquad S_{4,1}D=D^7 H_3(Q).
\]
Indeed
\[
 [X^{4n+c}]D=[q^{4n+c}]E(q)^3 E(q^4)^{-24n-6c-1}.
\]
Jacobi's formula gives \(E^3=\sum_{i\ge0}q^{i(i+1)/2}\).
Using the symmetry \(i\mapsto-1-i\), the terms in classes zero and
one modulo four have unique signed representatives \(i=8a\) and
\(i=8a+1\), respectively. Their exponents are
\(4(8a^2+a)\) and \(4(8a^2+3a)+1\). Apply the change of variable
again after taking the section. At \(n=m,\ c=1\) we have
\(-24m-7=1-2^{p-2}\), proving the direct formula.

## Linking the two sections with a sparse multiplier

There is also an exact relation between the two sections, valid
away from the special indices. Put
\[
 J=\sum_{i\ge0}X^{2^i},\qquad
 K=\sum_{0\le i<j}X^{2^i+2^j},\qquad
 F=S_{2,0}D,\qquad G=S_{4,0}D.
\]
Then
\[
 \frac{XD'}D=J,\qquad \frac{XF'}F=K,\qquad
 S_{4,1}D=G(1+K/X).
\]
For the first identity the logarithmic derivative of E counts odd
divisors modulo two. Its support consists of the integers with square
odd part, giving \(J(\Delta(q))\). For the second, the even section
commutes with substitution of Q and
\(S_{2,0}(1/E)=(S_{2,0}E)/E\).
Euler's pentagonal series and the quintuple product at base \(q^8\)
and argument q give
\[
 \begin{aligned}
 S_{2,0}E
 &=\sum_{a\in\mathbf Z}(q^{12a^2-a}+q^{12a^2+7a+1})\\
 &=\prod_{j\ge1}
 (1+q^{8j})(1+q^{8j-1})(1+q^{8j-7})
 (1+q^{16j-6})(1+q^{16j-10}).
 \end{aligned}
\]
Thus \((XF'/F)(\Delta(q))\) counts divisors \(d=\pm3\bmod8\)
modulo two. Denote this series by W. Its odd part is \(W+W^2\).
We claim that
\[
 W+W^2=\Delta(q)J(\Delta(q))^2.
\]

For odd n the right side counts positive representations by
\(x^2+y^2=n\) with x odd and y even, together with
\(x^2+2y^2=n\). In both cases the count is
\((I(n)-\mathbf1_{n=\square})/2\), where I is the number of ideals
of norm n in the corresponding norm-Euclidean ring. In the Gaussian
case choose the two associates with odd real part. In the other ring
the units are just the two signs. An ideal count vanishes for an inert
prime to an odd valuation and otherwise equals the product of
\(1+\nu_\ell(n)\) over split primes.

For nonsquare n, each ring gives parity \(\tau(n)/2\) when its
quadratic character at n is positive, and zero otherwise. Indeed
in the positive case any odd inert valuations occur at two or more
primes and force \(4\mid\tau(n)\). The two characters differ
exactly for \(n=\pm3\bmod8\). Those are precisely the classes where
one divisor per complementary pair contributes to W. For \(n=s^2\),
the representation parity in either ring is the sum of
\(\nu_\ell(s)\) over split primes. The combined parity is therefore
one exactly for \(s=\pm3\bmod8\), the condition for the sole
unpaired divisor to contribute. This proves the claim. Since
\(K+K^2=XJ^2\) and both series have zero constant term, it gives
\(W=K(\Delta(q))\).

Finally \(F^2=D(1+J)\), \(G^2=F(1+K)\), and \(J+J^2=X\).
The odd section of D is \(FJ/X\), hence
\[
 S_{4,1}D=G S_{2,0}\!\left(\frac{K(1+J)}{X^3}\right).
\]
The odd part of \(K(1+J)\) is \(X(J^2+J^4+K^2)=X(X^2+K^2)\).
This proves the multiplier formula.

At \(m=(2^{p-5}-1)/3,\ p\ge11\), this last formula requests
exactly \(\binom{p-6}{2}\) entries of G. Among \(0\le i<j\le p-7\)
only the largest pair exceeds the limit \(2^i+2^j-1\le m\),
and the constant term replaces it. No larger j fits.
At \(p=332192831\) this is 55,176,036,324,643,900 entries.
The direct section \(D^7H_3(Q)\) avoids listing these offsets.

## Cost of separating more low digits

Let \(P(i)=i(3i-1)/2,\ h(j)=8j^2+3j\).
The direct formula tests \(24(m-h(j))+1\) for squareness.
A square here has a unique signed root of the form \(6i-1\).
Completing the square in h gives the exact number of tests
\[
 s=\lfloor\sqrt{32m+9}\rfloor,\qquad
 1+\left\lfloor\frac{s+3}{16}\right\rfloor+
   \left\lfloor\frac{s-3}{16}\right\rfloor
 =\frac{2^{(p-5)/2}}{\sqrt6}+O(1).
\]

For a power of two d consider the mask
\(\mathbf1_{P(i)+h(j)=m\bmod d}\). It has **rank d** over the
binary field on \(0\le i<2d,\ 0\le j<d\).
The difference \(h(j)-h(k)=(j-k)(8(j+k)+3)\) proves that h
permutes the residues. Each residue of P has two preimages modulo
\(2d\), by induction from \(d=1\). The two lifts \(i,i+2d\)
have P values differing by d modulo \(2d\).
The matrix thus has two copies of each coordinate row.
All these index pairs lie inside the size cutoff when \(17d^2\le m\).

Consequently a sum of separated masks \(f(i)g(j)\) implementing
this congruence needs at least d products. Grouping by j modulo d
attains d, with the two corresponding i classes combined. The
remaining index in each product shrinks by a factor d. Across the
products each signed j in the original interval is still visited
exactly once by a direct loop. The bound concerns the residue mask
itself. It allows algorithms exploiting the exact equality or
computing a particular coefficient without constructing that mask.

## Verification

The replay enumerated 37 positive pairs in each sign branch over
20 odd exponents from 3 through 41. Both branches matched the
original binary pairs one for one and seven exponents had odd
parity. The direct loop used 214,040 positions across exponents
5 through 41. The old list and both single entries agreed with
direct divisor counts through 21. Both fourth sections and the sparse
multiplier agreed through index 21,845. The logarithmic derivative
of F agreed through index 43,690.

One low-priority, single-thread M4 replay built the following
tables for the last exponent 21. The timings include construction
of the inner series.

| Table | Entries | CPU ms |
|---|---:|---:|
| \(B^5U\) | 1,310,719 | 962.277 |
| \(D\) | 87,382 | 19.884 |
| \(D^7H_3(Q)\) | 21,846 | 7.111 |

| Direct exponent | Square tests | Exact hits | CPU ms |
|---:|---:|---:|---:|
| 21 | 105 | 6 | 0.016 |
| 31 | 3,344 | 1 | 0.337 |
| 41 | 107,020 | 0 | 17.047 |

At exponent 31 the six dissection widths \(d=1,4,\ldots,1024\)
all used 3,344 positions and found one hit.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_prefix.py
~~~
