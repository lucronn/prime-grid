# Individual Mersenne taps as divisor parities

Let \(p=2r+3\ge3,\ M=2^p-1,\ k_j=(4^j-1)/3,\ 0\le j\le r\).
For either \(e=1,2\), each tap in the [linear list](grid_inspector_mersenne_cubic.md)
satisfies
\[
 B_{4^r-1-e k_j}
 =
 \bigoplus_{\substack{z>0,\ (z,6)=1\\ H>0}}
   \left(\frac{\tau(H)}{2}\bmod 2\right),\qquad
 H=3M-8e\,4^j z^2 .
\]
Here \(\tau\) counts positive divisors. Every \(H\) is \(5\bmod 8\),
so the half count is integral. This formula allowed us to certify six
consecutive zeros at the high end of a list of over 166 million taps.
The total parity and primality of each candidate remain unresolved.

## From one inverse entry to ternary representations

Work over the binary field. Write \(E(q)=\prod_{n\ge1}(1+q^n)\),
\(\Delta(q)=qE(q)^{24}\) and \(Q(X)=XB(X)^8\) for the compositional
inverse of \(\Delta\). For \(a=7+8e k_j\), put \(D(X)=X^{(a+1)/8}\).
Then \(q\Delta^a=(B(\Delta)D(\Delta))^8\). Taking the coefficient
of \(q^{2^p}\) first removes this eighth power, then applies
\(p-3\) even sections followed by extraction of the linear term.
Even sections commute with substitution of \(\Delta\) since its powers
have support of the same parity as their exponents and its even powers
are squares. The linear coefficient is preserved by substitution.
This gives the [single-term lookup](grid_inspector_mersenne_bins.md#sharing-one-inverse-across-all-exponents-and-levels)
\[
 [q^M]\Delta^a=B_{4^r-(a+1)/8}=B_{4^r-1-e k_j}.
\]

Since \(3a=21-8e+8e4^j\), this is also
\[
 [q^{(M-a)/8}] E(q)^{21-8e} E(q^{8e4^j}).
\]
Euler's pentagonal theorem gives one term of \(E(q)\) for each
positive \(x\) coprime to six at exponent \((x^2-1)/24\).
Indeed the absolute values of \(6n-1\) for integral \(n\) enumerate
such \(x\) once each. Jacobi's identity gives one term of \(E(q)^3\)
for each positive odd \(y\) at exponent \((y^2-1)/8\).

Use \(E^{13}=E(q)E(q^4)^3\) for \(e=1\), or
\(E^5=E(q)E(q^4)\) for \(e=2\). Call the variable for the last Euler
factor \(z\). Multiplying the exponent equation by 24 and adding
\(3a\) gives the following counts of positive pairs for fixed \(z\).

| Scale | Equation | Residue of \(H\bmod24\) | Constraints |
|---|---|---:|---|
| 1 | \(x^2+12y^2=H\) | 13 | \((x,6)=1\), \(y\) odd |
| 2 | \(x^2+4y^2=H\) | 5 | \((x,6)=(y,6)=1\) |

In either case reduction modulo 8 forces both variables odd, and
reduction modulo 3 forces the listed coprimalities.

## From positive pairs to half the divisor count

Use the Eisenstein integers at scale 1 and the Gaussian integers at
scale 2. Both rings are norm Euclidean. Let \(I(H)\) count integral
ideals of norm \(H\). No ramified prime divides \(H\).

* In the Eisenstein ring every ideal of odd norm has six generators.
  Modulo 2 the ring is \(\mathbf F_4\), and the six units map onto
  its three nonzero elements with kernel \(\{1,-1\}\). Exactly two
  opposite generators reduce to 1, equivalently lie in
  \(\mathbf Z[\sqrt{-3}]\) since the norm is odd. In
  \(x^2+3v^2=H\), reduction modulo 4 forces \(x\) odd and \(v\)
  even. Thus \(v=2y\) gives exactly the required equation.
* In the Gaussian ring there are four generators. Since \(H\) is
  odd, exactly two opposite ones have odd real part and even
  imaginary part, giving \(x^2+(2y)^2=H\).

Thus there are \(2I(H)\) signed pairs in the required coordinates.
Neither axis contributes because \(H\) is odd and nonsquare.
Dividing by four sign choices gives \(I(H)/2\) positive pairs.

For each split prime of exponent \(b\), the conjugate prime ideals
give \(b+1\) choices. An inert prime of even exponent gives one
choice. If all inert exponents are even, \(\tau(H)\) is therefore
\(I(H)\) times an odd integer, proving the parity equality after
halving. If any inert exponent is odd, then \(I(H)=0\). There must
be an even number of such exponents since \(H\equiv1\bmod3\) in
the Eisenstein case and \(H\equiv1\bmod4\) in the Gaussian case.
Each contributes an even divisor count, so \(4\mid\tau(H)\). This
proves the stated identity in both cases.

## Certifying high indices without expanding M

At distance \(d=r-j\) from the highest tap,
\[
 H=(3\cdot4^d-ez^2)2^{p-2d}-3.
\]
Since \(p-2d\ge3\), the exact range is \(ez^2<3\cdot4^d\).
For each eligible \(z\), a prime \(q\) dividing \(H\) exactly once
gives \(\tau(H)/2=\tau(H/q)\). A nonsquare residue of \(H/q\)
modulo another odd prime \(t\) proves that this count is even. The
search uses the equivalent Euler-criterion test on \(qH\bmod t\).
The independent check evaluates the original expression for \(H\)
modulo \(q^2t\), checks exact divisibility and excludes \(H/q\bmod t\)
from an enumerated set of squares. No full-sized integer is needed.

The [replay](grid_inspector_mersenne_taps.py) tries primes
\(5\le q\le2000,\ 5\le t\le97\) and distances 0 through 8, stopping
at the first missing witness for each scale. A count of \(L\) certifies
\(j=r,r-1,\ldots,r-L+1\). The first unresolved tap may also be zero.
The first 1,600 rows in the December 20 refresh of `short.csv`
give the following exact counts. All runs stopped by distance 6.

| Certified length \(L\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(e=1\) | 594 | 184 | 326 | 365 | 104 | 24 | 3 |
| \(e=2\) | 376 | 283 | 185 | 420 | 282 | 51 | 3 |

The first four exponents below are in the sample. The last is a
separate check at the first eligible prime exponent.

| \(p\) | Scale 1 zeros | Witnesses | Scale 2 zeros | Witnesses |
|---:|---:|---:|---:|---:|
| 332,237,683 | 0 | 0 | 4 | 6 |
| 332,266,799 | 3 | 4 | 6 | 26 |
| 332,268,407 | 4 | 9 | 4 | 6 |
| 332,383,277 | 6 | 37 | 3 | 3 |
| 332,192,831 | 4 | 9 | 4 | 6 |

The number of eligible \(z\) at distance \(d\) is
\(2^d/\sqrt{3e}+O(1)\) by counting residues 1 and 5 modulo 6.
Explicitly visiting all terms thus grows exponentially in distance.
The two scales are alternative full lists, so their certified lengths
cannot simply be added to shorten one list.

## Replay

The script also compares ordered divisor pairs \(u<v,\ uv=H\)
against positive norm counts at all 131,072 relevant \(H\) through
\(3(2^{19}-1)\). It checks the resulting tap parities against the
independently composed inverse series at every odd \(3\le p\le19\).
All 90 lookups agree, including 30 ones.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_taps.py
```
