# How far can archived Mersenne residues extend an exact power?

Direct Chinese remainder reconstruction would extend the initial base-3
power by **12 squarings** for \(N=2^{332268407}-1\), even granting full
simultaneous residues for all 3,535 archived exponents. This is a bound on
the initial calculation before modular reduction. The [PrimeNet
snapshot](../../cofactor/reuse/refresh-20261218/proof.md) supplies short
result words and certification data. The bound grants every intermediate
base-3 state, even for Lucas–Lehmer and cofactor records, and ignores all
assembly costs. It yields no measured speedup.

## Exact prefix

Write \(X_t=3^{2^t}\), with \(X_0=3\). For a set of distinct prime
exponents let \(P=\prod_p(2^p-1)\), \(S=\sum_p p\), and let \(h\) be
the number of exponents. The identity
\(\gcd(2^a-1,2^b-1)=2^{\gcd(a,b)}-1\) gives pairwise coprimality.
Neither archive set contains the target exponent, so \(\gcd(P,N)=1\).

The [offline replay](principal_archive_crt.py) checks the report hashes,
merges the three test categories by exponent, and verifies primality of
the exponents. The smaller set requires a verified base-3 word of type
1 or 4 and no listed factor. Each row gives the last \(t\) for which
the least nonnegative CRT representative equals \(X_t\).

| Moduli | Count | Sum of exponents | Last \(t\) | Extra squarings |
| --- | ---: | ---: | ---: | ---: |
| Target by itself | 1 | 332,268,407 | 27 | 0 |
| Verified subset | 2,093 | 785,054,408,543 | 38 | 11 |
| All parents | 3,535 | 1,268,824,001,095 | 39 | 12 |

Indeed \(S-h<\log_2 P<S\) and \(3/2<\log_2 3<8/5\) by comparing
\(3^2\) with \(2^3\) and \(3^5\) with \(2^8\). Each row satisfies
\((8/5)2^t\le S-h\) and \(3\cdot2^t\ge S\), proving
\(X_t<P<X_{t+1}\) with integer comparisons.

## What the first reduction loses

At step \(t+1\) put \(L=3\cdot2^t\). The bit length of \(X_{t+1}\)
exceeds \(L\). Fix that length, the leading \(L-S-332268407-64\)
bits, the trailing 64 bits and all archive residues. This even grants
**380,111,172,098 leading bits** in the all-parent case.
The length and prefix specify a consecutive interval longer than
\(2^{64}PN\). For every residue modulo \(N\), CRT therefore supplies
an integer in that interval with that target residue and all the
specified source and low bits. These integers demonstrate ambiguity
under the stated observations. Exploiting the exact power structure
is a separate question.

For an explicit correction let \(x_t=X_t\bmod P\),
\(c_t=\lfloor x_t^2/P\rfloor\) and
\(u_t=(X_t-x_t)/P\bmod N\). Expanding the square gives
\[
u_{t+1}=P u_t^2+2x_t u_t+c_t \pmod N.
\]
Even granting \(x_t,c_t\) for free, the invertible change of coordinates
\(y_t=x_t+Pu_t\bmod N\) gives \(y_{t+1}=y_t^2\bmod N\).
The quadratic update has second difference \(2P\ne0\bmod N\), so a
single affine rule cannot implement it for every \(u_t\). The calculation
leaves open shortcuts specific to one trajectory or a different proof.

## Replay

The checks cover 31 nonempty subsets of five small Mersenne sources
and eleven target moduli. They compare CRT and quotient updates with
independent modular powers at 15,345 steps, including 13,167 nonzero
carries and 3,751 exact integer quotient checks. At step 7 they
construct three prescribed target residues with the same prefix, low
64 bits and source residues for every source set and target. The
low-priority run took 0.34 seconds elapsed with 45,465,600 bytes peak
resident memory. Run from this directory with the cached dependencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_archive_crt.py
~~~
