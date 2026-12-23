# A 64-byte shortlist for up to seven prime hits

Given the length and leading 480 bits of the prime product on **15,395,953
selected coordinates**, the decoder recovers the hit count and a list
of at most **364 coordinates** containing every hit when there are
at most seven. Across 128 planted seven-hit cases, the lists contained
7 to 20 coordinates, averaging 9.52. Two distinct two-hit sets gave
the same 64 bytes. Direct primality checks can resolve such ambiguity.

The full-size input remains unknown. The replay uses planted hits on
the large grid and measures the actual prime product on three small
grids. Its runtime measures those controls and the decoder.

[Replay](grid_eisenstein_head.py) · [Wheel construction and prime certificate](grid_eisenstein_wheel.md) · [Four coordinates per pair](grid_eisenstein_monomial.md#four-positions-per-split-prime-pair)

## Selecting the coordinates

Use the 75-million wheel with \(B=65536,\ T=Z(Z+1)\). Its labels are
\[
 N_i=1+Tu_i,\qquad u_i=a_i^2/d_i,\qquad
 a_i^2+3b_i^2=4d_i,\quad d_i=r_i s_i .
\]
Let S contain every prime congruent to 1 modulo 3 in \([1880,65536]\).
Keep \(r_i<s_i\) in S and require \(a_i\) to be coprime to every
member of S. The replay takes the four signed norm products for every
prime pair and looks up each a in a divisibility bitmap.

| Stage | Count |
|---|---:|
| Original wheel | 21,235,644 |
| Primes in S | 3,116 |
| Coordinates from pairs in S | 19,412,680 |
| After excluding multiples in a | 15,395,953 |

This count precedes the separate sieve through 76 million. Every
retained numerator is coprime to **every** retained denominator.
Consequently the leading coefficient of the product over k hits is
already reduced,
\[
 G=\prod_{i=1}^k(1+Tu_i),\qquad
 c_k=\prod_i u_i=\frac{P^2}{D},\quad P=\prod_i a_i,\quad D=\prod_i d_i .
\]
The required G is the gcd in the wheel certificate computed over the
selected labels. In particular, a prefix of the raw product of all
selected labels would encode different factors.

## Reading the prefix

The first four bytes store the unsigned bit length \(\ell\) of G.
The next 60 store \(H=\lfloor G\,2^{480-\ell}\rfloor\). Both fields
use big-endian order. Short values receive trailing zero bits, so the
empty product has \(\ell=1,\ H=2^{479}\). The length must fit the
field exactly. A producer must signal overflow for a longer length.

Write \(L=\operatorname{bitlength}(T)=332192842\). Since
\(2^{-32}<u_i<4\), each hit satisfies \(2^{L-33}<N_i<2^{L+3}\).
The seven ranges
\[
 k(L-33)<\ell\le k(L+3),\qquad 1\le k\le7
\]
are disjoint. The largest upper bound is 2,325,349,915. Every
product with eight or more hits has a length beyond those ranges.
These bounds also work on the reduced controls where \(T\ge2^{512}\).

Putting \(\widehat G=H\,2^{\ell-480}\), the truncation error obeys
\[
 0\le(G-\widehat G)/T^k<2^{-479}5^7<2^{-462}.
\]
A telescoping product gives
\[
 0<G/T^k-c_k\le k5^{k-1}/T<2^{-495}.
\]
The replay uses 832-bit Arb intervals. It rounds
\(2^{512}\widehat G/T^k\) to an integer by flooring the midpoint
and checks that the entire interval is within two units of the chosen
integer. Dividing by \(2^{512}\) adds less than \(2^{-511}\) error,
so the final approximation differs from \(c_k\) by less than
\(2^{-460}\). An unresolved interval boundary stops the calculation.

Every \(d_i<2^{32}\), hence \(D<2^{32k}\le2^{224}\). Two distinct
fractions with denominators below \(2^{224}\) differ by more than
\(2^{-448}\). The nearest fraction with denominator at most
\(2^{32k}-1\) thus recovers \(c_k\) uniquely. Its numerator gives P
by an exact integer square root. Dividing D by the primes of S yields
\(2k\) factors with multiplicity and at most \(2k\) distinct primes.

For every pair of distinct primes in that support, generate its four
coordinates and keep those with \(a\mid P\). Every true coordinate
passes, and every returned a meets the selection rule because P is
coprime to S. This gives at most \(4\binom{2k}{2}\le364\) entries.

## Measured controls

For the small grids use \(B=19,\ S=\{7,13,19\}\) and
\(A=\operatorname{lcm}\{j\le38:\gcd(j,6)=1\}=6183948445675\).
Ten coordinates pass the rule. For \(Z=3^{144}A^2W\) let M be the
product of their ten labels. The replay computes
\[
 X=2^{A^2T/3}\bmod M,\qquad G=\gcd(M,X^2+X+1)
\]
and checks G against the product of the primes independently proved
by FLINT. Each exact integer prefix agreed with the interval calculation.
All three decoded lists equaled the true sets.

| W | Bits of G | Prime coordinates \((a,b,d)\) |
|---:|---:|---|
| 1 | 1 | None |
| 19 | 637 | (17, 9, 133) |
| 311 | 1,290 | (25, 11, 247) and (31, 3, 247) |

## Planted controls on the full-size scale

Using random seed 30,030, each draw takes two distinct primes from S
and one of their four coordinates uniformly. Rejection removes excluded
a values and repeats within a trial. The replay computes the leading
window by multiplying Arb intervals for the planted factors. The
decoder receives only that window, T and S. It retained every planted
hit in 896 positive trials, returned an empty list for the empty
product and rejected an eight-hit length.

| Hits | Minimum list | Mean list | Maximum list | Exact lists out of 128 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1.000 | 1 | 128 |
| 2 | 2 | 2.000 | 2 | 128 |
| 3 | 3 | 3.133 | 5 | 112 |
| 4 | 4 | 4.359 | 8 | 93 |
| 5 | 5 | 5.461 | 8 | 83 |
| 6 | 6 | 7.258 | 12 | 45 |
| 7 | 7 | 9.516 | 20 | 20 |

One extra test switches the two a values between two denominators.
The products have the same leading coefficient but distinct linear
coefficients. At the actual T their lengths and leading 480 bits agree.
The decoder returns all four coordinates.

| Planted set | First \((a,b,d)\) | Second \((a,b,d)\) |
|---|---|---|
| A | (2411, 2279, 5348611) | (4049, 307, 4169287) |
| B | (4049, 1291, 5348611) | (2411, 1903, 4169287) |

## Model and replay

At the earlier per-label rate \(p=1.4026144023009192\cdot10^{-7}\),
independent equal-rate trials give
\(\sum_{j=1}^7\binom nj p^j(1-p)^{n-j}=0.88284756\)
at \(n=15395953\). The first n reaching one half is 4,941,833.
These figures assume the selection preserves the rate and ignore
dependence from the common Z. They describe the chance of one through
seven hits under that model. Actual discovery still requires obtaining
the leading window and proving a returned label prime.

Run the following command from this directory. To decode an externally
supplied window, call `decode(word, scale, split)` with the first two
outputs of `selected_grid()` inside `ctx.workprec(PRECISION)`.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_head.py
~~~
