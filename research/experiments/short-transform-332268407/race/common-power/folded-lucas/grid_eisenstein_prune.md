# Shortening the common exponent on the fixed grid

The [75-million grid](grid_eisenstein_wheel.md) allows a shared
**332,192,840-bit exponent** followed by a short calculation for each
different numerator a. This removes **378,182 bits (0.1137%)** from
the full exponent. The actual time also depends on distributing the
shared residue and processing each group. The calculation still
requires a power almost as long as a candidate.

The [replay](grid_eisenstein_prune.py) verified all 12,288 reduced
subsets, counted eligible positions after [screening through 150
million](grid_eisenstein_150m.md), and bounded the effect of changing
numerator support. The prize-size checks cover parameters and
candidate membership. Full-size primality remains unresolved.

## One shorter power for any batch

Keep \(A,F,U,K,Z\) fixed and set \(T=Z(Z+1)\). A candidate is
\(N=1+Ta^2/d\), where a and d are coprime to 6, \(d=rs\) is a
product of distinct primes congruent to 1 modulo 3, and \(a^2/d<4\).
For any batch product L compute
\[
 x=2^{T/6}\bmod L,\qquad R_a=(x\bmod L_a)^{a^2}\bmod L_a ,
\]
where \(L_a\) is the product of labels with numerator a. Within that
group let \(L_{a,+}\) contain labels congruent to 1 or 7 modulo 8,
and \(L_{a,-}\) those congruent to 3 or 5. The exact prime product is
\[
 G=\prod_{a,\sigma=\pm1}\gcd(L_{a,\sigma},R_a^2+\sigma R_a+1).
\]

Indeed for a prime label the [cubic reciprocity argument](grid_eisenstein_monomial.md#why-one-power-works)
gives \(R_a^2=2^{d(N-1)/3}\) of order 3, since \(d\equiv1\bmod3\).
Euler's criterion gives \(R_a^3=(2/N)^d=\sigma\). Thus
\(\sigma R_a\) is a nontrivial cube root of unity and the indicated
quadratic vanishes. For a prime divisor q of a composite label,
a vanishing quadratic would make \(R_a^2\) have order 3 modulo q.
The exponent \(Ta^2/3\) has 3-adic valuation \(m-1\), forcing
\(q\equiv1\bmod U\). The [discriminant argument](grid_eisenstein_wheel.md#construction-and-proof)
excludes such a proper divisor. Distinct prime labels do not divide
each other or any other label.

Alternatively use \(y=2^{T/3}\bmod L\) and \(S_a=y^{a^2}\bmod L_a\).
Then \(G=\prod_a\gcd(L_a,S_a^2+S_a+1)\), one bit longer with no
sign split. Either version can reuse the group residues for the
[second adaptive gcd](grid_eisenstein_address.md#why-two-readings-suffice)
by restricting each product to the requested subbatch.

For \(a<2^{17}\), the additional exponent \(a^2\) has at most 34
bits. A width-three sliding window needs at most four initial products
to prepare powers 2, 3, 5 and 7, then at most 33 squarings and eleven
additional products after the first window. This bound of 48 applies
per group before the final quadratic. Forming the group products,
reducing x to each group, and taking the gcds have additional costs.
The direct dense method still has the [shared-modulus traffic cost](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain).

## Keeping a single gcd

For a positive V coprime to 6 keep positions with \(a\mid V\). The
existing wheel needs no rebuilding. The exponent
\[
 E_V=V^2 T/3,\quad X=2^{E_V}\bmod L,\qquad
 G=\gcd(L,X^2+X+1)
\]
has multiplier \(d(V/a)^2\equiv1\bmod3\) relative to \((N-1)/3\).
This proves the prime direction. Its 3-adic valuation is still
\(m-1\), so the same argument excludes composites.

Write \(V_y=\operatorname{lcm}\{j\le y:\gcd(j,6)=1\}\). For a given
a, the smallest eligible y is the largest prime power dividing a,
with 1 assigned to \(a=1\). The two tagged populations use the
[45-bit decoder](grid_eisenstein_address.md) and both reserved tags.
The fixed table uses the original largest packed coordinate per tag.
The alternative table minimizes the required y first, then the packed
coordinate, among all surviving positions of each tag.

| Population | Target size | First y | Through y−1 | Through y | Bits of \(V_y\) | Bits of \(E_{V_y}\) |
|---|---:|---:|---:|---:|---:|---:|
| All survivors | 4,760,157 | 257 | 4,705,227 | 4,777,349 | 355 | 332,193,550 |
| Fixed table | 5,421,779 | 11,093 | 5,421,589 | 5,422,269 | 15,985 | 332,224,809 |
| Alternative table | 5,421,779 | 757 | 5,413,865 | 5,423,775 | 1,078 | 332,194,995 |

The sizes are those of the earlier illustrative probability models.
Selection by a can change the prime rate, which is unknown at this
scale. The alternative table has the same 7,703,481 occupied slots
as the fixed table. Its little-endian 32-bit SHA-256 is
`c6ae531a449777c23c6d7fc62b05601153ae192b50f0bbbe3df3b9b78a2857f0`.

### Choosing individual prime powers

For each population assign a weight \(w_q\) equal to the number of
positions with largest required prime power \(q=p^j\). A number V
can admit at most \(w_1+\sum_{q\mid V} w_q\) positions. Each such
prime power incurs a separate charge \(\log_2 p\) in \(\log_2 V\).
Requiring only the largest prime power per position and allowing
fractional choices relaxes the constraints. The replay rounds each
cost down to \(\lfloor\log_2(p^{256})\rfloor/256\) by integer bit
length, sorts by increasing cost per position, and fills to the
target including a fraction of the last bucket. Rounding the final
cost down again gives the lower bound.

For the constructive choice take the entire final bucket and form
the lcm of every a in these buckets, restoring all other required
prime powers. Recount all eligible positions. Keep the smaller of
this V and \(V_y\) above. The lower bounds apply to the corresponding
fixed population in each row. They do not optimize arbitrary changes
of tag representatives.

| Population | Lower bound on \(\log_2 V\) | Achieved \(\log_2 V\) rounded up | Eligible | Exponent bits |
|---|---:|---:|---:|---:|
| All survivors | 332.3359375 | 354.909 | 4,777,349 | 332,193,550 |
| Fixed table | 15,923.32421875 | 15,927.659 | 5,421,863 | 332,224,696 |
| Alternative table | 1,068.6796875 | 1,071.300 | 5,423,036 | 332,194,983 |

## Limits of character-based shortening

For any nonempty set let \(V=\operatorname{lcm}_i a_i\) and
\(g=\gcd_i d_i\). Then
\[
 \operatorname{lcm}_i ((N_i-1)/6)=T V^2/(6g).
\]
At a prime dividing some numerator a, the maximum numerator valuation
is attained with zero denominator valuation. At any other prime take
the minimum denominator valuation. This proves the identity.
A common factor in all d would leave at most \(4(3259-1)=13032\)
positions. Thus \(g=1\) on any batch above that size.

For a prime label p, put \(h=(p-1)/6\). Consider the restricted method
whose correctness at p uses only the known square sign and oriented
cubic character of the base. Allow every base b in the nonzero residue
field with the same two character values as 2. These bases form a
coset of size h. A test forcing \(b^e\) to have one fixed value on
the coset requires \(h\mid e\). The exponent \((p-1)/6\) achieves
this. More generally the image under raising to e has exactly
\(h/\gcd(h,e)\) elements. For a nonzero univariate polynomial P to
vanish on all these images,
\[
 e\deg P\ \ge\ e\, h/\gcd(h,e)\ \ge\ h\qquad(e>0).
\]
A division-free arithmetic circuit starting with b and constants can
at most double the polynomial degree with each product. Computing
such a nonzero polynomial test therefore requires at least
\(\lceil\log_2 h\rceil\ge332192807\) products at prize size. This
bound depends on correctness across the entire character coset.
Additional identities of the specific base 2, branching, or methods
using a different observable can escape this model.

## Verification

### Arithmetic timings

The [benchmark](grid_eisenstein_benchmark.py) used one CPU thread and
the same candidates for all three methods. Each set contained one
prime verified independently using Pocklington's theorem. Every other
candidate failed the base-two Fermat test. The timings include forming
products, powering, final corrections and collecting the prime product.
They exclude generating the candidates and validating the reference
answers. Each entry is the median of 6 to 45 interleaved runs in ms.

| Candidates | Groups | m | Largest size in bits | Original shared | Grouped | Individual |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 80 | 366 | 0.122 | 0.110 | 0.057 |
| 4 | 4 | 223 | 819 | 1.249 | 1.176 | 0.390 |
| 4 | 4 | 739 | 2,455 | 20.066 | 19.580 | 7.983 |
| 12 | 10 | 112 | 527 | 2.383 | 2.069 | 0.424 |
| 12 | 10 | 357 | 1,304 | 23.873 | 22.432 | 3.993 |
| 24 | 14 | 203 | 963 | 34.664 | 29.745 | 3.549 |
| 40 | 20 | 251 | 1,188 | 111.2715 | 96.076 | 10.0985 |

The grouped method lost to individual tests in all seven comparisons.
On 40 candidates it took 9.51 times as long. A repeat gave 94.2815 ms
versus 9.946 ms, a factor of 9.48. The extra exponent bits make up a
larger fraction on these small examples than at full size. The 0.1137%
figure measures exponent length only. The [unit-numerator experiment](grid_eisenstein_unit.md)
also times a construction that removes all group corrections.

### Correctness

For the first three split primes \(7,13,19\), use all twelve
coordinates, \(A=6183948445675\), \(m=144\) and
\(K=A^2 f\) for \(f\in\{1,19,311\}\). Each of the 4,096 subsets
per grid was classified independently with FLINT. The original
selector, the smaller-V selector, and both grouped variants returned
the correct prime product in all 7,168 empty, 4,096 one-prime and
1,024 two-prime batches. The replay also verified the exact lcm
identity on every nonempty subset. Full-grid lengths used directed
interval arithmetic. The entire replay took 3.84 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_prune.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_benchmark.py
~~~
