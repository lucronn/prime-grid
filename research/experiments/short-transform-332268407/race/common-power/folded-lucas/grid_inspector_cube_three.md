# Recovering every power count from one pass over pairs

For both norm forms in the [four-count test](grid_inspector_cube_four.md),
one pass over unordered pairs of norm-N representatives suffices.
Only products of norm \(N^2\) are needed. The histogram of their
ordered multiplicities determines every \(T(k)=\tau(N^k)\).
The smaller examples ran **74.5× to 101.4× faster** than constructing
the sets through the fourth power. Directly counting just the base
points was faster still. The histogram method needs those points and
does not furnish a fast scalar calculation at prize size.

[Replay](grid_inspector_cube_three.py) · [Full product replay](grid_inspector_cube_four.py)

## The histogram

Use the same split-prime hypotheses and unit representatives as the
four-count test. For proof only, write \(e_i\) for the prime exponents
of N. A norm-N ideal chooses how much of each exponent goes to one
of the two conjugate prime ideals, so the points form a box
\(B=\prod_i[0,e_i]\) in integer coordinates. Product is addition and
conjugation sends \(a_i\) to \(e_i-a_i\).

For each product z let \(r(z)\) count its ordered decompositions as
a pair from B. Process the diagonal once and all other unordered
pairs with weight two. In one coordinate of length \(m=e_i+1\)
the multiplicity list is
\[
                1,2,\ldots,m-1,m,m-1,\ldots,2,1 .
\]
The full multiplicity is the product of the local ones. Thus
\(H(t)=\#\{z:r(z)=t\}\) is the multiplicative convolution of the
local histograms, each having value two at \(1,\ldots,m-1\) and
one at m.

The largest occupied t is \(D=\prod_i(e_i+1)\). If \(m\) is the
longest side, the second largest is \(d=D(1-1/m)\). Decreasing one
maximal coordinate multiplicity by one makes the smallest possible
relative decrease. Therefore \(m=D/(D-d)\).

Remove this side by iterating \(q=D/m,D/m-1,\ldots,1\).
The remaining count at qm is exactly the new histogram at q.
Every contribution with a local multiplicity below m came from a
larger index and has already been removed. Subtract this count once
at qm and twice at \(q,2q,\ldots,(m-1)q\). Repeat on the new
histogram until only one unit entry remains. Each side contributes
a factor \(1+k(m-1)\) to every requested power count. The entire
procedure uses only point products and integer counts.

The first pass visits \(D(D+1)/2\) unordered pairs and stores
\(T(2)\) distinct products. After forming H the product keys can be
discarded. Each removal uses at most D subtractions and the successive
values of D at least halve. In comparison the full product calculation
uses \(D(D+T(2)+T(3))\) ordered products and reaches \(T(4)\) points.

## Independent midpoint formula

A second implementation uses the product table twice. For a
decomposition \(a+b=z\), inspect the multiplicity of the product
of a with the conjugate of b. In box coordinates this score is
\[
              \prod_i(e_i+1-|a_i-b_i|).
\]
For fixed z every coordinate is maximized by splitting \(z_i\)
as evenly as possible. Exactly \(2^{h(z)}\) ordered decompositions
attain the maximum, where \(h(z)\) counts the odd coordinates.
These maxima and tie counts are available from point operations
without the coordinates. Hence
\[
 \sum_z(k-1)^{h(z)}
    =\prod_i\big((e_i+1)+(k-1)e_i\big)=T(k).
\]
Here \(0^0=1\). This uses only the first and second norm levels even
for large k.

A possible one-bit test is the parity of \(H(2)\). Conjugation pairs
all z except the center, whose multiplicity is D. Hence this bit
merely checks \(D=2\), the initial primality criterion.

## Checks and cost

The histogram inversion and one-bit identity passed all 461 sorted
side lists of dimension 1 through 5 with lengths 2 through 7.
The two implementations recovered 12 generated profiles in the two
rings. Both agreed on the four residues with independent full norm
sets for 24 small quartics, 128 labels \(1+16t^2\) and 10 Mersennes.

Each timing below includes construction of the base set. The inputs
are products of six distinct split primes, so all four counts are
64, 729, 4,096 and 15,625 respectively. The table gives median
single-thread CPU milliseconds over three runs.

| N | Norm | Base alone | Histogram | Midpoints | Through fourth power |
|---:|---|---:|---:|---:|---:|
| 48,612,265 | \(x^2+y^2\) | 0.183 | 0.544 | 1.198 | 55.186 |
| 163,500,169 | \(x^2-2y^2\) | 0.493 | 1.083 | 2.287 | 80.712 |

These inputs exercise the product expansion. The timing ratio is
specific to that comparison and does not change the direct prime
search estimate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_three.py
~~~
