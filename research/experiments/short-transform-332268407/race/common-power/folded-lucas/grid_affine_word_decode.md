# Reading a prime product in 254 bits

Five residues of the product of all prime hits identify the winning
coordinates **uniquely whenever the grid contains one or two primes**.
For three or four hits the decoder returns every compatible set. It
recovered all 14 planted examples on the 8,924,558 screened locations.
The proof for pairs covers the larger set of **all 21,233,664 even
locations**, including entries removed by trial division.

The remaining computational problem is obtaining those five residues.
The full-size experiments supplied them from planted locations. Exact
gcd quotients were evaluated on reduced grids only. Each decoded
candidate can be verified by its individual base-three Proth test.

[Decoder and checks](grid_affine_word_decode.py) · [Shift grid and sieve](grid_affine_word_shifts.md)

## What the five words represent

Use the original even column \(k=2j\), with \(1\le j\le262144\).
Write \(D=2^{24}\), \(b=2^h u\) and
\[
 n_{b,k}=1+b^D2^{32j}=1+u^D2^K,\qquad K=hD+32j .
\]
Let \(L\) be the lcm of survivors, \(U\) the lcm of the odd row
parts, \(K_0=10D+32\), \(K_{\max}=17D+D/2\), and
\[
 G(e)=\gcd(L,3^{U^D 2^e}-1),\qquad
 P=G(K_{\max})/G(K_0-1).
\]
Here \(P\) is exactly the product of the prime hits, counting each once.
For \(Q=2^{K_0}\), a divisor \(1+Qx>1\) of a composite label would
give a complementary divisor \(1+Qy>1\). With \(c=2^{K-K_0}\),
\[
 x+y+Qxy=c u^D .
\]
Since \(K\le2K_0\), \(c\mid Q\) and \(c\mid x+y\). But
\(u^D<Q/2\) gives \(xy<c/2\). This excludes \(c=1\), and for
\(c\ge2\) gives \(x+y\le xy+1<c\).

For any odd prime power \(p^a\mid L\), if it divides the higher
power difference and misses the lower one, the order of three
modulo \(p^a\) must contain \(Q\). Thus \(Q\mid p-1\), since
\(p^{a-1}\) is odd. Such p can occur only as a whole prime label,
and then only to exponent one in L. Each prime label is five modulo
twelve, so its base-three order has two-part \(2^K\) and odd part
dividing \(U^D\). It occurs in the numerator alone.

Take \(P\bmod m\) in the following order.

| m | Bits | Information |
|---|---:|---|
| \(97\cdot673(2^{48}+1)\) | 64 | Rows, \(j\bmod3\) and hit count modulo 32 |
| \(2^{37}-1\) | 37 | \(j\bmod37\) |
| \(2^{47}-1\) | 47 | \(j\bmod47\) |
| \(2^{53}-1\) | 53 | \(j\bmod53\) |
| \(2212009(2^{31}-1)\) | 53 | Distinguishes column assignments |

All these moduli are coprime to L. The replay checks every projected
row and position for the first four. Both prime factors of the last
modulus lie outside the required divisor class \(1\bmod64\).
Hence the two actual gcd residues can be divided modulo each m.
Computing gcds *after* reducing the inputs modulo m loses information.
In particular, every factor of L is a unit modulo m. The 254-bit
output still requires a method for evaluating the gcds or their
residues. The dense common-power calculation has a lower bound of
4.51 TB per residue under the grid's lcm estimate.

## How to recover the hits

The first modulus contains 65,537. Every row has \(b^D=1\) and
\(2^{32}=1\) modulo this prime. Thus \(P=2^r\bmod65537\) for
r hits, and two has order 32. The decoder assumes \(0\le r\le4\).
Larger counts can alias after 32. The individual Proth verification
also protects against this case.

For \(T=2^{32}\), each of the first four moduli gives \(T^w=1\)
for its period \(w=3,37,47,53\). The first table contains 243 distinct
values for the 81 rows and three classes. All **29,646** unordered
products of two entries, allowing repetitions, are distinct. To find
three hits, divide by each singleton and look up the other pair. For
four, do the same with each pair. Retain every sorted solution.

For each row list, the next three windows use products of two halves
of that list. For four hits this takes at most \(2w^2\) partial
products per window, plus matching outputs. Retain every compatible
assignment to the ordered rows. Chinese remaindering recovers each
column modulo
\[
 M=3\cdot37\cdot47\cdot53=276501>262144.
\]
Discard out-of-range columns and repeated cells, apply the fifth
check, then return the distinct surviving sets in \((b,k)\) coordinates.

### Why two hits always decode uniquely

Write \(v_{b,j}=1+b^D T^j\bmod m\). In each of the three later
windows the replay checks that the ordered quotients
\(v_{b,j}/v_{b,k}\) for \(j\ne k\bmod w\) are distinct over
all rows and never one. The exact counts are 107,892, 175,122 and
223,236. Thus a product equality for the same pair of rows forces
identical projected column assignments unless the rows coincide,
in which case it permits swapping. The first window already fixes
the unordered row and residue pairs.

For two hits in the same row these swaps preserve
\(s=j_1+j_2\bmod M\). Modulo the prime \(p=2212009\),
\(T\) has order M, verified by testing M and M divided by each
of its prime factors. Put \(A=b^D\bmod p\). Then
\[
 T^{j_1}T^{j_2}=T^s,\qquad
 T^{j_1}+T^{j_2}=(P-1-A^2T^s)/A\bmod p .
\]
The sum and product determine the unordered roots. The allowed
indices are shorter than one period, so this fixes both indices.
The additional \(2^{31}-1\) check helps filter larger sets.

## Independent checks

At reduced size \(D=16\) use \(b=256u\), \(1\le j\le6\),
\(K_0=160\), \(K_{\max}=320\) and 17 as the counter prime.
Five grids of 12, 18, 18, 24 and 30 labels contain zero through
four primes respectively. Direct gcd quotients matched products
from FLINT's independent primality decisions, including two hits in
the same row. Decoding the residues of the two gcds after modular
division recovered all five sets uniquely.

For the actual grid, independent GMP powers generated the five
residues from selected survivors. Two pairs in row 913408 illustrate
the need for the fifth word. Columns \(\{22,15042\}\) and
\(\{96,14968\}\) agree in all four windows. The last words are
4,010,864,425,087,829 and 765,988,783,911,791 respectively.
All 14 planted cases decoded uniquely. After table setup, one and
two hits took under 1 ms, three took 9.6–11.4 ms and four took
66–149 ms of CPU time in one run. These measurements exclude
generating the gcds and proving primality.

Under the shift grid's **independent** survivor model, the replay
evaluates the first five coefficients of
\(\prod_i(1-p_i+p_i z)\) via Newton sums.

| Hits | Probability |
|---:|---:|
| 0 | 33.9082% |
| 1 | 36.6722% |
| 2 | 19.8307% |
| 3 | 7.1491% |
| 4 | 1.9329% |
| 5 or more | 0.5069% |

The one-or-two case has modeled probability **56.5029%**. The
one-through-four range covers **65.5849%**, or **99.2330%** of
modeled nonempty grids. The probability of 32 or more is bounded
by \((\sum p_i)^{32}/32!<4.67\cdot10^{-35}\) under independence.
These describe the grid population. The cost of obtaining the five
words remains open.

Run the full replay or decode the first planted pair directly.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_decode.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_decode.py --decode 3150103446199514571 726176086 135961195572290 4488499787607063 4010864425087829
~~~
