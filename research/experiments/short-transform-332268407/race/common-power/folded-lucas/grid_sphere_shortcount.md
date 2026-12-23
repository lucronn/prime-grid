# A short power for locating primes in the grid

I matched a 100-million-digit family to the prime pixels in
\((110000000,218000000]\). Out of 36,000,000 positions, **5,715,127**
pass trial division through 110 million. The installed viewer and an
independent ascending sieve agreed at every position.

One point count, reduced to **135 bits**, would give the number of
prime candidates and both addresses for up to two hits. A random choice
of the grid parameters allows **128 squarings** in the equation in
place of 166,096,403, with probability of any false contribution below
\(2^{-72}\). This bound describes accuracy for a fresh draw. The odds
of finding a prime and the time required to obtain the count are
separate questions. The point count at prize size remains unevaluated.
[Replay](grid_sphere_shortcount.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

The [single-polynomial version](grid_sphere_shortlift.md) reduces
the readout to **80 bits** for the count and up to two locations.
The [two-level ratio](grid_sphere_shortratio.md) targets the count
alone on a separate affine family.

## Screening from the picture

Use the [base-three rotation](grid_sphere_bandrotate.md) with
\(r=166096403,\ b=2,\ j=-3\). For \(L=2^{r-11}\) and odd \(0<C<L\),
write
\[
 N(C)=23\cdot2^{2r}+6\cdot2^r+1+2^{r+10}C.
\]
All our choices give \(N=17\bmod24\). Each lies strictly between
\(2^{332192810}\) and \(2^{332192811}\) and has 100,000,001 digits.
The [proper-divisor proof](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact)
ensures that \(3^{(N-1)/2}=-1\bmod N\) is a deterministic final test.

Put \(Y=110000000,\ U=218000000,\ W=\prod_{5\le p\le Y}p\)
over primes. Take an affine coefficient \(C(a)=C_0+C_1a\), so
\(N_a=A+Da\), with \(A=0\bmod W\) and D a unit modulo W.
At each address \(Y<a\le U\) coprime to six,
\[
 \gcd(N_a,W)=\gcd(a,W).
\]
A composite address has a prime factor between five and \(\sqrt U<Y\).
A prime address exceeds Y. Thus the prime pixels give the exact
surviving positions.

| Address mod 6 | Positions | Survivors |
|---:|---:|---:|
| 1 | 18,000,000 | 2,857,579 |
| 5 | 18,000,000 | 2,857,548 |

This rejects 30,284,873 constructed candidates before testing. The
factor information matches the chosen construction by design. The
[rectangle experiment](grid_twin_rectangles.md#fourth-test-and-pooled-sanity-check)
measures how well prime pixels predict *other* primes.

## The point count

Let P be the product of the candidates at prime addresses, or any
subset of them. Put \(T=2^k\) and count pairs modulo P satisfying
\[
              z^{2T}=1,\qquad (1+z^T)(w^2-3z)=0.
\]
Call the count F. Suppose every prime divisor of every composite
candidate has \(v_2(p-1)\le k\). This is unconditional for \(k=r\).
For smaller k, the probability calculation below applies. Under
this condition
\[
 F=2^\lambda G,\qquad
 \lambda=\sum_{p\mid P}\min(k,v_2(p-1)),\qquad
 G=\prod_{\text{prime }N_a\text{ selected}}N_a .
\]

At a prime power \(p^e\) of a composite label, write \(v=v_2(p-1)\).
The first equation allows the subgroup of \(2^v\) roots. Each has
\(z^T=1\). Exactly half give \(3z\) square, each with two square
roots. These statements follow from cyclicity modulo odd prime powers
and \(p\nmid6\). The local count is \(2^v\) even if labels share factors.

At a prime label p, \(v=r+1\) and 3 is a nonsquare. The T choices
with \(z^T=1\) are squares and allow no w. The T choices with
\(z^T=-1\) allow every w, giving \(Tp\) pairs. Such a prime
occurs just once since all distinct labels lie in one binary interval.
Multiply the counts by the Chinese remainder theorem. If a prime
power in a composite label instead has \(v>k\), it contributes
\(T(p^e+2[3\text{ is square mod }p])\). This is the source of the
false hits in the smaller experiments.

## Choosing the coefficients

Write \(n=5715127,\ B=n(2r+5)=1898524103351997,\ M=3^{48}\).
Then \(0\le\lambda\le B\) by the bit bound for P. Draw a uniform
\(\beta\bmod M\) subject to
\[
      |2\beta d|_M>B,\qquad 1\le d\le n ,
\]
where \(|\cdot|_M\) is distance to the nearest multiple of M.
For each d the residue is uniform on multiples of \(\gcd(d,M)\).
The failure probability before conditioning is at most
\(n(2B+n)/M<0.273\) by a union bound. Two floor sums check all d.

Let \(K=2\cdot3^{49}W\). Take the unique \(0<c<K\) with c odd,
\(N(c)=0\bmod W\) and \(N(c)=-4^\beta\bmod3^{49}\). Draw v uniformly
among the units modulo W. Use its least positive representative,
adding W if divisible by three. Choose a uniform h with
\(0\le h<H=\lfloor L/K\rfloor-2U-1\), independently. Set
\[
 C_0=c+Kh,\qquad C_1=2\cdot3^{49}v,\qquad D=2^{r+10}C_1.
\]
These choices ensure \(0<C(a)<L\) and the required conditions
modulo 2, 3 and W. W has 158,689,623 bits. H has 7,406,691 bits.
The full-size replay uses a reproducible example with
\(\beta=9699690^3,\ v=1,\ h=0\). The spacing comes from the
[16-prime run](grid_straight_runs.md). Its first coefficient ends
in hexadecimal 0af65241ce50b193. The error bound is for uniform
sampling, leaving that particular example's count unknown.

## Why the short power works

For fixed a, \(C(a)\) determines all three draws. Its N value
modulo \(3^{49}\) determines \(\beta\) by the order of 4, its value
modulo W determines v since a is a unit, and the coefficient then
gives h. The sampled subset of \([0,L)\) therefore incurs a density
loss at most
\[
 \frac{L}{(1-0.273)3^{48}\varphi(W)H}
 \le\frac{12}{1-0.273}\frac{W}{\varphi(W)}<182.
\]
Here \(H\ge L/(2K)\) and \(W/\varphi(W)<11\) by the Mertens product
bound with factors two and three removed.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Set \(Q=2^{129}\). If a composite candidate has a prime factor
one modulo Q, its cofactor is also one modulo Q. The smaller of
the two is \(d=1+iQ\le 2^{r+3}\) for some \(i\ge1\). For each such
odd d, N is affine with invertible slope modulo d. Over all \(0\le C<L\)
the fraction divisible by d is at most \(1/d+1/L\). A harmonic
sum and the union bound over all n labels give
\[
  \Pr[\text{any false contribution}]
   \le 182n\frac{1+(r+3)\log 2+2^{14}}{2^{129}}
   < 2^{-72}.
\]
The bound holds simultaneously for all subsets. The replay uses
the unrounded constants and gives \(\log_2\) of the bound below
−72.27. Neither the candidates nor the trial-divisor events need
to be independent. The final base-three proof still applies at each
suggested address.

## Recovering the addresses

For m prime hits, \(F^2=4^{\lambda+2\beta m}\bmod3^{49}\).
The order of 4 here is \(3^{48}\), since \(v_3(4^{3^i}-1)=i+1\)
by the binomial expansion. Lifting one ternary digit at a time
gives \(\lambda+2\beta m\bmod M\). The spacing check makes the
intervals \(2\beta m+[0,B]\) disjoint. Two floor sums count
intersections of a prefix of those intervals with the observed
point. Binary search then recovers m and \(\lambda\).

Take \(J=47\#/6=102481630431415235>U^2\). Since \(J\mid W\),
\[
   F\,2^{-\lambda}D^{-m}\bmod J
       =\prod_{\text{hits}}a\bmod J.
\]
For at most two hits the right side is the actual product.
Its small prime divisors are precisely the grid addresses. One
residue modulo \(3^{49}J\) uses 135 bits. For more hits, a
78-bit count on subsets permits bisection in at most 23 additional
queries to find one. Alternatively use W in place of J to cover
every hit in a single read. The bit length of \(U\#\) is 314,479,748,
which is below twice the lower bound on \(\log_2 W\). Thus even
\(U\#/Y\#<W\).

## Validation and cost

* Literal pair enumeration matched the local formula on 1,162
  small modular rings and depth choices, including prime powers.
* For 64 smaller grids the replay computed counts from complete
  decompositions of 121-bit controls. FLINT and separate base-three
  tests agreed. There were 55 empty grids, eight with one hit and
  one with two hits. The counts gave the wrong odd part in 42 grids
  at depth 3 and ten at depth 6. All addresses were correct at
  depths 12 and 58.
* The full-size replay constructed the coefficients and checked the
  screen, height and 72 synthetic readouts, including both endpoints
  of the count and exponent ranges. The replay with the collision
  check took 7.32 CPU seconds on one low-priority thread, excluding
  the Node viewer. The direct product
  would need at least **237,315,512,204,609 bytes** per dense residue.

### A collision for a cheaper input

Take r = 58, Y = 19, U = 35, k = 12 and nine ternary digits.
Choose β = 182 and v = 1. At both shifts h = 0 and h = 7, the
three candidates at addresses 23, 29 and 31 reduce respectively to
31,718,612,378, 26,656,380,974 and 14,362,359,491 modulo the combined
readout modulus. The number of 4,096th roots of unity modulo the
candidate product is exactly 268,435,456 in both grids. At h = 0,
the pair count has residue 17,571,681,784 and the last two candidates
are prime. At h = 7, its residue is 268,435,456 and all three are
composite. Even the input residues together with the exact count
of 4,096th roots leave the answer ambiguous.

### Discovery odds and remaining cost

An illustrative independent rough-number model gives
\(p=e^\gamma\log Y/((2r+5)\log 2)\), about one in 6.98 million.
For n labels this models 55.89% chance of at least one prime and
50.88% of exactly one or two. These estimates assume independent
trials despite the shared parameters. Prime existence in the actual
grid remains unproved.

The 1,297,628-fold reduction in power depth applies to evaluating
the **equation at a supplied pair**. Obtaining F requires counting
the pairs. Direct enumeration grows exponentially, and the small
replay uses factors to get F. For a single prime p, just
\(2^{128}p\) of the \(p^2\) pairs qualify. A uniform random pair has
probability below \(2^{-332192682}\) of meeting the condition.

One can produce a qualifying z at a prime by taking
\(z=3^{(N-1)/2^{129}}\bmod N\). Testing \(z^{2^{128}}=-1\)
then gives exactly the deterministic Euler test. The binary powering
schedule uses 332,192,681 squarings to make z and 128 to check it.
This restores the entire cost of 332,192,809 squarings.
No affordable count or search time has been established.
The [Mersenne benchmark](grid_sphere_rotateodds.md#separate-mersenne-comparison)
uses different numbers and odds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_shortcount.py
~~~
