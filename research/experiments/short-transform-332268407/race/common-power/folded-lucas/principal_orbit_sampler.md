# Sampling quadratic solutions and canceling duplicates

On three reduced lists, eight simultaneous conditions left **7,368 primes and 10 composites**. Sampling one solution uniformly instead of one distinct number uniformly lowered the prime fraction from **99.86% to 74.21%**. Every one of those composites contributed 256 solutions.

For the first condition alone an exact cancellation algorithm recovered every prime in all three lists. A [native version](principal_orbit_stream.cpp) beat independent base-three Proth tests by 3.37–3.76 times on four dense, presieved ranges. At fixed multiplier width it lost the advantage as the exponent increased. The prize-size calculation still needs over \(2^{166096414}\) visits to possible even coordinates. This result gives no improvement in the discovery estimate.

[Sampler and two independent checks](principal_orbit_sampler.py) · [Form library](principal_quadratics.md) · [Limit on using extra sign information](principal_orientation.md)

## Direct sampler

Use \(n=1+k2^m,\ k=2\bmod 3,\ 0<k<2^h,\ h\le m\), with odd \(m\ge9\). Thus \(n=17\bmod24\). For the sampler remove divisibility by any prime in 5 through 23 and omit \(2k\) square. Choose the same eight tests as the form library, including the squareclass adjustment. One solution means one tuple of roots \(s_i^2=-D_i\bmod n\), identifying the two global signs separately at each i.

For each form \([a,b,c]\) set \(\delta=4ac-b^2\). A primitive point has
\[
 z^2+\delta y^2=4an,\qquad z=2ax+by .
\]
Build one lookup table of all positive z up to the largest required bound, indexed by \(z^2\bmod 2^{m+2}\). For each positive y retrieve all z at \(4a-\delta y^2\) modulo that power of two. Recover k by exact division and try both signs of y to enforce integrality of x and \(\gcd(x,y)=1\). Neither z nor y can vanish for a primitive point at these sizes, as the associated norm would have only small prime divisors. Each y is a unit modulo n because n is coprime to a and the point is primitive. Store \(z/y\bmod n\) up to sign, removing repeats from equivalent points and forms. It is a root for \(-\delta\), in bijection with the desired roots by dividing by two when \(\delta=4D\). Multiply the sizes of these sets to count tuples without explicitly forming their Cartesian product.

The generator uses neither the factors nor primality of the labels. Separately FLINT factored every input, and both FLINT and base-three Proth tests checked every prime label. At a prime power dividing n there are exactly two roots for each passing test, since all the radicands are units and the roots lift uniquely. For \(r=\omega(n)\) distinct prime factors the total weight after j passing tests is
\[
                         w_j(n)=2^{j(r-1)}.
\]
It is zero on a failed test. Every observed weight matched the local prediction at every stage. Whenever two unequal roots up to sign were available, the gcd of their difference with n supplied a proper divisor.

| m | h | Labels | Primes | Eight tests, CPU ms | Parity only, CPU ms | Direct Proth, CPU ms |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 15 | 5,322 | 1,612 | 188.84 | 5.20 | 1.58 |
| 17 | 16 | 10,669 | 2,928 | 456.56 | 13.72 | 3.31 |
| 19 | 16 | 10,663 | 2,828 | 796.33 | 26.15 | 3.51 |

The following fractions pool all labels from the three runs. The denominator in the last column counts solutions. At stage zero all 26,654 labels have weight one.

| Tests | Distinct numbers | Solutions | Prime fraction by number | Prime fraction by solution |
|---:|---:|---:|---:|---:|
| 0 | 26,654 | 26,654 | 27.64% | 27.64% |
| 1 | 15,088 | 26,254 | 48.83% | 28.06% |
| 2 | 10,359 | 22,716 | 71.13% | 32.44% |
| 3 | 8,586 | 19,184 | 85.81% | 38.41% |
| 4 | 7,902 | 17,592 | 93.24% | 41.88% |
| 5 | 7,582 | 17,192 | 97.18% | 42.86% |
| 6 | 7,460 | 13,256 | 98.77% | 55.58% |
| 7 | 7,402 | 11,720 | 99.54% | 62.87% |
| 8 | 7,378 | 9,928 | 99.86% | 74.21% |

These are exact sampling probabilities for these finite pools only. Under the earlier independent splitting model, at fixed r the fraction passing is \(2^{-j(r-1)}\). Multiplication by \(w_j\) cancels that rarity in the expected number of solutions across pools. The ratio in a fixed pool can differ sharply. For example, with no qualifying composites, any solution in a nonempty pool gives a prime.

## Exact cancellation with one form

On this progression every prime has precisely one positive pair \(x^2+y^2=n\) with x odd and y even. Every eligible n is a nonsquare modulo three. If \(n=a^d\) with odd \(d>1\), the odd geometric sum in \(a^d-1\) forces \(a=1\bmod 2^m\), hence \(a^d>n\). There are no higher powers. No assumptions on factor sizes are needed.

If a prime divisor is 3 modulo 4 there are no primitive pairs. Otherwise each distinct prime divisor contributes a choice of all its copies on one of two conjugate sides in the Gaussian factorization of \(x+iy\). Primitivity forbids mixing the two. Removing units and conjugation leaves exactly \(2^{r-1}\) positive pairs with x odd. Hence toggling a bit for each primitive pair leaves precisely the prime bits. The Python replay uses a second table with \(x^2\bmod 2^m\) and verifies both the total and the distinct support against the eight-stage program. A random partial stream lacks this cancellation guarantee.

## Generating many points per square root

The C++ program dispenses with the square table. Put \(H=2^{m-1}\) and \(S=3\cdot 2^{(m+1)/2}\). Because n is 1 modulo 8 and 2 modulo 3, every even y is divisible by four and coprime to three. Visit progressions \(y=y_0+jS\), taking the eligible \(0<y_0<S\). For \(v=1-y_0^2\) find an inverse square root u by starting at 1 and iterating
\[
                   u\gets u(3-vu^2)/2.
\]
The error \(e=1-vu^2\) becomes \(e^2(3+e)/4\). The 2-adic precisions starting at four are at least 6, 10, 18 and 34 after successive steps. Four suffice throughout the native tests, which have \(m\le31\). Unsigned wrap before the right shift preserves the required low bits.

For every j one now has
\[
        x_j=vu-j y_0 S u\bmod H,\qquad x_j^2+(y_0+jS)^2=1\bmod 2^m.
\]
Expansion proves the formula since \(vu^2=1\bmod 2^m\) and \(2^m\mid S^2\). The two classes \(\pm x_j\bmod H\) exhaust the four roots modulo \(2^m\), by the usual factorization of a difference of odd squares. This takes one masked addition to advance the root. Enumerate all positive x in those classes within the coordinate bound, compute k, test the shared sieve and primitivity, and toggle the output. Only the sieve and output arrays grow with the number of labels.

## Native comparisons

The implementation checked 28,986 label occurrences by trial division for odd m from 9 to 15 and all \(2\le h\le m\). The larger tests compared every output bit against a separate Montgomery implementation of the Proth criterion. Median process CPU times over three trials on one low-priority thread exclude the identical sieve setup. All rows here use the sieve through 1,024. The first four include every eligible k in the full interval, including square exceptions omitted from the earlier sampler.

| m | h | After sieve | Primes | Stream ms | Proth ms | Proth / stream |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 15 | 2,657 | 1,621 | 0.072 | 0.252 | 3.50 |
| 17 | 17 | 10,596 | 5,800 | 0.355 | 1.198 | 3.37 |
| 19 | 19 | 42,305 | 20,793 | 1.575 | 5.535 | 3.51 |
| 21 | 21 | 169,292 | 74,902 | 6.865 | 25.805 | 3.76 |
| 19 | 15 | 2,668 | 1,478 | 0.108 | 0.301 | 2.79 |
| 23 | 15 | 2,630 | 1,312 | 0.255 | 0.342 | 1.34 |
| 27 | 15 | 2,659 | 1,210 | 0.513 | 0.382 | 0.74 |
| 31 | 15 | 2,640 | 1,063 | 1.282 | 0.430 | 0.34 |
| 17 | 16 | 5,289 | 2,940 | 0.212 | 0.600 | 2.83 |
| 19 | 16 | 5,308 | 2,845 | 0.265 | 0.643 | 2.43 |
| 25 | 16 | 5,288 | 2,425 | 0.571 | 0.770 | 1.35 |
| 31 | 16 | 5,298 | 2,088 | 1.905 | 0.881 | 0.46 |

At \(m=h=21\) before trial division, 699,050 labels took 20.510 ms by parity and 105.528 ms by direct tests. The whole native replay used 0.66 user CPU seconds and peaked at 8.1 MB resident memory. The Python sampler used 1.86 user CPU seconds and peaked at 57.4 MB. Timings are implementation-specific.

**Scaling.** With \(K\) the largest multiplier, \(R=\lfloor\sqrt{1+K2^m}\rfloor\). Exactly \(\lfloor R/4\rfloor-\lfloor R/12\rfloor\) positive y pass the initial restrictions. For \(m=h\) this is linear in the label count. At the actual \(m=332192807,\ K=3\cdot2^{26}-1\), \(R>2^{166096417}\), so the count exceeds \(2^{166096414}\). There are \(S/6=2^{166096403}\) separate starts. Even jumping over every empty interval after initializing each start would leave that many initializations. The [earlier line solver](principal_quadratics.md) has a lower but still prohibitive start count. The timings give no reason to scale either enumerator to prize size.
