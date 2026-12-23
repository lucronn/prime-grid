# One square root for many prime-search counts

On a 60-position reduced grid the fastest shared count took **0.315 ms**, down from **7.923 ms** for the same code at its original spacing. FLINT classified all 60 numbers directly in **0.026 ms**. The figures exclude setup. Generating the fastest table took another 51.5 ms. Six calls produced a small prime, **723,233,072,101**, which passed an independent order proof.

At full size, 235 additional small primes excluded **367,452** of the 14,317,343 survivors from the [fixed grid](grid_heritage_omission_theta.md#a-paired-experiment-on-prize-size-numbers). The remaining **13,949,891** starting roots were computed and independently reproduced. The full counts remain unknown. A bound below rules out finding a prize prime by scaling this coordinate sweep, even with a different table at each position chosen from the trial results.

[Implementation and replay](grid_heritage_omission_angles.py) · [Earlier two-bit search](grid_heritage_omission_theta.md#two-bits-for-detection-and-24-for-location)

## Computing the shared answer

For \(n=5\bmod8\), let \(P_k(n)\) count positive odd solutions of \(x^2+4^k y^2=n\) modulo two. The original mark \(P_1(n)\) equals \(\tau(n)/2\bmod2\), so it retains every prime and some composites. Give each desired position a binary tag and XOR the tag into one accumulator whenever a solution occurs. Two tag bits can read two disjoint groups. An odd group can be bisected. Acceptance still requires a proof.

For \(2\le k\le12\) I constructed lists \(D_k\) satisfying
\[
 P_1(n)=\bigoplus_{d\in D_k} P_k(dn)
 \qquad\text{if }\gcd(n,\prod_{d\in D_k}d)=1.
\]
For example \(D_3=\{5,13\}\) and \(D_5=\{5,13,37,53,85,205\}\). An input larger than all multipliers that fails coprimality is composite and can be dropped.

Put \(h=2^k\). Give each \(d=5\bmod8\) a binary column. For every \(d=a^2+b^2\) with a positive odd and \(b>0\) twice an odd integer, toggle the entry indexed by
\(s=\pm b/a\bmod 2h\), identifying opposite signs. There are \(h/4\) entries since \(s=2\bmod4\). Binary elimination selected columns with XOR equal to the all-ones vector.

To see why this works, take a representation \(n=u^2+v^2\) with u positive odd and v positive even, so \(v=2\bmod4\). For each representation of d, the two Gaussian products have imaginary parts \(av\pm bu\). Exactly one of these is h modulo \(2h\) if the column has a contribution at the class of \(h-v/u\), and neither is otherwise. Both cannot qualify because \(2bu\) has valuation two. Coprimality and Gaussian unique factorization give all representations of \(dn\) this way, fixing odd real coordinate and identifying signs. Neither input has a real-axis representation. Thus an all-ones sum contributes one bit for each original pair.

For these twelve depths the search attains the smallest possible maximum d for this direction cover. In fact the direction \(h-2\) forces \(2a\pm b\) to be an odd multiple of h. In
\[
 5d=(2a\pm b)^2+(a\mp2b)^2
\]
the second square is odd. If the multiple has absolute value one, its companion square is \(-4^k\bmod5\), hence at least 1 for k odd and 9 for k even. Larger multiples cost more. The implementation obtains full rank through \((4^k+1)/5\) for odd k and \((4^k+9)/5\) for even k, for every tested \(k\ge2\). At depth one use just \(d=1\).

### Skipping coordinates

For each d precompute a square root of \(5d-h^2\) modulo \(8h^2\). In the grid compute a single root of \(n/5\) modulo the same power of two. Both inputs to the roots are 1 modulo 8. Their product gives the required root since
\[
 (5d-h^2)(n/5)=dn-h^2\pmod{8h^2}.
\]
A root at the deepest level supplies all smaller levels by reduction for the \(n/5\) factor. The four odd roots reduce to two opposite residues modulo \(4h^2\). Visit only positive x in those classes through \(\sqrt{dn}\), and test \((dn-x^2)/h^2\) for an exact square. Any such square is 1 modulo 8 and supplies a positive odd y. A lookup and modular multiplication per d replace the separate lifts.

The native loop was tested on \(n=1+4620q_i(2x+1)\), \(64\le x<128\), where \(q_i\) omits one factor from \(997\cdot1013\cdot1021\). Of the 192 labels, 62 passed trial division through 4,096 and 60 passed the table checks too. All 29 marks in this sample were prime. The odd group led to the row \(x=77\) omitting 1,021. Its prime passed both FLINT and the [order and discriminant check](grid_circle_certified.md#an-order-test-from-the-spacing).

| k | Multipliers | Largest d | x values tested | Median ms |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 7,050,566 | 7.923 |
| 3 | 2 | 13 | 2,574,159 | 2.878 |
| 5 | 6 | 205 | 1,177,172 | 1.317 |
| 7 | 24 | 3,277 | 670,824 | 0.762 |
| 9 | 82 | 52,429 | 345,862 | 0.422 |
| 10 | 170 | 209,717 | 261,599 | 0.344 |
| 11 | 324 | 838,861 | 176,108 | 0.315 |
| 12 | 634 | 3,355,445 | 126,775 | 0.424 |

Times are five-run CPU medians for one two-bit read on labels up to 41 bits. The table, label arrays and constant roots were prepared before timing. Generating the depth-12 table alone took 247 ms. The fastest depth visited 40 times fewer x values than depth one. At depth 12, overhead per multiplier already outweighs the saving in x visits.

The replay checked 7,469 additional small input and depth combinations against the divisor formula. An independent sweep over odd y at depths 3, 4, 5 and 7 gave 21,672 agreements below 65,536. At depth seven it found 1,626 prime marks and 289 composite marks. This is the reason for the separate certificate.

## Prize-size calculation

Use the [archived 29# control](grid_heritage_omission_theta.md#a-paired-experiment-on-prize-size-numbers), where \(29\#=6469693230\). The tables together require 235 primes above 4,096, reaching 453,461. These are selected divisors of table entries. At each prime the calculation sorted the column residues and used the two endpoints of the matching range for every row. Direct evaluation of the original progression checked every strike. For each remaining label it lifted the root of \(n/5\bmod 2^{27}\) which is 1 modulo 4, stored modulo \(2^{26}\). The 13,949,891 positions used 9,465,113 distinct roots.

An independent implementation reduced 32-bit words by integer arithmetic and linked row indices sharing a forbidden residue. Five inverse-square-root Newton steps followed by sign normalization reproduced every root. The mask has the same column and bit order as the earlier replay. Root words are 32-bit little-endian in surviving column-major order, row increasing within each column.

~~~text
mask   aafe43cccde851f87dd8a235464fa80731ed8d2f03475b818169b42213ba50d9
roots  6bc6b83445b2d943dd4a1bc1e97f0b7da7cc30c15df58eecd75c4f4730feda48
~~~

## A limit on using short scans to find a prime

This calculation concerns a **fresh draw of rows**, with any fixed valid ordered list of distinct 512-bit factors. It requires no prime-density heuristic. Write \(N=332192810,\ X=2^N,\ U=2^{N+44}\). At a fixed column write \(q=q_i\) with \(F=216696\) distinct factors. Conditional on the factors, x is uniform over K integers, independently in each row. The construction gives \(K\ge2^{221244458},\ qK\ge X/2,\ X<n<U,\ n=1\bmod q\). There are \(2^{25}\) positions.

At each position allow any menu of searches for
\[
             z^2+h^2y^2=dn,\qquad z\text{ odd},\qquad 1\le d<X\text{ odd}.
\]
Charge each pair the nominal work
\[
 c(d,h)=\max\{1,\sqrt{dX}/(4h^2)\}.
\]
For the implemented dyadic sweep, one setup and all x visits cost at least this much. There are two residues in each full period of length \(4h^2\). For general h the charge specifies a comparison model. Each position has its own menu of cost at most B. The selection may depend on the factors, every trial residue through 4,096 on the grid, independent randomness and b additional bits of arbitrary information about the draw.

| Allowed h | B per position | b | Probability of covering any prime below |
|---|---:|---:|---:|
| Powers of two | \(2^{110200000}\) | 0 | \(2^{-23600}\) |
| Any positive h coprime to d | \(2^{82800000}\) | 0 | \(2^{-23600}\) |
| Either of these | \(2^{100}\) | 80,000,000 | \(2^{-2800000}\) |

Coverage means that at least one chosen equation has a solution at a prime position. It allows arbitrary processing of those solutions. A procedure predicting a prime from other data, or summing entire regions without these charges, has different assumptions.

### Counting primitive directions

A prime \(n=5\bmod8\) has a primitive representation \(n=u^2+v^2\), u odd. A solution at \(dn\) gives a Gaussian integer of norm d after dividing by \(u+iv\) or its conjugate, since \(d<n\). Taking conjugates as needed and identifying overall signs gives at most \(\tau(d)\) choices of \(a+ib'\) of norm d with a odd. Each requires
\[
                        b'u+av=0\bmod h .
\]
This is a lattice of determinant h by \(\gcd(h,d)=1\). Choose a shortest nonzero lattice vector w of length \(\lambda\le2\sqrt h\) by pigeonholing a square of side \(\lfloor\sqrt h\rfloor+1\) in lattice cosets. Extend w to a lattice basis \(w,w'\). The point \(rw+tw'\) has \(|t|\le\sqrt U\lambda/h\) by its determinant with w. On one such line the interval of r has length at most \(2\sqrt U/\lambda\).

At each prime dividing q where w is nonzero modulo the prime, the norm-one condition gives at most two residues for r. If w is isotropic and the linear term also vanishes, the offset is proportional to w in the plane, so its norm cannot be one. When h is dyadic, w is nonzero modulo every prime of q, since dividing a common odd prime out of w preserves the lattice. The central line contains at most two primitive vectors. The number per lattice is bounded by
\[
 2+4\cdot2^F\left(\sqrt{U/h}+U/(hq)\right).
\]
For arbitrary allowed h put \(G=\gcd(w_1,w_2,q)\le\lambda\). Each prime dividing G restricts t instead, via \(t^2\lVert w'\rVert^2=1\) modulo that prime. Applying the Chinese remainder theorem first to t and then r bounds the count by
\[
 2^F\left(1+\frac{2\sqrt U\lambda}{hG}\right)
     \left(1+\frac{2\sqrt U G}{q\lambda}\right)
 \le 2^F\left(1+4\sqrt{U/h}+2\sqrt U/q+8U/(hq)\right).
\]

### Summing over the menu

Let \(S_j=\sum\tau(d)h^{-j}\) over selected pairs and \(A=1+\log X<2^{28}\). For powers of two retain just the smallest h at each d in the necessary lattice conditions, since it divides all the others. For \(r=4,8\),
\[
        \sum_{d\le X}\frac{\tau(d)^r}{d}\le A^{2^r}.
\]
Indeed \(\tau(d)^r\le\tau_{2^r}(d)\), where the right side counts ordered products of \(2^r\) factors. At each prime exponent e, encode r divisors by the multiset of e nested subsets indicating which exponents reach each level. This gives the inequality, and dropping the product cutoff from the harmonic sums gives the bound.

Use \(1/h\le2\sqrt{c}(dX)^{-1/4}\) and Hölder's inequality. Since \(c\ge1\) and \(\sum c\le B\),
\[
 S_0\le X^{1/8}A^{32}B^{7/8},\quad
 S_{1/2}\le\sqrt2 X^{-1/8}A^{32}B^{7/8},\quad
 S_1\le2X^{-1/4}A^4B^{3/4}.
\]
For general h use \(\tau(d)\le2^{162}d^{1/8}\). Each prime at least 256 pays for its local factor. At each of the 54 smaller primes use \(e+1\le8\cdot2^{e/8}\). Hence
\[
 S_0\le2^{162}X^{1/8}B,\quad
 S_{1/2}\le2^{162}\sqrt2 X^{-1/8}B,\quad
 S_1\le2^{163}X^{-1/4}B.
\]

At one position, freeze every other row. Each possible value of x modulo the primorial through 4,096 determines all disclosed trial residues. Its bit length is 5,811. Union over the resulting menus and extra information, using the original uniform denominator K. Each prime representation fixes at most one x for the position. Finally union over positions. Thus multiply the appropriate lattice count summed using \(S_j\) by \(2^{25+5811+b}/K\). At the first budget the three terms have base-two logarithms below \(-83288623,-23701,-175510\). At the second budget the largest is below \(-25459\). The code checks these ceilings using integers. The bounds apply before assigning any cost to proving primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_omission_angles.py
~~~
