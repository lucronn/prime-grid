# A thin family with a prescribed prime address

A new family of **45 million** positions has an explicit positive pair,
a common base-five primality calculation and a 56-bit answer locating
up to two prime positions. A second choice of multipliers gives the
exact [52-bit weighted sum](grid_order_new_theta36_circle.md) of
**prime indicators** for any number of hits. These distributions
replace the affine labels and their raw marks. The affine probability
bounds do not transfer. [Replay](grid_order_new_theta36_thinpair.py)

## Follow-up checks

Changing to an arithmetic progression eliminated 7,494,789 of 45 million
labels. A reference with two random residue classes per trial prime
predicts 7,495,052 eliminations. Only six of the first 1,024 original
positions were excluded in the separate short comparison.
[Screen and reference calculation](grid_order_new_theta36_thinearly.md)

A different set of 10,914,022 pairwise coprime labels clears every
prime through 150 million. The exact grouped test found the same
32 primes as FLINT on 1,024 small inputs. Groups of 64 took 26 times
as long as individual tests. [Timings and cost bounds](grid_order_new_theta36_chunks.md)

Under a specified random common multiplier, the probability bounds
still require at least 188,566 individual decisions after observing
small-prime residues. A separate character formula counts hits modulo
three. Omitting its expensive weight returns the size of the group
modulo three. [Randomized model](grid_order_new_theta36_thinyield.md)
· [Character calculation](grid_order_new_theta36_thinshared.md)

## One surviving pair, and the prime criterion

Let R multiply the primes \(p=1\bmod3\) through \(2^{20}\), and set
\[
 e=104318760,\quad Q=3^e R,\quad n_i=1+12Q^2 b_i^2,
 \quad H=12Q^2,\quad b_i\mid C,\quad (C,30)=1.
\]
Both constructions below satisfy \(2^{332192810}<n_i<3^{4e}\).
The 56-bit version has 100,000,001 through 100,001,187 decimal digits.
Every prime divisor splits in the Eisenstein integers since \(-3\)
is a square there. Thus every position clears the screen through
\(2^{20}\) by R and the form of n.

In \(x^2+12y^2=n_i\) there is exactly one positive pair with
\(3^e\mid y\). Indeed \(x^2=1\bmod 3^{2e+1}\) forces \(x=1\)
by size, and then \(y=Qb_i\). This thin count is identically one.
Among **all primitive** positive pairs the count is
\(2^{\omega(n_i)-1}\) by allocating each split prime power to
one conjugate side in the [Eisenstein count](grid_order_new_theta36_line.md#which-coefficient-to-read).
No proper power \(n_i=z^\ell\) with prime exponent is possible.
All divisors are one modulo three, and lifting gives
\(v_3(z-1)\ge 2e+1-v_3(\ell)\ge2e\), too large for \(z\le\sqrt{n_i}\).
Thus the full primitive parity is exactly primality.

For any selected positions put \(M=\prod_i n_i\) and compute
\[
 E=4Q^2 C^2,\qquad Z=5^E\bmod M,\qquad
 G=\gcd(M,Z^2+Z+1).
\]
Then G is exactly the product of the prime labels. For prime n the
[cubic reciprocity calculation](grid_eisenstein_slice.md#why-the-same-two-residues-detect-every-prime)
with \(t=2Qb_i\) gives a primitive cube root at \(5^{(n-1)/3}\),
since \(t\ne0\bmod5\). The common exponent multiplies that exponent
by \((C/b_i)^2=1\bmod3\). Conversely a prime p contributing to G
has \(3^{2e+1}\mid p-1\) by the order of five, since \(v_3(E)=2e\).
In any label it divides, its cofactor is also one modulo \(3^{2e+1}\).
The size bound forces that cofactor to be one. The encodings give
distinct labels, so no prime is counted twice.

## Prescribing a 56-bit answer

Use \(P=45000019\) prime, \(P=3\bmod4\), and zero-based positions
\(i<45000000\). Set
\[
 a_i=2Pi+(i^2\bmod P),\qquad b_i^2=1+3a_i\bmod3^{35}.
\]
At each \(1\le j\le34\) take \(c_j=1+2\cdot3^j\), replacing it by
\(4\cdot3^j-1\) if divisible by five. Both squares equal
\(1+3^j\bmod3^{j+1}\). Starting from \(b_i=1\), multiply by
\(c_j^d\) for the unique \(d\in\{0,1,2\}\) setting the next trit of
its square. Thus every multiplier divides the same 1,971-bit
\(C=\prod_j c_j^2\).

Read \(s=((G-1)/H)\bmod3^{35}\). All cross terms vanish since
\(3^{35}\mid H\). For zero, one or two primes the integer sum of
their codes \(1+3a_i\) is below \(12P^2+2<3^{35}<2^{56}\).
Hence \(s\bmod3\) gives the count. Dividing \(\lfloor s/3\rfloor\)
by \(2P\) gives the sum of the indices and the remainder gives the
sum of their squares modulo P. For two hits the squared difference
is twice that remainder minus the squared sum modulo P. Taking its
square root and combining with the sum recovers the unordered pair.
Larger sets can alias. Verify any proposed prime independently.

## Exact weighted sum when there are more hits

Alternatively take \(B=3^{17}>45000000,\ A=B^{52}\).
For bit h of the field tag \(u^i\) form \(c_h=1+10AB^h\),
\(0\le h<52\). Put \(C=\prod_h c_h\) and let \(b_i\) multiply
the factors for its set bits. Now C has 108,759 bits, every factor
is coprime to 30, and distinct tags give distinct squares modulo
\(A^2\) by expansion. As \(A^2\mid H\),
\[
 ((G-1)/H)\bmod A^2
 = k+20A\sum_{h=0}^{51} k_h B^h \pmod {A^2},
\]
where k is the prime count and \(k_h\) the count with bit h set.
Reduce modulo A for k, subtract k, divide by A and multiply by
\(20^{-1}\bmod A\). Every base-B digit is below B. Their parities
give the requested 52-bit field sum. More than two hits can still
make the original field decoder ambiguous.

## Cost and checks

The illustrative rate \(e^\gamma\log(2^{20})/\log H\) assumes the
same density as ordinary screened integers. The table assumes
independent hits at that rate. Both assumptions are unverified for
these structured multipliers. Costs use the 56-bit family with
\(\lfloor\log_2 E\rfloor=332196750\). Charge a single dense read
and write per binary square at 320 GB/s, ignoring all other work.

| Positions | Modeled mean | Modeled one or two | One residue above | Stream years above |
|---:|---:|---:|---:|---:|
| 13,200,000 | 1.415 | 58.69% | 548 TB | 36,061 |
| 45,000,000 | 4.825 | 13.21% | 1,868 TB | 122,937 |

The short output leaves the long modular power as the bottleneck.
The replay checked 1,029 planted singleton, pair and empty words,
plus 64 successive planted prefixes of the full weighted version.
On 64 reduced seven-position batches the common-power test agreed
with independent FLINT primality on the prime products, with nine
singletons and one pair. Direct representation counts on 26 smaller
labels found the unique thin pair everywhere and additional pairs
on all 20 composites. The checks took 1.226 single-thread CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_thinpair.py
~~~
