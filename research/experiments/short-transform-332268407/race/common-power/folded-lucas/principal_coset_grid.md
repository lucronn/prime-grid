# Testing two bases together for Mersenne factors

A two-base calculation detected **79 of 409 published factors** in
a projection experiment. A one-base comparison using the same number
of differences detected 71. Of these, 70 were common to both. The
smaller calculation missed every factor of 81 bits or more. At this
size it takes a second modular power to obtain the improvement.

A wider version is guaranteed to catch every prime factor through
82 bits in the target range. One explicit polynomial at the reference
exponent would take **4.35 decimal petabytes**. The measured CPU gain
of 3.81–4.05 times is relative to evaluating the same differences one
by one. Direct Lucas–Lehmer testing won every small comparison. The
discovery estimate therefore receives no speedup from this calculation.

[Grid algorithm and replay](principal_coset_grid.py) ·
[Directions and cost model](principal_coset_tail.py) ·
[Source of the 409 factors](principal_factor_trace.md) ·
[December 18 archive update](../../cofactor/reuse/refresh-20261218/proof.md)

## A one-sided screen

Let p be an odd prime at least five, \(M=2^p-1\) and \(C=(M-1)/(2p)\).
Choose \(S\ge1\) coprime to C and put
\[
 A=3^{2pS}\bmod M,\qquad B=5^{2pS}\bmod M.
\]
Both bases are units since p is odd. To build S from a smoothing
bound T, take the least common multiple of 1 through T. Repeatedly
divide out its gcd with \(2^{p-1}-1\) until that gcd is one.
All calls use \(T<p\), so this keeps exactly the prime powers that
are coprime to C. The residues for this preprocessing use small moduli.

Choose nonnegative h,k with \(3^h5^k<2^{p-2}\). Test
\[
 G=\gcd\left(M,\prod_{\substack{0\le i\le h,\ -k\le j\le k\\
 (i,j)\ne(0,0)}}(1-A^iB^j)\right).
\]
Any \(G>1\), including \(G=M\), proves compositeness. A proper G
also gives a divisor. A miss leaves the candidate open.

Indeed, if M is prime, the kernel of raising to \(2pS\) has size
\(2p\) and consists of the signed powers of two. A hit implies
\(x\equiv\pm 2^a y\bmod M\), for \(0\le a<p\), with x and y distinct
positive odd integers in the reduced fraction \(3^i5^j=x/y\).
Here \(xy<2^{p-2}\). The two orientations give scaled terms
\(2^a y\) and \(2^{p-a}x\) of product \(2^p xy<2^{2p-2}\).
At least one is below \(2^{p-1}\). The opposite unscaled term is
below \(2^{p-2}\). The congruence in that orientation must hold
as an integer equality, impossible by positivity, oddness and
unique factorization.

For any prime \(q\mid M\), the order of 2 is p, so \(q=2pb+1\).
The image of raising to \(2pS\) modulo q has size
\[
                    r=b/\gcd(b,S).
\]
The \((h+1)(k+1)\) points \(A^iB^j\) in the nonnegative rectangle
must collide if \(r<(h+1)(k+1)\). Subtract their indices and reverse
both signs as needed. The result is a tested pair, proving \(q\mid G\)
with no assumption on the distribution of the bases.

## Computing the differences

Define \(P_n(X)=\prod_{i=0}^{n-1}(1-A^iX)\). Form
\(P_{2n}(X)=P_n(X)P_n(A^nX)\) by coefficient scaling and polynomial
multiplication. Add the last linear factor for odd sizes.
At \(n=h+1\), the products for nonzero j are \(P_n(B^j)\).
The missing row at zero is \(-P_n'(1)\).

All geometric evaluations fit in one convolution. Write
\(T(i)=i(i-1)/2\) and \(c_i=[X^i]P_n\). Then
\[
 P_n(B^{s-k})=B^{-T(s)}
    \sum_{i=0}^{n}c_i B^{-ki-T(i)} B^{T(i+s)},\quad 0\le s\le2k .
\]
Reverse the first coefficient array before multiplying. Negative
exponents require only inversion of the known unit B. This uses no
division by a difference that might contain a factor. The coefficient
array lengths grow linearly with h+k while the product covers
\((h+1)(2k+1)-1\) differences.

## End-to-end controls on small Mersenne numbers

The full calculation ran at each prime exponent from 5 through 127
with T = 1 and 12. The two settings give 58 tests. All 20 prime cases
passed. Among the 38 composite cases, 22 produced a proper gcd, four
gave the whole modulus, and 12 had no hit. Direct evaluation checked
each row, and a separate table of powers at each prime factor agreed
with every gcd. All 38 forced factor occurrences and three additional
ones were detected, counting both settings.

The timings below use the same FLINT arithmetic library for the direct
and polynomial calculations. The two grid columns give medians over
three runs. Each Lucas time measures one complete test. The latter two
grids have capped widths to bound CPU use.

| p | h | k | Differences | Polynomial ms | Direct ms | Lucas ms |
|---:|---:|---:|---:|---:|---:|---:|
| 521 | 163 | 111 | 36,571 | 4.108 | 16.079 | 0.233 |
| 1,279 | 192 | 128 | 49,600 | 15.061 | 60.975 | 1.091 |
| 2,203 | 192 | 128 | 49,600 | 38.269 | 145.938 | 3.592 |

## Testing the actual factor records

All 409 published q and their exponents p passed primality checks
and \(2^p=1\bmod q\). Use \(h=k=w\), calculating directly modulo each
known q. A hash table locates collisions and a separate modular
power of \(3^i5^j\) verifies each two-base match. This measures which
known factors the grid would catch. It supplies no new factorization
of an untested parent.

The one-base control sets \(B=A^{2w+1}\), reusing the same differences.
The absolute exponents cover 1 through \(D=2w(w+1)\). The same prime
safety argument applies since \(3^D<2^{p-2}\) at these sizes. Its
guarantee is \(r\le D\). It has a stronger guaranteed cutoff at fixed
w and needs only a short power after A. The two-base test can reach
more factors beyond that cutoff.

| T | w | Two-base forced | Two-base hits | One-base forced | One-base hits | Common |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 512 | 4 | 4 | 4 | 4 | 4 |
| 256 | 512 | 7 | 12 | 8 | 10 | 9 |
| 1,024 | 512 | 26 | 39 | 29 | 32 | 30 |
| 2,048 | 512 | 33 | 46 | 36 | 39 | 37 |
| 2,048 | 2,048 | 60 | 79 | 69 | 71 | 70 |

At the largest tested setting 77 records have prime \(r>D\). A
one-base hit on those records would require \(A=1\). None occurred.
The two-base test caught five. For example, at p = 346,760,347,
\(q=448885947763243645199,\ r=12130681\), it found
\(A^{84}B^{223}=1\bmod q\).

For a model with two independent uniform logs in the prime-order
group, every pair (i,j) gives a line of solutions. Since \(r>2w^2\),
two directions coincide modulo r only if their integer determinant
vanishes. There are \(4\sum_{i=1}^w\varphi(i)\) distinct directions,
including the axes. This follows by counting coprime positive pairs
in the square, allowing both signs of j and adding the axes.
The \(5,102,344\) lines at w = 2,048 intersect only at the origin.
The model probability is \((1+5102344(r-1))/r^2\), compared with
\(1/r\) for one base. Summing across these 77 factors gives 4.122
expected two-base hits and \(8.08\cdot10^{-7}\) one-base hits.
The archive is a selected sample, and the actual bases are fixed.
The replay checks all directions through w = 30 and every log pair
through w = 5 in small prime fields.

## Scale and stopping decision

For \(S=1\) take \(h=\lfloor50000(p-2)/158497\rfloor\) and
\(k=\lfloor50000(p-2)/232193\rfloor\). Integer powering checks the
logarithm bounds. Every prime factor at most \(2p(h+1)(k+1)\) is
guaranteed. The smallest listed p is the first prime exponent at the
100-million-digit boundary. The guarantee increases with p.

| p | h | k | Guaranteed through | Packed polynomial bytes |
|---:|---:|---:|---:|---:|
| 332,192,831 | 104,794,674 | 71,533,773 | 4,980,473,169,624,256,157,233,900 | 4,351,505,011,770,970 |
| 332,268,407 | 104,818,515 | 71,550,047 | 4,983,873,162,575,784,317,905,152 | 4,353,485,208,461,553 |
| 337,223,773 | 106,381,752 | 72,617,126 | 5,210,199,872,972,149,050,719,526 | 4,484,307,057,779,731 |

These dimensions guarantee detection of 397 of the 409 records.
Using T = 1,024 would raise that count to 402. No full grid was
materialized at these exponents. More bases can raise coverage further.
For example, 3, 5, 7, 11 and 13 with \(2^{22}\) choices of each
exponent still satisfy the product bound since
\(14(2^{22}-1)<p-2\). Their \(2^{110}\) points would force a collision
for every factor through 139 bits in this range. This expands the
number of differences dramatically.

At a budget of 20.386 seconds per input and 320 GB/s, writing just
the reference polynomial once costs about 667 times the budget.
Even granting free arithmetic and comparisons, two materialized lists
of full-width residues at p = 332,268,407 can have only 157,067 total
entries in that budget. Their cross product offers at most 6,167,510,622
comparisons. For a prime residual \(r\ge2^{50}\) with independent
uniform logs and nonzero comparison directions, the union bound for
a hit is below \(5.48\cdot10^{-6}\). This particular model charges
each list entry one external write. It leaves open an implicit product
that can be evaluated without those lists.

## Replay

The grid and tail replays used 5.46 and 0.80 CPU seconds respectively,
each on one low-priority thread. Run from this directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_coset_grid.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_coset_tail.py
~~~
