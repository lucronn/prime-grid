# Can a million Proth tests share row and column calculations?

On **1,048,576 labels of 100,000,001 to 100,000,007 digits**, the
parity plane of an early repeated-square residue already required at
least **1,023 separable row-by-column terms** in each of three
1,024-square layouts. A short identity gave the exact low 64 bits of
two checkpoints. This measures the structure of the early states.
Primality on the large grid is still unknown.

On a separate million-label grid small enough to finish, all 88,815
prime results agreed with an independent complete sieve. Taking all
labels through the squaring loop together cost 0.778 CPU seconds.
Doing the same arithmetic one label at a time cost 0.753 CPU seconds.
[Single-threaded replay](grid_parallel_rank.cpp)

## Labels and layouts

Use \(h_i=6i+1,\ n_i=1+2^m h_i,\ 0\le i<2^{20}\). Both choices of
m are even and \(h_i<2^m\). Each label is 17 modulo 24. For a prime
label, 3 is a quadratic nonresidue and 2 a square. Hence every
\(a=3\cdot2^u\) with \(u\ge0\) satisfies the equivalence
\[
 n_i\ \text{prime}\quad\Longleftrightarrow\quad
 a^{(n_i-1)/2}=-1\bmod n_i.
\]
Euler's criterion gives necessity and Proth's theorem gives sufficiency.
Write \(y_t(i)\) for the least nonnegative residue of \(a^{2^t}\)
modulo \(n_i\). The last step after \(y_{m-1}\) raises it to \(h_i\).

For each bit, use its entries as a matrix over \(\mathbf F_2\).
The first three layouts use all \(1024^2\) labels.

* Straight rows use \(i=1024r+c\).
* Wrapped diagonals use \(i=1024r+((r+c)\bmod1024)\).
* Interleaved coordinates place the bits of c at even positions of i,
  starting at position zero, and those of r at odd positions.
* The screened layout takes the first \(512^2\) labels, in increasing
  i, which survive all primes through 251. Pack these in straight rows.

The rank is the minimum number of terms in an exact decomposition
\(A_{rc}=\sum_j u_j(r)v_j(c)\) over that field. For the parity
plane it also lower-bounds the rank of the full integer residue
matrix over the rationals or reals, because a nonzero minor modulo
two has odd determinant. Invertible linear changes on the row and
column axes preserve rank. Reversing either axis has the same property.

## Two exact checkpoints at prize width

Set \(m=332192810,\ X=2^m,\ a=3\cdot2^{10381026}\). This choice
places the first modular reduction at the fifth square. The previous
value has at most \(16\cdot10381026+26<m\) bits, while
\[
 a^{32}=AX,\qquad A=3^{32}2^{22}=7772129990182032113664 .
\]
Since \(hX\equiv-1\bmod n\), we can recover the canonical residues by
exact integer divisions
\[
 y_5=\frac{n z_5-A}{h},\qquad
 y_6=\frac{n z_6+A^2}{h^2}.
\]
Take \(z_5\equiv A\bmod h,\ 1\le z_5\le h\), and
\(z_6\equiv-A^2(1-Xh)\bmod h^2,\ 0\le z_6<h^2\).
Indeed \(n^{-1}\equiv1-Xh\bmod h^2\), and \(A^2<n\) guarantees
both quotients are in \([0,n)\). For \(h=1\) these rules give
\(z_5=1,\ z_6=0\).

The program only needs \(X\bmod h\) for the second correction, and
\(h^2<2^{46}\). For the low word of either quotient, use
\(n\equiv1\bmod2^{64}\) and the inverse of the odd h modulo \(2^{64}\).
Ordinary unsigned multiplication implements wraparound at that word
size. Screening through 251 and generating both low words for the
entire grid took **0.421 CPU seconds**. The screen retained 315,702
positions.

| Checkpoint and bit | Straight | Diagonal | Interleaved | Screened, max 512 |
|---|---:|---:|---:|---:|
| Square 5, bit 0 | 1,023 | 1,023 | 1,024 | 511 |
| Square 5, bit 50 | 67 | 67 | 183 | 51 |
| Square 6, bit 0 | 1,023 | 1,023 | 1,023 | 512 |
| Square 6, bit 50 | 1,023 | 1,024 | 1,022 | 511 |

There is a visible exception at bit 50 after square five, but the
parity plane at that same step already has near-maximal rank. The
best 64 Walsh terms of the signed parity plane carry 0.10537% and
0.10879% of its squared norm at the two checkpoints.

For an independent arithmetic check, a Python run reduced n modulo
\(2^{64}h^2\), solved for \(z_6\) using direct modular inversion and
performed the two exact divisions before masking to 64 bits.
The checksums \(\sum_i(i+1)y_t(i)\bmod 2^{64}\) agreed with the
replay at 8925944868654662097 and 8273960962947750869.
Integer bit-vector elimination reproduced all four straight ranks.
At \(m=202\) and \(a=3\cdot 2^{\lceil m/32\rceil}\) the same A
applies. Direct powering agreed with both exact division formulas
at every 257th label, 4,081 labels in total.

For later \(t\), let \(j=2^{t-5}\). The identity generalizes to
\(y_t\equiv(-A)^j/h^j\bmod n\). Through \(t=27\),
\(73j<m\) still guarantees \(A^j<n\), but the correction modulus
\(h^j\) grows exponentially in t. At \(t=28\), \(A^j>n\), so
choosing a correction in \([0,h^j)\) alone no longer guarantees a
canonical residue. The two measured checkpoints are far short of
the \(m-1\) squares needed by this Proth chain.

## A complete run at reduced width

Here \(m=30,\ a=3\), and the labels range from 1,073,741,825 to
6,755,394,072,346,625. A segmented sieve generated every prime from 5
through \(\lfloor\sqrt{\max n_i}\rfloor=82191204\). For each prime p
it struck the single progression
\(i\equiv-(1+2^{30})(6\cdot2^{30})^{-1}\bmod p\).
All labels exceed this sieve limit and avoid 2 and 3. The resulting
mask is an independent primality classification.

The Proth test and sieve agreed at all 1,048,576 positions. Direct
binary powering, locally reordered powering and the simultaneous
sweep also agreed on every final residue. A separate FLINT primality
count reproduced 88,815. The screen through 251 kept 315,715 labels.

| Checkpoint, parity | Straight | Diagonal | Interleaved | Screened, max 512 | Energy in best 64 Walsh terms |
|---|---:|---:|---:|---:|---:|
| Square 4 | 1 | 1 | 1 | 1 | 100% |
| Square 5 | 34 | 34 | 119 | 27 | 92.0441% |
| Square 6 | 1,024 | 1,022 | 1,024 | 511 | 0.11227% |
| Square 7 | 1,023 | 1,024 | 1,023 | 511 | 0.10853% |
| Square 14 | 1,023 | 1,023 | 1,023 | 511 | 0.11012% |
| Square 21 | 1,022 | 1,023 | 1,023 | 512 | 0.10925% |
| Square 29 | 1,023 | 1,023 | 1,023 | 511 | 0.11270% |
| Prime indicator | 1,023 | 1,011 | 1,023 | 512 | |

Before square five every label has the same residue. Some labels
wrap at that step and all require reduction at the next. From square
six through 29 inclusive the lowest ranks in the four layouts were
1,022, 1,022, 1,022 and 510. The high rank of the prime indicator
also concerns the exact full mask. Finding just one prime can require
less information.

The Walsh calculation uses the ordinary index bits and maps each
parity value u to \((-1)^u\). The unnormalized transform has squared
norm \(2^{40}\). At square six all 1,048,576 coefficients were
nonzero. The largest 64 squared magnitudes summed to 1,234,416,512.
The fractions in the table measure squared-norm approximation.
They give no direct classification rate.

## Timing comparison and scope

| Computation | CPU seconds |
|---|---:|
| Complete independent segmented sieve | 0.569 |
| Direct binary powering for all labels | 0.875 |
| First 29 squares locally per label, then power by h | 0.753 |
| First 29 squares across the grid | 0.221 |
| Final powers by h after that sweep | 0.557 |
| Direct binary powering of the pre-screened labels only | 0.226 |

The last row excludes creating the screen. The sweep and local
reordering use the same number of modular products as ordinary
left-to-right binary powering. Each operation uses a 128-bit product
and word-size remainder. These are single-run timings on one
low-priority CPU thread. The replay including diagnostics took
4.67 CPU seconds with peak resident memory about 29.6 MB.
The independent Python cross-check was separate.

A dense rank factorization of a \(1024\times1024\) residue matrix
of rank 1,022 would store \(2\cdot1024\cdot1022\) scalar slots,
more than the original matrix. These measurements rule out that
specific exact compression on the tested states and layouts.
They leave other bases, nonlinear representations, different
label orderings and ways to skip intermediate states open.

~~~sh
rtk proxy nice -n 19 clang++ -O3 -Wall -Wextra -std=c++20 grid_parallel_rank.cpp -o grid_parallel_rank.bin
rtk proxy /usr/bin/time -l nice -n 19 ./grid_parallel_rank.bin
~~~

