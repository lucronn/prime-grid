# Which prime factors cover whole blocks of the 24-bit grid?

Two prime factors can cover a block with at least two independently
varying bits on the [product grid](grid_affine_word_paircode.md).
They cover **2,958,770 distinct labels**, all inside the existing screen.
That leaves **8,301,352 unresolved** after the extended screen.
This shortcut saves zero further tests.

| Prime factor | Free bit positions, starting at zero | Largest such block | Labels divisible | Example index |
|---:|:---|---:|---:|---:|
| 786,433 | 2, 3, 4, 19 | 16 | 2,796,224 | 2 |
| 11,272,193 | 0, 3 | 4 | 195,128 | 212 |
| Both | 3 | 2 | 32,582 | 517 |

Bits outside a block's free positions stay fixed. Both factors allow
bit 3 to vary. Each example identifies one block by flipping any subset
of its free bits.

## Why the list is exhaustive

The labels have \(N_j=1+(2^{1453}u_j)^D\), with \(D=2^{17}\).
Each index bit selects one of the two integers \(a_i,b_i\) in the
product \(u_j\). If a prime q divides a label, \(2^{1453}u_j\) has
order \(2D\) modulo q, since its Dth power is \(-1\), q is odd and
\(2D\) is a power of two. Thus \(q=1\bmod 262144\).

If q divides labels at both ends of an edge in direction i, cancelling
all common factors in their Dth powers gives \(q\mid M_i\), where
\[
g_i=\gcd(a_i,b_i),\qquad M_i=(b_i/g_i)^D-(a_i/g_i)^D .
\]
Conversely, if q divides \(M_i\) and a label, flipping bit i preserves
that hit. A shared factor on three corners of a two-bit square therefore
covers the fourth. The same q would have to divide two different
\(M_i\) even when the edges occur in separate parts of the grid.

For each i the [replay](grid_affine_word_paircode_early.py) evaluates
\[
C_i=\gcd\left(M_i,\prod_{h\ne i}M_h\right).
\]
A balanced product tree passes the product outside each branch down
modulo that branch. The 24 exact gcds have 61 distinct prime factors.
The largest is 4,868,933,203. Only the two primes in the table satisfy
the order condition. The replay verifies each factorization and
independently recovers the bit positions with modular powers.

To count hits, start at \(2^{1453D}\) modulo each prime and their product.
For every bit, accumulate counts after multiplying each occupied residue
by \(a_i^D\) and \(b_i^D\) separately. The count at \(-1\) gives the
corresponding table entry. An independent check enumerates the 4,096
products in each half of the grid and matches their residues in pairs.
Both checks use the original multipliers including the common factors.

## Implications for scanning

After the existing screen, a single prime factor can cover at most two
corners of every two-bit square. It also cannot cover five consecutive
indices at a power-of-two stride. For stride \(2^s\), discard the fixed
low s bits. Among the resulting five consecutive integers, at least
three belong to the same aligned block of four. Those three would
supply edges in two directions. This leaves open hits at more widely
spaced indices and blocks covered by several distinct factors.

The replay also checks that each of the 48 input choices contains a
prime appearing exactly once in the product of all choices. Each
\(2^{1453}u_j\) therefore has a prime of valuation one. The usual
factorization of \(X^m+1\) for odd \(m>1\) cannot apply through a
perfect-power substitution, since every exponent of such a substitution
would have to divide D.

## Reproduction

The full replay used 18.9 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_early.py
~~~
