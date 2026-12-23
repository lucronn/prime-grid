# Saving intermediate order witnesses for independent verification

For the [translated grid](grid_reciprocal_template.md), storing **53
residues** takes at most **2.201 GB** for one proposed prime. It lets a
second verifier check the large-modulus part of the certificate in at
most **840,635,996 modular products**. The producer spends up to
648,723,439 to make those residues. Their sum is about 1.42% below
the earlier 1,510,882,765-product bound for one complete order test.

The benefit grows when several people verify the same candidate.
A certificate with a residue for every small prime cuts verification
to 136,519,109 products and takes nearly 9 TB. All these figures
apply after locating a candidate. They count a squaring as one
product, and exclude gcds, generating and checking the small primes,
ordinary integer work, storage traffic and the locator itself.
[Earlier order tree](grid_radial_order_tree.md) · [Replay](grid_reciprocal_cuts.py)

## What to save

Let \(F=216697\), and let \(q=\prod_{i=1}^F p_i\) be the grid step
with distinct certified 512-bit prime factors. Check
\(n=1+kq,\ k\ge1,\ n<q^3\). Partition the factor list into consecutive
blocks of at most h factors, filling every block except possibly the
last. For a block of product P, save **one** residue x modulo n.

A producer can take a uniform witness a in \([1,n)\), put
\(r=a^k\bmod n\) and use \(x=r^{q/P}\bmod n\). The producer stops at
this level of the tree. For a prime n the entire list succeeds except
with probability at most \(\sum_i 1/p_i<2^{-493}\), the same as for
the full-depth tree.

The verifier checks the factor proofs and partition. For each block
compute \(v_i=x^{P/p_i}\bmod n\) for its factors. Choose the first
factor j in that block and require \(v_j^{p_j}=1\bmod n\). Include
every leaf in the single global check
\[
                 \gcd\left(n,\prod_i(v_i-1)\right)=1 .
\]
For any prime divisor of n the block's x has order dividing P, and its
order divides none of the \(P/p_i\). Thus it has order P. Every prime
divisor of n is 1 modulo each block product and hence 1 modulo q. The
argument permits independent roots for the different blocks.

A composite satisfying these checks must be \((1+uq)(1+vq)\) with
positive u,v and \(uv<q\), since \(n<q^3\). Then
\(u+v\le uv+1\le q\). Compute \(s=1+((k-1)\bmod q)\) and
\(w=(k-s)/q\). Reject when \(w>0\) and \(s^2-4w\) is a nonnegative
square. This detects precisely the remaining composite case.
[Discriminant proof](grid_circle_certified.md#an-order-test-from-the-spacing)

## Sharing exponent digits

At a node with l children, the exponents \(E_i\) are the products
outside each child. Use radix \(D=2^b\) with digits \(d_{ij}\).
All children share one stream \(x,x^D,x^{D^2},\ldots\).
If \(m_i=\lceil\operatorname{bits}(E_i)/b\rceil\), the stream costs
\(b(\max_i m_i-1)\) squarings.

Partition the children into groups of a few adjacent outputs. For a
group of size a, the mask at column j is the tuple of its a digits.
Multiply the stream value into one bucket for the entire tuple,
skipping the all-zero tuple. For coordinate i, sweep digit values
from \(D-1\) down to 1. At each value multiply into a running product
every bucket with that digit in coordinate i. Multiply the output by
the running product at each step, skipping initial empty steps. A
bucket whose digit is d therefore contributes exactly d times.

For \(m=\max_i m_i\) in the group, U occupied buckets and \(u_i\)
occupied buckets with nonzero digit i, the insertion cost is at most
\(m-U\). The read cost is at most \(u_i+D-3\) per coordinate,
because the first running product and first output use assignment.
A tuple with j nonzero digits contributes \(j-1\ge0\) to
\(\sum_i u_i-U\). Include all possible nonzero tuples to obtain the
upper bound on other products in that group.
\[
  m+a(D-1)D^{a-1}-(D^a-1)+a(D-3).
\]

For a pair of primes, the two exponents have 512 bits each. With
3-bit digits, a single pair of digits indexes at most 63 nonzero
buckets. The cost is at most 510 squares and 230 other products.
For three primes the exponents have at most 1,024 bits. With 2-bit
digits and one three-coordinate mask, the cost is at most 1,022
squares and 596 other products. Each block also needs one scalar power
to check \(x^P=1\bmod n\).

## Product counts

Define \(C(f,b_0)\) to be the bound for the complementary powers at
f leaves, each of width at most \(b_0\). At a node use two, three or
four balanced children. Try every group length up to the number of
children and each digit width with at most six bits per tuple. A
final group can be shorter. Sum the children's costs and the stream
and mask bounds above, minimizing at each node. A leaf costs zero.
For a child containing c of f leaves, its exponent width is bounded
by \((f-c)b_0\).

For a scalar exponent of w bits and a sliding window of width j,
precompute odd powers using \(2^{j-1}\) products. At most
\(\lceil w/j\rceil\) nonzero windows occur since successive starts
are at least j places apart. With the leading window assigned
directly, a bound is
\[
 S(w,j)=2^{j-1}+w-1+\lceil w/j\rceil-1 .
\]
In particular \(S(512,5)=629\). For \(b=\lceil F/h\rceil\) blocks of
actual sizes \(h_i\), the two budgets are
\[
 \begin{aligned}
 \text{creation}&= S(332192854-511F,9)+C(b,512h),\\
 \text{verification}&=\sum_i C(h_i,512)+629b+F-1 .
 \end{aligned}
\]
The last \(F-1\) multiplications form the product of differences.
The table allows 41,524,107 bytes per residue, using the full
\(n<2^{332192854}\) bound. The GB column is decimal and rounds up
to the next 0.001 GB. It prices stored block roots only. Rows can
be streamed one block at a time.

| Factors per block | Roots | GB | Creation | Verification | Combined |
|---:|---:|---:|---:|---:|---:|
| 1 | 216,697 | 8,998.150 | 1,490,118,600 | 136,519,109 | 1,626,637,709 |
| 2 | 108,349 | 4,499.096 | 1,416,210,953 | 148,545,737 | 1,564,756,690 |
| 3 | 72,233 | 2,999.411 | 1,376,407,816 | 162,522,629 | 1,538,930,445 |
| 4 | 54,175 | 2,249.569 | 1,344,101,752 | 179,208,221 | 1,523,309,973 |
| 16 | 13,544 | 562.403 | 1,203,416,919 | 293,893,281 | 1,497,310,200 |
| 64 | 3,386 | 140.601 | 1,064,223,012 | 426,580,463 | 1,490,803,475 |
| 256 | 847 | 35.171 | 925,848,999 | 563,731,685 | 1,489,580,684 |
| 1,024 | 212 | 8.804 | 787,667,587 | 701,960,850 | 1,489,628,437 |
| 4,096 | 53 | 2.201 | 648,723,439 | 840,635,996 | 1,489,359,435 |
| 16,384 | 14 | 0.582 | 531,280,868 | 976,927,840 | 1,508,208,708 |
| 216,697 | 1 | 0.042 | 246,067,684 | 1,244,268,241 | 1,490,335,925 |

For fixed block size verification uses a linear number of modular
products in F. In the ordinary model that constructs each \(x^P\)
by multiplications starting from x, each product can at most double
the largest exponent so far. Separate block checks therefore take
at least \(\sum\log_2 P=\log_2 q\ge110732167\) products. The
two- and three-prime checks approach this scale. A linear count of
products still operates on full-size residues. With a full read and
write of each dense residue, traffic grows quadratically in the
candidate bit length as \(\log_2 q\) grows proportionally.

## Scaled checks

The replay compared 792 masked powers with direct modular powers.
It generated and checked 900 certificates at smaller sizes, including
76 passing witnesses. Each result agreed with the original full-tree
check. Replacing the last residue of each passing certificate with one
caused rejection. The controls also rejected the composite examples
5,461 and 26,824,547.

The first 16 chains from the [saved factor proofs](grid_radial_seed.cert)
were checked independently of the new draw. Using their actual
512-bit outputs as exponents modulo 65,537, blocks of size 2, 3, 4,
7 and 16 took 733, 1,613, 2,657, 6,974 and 20,908 products for the
complementary powers, respectively. Every output agreed with direct
exponentiation. The full-size costs in the table are arithmetic bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_cuts.py
~~~
