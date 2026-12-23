# One subset size class gives the entire Mersenne decision

For any odd \(p\ge3\), set \(M=2^p-1\). The parity of subsets of
\(0,1,\ldots,M-1\) with
\[
      |B|=2\bmod12,\qquad \sum_{j\in B} j=1\bmod M
\]
is **one exactly when M is prime**. One pass using ordinary sums
can supply the bits at multiple exponents. With a common set of
positions, a single parity gives the XOR of the answers in any
chosen batch. All 127 reduced batches agreed with FLINT.

The row for subset size two modulo 12 has density one at a prime and
density below \(1.57\cdot10^{-16}\) at a composite in the December 20
pool, assuming the recorded depths. The difficulty is to estimate this density
after the correct cyclic reduction. Folding at even half the binary
range can give identical data on primes and composites.
[Offline replay](grid_inspector_mersenne_subset.py) ·
[Order parity and sampling](grid_inspector_mersenne_field.md) ·
[Earlier half product](cyclic_sign.md)

## The decision and the common input

For a nonempty finite set S of odd exponents at least three let
\(N=2^{\max S}-1\).
Use B in the common interval \([0,N)\), but give each position
\(j\ge M_p=2^p-1\) weight zero in the sum for p. Such positions
still count toward the size of B. In the ring with binary coefficients,
\(X^{M_p}=1,\ y^{12}=1\), form
\[
 R_p(X)=[y^2](1+y)^{N-M_p}
              \prod_{j=0}^{M_p-1}(1+yX^j).
\]
All coefficient indices refer to canonical cyclic representatives.
Then \([X^1]R_p\) is the decision for p. Taking the XOR of the
residue indicators within each B of the specified size, followed
by XOR over B, gives the corresponding [group query](grid_inspector_mersenne_packet.md).

To prove the identity, at any root a of odd order \(d\mid M_p\)
one full period of factors gives \(1+y^d\). Put \(m=M_p/d\).
The main product becomes \((1+y^d)^m\).
Both d and m are units modulo 12, with \(dm=7\bmod12\).
In the y ring
\[
 E=(1+y)^{12}=y^4+y^8=E^2=(1+y^d)^{12},
 \qquad (1+y^d)^{16}=(1+y^d)^4 .
\]
The extra factor on the left of the product is 1 or E. The possible
reduced exponents and the two readouts are as follows.

| d modulo 12 | Reduced m | \([y^2](1+y^d)^m\) | \([y^2]E(1+y^d)^m\) |
|---:|---:|---:|---:|
| 1 | 7 | 1 | 1 |
| 5 | 11 | 1 | 1 |
| 7 | 1 or 13 | 0 | 0 |
| 11 | 5 | 0 | 0 |

Thus \(R_p(a)=[d=1\bmod4]\) with either padding. Since the roots
are distinct this also proves equality of the full padded and
unpadded rows. The coefficient of X equals the sum of
\(a^{-1}R_p(a)\) over the roots, since \(M_p=1\) in the field.
At exact order d the sum of the inverses is \(\mu(d)\bmod2\).
There are \(2^{\omega(M_p)-1}\) squarefree divisors equal to one
modulo four, by toggling one prime equal to three modulo four.
The [prime-power exclusion](grid_inspector_mersenne_field.md)
finishes the proof.

One can remove the order sums entirely from the **description** of
the shared computation. Start with twelve binary polynomials, the
zeroth one equal to one and all others zero. At step j add \(X^j\)
times the preceding old lane into each lane, with lane 11 preceding
zero. At each desired prefix length \(M_p\) fold lane 2 modulo
\(X^{M_p}+1\) and read address one. The unfurled degree reaches
\(N(N-1)/2\). A separate cyclic pass per label uses only \(12M_p\)
bits of live coefficient storage and \(M_p\) simultaneous lane steps.
Even this latter route exceeds the [one-year budget](grid_inspector_mersenne_budget.md).

## Full density versus vanishing density

For \(q^e\parallel M_p,\ q=3\bmod4\), the order quotient \(M_p/d\)
has q-adic valuation v precisely when \(a^{M_p/q^i}=1\) through
\(i=v\) and fails at the next available index. Each such true
condition contributes one to the parity testing \(d=1\bmod4\).
Consequently in the cyclic ring
\[
 R_p(X)=\bigoplus_{\substack{q^e\parallel M_p\\q=3\bmod4}}
      \bigoplus_{i=1}^e \sum_{j=0}^{q^i-1}X^{j M_p/q^i}.
\]
These inner sums are exactly the condition indicators on roots.
A prime gives all ones. On a composite every nonzero address in
the support has a common divisor with \(M_p\) greater than one,
since \(M_p\) has at least two distinct prime factors. Zero also
belongs to the nonunit set. The trial-depth estimate and archive
replay in the field calculation give the density bound above.
At exponents 9, 11 and 15 the measured support sizes were 7, 23
and 187 respectively. A method for approximating a typical bit
after the exact fold could exploit the gap.

## A faster way to build the row

The field proof gives \(1+T(a)=1+H(a)+H(a^{-1})\). Hence in the
cyclic ring the same full row is
\[
 R_p(X)=1+\sum_{j=1}^{(M_p-1)/2}(X^{j^2}+X^{-j^2}).
\]
The implementation toggles two addresses at once for each j.
At p = 13 the twelve-lane calculation took 55.54 ms and this
version took 0.631 ms for an identical row. At p = 15 the
measurements were 675.21 and 2.427 ms. The fast version still
visits \(2^{p-1}-1\) squares. Retaining just one address would
save space while leaving that loop.

For the actual decision, the existing Lucas–Lehmer routine took
1.081 microseconds on average over 10,000 repetitions at p = 23.
Constructing the row there took 714,197 microseconds and gave
47 set bits. The timing compares the work to get the primality
answer by each implementation. Only one of them also builds a row.
Both calculations agreed with FLINT through p = 23, including
at p = 21 with a repeated prime factor. The direct tests use an
exponent check that skips Lucas iteration at composite exponents.

## Why a shorter period loses the distinction

For this section use the unpadded product and ordinary subset sums
before any reduction. In a binary ring with \(X^{2^{p-1}}=1\)
one has the **entire polynomial** identity
\[
 \prod_{j=0}^{2^p-2}(1+yX^j)
              =\sum_{k=0}^{2^p-1} y^k X^{-k}.
\]
Append the missing factor \(1+yX^{-1}\). Pair equal terms half a
cycle apart and square them. Repeat on the half-size problem with
variables \(y^2,X^2\) to obtain \(1+y^{2^p}\). Cancel the missing
factor as a polynomial in y before reducing y. In particular lane
2 has a zero at address one for every odd \(p\ge3\), including
all the primes.

There are much larger simultaneous collisions across different
periods. Take odd \(p'>p\) and any \(g\mid p'-p\) with \(g\le p-2\).
**All twelve lanes** agree between the two inputs modulo \(X^L+1\)
for
\[
               L=2^{p-g-1}(2^g-1).
\]
Write \(L=2^h b\) with b odd. The shorter product has at least
\(2L\) factors and the extra length \(2^{p'}-2^p\) is a multiple
of \(2L\). Every block of \(2L\) consecutive factors has the same
product C since its X powers repeat. Pair and square \(h+1\) times.
With \(u=y^{2^{h+1}},\ z=X^{2^{h+1}}\) this gives
\[
 C=\prod_{j=0}^{b-1}(1+uz^j),\qquad u^3=z^b=1,
\]
where \(h\ge1\) ensures \(u^3=1\). Directly in the cyclic ring,
\[
 C^2=\prod_j(1+u^{-1}z^{2j})
   = u^{-b}z^{b(b-1)}\prod_j(1+uz^{-2j})=y^{-2L}C
\]
because multiplication by minus two permutes indices modulo b.
The shorter product already contains C. Thus the extra blocks
only multiply it by \(y^{-(2^{p'}-2^p)}=1\), since both powers
of two equal eight modulo 12.

For the [opposite known outcomes](grid_inspector_mersenne_mix.md)
\(p=77{,}232{,}917\) and \(p'=407{,}534{,}357\), the difference is
330,301,440. There are **248 simultaneous periods** of this form,
including \(2^{11172628}(2^{66060288}-1)\), and all their divisors.
The positive exponent is in the pinned GIMPS list and the second
number is divisible by 64,390,428,407. These rows alone cannot
distinguish the two outcomes. The equality is symbolic at these sizes.

## Is a smaller size modulus enough?

If the goal is the full order indicator, 12 is minimal among fixed
periodic binary weights on subset size, even allowing the addition
of a constant function of the root for each p. Indeed for a period
r the vector of counts at order d is
\((1+y^d)^{M_p/d}\bmod(y^r+1)\). Subtract its order-one vector.
A working mask must have dot product \([d=3\bmod4]\) with each
difference. The replay exhausts all masks on the following cases.
Use the full order for prime exponents through 23, and also orders
23 and 89 at p = 11 and 47 and 178,481 at p = 23.
All periods 1 through 11 fail. This tests pointwise spectral
reconstruction. A different formula for a single coefficient may
have a shorter period.

## Rank at any balanced cut of the shared test

Suppose the individual Boolean value on each B is evaluated by a
product of binary matrices, one selected by each membership bit,
in any fixed order. The matrices can depend on the position.
Summing each pair of matrices would then contract the parity.
For \(t=\max S\) prime and \(t\ge11\) this method needs at least
**\(12N\) coordinates** at the middle cut in every such order.

Set every position before the last shorter prefix to zero, meaning
all \(j<\max_{p<t} M_p\), with an empty restriction for a singleton.
No shorter label now contributes. Each side retains at least
\((N+1)/4\) positions since the smaller exponents are at most \(t-2\).
On either side each cardinality from 12 to 23 can attain every sum
in \(\mathbf Z/N\). To see this, reserve the extra positions above
12 arbitrarily, leaving \(m\ge(N+1)/4-11\) to choose from.
Count ordered pairs of distinct remaining positions, and let A be
the sums with more than 20 such representations. Then
\[
 |A|\ge\frac{m(m-1)-20N}{m-20}>0.21N
\]
for \(N\ge2047\), since a sum has at most m representations.
Every prime divisor of N is at least \(2t+1\ge23\).
If \(6A\) were proper its stabilizer would have size at most
\(N/23\). Kneser's addition theorem would imply
\(|6A|\ge6|A|-5N/23>N\). Hence six popular sums reach the
required residual target. Choose their pairs successively. At most
ten previously used positions exclude at most 20 ordered pairs
at the final choice.

Keep one assignment for each size class and sum on each side.
The acceptance matrix on these assignments is a permutation matrix
of size \(12N\), since the other side must supply the complementary
size and sum. Any proposed matrix product factors this matrix
through the middle state. This proves the bound for individual
subset evaluation. A direct formula after summing over subsets
could have a smaller state.

## Independent checks

The reduced cyclic calculation used every odd exponent from 3
through 15. Independent enumeration in two halves reproduced the
rows for lengths 7 and 31, including padding length 7 to 31.
The shared ordinary prefix calculation matched all 60
lanes at odd exponents through 11, and there were 29 direct mixed
period comparisons. Eight variable orders at \(N=2047\), including
the natural order and six shuffles, attained every one of the
24,564 required size and sum pairs on each side after discarding
positions below 511. One low-priority M4 replay used 2.63 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_subset.py
~~~
