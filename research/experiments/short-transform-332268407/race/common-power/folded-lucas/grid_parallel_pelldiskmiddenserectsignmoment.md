# One derivative per group for an exact prime count

The [4,474,138 surviving positions](grid_parallel_pelldiskmiddenserectsignpriority.md)
split into **253 groups**. For each group one scaled derivative of
the consecutive-unit count gives the exact number of prime entries
in just 10–16 output bits. There is an equivalent weighted sum over
short gaps. Two arithmetic implementations agreed in **2,394 reduced
batches**, including cases with overlapping composite entries.

The largest group contains 35,197 positions. Determining all the
derivatives by interpolation may take up to **35,996,149,330,969**
run counts across the groups. Efficient evaluation of those counts
remains open. The interpolation bound below describes a case where
every sample is needed by a general polynomial method.

[Replay](grid_parallel_pelldiskmiddenserectsignmoment.py) ·
[Three-position rule](grid_parallel_pelldiskmiddenserectsignlocate.md) ·
[Earlier logarithmic derivative on a different family](proth_divisor_derivative.md)

## Grouping the actual addresses

Use \(K=403D=112814208,\ O=61487\cdot21523,\ M=6D=2^8 3^8\)
from the [construction](grid_parallel_pelldiskmiddenserectsign.md).
Put \(h=v_2(s)\), \(v=sq/2^h\), \(T=K+Mh\), so that
\[
             X=2^T O^D v^M,\qquad N=X^2-X+1 .
\]
Within a fixed h, group v by its residue up to sign modulo
\(2^{b-8}\), starting at \(b=10\). Increase b until every group
has size below \(2^b\). Let r be the smaller positive representative
of the two signs and take \(C=2^T O^D r^M\). Then
\(v^M=r^M\bmod 2^b\) by successive squaring. At a prime entry
\[
                 -\frac C{N-1}=\frac{r^M}{v^M(1-X)}
                            =1\bmod 2^b .
\]

A prime p dividing a composite entry has \(v_2(p-1)<112635356\)
by the [single-divisor size argument](grid_parallel_pelldiskmiddenserectsign.md#a-shorter-check-of-a-supplied-witness).
Indeed every p is one modulo 6561, so the same two complementary
multiples of 6561 would be forced if p were also one modulo
\(2^{112635356}\). Thus \(-C/(p-1)=0\bmod 2^b\). A prime entry
cannot divide any other entry, and all entries are distinct.

| h | Survivors | b | Groups | Largest group |
|---:|---:|---:|---:|---:|
| 0 | 2,237,254 | 16 | 64 | 35,197 |
| 1 | 1,117,797 | 16 | 64 | 17,643 |
| 2 | 559,458 | 15 | 32 | 17,704 |
| 3 | 279,571 | 15 | 32 | 8,888 |
| 4 | 140,784 | 14 | 16 | 8,872 |
| 5 | 68,963 | 14 | 16 | 4,371 |
| 6 | 35,368 | 13 | 8 | 4,489 |
| 7 | 17,828 | 13 | 8 | 2,290 |
| 8 | 8,201 | 12 | 4 | 2,075 |
| 9 | 4,457 | 12 | 4 | 1,124 |
| 10 | 2,225 | 11 | 2 | 1,116 |
| 11 | 1,482 | 11 | 2 | 750 |
| 13 | 750 | 10 | 1 | 750 |

## One global count

Let P be the product of all entries within a group. Write \(U_j\)
for the number of starting positions of runs of j consecutive units
on the residue cycle modulo P. Set \(U_0=P\). Each prime divisor of
P exceeds \(2^{42}\). For \(0\le j\le2^{42}\) each local cycle
excludes exactly j starting classes modulo its prime, giving
\[
 U_j=F(j-1),\qquad F(z)=\prod_{p^e\parallel P} p^{e-1}(p-1-z).
\]
The product uses distinct p, so overlaps of composite entries cause
no difficulty. The logarithmic derivative is
\[
      C\frac{F'(0)}{F(0)}
       =-\sum_{p\mid P,\ p\ {\rm prime}}\frac C{p-1}
       =\#\{\text{prime entries in this group}\}\pmod{2^b}.
\]
One reduces odd denominators by inversion. The least nonnegative
answer is exact by the choice of b.

There is also a coarser grouping. For each h split into batches of
at most 546,654 entries, giving 20 batches in total. Set \(r=1\)
so each prime gives \(a_p=-C/(p-1)=1\bmod 2^{10}\). Use
\(2a_p-a_p^2=1-(1-a_p)^2\) to obtain the count modulo \(2^{20}\).
The sum of squares is
\(C^2((F'/F)^2-F''/F)\) at zero. This variant uses two derivatives.
The replay checks the coarse group count and evaluates the
single-derivative method.

## From ordinary counts or short gaps to the derivative

Each \(p=1\bmod256\), so the degree is \(d=v_2(U_3)\) since
\(v_2(p-3)=1\). It is at most 8,045,382 per entry by the size and
trial cutoff. Thus even the largest refined group has degree at
most 283,173,310,254, and both groupings have \(d+1\le 2^{42}\).
All refined groups contain distinct entries and have \(d\ge2\).

Differentiate the Lagrange formula at the nodes \(0,1,\ldots,d\).
For \(w_j=(-1)^{j-1}\binom dj\) this gives
\[
 F'(0)=-F(0)\sum_{j=1}^d\frac1j+\sum_{j=1}^d \frac{w_j}j U_{j+1}.
\]
The first sum vanishes after scaling by \(C/F(0)\) and reducing
modulo \(2^b\), since \(v_2(j)\le41\). Put \(V=v_2(F(0))\).
When \(V<T\) the group has no primes. Otherwise the jth term needs
only the low
\[
        \max\{0,b+V-T+v_2(j)-v_2(w_j)\}
\]
bits of the run count. The replay sums the integer numerators
after aligning the powers of two and checks divisibility before
the final shift. Although b is small, V can be very large.

Alternatively let \(\gamma_l\) count cyclic gaps of length l between
successive nonunits, as in the three-position rule. Then
\[
 F'(0)=F(0)-P+
       \sum_{l=1}^d \gamma_l
       \left(\sum_{j=l}^d w_j-(l-1)\sum_{j=l}^d w_j/j\right).
\]
A gap l contributes \(\max(l-1-j,0)\) to \(U_{j+1}\). Extending
the linear term without truncation gives \(F(0)-j(P-F(0))\).
Its derivative is \(F(0)-P\), and the corrections give the two
suffix sums above. The replay uses only aggregate gap multiplicities,
obtained by second differences of the run counts.

## An interpolation limit

Suppose the inputs to an interpolation algorithm are only \(F(0)\),
an upper degree bound d and values \(F(j)\) at positive integers
\(j<2^{42}\), allowing adaptive queries. Require the scaled derivative
modulo \(2^b\) for every integral polynomial of degree at most d
with 2-adically integral scaled derivative. At r distinct positive
queries one needs \(r\ge d\) or
\[
        \sum_{e=1}^{41}\min(r,2^{42-e}-1)\ \ge\ V-T+b.
\]
Indeed the left side bounds the sum of the valuations of the query
addresses. If it is too small and \(r<d\), add
\(2^u z\prod_j(z-j)\) over those addresses. Choose \(u\ge0\)
to make the change in the scaled derivative have valuation exactly
\(b-1\). All answers agree while the requested bit changes.

A group containing a prime has \(V\ge T+8(d-1)\). If
\(d\ge2^{35}\), even taking \(r=d-1\) leaves the left side at
most \(8(d-1)-35\). Thus all d positive queries are necessary in
this interpolation model. The unknown d at prize size may be much
smaller. A method using further properties of the run polynomials
can escape the bound.

## Reduced test

For \(X=2^k a^4\) the pairs of a values at \(k=32,33,40,56\)
were respectively \((1,5),(3,9),(9,13),(9,15)\). FLINT proved
all eight corresponding entries prime. The test included zero, one
or two such entries subject to the common scale condition at 4–7
output bits. Each batch also included synthetic composite controls
assembled from two to six of 17, 29, 37, 41, 97 and 257, with
overlaps and repeated constituents. Their small valuations mimic
the valuation gap on the real grid. The supplied aggregate samples
were computed by the run product formula from these known inputs.

The truncated interpolation and exact rational gap computation
returned the correct count on all 2,394 batches with 1,767 prime
occurrences. The first method used 6,603 nonzero-width summands,
requesting up to 88 bits per summand. This tests extracting the
answer from aggregate counts. Computing those inputs on the large
grid remains the missing operation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignmoment.py
~~~
