# A signed reverse scan for the seven cubic prefix fields

## Protocol · December 23, 2026

The [five-field output](gfn_discovery_trit_coset.md) uses seven
nonrotation input fields. A preliminary integer pilot suggested
that starting each dot with the preceding suffix could remove
the explicit prefix additions. It also suggested that mixing the
two raw squares at half scale could keep the octets in range.
This protocol precedes the independent source replay. It uses
public arithmetic fixtures only.

1. Check every width-eight prefix field and each width-four field
   with a root of order \(2n/D\), \(n=2^{21}\). Start from the
   full signed 32-bit input range and apply one plain fold.
   Bound every signed operand, accumulator, reduction numerator,
   correction and first sibling join, including the weighted arm.
   Check the small field's remaining inverse correction count.
2. Run both archived radices with both signs of root powers 3
   and 31. Use all sign corners at the folded radius, 128 seeded
   dense draws per case and explicit raw fold endpoints. Compare
   with an ordered cube in the original variable and check
   multiplication by \(B-X\) after decoding the scale. Verify
   both sibling joins as residues. Require every interval and
   comparison to pass.
3. Require a missing correction to fail on each nonzero test with
   nonzero correction. Check that the octet parity bias matters on
   each large field. As a range control try the full-scale octet
   mix on the same folded inputs. Reject any schedule with an
   uncertified narrowing even if its sampled residues agree.
4. Compare local operations with the [coset tariff](gfn_discovery_trit_coset_price.py).
   Keep a variant only if it costs less under explicit assumptions.
   Identify additional shifts, input folds, reduction costs and
   dependencies before assigning any timing benefit. One low-priority
   host thread, no VM, GPU, new candidate outcomes or campaign run.

## Replay result

All eleven supported field and width combinations passed the
[signed replay](gfn_discovery_trit_reverse.py). On 27,800 children
it checked 201,408 output coefficients against ordered convolution,
then 27,800 sibling joins including the plain fold or inverse
root multiplication. The test rejected 27,712 omitted corrections,
27,712 lost suffixes and 13,028 dropped parity biases. Every group
contains eight zero children. Omitting the bias had an effect
on each of the six large fields.

The six fixed primes are 1,103,626,241, 1,102,053,377,
1,099,431,937, 1,095,761,921, 1,092,616,193 and 1,091,043,329.
The second, fourth and fifth also admit quartets. The seventh
prefix field, 576,716,801, admits both widths.

## A reverse division

Work modulo q with \(X^D=\beta\). Multiply input coefficient i by
\(B^i\) and cube using the wrapped root \(\beta/B^D\). For unweighted
cube coefficients \(c_i\), let \(u_i=B^ic_i/(\lambda R^2)\),
where \(R=2^{32}\) and \(\lambda=2\) on the fixed octets and 1
elsewhere. Define

\[
 t_i=\sum_{j>i}u_j,\qquad C=\frac{B^D}{B^D-\beta}\sum_{j=0}^{D-1}u_j,
 \qquad y_i=C-t_i .
\]

The highest coefficient is C. Set \(z_i=\lambda R^2 B^{-i-1}y_i\).
For \(i>0\), \(Bz_i-z_{i-1}=c_i\), and the choice of C gives
\(Bz_0-\beta z_{D-1}=c_0\). The required inverse scale for the
[coset carry](gfn_discovery_trit_coset.md) includes one further
factor \(1/(S/q)\). The replay applies it and undoes that factor
to compare with the ordered cube. The usual full inverse transform
also needs its common normalization.

Write \(Y=X^2\) and the preweighted input as \(U(Y)+XV(Y)\).
Let P and T be raw square accumulators for \(U^2\) and \(YV^2\)
at the twisted root. The second pair of products uses U with
\(P+3T\), V with \(3P+T\). Both stages contribute one Montgomery
factor \(1/R\). The same wrapped inputs serve both products.
The small field finishes P and T first, then mixes in signed
words. The fixed quartets mix the raw squares with three wide
adds and finish each mixture. Fixed octets use the following
half-scale version.

## Half-scale signed finish

For each raw pair form \(G=P+T\), \(b=(G\bmod 2)(q-1)/2\) and
\(v=\lfloor G/2\rfloor+T\) or \(\lfloor G/2\rfloor+P\). Extract
b by AND with the sign-extended low bit of G. Then
\(2(v-b)=G+2T-(G\bmod 2)q\) or its counterpart with P.
Take the signed low word

\[
 k=\operatorname{signedLow}_{32}\big(v(2-q)-b\big).
\]

Every field has \(2R\mid(q-1)^2\). Thus \(2-q\) is the inverse
of q modulo R and \(b(2-q)\equiv b\bmod R\). The low word of
\(v-qk\) equals b. Its signed high word is exactly
\((v-b-qk)/R\). A low multiply-add with addend \(-b\) and the
high half of a signed wide multiply-add suffice. Independent
high-word subtraction can lose a borrow. The code checks the
low word, the exact equality and both modular mixture identities.
Restoring the factor two in the inverse constants cancels this
half scale.

## Word ranges and suffixes

Use \(L=2^{31}\), \(K=2^{30}\) on the fixed fields and
\(2^{29}\) on the small field. For signed input z the plain fold
subtracts \(jq\), with \(j=((z\gg(\log_2 K-1))+1)\gg1\) using
arithmetic shifts. All shifts and the intervening add fit signed
32 bits. Use low-word arithmetic for the product and subtraction.
The [fold bound](gfn_discovery_trit_narrow.md#correction-counts-and-terminal-work)
agrees with clipping every bin on the signed input range. Let H
be this full folded radius. For an absolute sum A, each unshifted
Montgomery numerator has magnitude at most \(A+qL\). Require
this below \(2^{63}\) and put \(F(A)=\lfloor(A+qL)/R\rfloor\).
For the biased finish, include the extra \(b\le\lfloor q/2\rfloor\)
in A to bound the exact divisible numerator. Using the unsigned
low word of v keeps the product before extracting k within
signed 64 bits.

For \(m=D/2\) and \(W=F(H\lfloor q/2\rfloor)\), coefficient h of P
has radius \(H((h+1)H+(m-h-1)W)\). For T the count of unwrapped
terms drops from \(h+1\) to h. The ordered counts include doubled
cross terms. The mixed dot with radii \(a_j\) has bound
\(H\sum_{j\le h}a_j+W\sum_{j>h}a_j\). These absolute sums also
bound every partial accumulation. The script checks the raw
square sums, all mixing arithmetic and each subsequent finish
against the signed limits.

* Octets start the next raw dot at \(Rt\) using the preceding
  folded suffix t. The new finish represents the dot divided by R
  plus t. The first seven finishes are folded and the final one
  feeds C directly. Each sibling pair forms both folded corrections
  from \(C_+\pm C_-\). Each joined coefficient combines the
  corresponding correction with two signed folded suffixes and
  has magnitude at most \(3H\). Keeping the full-scale fixed
  octet mix would fail the numerator interval on all fixed fields
  except 1,091,043,329. The failed interval leaves the actual
  reachability of overflow open.
* Quartets retain the unmodified 64-bit suffix across all dots.
  Each intermediate finish reads the accumulator without changing
  it. For fixed primes fold C and the three differences \(C-t_i\)
  for \(i<3\). The largest pre-fold difference is 2,140,678,376.
  At 576,716,801 fold only \(t_0,t_1\), then subtract each suffix
  from C. The small-field schedule keeps the larger first join
  inside the signed limit.

| Maximum certified magnitude | Fixed 8 | Fixed 4 | Small 8 | Small 4 |
| --- | ---: | ---: | ---: | ---: |
| Input H | 596,639,746 | 593,494,018 | 427,819,012 | 427,819,012 |
| Mixed word | 1,248,037,393 | 1,239,689,609 | 1,824,239,672 | 1,483,321,395 |
| Second-stage finish numerator | 7,996,908,113,036,083,362 | 8,268,273,446,363,608,668 | 6,084,478,998,645,904,344 | 5,875,902,053,756,826,544 |
| Finished suffix or total | 1,861,925,263 | 1,925,107,428 | 1,416,653,161 | 1,368,090,057 |
| C | 791,031,423 | 798,010,075 | 383,470,612 | 380,210,149 |
| Sibling join | 1,789,919,238 | 1,186,988,036 | 1,283,457,036 | 1,919,358,054 |
| After plain fold or inverse root | 781,780,161 | 703,312,385 | 374,528,001 | 427,819,012 |

In every case twice the last radius is at most
\(\lceil3q/2\rceil\), preserving the original start for the
remaining inverse correction schedule. The checks end at that
interface. The other transform layers, device lowering and the
complete carry remain separate tests.

## Local cost and cutoff

Use a half unit per narrow add or mask AND, a unit per wide add
or plain fold, free shifts and the same two-product charge per
finish on both sides. Keep the existing correction product and
sibling butterfly charges, including the join with zero tails.
The original prefix has \(2D-1\) additions and D folds. Octets
use D adds per child including its share of the two sibling
corrections and D folds, plus four mask operations on fixed
fields. Quartets use three adds and either four or two folds.

| Field and width | Saving per coefficient |
| --- | ---: |
| Fixed 8 | 3/16 |
| Fixed 4 | 1/2 |
| Small 8 | 7/16 |
| Small 4 | 1 |

Across the seven fields this gives 1.5625 units per trit for
all octets and 3.0625 when every supported quartet is used,
relative to the original tariff at those same widths. Each
figure assumes both terminals receive the same folded inputs.
An additional input fold per word on this side alone costs
seven units. The fixed octet margin disappears at 3/16 of
extra work per word for the shifts, masks or wide finishes.
A native comparison needs to charge that work, the dependency
through all eight dots, registers and load traffic before
crediting the method with a speedup.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_trit_reverse.py
~~~

The final replay used 3.49 CPU / 3.50 wall seconds, peak RSS
78,036,992 bytes on a single low-priority host thread. Earlier
pilots and the first source replay were additional. No GPU or
paid compute was used.
