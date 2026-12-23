# Sharing tensor accumulators across two prime-test outputs

## Protocol · December 23, 2026

A [single output](gfn_discovery_byte_pairs.md) of the eight-point
column transform needs at least three signed byte dot products.
That leaves open returning **two outputs from four shared sums**
with a linear field decoder. An eight-by-eight-by-sixteen T4
instruction returns two neighboring accumulators to each lane.
With two input chunks and four sums for each output pair, four
matrix instructions would replace eight on 64 results in one
direction. Test the algebra before spending for new hardware.

Use the six field primes present in every [public base](gfn_discovery_parity_grid.md).
Consider all 28 pairs of forward outputs from an eight-point
negacyclic transform, then all pairs of ordinary inverse outputs.
Check the actual signed permutations and input weights of the
staged B boundary before transferring conclusions. Allow any
invertible combination of a pair at the output, arbitrary linear
reconstruction of both answers from the same four sums and
coefficients between −128 and 128 inclusive, relaxing the signed
byte limit. Preserve four ordinary base-256 input bytes. Permit
constant bias correction. A code with output groups spanning more
than two rows requires its own accounting.

For each input word take the three differences between a byte
column multiplied by 256 and its successor. The previous two-sum
obstruction and a determinant estimate suggest a short normal
in the row span of the decoder. Its target at that word must be
at most three in absolute value. Bound its effect on all 32
input bytes. Test every possible linear combination satisfying
these inequalities, allowing different combinations per word.
Cross-check independently, including examples that should survive.
If some pairs survive, count complete pairings and investigate
whether the normal vectors for those words can coexist. Relate
the result to the existing additive work prices and the direct
four-accumulator control. A lower bound on this architecture
supplies no device timing. One low-priority M4 thread offline,
no new candidate outcomes, GPU time or reserved data.

## Result

**The physical forward and inverse each require at least five
shared sums for any pair of outputs in every mandatory field.**
This applies to the [staged column transform](gfn_family_column_middle.py)
on four ordinary input bytes with a constant bias and a linear
decoder. It allows every change of basis on the two outputs.

The first test rejects all 28 forward pairs in each field. Of the
28 inverse pairs, just (0,1), (2,3), (4,5) and (6,7) survive it
in the ordering below. A second test using an exact integer
relation rejects all four. For comparison the ordinary inverse
without the staged weights has 20 survivors and 21 complete
pairings per field after the first test. Its remaining pairs are
unresolved here.

[Python enumeration](gfn_discovery_byte_shared.py) ·
[Independent integer check](gfn_discovery_byte_shared_check.cpp) ·
[Physical matrices](gfn_discovery_byte_shared_matrix.cpp)

### A short projection for each word

Write \(B=256\), \(H=128(B+1)\). Use a field prime q from
the table below. Let M be the two chosen rows with nonzero
columns \(m_i\). Four sums and a common linear decoder would
give a rank-two matrix D of size \(2\times 4\), and for each
word i four integer columns \(v_0,\ldots,v_3\) of length four,
entries in \([-128,128]\), with
\[
 Dv_j=B^j m_i\pmod q.
\]
These equations follow by varying one byte at a time. An
invertible change of outputs can be absorbed in D.

Put \(V=[v_0,v_1,v_2,v_3]\) for this word and
\(E=[Bv_0-v_1,Bv_1-v_2,Bv_2-v_3]\). Modulo q the three
columns of E are in the kernel of D and \(v_0\) is outside it.
The column space of V is spanned by E and \(v_0\), so V has
rank at most three. With rank at most two, two independent
accumulator rows would suffice on this word, contradicting the
[one-word obstruction](gfn_discovery_byte_pairs.md). Thus V has
rank three and E has rank two over the field.

Let \(*[a,b,c]\) denote the signed vector of three-row minors
orthogonal to the three columns. All norms below are Euclidean.
Every byte column has norm at most B and every difference has
norm at most \(2H\).

* If E has rational rank three, \(n=*E/q\) is an integer vector
  by its field rank. Its norm is at most \((2H)^3/q\).
  Also \(|n\cdot v_0|=|\det V|/q\le B^4/q<4\).
* If E has rational rank two, take two independent columns
  \(d,d'\) and set \(n=*[d,d',v_0]\). It is nonzero since
  V has rank at least three. Replacing \(v_0\) by \(v_3\)
  multiplies the vector by \(B^3\), since the other terms lie
  in the span of E. Its norm is at most
  \((2H)^2 B/B^3=66,049\), and \(n\cdot v_0=0\).

In either case n is nonzero modulo q, annihilates E and lies
in the row space of D modulo q. Choose its sign so
\(k=n\cdot v_0\in\{0,1,2,3\}\). It gives a nonzero linear
combination z of the two rows of M with
\[
 z_i=k,\qquad
 |\operatorname{center}_q(B^j z_l)|\le
 T=\left\lfloor B(2H)^3/q\right\rfloor,\quad
 0\le l<8,\quad 0\le j<4.
\]
The centered residues equal the actual integer dot products
of n with all 32 byte columns because \(2T<q\). This necessary
test applies separately at every i. To run it, choose a second
column independent of \(m_i\). Its image y and k specify the
two weights uniquely. Enumerate every y whose four shifts fit
the interval, using sign symmetry only at k = 0. The first
word already rejects all the failed pairs.

### The remaining inverse pairs

The host checker uses the generated roots, layer routines and
exchange on unit inputs for all four groups. It checks isolation,
the same matrix in each group and agreement of fused and split
inverse joins on the basis inputs. The outer order on the first
group is 0, 8, 2, 10, 4, 12, 6, 14 in the lower lane. The
inner order is 0, 4, 8, 12 on each of lanes 0 and 16. A separate
root formula reproduces both matrices. With \(\rho\) the primitive
sixteenth root, the forward has columns \(j=0,4,1,5,2,6,3,7\)
and rows \(e=1,9,5,13,3,11,7,15\), with entries \(\rho^{ej}\)
on the first four rows and \(\rho^{e(j-1)}\) on the last four.

For every surviving inverse pair, the four input columns of
one lane are proportional. The other four form a second,
independent direction. Within one lane the magnitudes up to
a common field scale and signs are
\((1,1,\rho^e,\rho^e)\). Exchanging the two values or changing
a sign reduces e to 1 or 3. **Each pair needs both types**, one
per lane. The code checks these collinearities and ratios from
the generated matrices. In all six fields multiplying any of
\(k=1,2,3\) by any relevant ratio, including its inverse, violates
the four-shift test. Only \(k=0\) remains.

For any word i, n therefore annihilates its whole V over the
integers. This gives rational rank three. Divide n by the gcd
of its coordinates to obtain a primitive normal N. The gcd
is coprime to q, so N still gives a nonzero projection of the
two rows, vanishes on the anchor lane and has all 32 dot
products bounded by T. On the opposite lane its nonzero images
are, up to signs, the four centered shifts of w and of
\(\rho^e w\). Choose \(w>0\) by sign. Let m be the smallest
possible peak absolute value among these eight integers over
either type. Some byte column must then have absolute dot
product at least m. Thus \(\|N\|\ge m/B\).

### An integer relation common to all words

Each signed vector of minors from three columns of V is an
integer multiple of N since N is primitive. With alternating
signs on the omitted-column indices, call the four multipliers
\(c_j\). Expansion by cofactors gives
\[
 \sum_{j=0}^3 c_j v_j=0,\qquad
 |c_j|\le B^3/\|N\|\le B^4/m,\qquad
 \sum_{j=0}^3 c_j B^j=0\pmod q .
\]
For example, select one nonzero coordinate of N. Deleting that
row of V gives a three-row matrix whose signed kernel minors
are the \(c_j\) times that coordinate. At least one minor is
nonzero. The last congruence follows by applying D.

The bound \(C=\lfloor B^4/m\rfloor\) is less than B. The
integer sum of the digits cannot be zero, by successively
reducing modulo B. Up to sign enumerate all positive multiples
of q through \(C(1+B+B^2+B^3)\), retaining every expansion
with digits bounded by C. In each field the answer after
removing a common factor is a single tuple \((1,0,t,u)\).
The bound uses the minimum over both types and therefore
works on every word. The exact relation
\[
 v_0+t v_2+u v_3=0
\]
must hold on **all** words. Taking a dot product with the normal
of any other word preserves this equality over the integers.
Each projected four-shift list, including its partner, has to
satisfy it.

| q | T | m | C | (t, u) | Before, e = 1 / 3 | After, e = 1 / 3 |
| ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 1,103,626,241 | 66,059,793 | 47,269,223 | 90 | (−56, 66) | 27 / 24 | 0 / 0 |
| 1,102,053,377 | 66,154,075 | 38,598,655 | 111 | (−80, 66) | 27 / 20 | 0 / 1 |
| 1,099,431,937 | 66,311,810 | 34,407,936 | 124 | (−120, 66) | 22 / 31 | 0 / 0 |
| 1,095,761,921 | 66,533,907 | 38,467,841 | 111 | (80, 65) | 27 / 23 | 0 / 0 |
| 1,092,616,193 | 66,725,463 | 29,926,108 | 143 | (32, 65) | 31 / 21 | 1 / 0 |
| 1,091,043,329 | 66,821,655 | 30,147,066 | 142 | (8, 65) | 19 / 31 | 0 / 2 |

Every field loses at least one mandatory type. For that type,
a word on the opposite lane cannot have its required normal.
This excludes the last four pairs.

### Independent checks

The Python calculation intersects preimages of the allowed
interval. C++ branches on successive nearest multiples of q
in the scaled intervals. All survivor sets and interval counts
agreed. Direct loops over both weights on reduced fields agreed
with 288 anchor tests, including 112 positive cases.

For the final obstruction C++ independently excludes peaks small
enough to allow C above 130 in the first four fields or 143 in
the other two. Write \(q=1+K B^2\). At these looser bounds the
first two digits of a positive multiple \(h q\) must be h and
zero, and direct enumeration of the last digit still forces the
same primitive relation. For a positive projection x write
\(y_2=B^2 x-rq,\ y_3=B y_2-sq\). Substitution gives
\(x=Kr+us\). Enumerate \(0\le r\le(B^2+1)T/q\) and
\(|s|\le(B+1)T/q\), check all shifts and look for the absolute
centered partner in this independently built set. This gives
the last column of the table.

### Price and scope

A lane receiving four complete sums would have to return two
outputs on average in the proposed four-instruction layout.
No lane can return two from its own four sums. Keeping disjoint
pairs instead requires at least 20 accumulator columns, rounded
to 24 in groups of eight, with two input chunks. That gives at
least **six** matrix instructions. The four-instruction proposal
would require exchanging data or changing the arithmetic model.

At the [existing additive prices](gfn_discovery_byte_pairs.md#cost-consequence),
charging six tensor units, one input XOR, three high products
and four low products per direction gives 28 or 34 units total
at high-product prices one or two. The corresponding K allowances
are 21.4375 and 24.4375. The product counts here describe the
existing generic three-weight decoder. They do not bound every
possible decoder. The column count only applies to disjoint pairs.
A shared decode across larger groups, nonlinear recoding or changed
input scaling needs a fresh analysis.

Run in the [offline environment](gfn_discovery_trits.md#validation-and-resources)
with Clang C++17, assertions on, one numerical thread and the
existing column source generator.

~~~sh
nice -n 19 python -B gfn_discovery_byte_shared.py
~~~

The final M4 run used 6.61 CPU seconds, 7.60 elapsed and
128,040,960 bytes peak resident. Development and initial tests
add work. No GPU or Colab expenditure, no new candidate labels
and no device timing. This rules out one proposed optimization
and gives zero validated time saving.
