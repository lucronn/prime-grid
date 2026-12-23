# A two-product tag with the affine index's collision guarantee

## Protocol before arithmetic controls · December 21, 2026

The [progression index](gfn_progression.cuh) uses three limb
products to give a field-valued tag. The [low-word alternative](gfn_discovery_sign_tag.md)
uses no products on full keys but can send adversarial unequal
keys to the same bucket with certainty. Test an intermediate
choice using two products. Freeze all keys independently of the
tag parameters. Require pairwise uniformity for different keys
and independent coefficient vectors for different positions.
Use the same 16 independent uniform field elements as the
progression index. Preserve the complete chain and direct check
of each possible match.

* Exhaust all distinct unordered key pairs and all parameter
  choices over fields of two and three elements. Check the
  position coefficient map separately. Reject any unequal
  output-pair counts. Exhibit a counterexample to stronger
  independence.
* Use exact integers at the signed and unsigned limits. Predict
  that the proposed \(2^{61}\) bias permits the current one-fold
  reducer through 85 bits and fails at 86. Require the corrected
  bias and a seed-translated implementation to produce the
  literal field value at every tested width through 86. Include
  limb, field, coefficient-wrap and k-chunk boundaries, fixed
  device test parameters, and a deterministic low-31 collision.
* Count widened products, wide additions, narrow additions and
  setup in the actual wave schedule. Require fewer widened tag
  products than the affine control while retaining the same
  visit and confirmation tail. Give no elapsed saving for
  source counts. Use a tiny local integer check only.

## The field law and the tail

Put \(P=2^{31}-1,\ A=2^{28},\ H=5A\). The current
[wave kernel](gfn_wave.cuh) uses canonical base-\(2^{29}\)
limbs \(x_0,x_1,x_2\), then generates \(a,b,c,d\) from
the three 21-bit chunks of k. Each coefficient is a dot
product of one of four independent uniform field rows with
\((1,k_0,k_1,k_2)\). Since \(k<2^{62}\), the chunks are
injective and any two such augmented vectors at distinct
positions have rank two. Hence the two four-coefficient
vectors are independent uniform draws. This is a statement
about a fresh 16-parameter draw after keys and positions are
fixed. The reproducible [test seed](gfn_progression_t4.py)
alone gives no tail probability.

Use the tag
\[
 h(x)=(x_0+a-H)(x_1+b-H)+cx_2+d+2^{61}\pmod P.
\]
At one position \(h(x)-h(y)\) is a constant plus
\[
 (x_1-y_1)a+(x_0-y_0)b+(x_2-y_2)c .
\]
For distinct keys some coefficient is nonzero modulo P.
Thus the difference is uniform. Given \(a,b,c\), adding d
makes \(h(y)\) uniform independently of that difference.
The two tags are independent uniform field elements.
Neither this nor the affine construction promises mutual
independence. For example varying the top limb over three
consecutive values gives three tags in arithmetic progression.

With \(M=2400^2\) ordered pairs at one position, the upper
means for unequal-key visits and false confirmations are
\[
 M\theta_{11}\simeq2812.5000000000014,\qquad
 M\theta_{31}=M/P\simeq.00268220901614,\qquad
 \theta_w=2^{-w}+(1-2^{-w})/P^2.
\]
There is one short bucket when projecting a uniform field
element to its bottom w bits. The estimates count only
accidental traffic. Equal full keys and the resulting direct
checks still need their separate charge. In any fixed band
of T masked positions, let X count unequal matches at one
position, zero at skipped positions. Since \(0\le X\le M\),
\(\operatorname{Var}X\le M E X\le M^2\theta_w\).
Position counts are pairwise independent. At risk \(\eta\)
for one band and width, the average is at most
\[
 M\theta_w+M\sqrt{\theta_w/(T\eta)} .
\]
This preserves the [existing Chebyshev and union argument](gfn_confirm_bound.md#lookup-uncertainty-with-twelve-parameters)
with 11 and 31 bits. No independence among the \(M\) pairs
is required. Apply the bound to the predetermined superset,
including the same skip decisions regardless of the tag seed.
Store every chained index, confirm each matching tag, and
replay any overflow. For sign folding, use canonical even
representatives first and charge their construction separately.

## A single reduction and an 86-bit failure

The first two centered operands range from \(-5A\) to
\(5A-3\), inside signed 32 bits. Their product lies in
\([-25A^2+15A,25A^2]\). For \(x_2<2^r\) the remaining
term \(cx_2+d\) is at most \((8A-2)2^r\). With the
original \(2^{61}=32A^2\) bias the total S is positive
and at most \(59A^2-2^{27}\) at 84 bits or
\(61A^2-2^{28}\) at 85. Both are below \(P^2\).
For \(0\le S<P^2\) the folded sum
\[
 t=(S\mathbin{\&}P)+(S\mathbin{\gg}31)
\]
is below \(2P\), fits unsigned 32 bits and is congruent to S.
One conditional subtraction of P is sufficient.

At 86 bits take \(x_0=x_1=a=b=0,\ x_2=A-1,\ c=P-1,\)
\(d=2^{29}-3\). This key is canonical for
\(q=1+(2^{62}-1)2^{24}\). The unreduced S is
4,683,743,610,317,832,191. Its fold gives 4,328,521,725.
The current unsigned sum wraps to **33,554,429** while the
correct field residue is **33,554,431**. The bias can be
replaced throughout by
\[
 K=2^{61}-2^{26}P=30A^2+2^{26}.
\]
The total then lies between \(5A^2+15A+2^{26}\) and
\(63A^2-2^{29}+2^{26}<P^2\) for every width through
86 bits. Widen the signed products before adding. The
64-bit addend \(K+d\) packs a constant high word
\(30\cdot2^{24}\) with low word \(d+2^{26}\), which fits
unsigned 32 bits.

## Moving centering to the seed constants

The direct implementation needs two coefficient subtractions
and one low-word bias addition every time an index is built.
Translate the constant entries of the a, b and d rows once
by \(-H,-H,+2^{26}\) respectively modulo P. The last row
now gives \(d'=(d+2^{26})\bmod P\). Use \(30A^2+d'\)
as the packed addend, which preserves h modulo P. The high
word is constant and the low word is just the new d row.

The a and b rows need a centered reduction. With the translated
constants, the dot product before reduction is at most
\((5\cdot2^{20}-2)(P-1)\), from the three chunk maxima.
Thus the raw fold t is below \(P+5\cdot2^{20}<2P-H\).
Subtract P when \(t\ge P-H\), using a signed result.
This gives the unique representative in \([-H,P-H)\)
congruent to the translated row, exactly \(a-H\) or \(b-H\).
Use unsigned arithmetic for the comparison and signed wide
arithmetic or a defined two's-complement conversion for the
difference. The c and d rows keep threshold P. Translation
permutes the independent seed space and requires no additional
randomness or per-position arithmetic beyond the changed
threshold. The two additions of the centered offsets to the
key limbs still occur on every tag.

## Controls and cost

The [integer replay](gfn_discovery_sign_bilinear.py) exhausted
both maps over fields of sizes 2 and 3. For each map, the 28
and 351 distinct unordered pairs with 16 and 81 seeds gave
exactly 4 and 9 occurrences of every ordered output pair.
All 21,600 boundary combinations and 1,530 canonical key
checks passed against the expanded field polynomial. Setup
used 10 parameter streams, including the device test seed
and extremal and wrap cases, at 51 k values. The 86-bit
counterexample reproduced the predicted disagreement.

The [416-thread configuration](gfn_progression.cu) constructs
one index in each thread of 13 warps. The two terminal loops
each issue 75 full warps. Count each 32-by-32 widened product
and wide accumulation once at source level. The shared setup
uses 12 products and 12 wide adds per index plus four folds.
Both field methods apply one more fold per tag. Exclude fixture
injections and count the normal path before chain traversal.

| Per position, warp operations | Wide products | Wide adds | Extra narrow adds before folding | Folds |
| --- | ---: | ---: | ---: | ---: |
| Affine | 606 | 606 | 0 | 202 |
| Two products, direct bias | 456 | 456 | 339 | 202 |
| Two products, translated seeds | 456 | 456 | 300 | 202 |
| Full key, deterministic low 31 | 0 | 0 | 0 | 0 |

The translated method saves 4,800 scalar wide products and
4,800 wide additions per join at a cost of 9,600 narrow
additions, three seed translations once per draw and packing
the constant high word. Its index including setup has 24.75%
fewer widened products. A fused wide multiply-add may execute
differently from separate arithmetic. The narrow additions
must cost less than the removed wide multiply-accumulate
per key after any packing, register and dependency penalties.
The deterministic method uses the low 29 bits and two bits
of the next limb, requiring masking, shifting and combining.
It can avoid the complete right-hand negation by subtracting
low words. All 4,800 distinct keys \(2+j2^{31}\),
\(0\le j<4800\), have the same low 31 bits, giving all
5,760,000 unequal cross-pair encounters if split into two
halves. This is a worst-case key example, independent of
how often these residues appear on the real axes.

The two-product method meets the arithmetic and traffic-law
requirements. Neither elapsed benefit nor campaign savings
have been measured. Credit **0%, 1×**. A matched comparison
would need the actual compiled kernel with signed products,
packing, setup, occupancy, chain traversal and direct checks.
This check uses no candidate labels, training, accelerator,
cloud computation, target tests or new discoveries.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_discovery_sign_bilinear.py
~~~
