# Evaluating a dyadic divisor box at one phase

## Protocol · 2026-12-18

Use the [trailing-bit selector](quadratic_line_radius_orientation.md)
and the [box polynomial](quadratic_line_radius_boxes.md). Seek an
exact evaluation of the whole box polynomial at one supplied phase
without a loop over either full side of a large rectangle. Exchange
the two progressions before splitting into short blocks. Require a
sum of square-root block costs bounded by a constant times \(\sqrt X\)
plus the number of box progressions. Include the trivial phase,
singular geometric sums, short cycles and incomplete final blocks.

* For \(X=2^a,\ a=3,4,5\) test all \(2X^2-1\) phases, grouping
  only by binary Frobenius. Compare every rectangle at each orbit
  representative with a literal product sum, then every completed
  polynomial value with the direct binary coefficients. Check the
  fixed-phase product with the actual 32-bit tags on every odd
  \(w\le\sqrt{X-2}\) using all positive odd slopes. Require exact
  agreement with direct divisor selection and a lower bound on the
  number of live phase products. These are arithmetic controls,
  including heights below the selector theorem's \(a\ge5\).
* In the 511-cycle test the rectangle with sides \(7+16i,1+2j\)
  at orders 1, 7, 73 and 511, with short lengths 3, 7, 17, 49
  and 64 and long lengths twice the short length plus one or two.
  Include a simple pole, repeated phases, a nonempty tail and odd
  long length. Require errors from dropping the derivative term
  or the final incomplete block. Use exact product and remainder
  trees on the small polynomials.
* Count the surviving orbits of the **actual** summed polynomial
  times the slope mask before orbit traces. Price both a single
  phase and the explicit sweep, including operands and input
  generation. One low-priority CPU thread, no target powers, new
  prediction labels, GPU or cloud.

## The sum for one supplied phase

Put \(a=166096417,\ X=2^a,\ h=2a+1,\ M=2^h-1=2X^2-1\).
Over the binary field set
\[
 P(z)=\sum_{j=1}^{2a-1}\ \sum_{\substack{2^j\le d<2^{j+1}\\d\in D}}
                \ \sum_{\substack{0<e<2^{2a-j}\\ e\ {\rm odd}}}z^{de},
 \qquad D=\{2^\lambda(4i+1)\pm1:\lambda\ge2,\ i\ge0\}.
\]
Every product is less than \(M\) by multiplying the two largest
allowed integers in each box. Every positive odd product below
\(X^2\) with \(d\in D\) occurs for its unique \(j\), since
\(e<X^2/d\le2^{2a-j}\). The [orientation proof](quadratic_line_radius_orientation.md)
identifies \([z^{N_t}]P\) with the ordinary half-divisor bit at
all the target labels. Include the stated content sign if the
odd-coordinate bit is requested on imprimitive input. For prime
discovery the whole batch with \((A,u)>1\) can be discarded.

For \(j=1\) there is just \(d=3\). At \(j\ge2\) use the two
singletons \(2^j+1,2^{j+1}-1\), then for \(2\le\lambda\le j-2\)
take the two progressions
\[
 d=2^j+2^\lambda\pm1+2^{\lambda+2}i,
 \qquad 0\le i<2^{j-\lambda-2}.
\]
This follows by grouping the defining centers \(2^\lambda(4i+1)\)
inside the dyadic interval. The neighboring centers of valuation
\(j-1\) lie outside. The signs have different residues modulo four
and each odd part determines its valuation uniquely. In particular
there are \(2^{j-2}\) selected \(d\)'s for \(j\ge3\). A literal
construction before cancellation uses \(hX^2/8\) products, including
both short initial bands.

### Exchange the two progressions first

For **each** of these progressions paired with the odd \(e\)'s,
call the shorter side \(a_0+p i,\ 0\le i<K\) and the longer one
\(b_0+q j,\ 0\le j<T\). Both steps are powers of two, allowing
step one at singletons. For a supplied phase \(\zeta^M=1\) put
\[
 c=\zeta^{a_0 b_0},\quad r=\zeta^{p b_0},\quad
 v=\zeta^{a_0q},\quad w=\zeta^{pq}.
\]
The rectangle sum is
\[
 c\sum_{i<K} r^i G_T(vw^i),\qquad
 G_T(y)=\sum_{j<T}y^j=
 \begin{cases}
 (1+y^T)/(1+y),&y\ne1,\\
 T\bmod2,&y=1.
 \end{cases}
\]
Here \(T\) is a power of two, so \(y^T\) is a Frobenius power.
The same evaluation works at other positive lengths.

Put \(s=\lceil\sqrt K\rceil,\ g=\lfloor K/s\rfloor\). Use a
single geometric sum if \(K=1\). Otherwise compute \(1,w,\ldots,
w^{s-1}\). If a positive power in this list first returns to one
at \(l\), then \(l\) is also the order of \(\zeta\), since \(pq\)
is a power of two and the order is odd. Hence \(r^l=1\).
Pairs of cycles cancel in characteristic two. Directly evaluate
just \(K\bmod 2l\) terms. This handles the trivial phase as well.

### Two numerators on one product tree

In the remaining case the following denominator has simple roots.
Build three polynomials by combining fractions up a binary tree,
using one denominator for both numerators at every node.
\[
 D_s(Y)=\prod_{i<s}(1+w^iY),\qquad
 \frac{U}{D_s}=\sum_{i<s}\frac{r^i}{1+w^iY},\qquad
 \frac{V}{D_s}=\sum_{i<s}\frac{r^i w^{iT}}{1+w^iY}.
\]
For \(0\le b<g\) set \(Y_b=v w^{sb}\). The complete block starting
at \(i=sb\) contributes
\[
           c r^{sb}\,\frac{U(Y_b)+Y_b^T V(Y_b)}{D_s(Y_b)} .
\]
At a zero of the denominator the geometric polynomial identity
forces the numerator to vanish too. Divide the derivatives there,
giving the regular value before the same outer weight,
\[
          \frac{U'(Y_b)+T Y_b^{T-1}V(Y_b)+Y_b^T V'(Y_b)}
               {D_s'(Y_b)} .
\]
The middle term uses \(T\bmod2\). The actual nonsingleton dyadic
boxes have even \(T\). The odd-length control detects an error if
the same simplification is extended to arbitrary rectangles.

Evaluate all three polynomials and their derivatives at the \(g\)
points with one subproduct tree of the linear factors and six
remainder descents. Repeated evaluation points are harmless since
each descent takes a remainder, with no interpolation. The remaining
\(K-gs<s\) terms use the original geometric formula. The only
divisions at a singular point use the nonzero \(D_s'\).

### Work summed over the boxes

With fast polynomial products and remainders this costs
\(\widetilde O(s)\) field operations per rectangle. The setup
powers require \(O(a)\) operations by binary powering. Build powers
of \(r,w,w^T\) successively, and advance the giant points, their
\(T\)-th powers and weights by fixed ratios. Even charging \(O(a)\)
per input or tail power fits within the logarithmic factors. A tree
with all levels stored needs \(O(s\log(2s))\) field elements.

For fixed \(\lambda\), put \(p_0=2a-\lambda-3\). The two log lengths
are \(k=j-\lambda-2\) and \(p_0-k=2a-j-1\). For one sign,
\[
 \sum_{k=0}^{p_0}2^{\min(k,p_0-k)/2}
 \le \frac{2\cdot2^{p_0/4}}{1-2^{-1/2}}.
\]
Summing both signs and then \(\lambda\ge2\) bounds the contribution
of the unrounded square roots by
\[
 \frac{4\cdot 2^{-5/4}}{(1-2^{-1/2})(1-2^{-1/4})}\sqrt X
 <37\sqrt X .
\]
Add one per progression for rounding or a singleton, fewer than
\((2a)^2\) in all. Thus one phase can be computed with
\(\widetilde O(\sqrt X)\) field operations instead of enumerating
both sides. The replay uses ordinary small polynomial arithmetic
to test the tree identities. Its timings do not measure a
fast-polynomial implementation at the target.

At \(j=a+1,\ \lambda=2\) the two lengths are \(2^{a-3}\) and
\(2^{a-2}\). A primitive phase takes the tree branch with
\(s=2^{83048207}\). Even one streamed bit per leaf exceeds
\(2^{83048140}\) years at 320 decimal GB/s. A primitive phase
has binary degree \(h=332192835\), since no smaller positive
power of two is one modulo \(2^h-1\). One dense field element
already uses 41,524,105 bytes. The tree still requires field
setup, powers, products, remainders and recovery of the sums.

## After every rectangle has been added

Take \(A=X-1,\ m=(Lu)^2,\ N_t=A^2-Xmt^2\) at the [complete
radius](quadratic_line_radius.md). The slope mask is
\[
 K(z)=\sum_{t=1,3,\ldots,16383}\alpha^{t^2}z^{-N_t}.
\]
The sum of \(P(\zeta)K(\zeta)\) over every \(\zeta^M=1\) gives
the requested divisor word since \(M\) is odd and no positive
product reaches \(M\). This trace includes the trivial phase.

Two degree bounds survive all cancellations in \(P\) and \(K\).
Every exponent of \(P\) is odd, hence \(P(z)=zF(z)^2\) with
\(\deg F\le(M-1)/2\) in the binary field. The coefficient at
three is one by the unique pair \(d=3,e=1\). Also
\[
 z^{A^2}K(z)=
 \left(\sum_t\big(\alpha^{t^2}\big)^{1/X}z^{mt^2}\right)^X .
\]
The coefficient roots exist by the Frobenius automorphism in
the decoder field. The inner polynomial is nonzero with distinct
exponents and degree less than \(A^2/X<X\) by positivity of
the last label. Thus more than \(M/2-X>X^2/2\) phases have a
nonzero **actual product**. This uses no assumption on primes.

Each orbit under the \(2^{32}\)-power map has length at most
\(h<2^{29}\). Therefore more than \(2^{2a-30}=2^{332192804}\)
orbits have nonzero products. One bit of traffic per such orbit
exceeds \(2^{332192737}\) years. This bound is for explicitly
visiting live products before the individual orbit traces. An
orbit with nonzero products can have zero trace. Neither this
count nor the single-phase tree price bounds an implicit sum over
all roots.

The decoder need not be present in the polynomial arithmetic for
\(P\). Since \(h\) is odd, a binary basis of \(\mathbb F_{2^{32}}\)
remains independent over \(\mathbb F_{2^h}\). For each mask term
accumulate \(P(\zeta)\zeta^{-N_t}\) in the binary channels selected
by the bits of \(\alpha^{t^2}\). A binary Frobenius orbit also
forms one orbit over the decoder field since every orbit length
divides \(h\). The channel sums on each orbit therefore lie in
\(\mathbb F_2\). Recombine them as the original 32-bit word.

## Replay and decision

Run [the program](quadratic_line_radius_box_phase.py) with the
[single-thread environment](quadratic_line_supply.md), substituting
this filename. On the M4 the run used .67 CPU seconds, .69 wall
seconds and 59,801,600 bytes peak RSS. The field tables verified
each generator by exhausting all nonzero words. At the 265 orbit
representatives the replay checked 13,265 rectangle evaluations
against literal products. These included 9,171 singleton sums,
26 short cycles, 4,068 rational trees, 5,184 giant points and
18 simple poles. All 2,685 completed phase values matched direct
evaluation. All six weighted cycles agreed with the divisor
oracle on nine labels, with five nonzero words. Across those
cycles 7,277 live products formed 691 live orbits. Of these,
246 gave zero trace.

All 40 extra rectangle checks passed, including two nontrivial
short cycles and 24 simple poles. Dropping the middle derivative
term changed four sums. Omitting the final tail changed sixteen.

This improves a single-phase algorithm, with no measured discovery
enrichment or training. The [conditional .50539735 schedule](quadratic_line_radius.md)
still needs an affordable evaluator and the unverified mean.
After charging slot generation, 75 reserve days, rigorous proof
and independent replay, the available time is 17,950–20,120
seconds per batch. The projected direct cost is
455,418–683,154 T4-years. A decisive test would sum the orbit
traces before constructing the live products or the large trees.
