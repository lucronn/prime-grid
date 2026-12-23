# Adaptive signs of real matrices at the 23-answer boundary

## Protocol · 2026-12-19

Use all [unguarded row designs](prime_norm_prefix.md). Split
each uniform anchor at its middle and give away the slopes.
Allow 23 adaptive binary answers and a publicly determined
single proposal. On the inputs actually reaching a question,
try to replace its answer by a sign of a low-rank real matrix,
or a nonlinear Boolean function of several such signs. Let
the completions outside this promise have arbitrary magnitude.
Allow a small probability of a mistake anywhere along the
true transcript. Seek a ceiling below .50 for real sign rank
above 100,000 at every node. Use a finite one-inclusion graph
in place of a row packing, conditioning anew on the rectangles
of the approximating protocol.

For the reduced checks, use homogeneous signs of polynomials
of degrees 0, 1 and 2, including zeros and duplicated columns.
Test graph density on all trace subfamilies of small cubes,
orient every edge by integral assignments and verify the
leave-one-out error. Compare the exact numbers of messages
and errors on a three-answer tree on two small independent
words with a common-divisor restriction, a changed answer
and arbitrary values on unreached cells. Test nonlinear
decoding on the same rectangles. Require a failure of the
prediction rule with a deliberately wrong hidden position.
Check both ends of the physical sieve bands, all caps and
the correction coefficients by rational inequalities.

## Result

Take independent uniform anchors and fix every slope, as well
as any independent training, coins and other public data. Set
\(l=83048410\). The first party has **all** low \(l\)-bit
anchor halves, the second all high \(l\)-bit halves.
Use this same split at every node. At each true history the
answer is approximated by
\[
       f\big([M_1(x,y)>0],\ldots,[M_m(x,y)>0]\big),\qquad
       \operatorname{rank}_{\mathbb R} M_j\le d_j.
\]
Ties can instead consistently go to one. The matrices, the
ranks and the decoder may change with the public history and
fixed data. Even allowing the decoder to depend on the second
party's input works. Each matrix needs a completion of the
indicated rank to the full grid of halves. There is no bound
on its entries, margin or accuracy off the reached set. A
matrix that happens to be constant on the promised cells
can be handled as a constant. Empty histories cost nothing.

Let \(E\) be the eligible set, for example where all
[common-divisor prechecks](prime_norm_prefix_rank.md) pass.
Let \(\eta\) be the probability that an eligible draw sees
**any** incorrect decoded answer on its actual path. The
sum of the individual reached-error probabilities suffices.
An aborted draw earns no success. The following alternatives
each give an upper bound of **\(.49383221+\eta\)** on the
unconditional probability of an eligible prime proposal.

| Per answer | Rank allowance per node | Simulated public bits over 23 answers |
|---|---:|---:|
| One real sign | 108,690 | 29,998,463 |
| Arbitrary Boolean function of up to 256 signs | 65,000 total | 29,900,023 |
| Arbitrary Boolean function of up to 32,768 signs | 48,300 total | 29,994,323 |

Thus even \(\eta=.005\) keeps the ceiling below .499. For
resampling after common-divisor rejection, average over
the original slope law before dividing by the acceptance
probability, above \(1-1.20\cdot10^{-7}\) for the schedules
with wheel through \(2^{25}\). The bound prices all such
selectors at zero computation and grants success at a prime
before proof and replay. It uses neither independence of
prime labels nor a hypothesis on their density.

An unrestricted nonlinear function of a single **real value**
lies outside the result. The rank-one value
\(2^{\operatorname{index}(x)}3^{\operatorname{index}(y)}\)
already distinguishes every pair of finite inputs. The
restrictions here are on the binary tests that intervene and
the public determination of the proposed slot.

## One-inclusion simulation

The following proof uses the
[one-inclusion graph](https://doi.org/10.1006/inco.1994.1097)
with an elementary edge count. The row signs of a rank-\(d\)
matrix have VC dimension at most \(d\). In a factorization
by \(d\)-vectors, any \(d+1\) column vectors have a nonzero
linear dependence. Reverse its sign to have a positive
coefficient and demand a strictly positive inner product on
the positive coefficients, a nonpositive one on the negative
coefficients. Taking the linear combination is contradictory.
Reverse the strict signs if the tie rule is reversed.
Consequently the same numerical allowances hold with
\(d_i\) bounding the VC dimensions of the completed binary
row families directly, even without a real factorization.

For a family \(F\) of binary traces on \(h\) positions of
VC dimension at most \(d\), its graph joins words differing
in one position. It has at most \(d|F|\) edges. Indeed take
the union \(U\) and intersection \(I\) of the two projections
at the last bit. Their dimensions are at most \(d,d-1\).
Of the edges in the two slices, each is counted in the union
and those counted twice also occur in the intersection.
The last coordinate adds \(|I|\) edges. Induction gives
\(d|U|+(d-1)|I|+|I|=d|F|\), with the empty and constant
cases immediate. The argument applies to every subfamily.
Each edge can therefore be assigned to one of its endpoints
with capacity \(d\) per vertex, by Hall's theorem applied to
the edges and \(d\) copies of each vertex. Orient out of the
assigned endpoint. With all but one bit supplied, predict
the unique extension or the head of the ambiguous edge.
Each possible true trace has at most \(d\) wrong predictions
over the \(h\) possible hidden positions.

At a nonempty rectangle of the simulated public transcript,
use the uniform laws on its two sides. For one sign let
\(h=1024\cdot 2^j d\), where the number of signs is at most
\(2^j\) and \(d\ge1\). Draw \(h-1\) independent uniform
columns of this **current rectangle**, with replacement.
The first party publicly sends its trace on these columns.
Insert the second party's actual column at a uniformly random
one of the \(h\) positions. The second party constructs the
graph on the resulting ordered column list and all rows of
the rectangle. Choose its orientation by a fixed rule using
only that graph, independent of which position is hidden.
Predict the missing bit. The full column list is iid uniform
and independent of the hidden position, conditional even on
the actual row. Hence the probability of disagreement with
the sign is at most \(d/h\). Repeated columns are harmless.

For the message length, the same union and intersection
recursion gives the Sauer bound
\[
   \#\{\text{traces}\}\le \sum_{i=0}^d\binom{h-1}i
     \le (e(h-1)/d)^d<2^{(12+j)d}.
\]
The middle inequality follows by weighting the binomial
sum with powers of \(d/(h-1)\). Send the index in any
public ordering, using \((12+j)d\) bits. Use the original
rectangle for all component signs of the question, then
publish just the decoded answer. A union bound costs
\(1/1024\) error per question. The path charge is
\[
         \sum_{\text{questions}}\left(1+(12+j)\sum_i d_i\right).
\]
The listed budgets can also be shared unevenly, up to a total
of \(29,999,808\) on every path. Truncate a simulated path
before exceeding this limit if it is available only along
eligible true paths. Truncation cannot happen first on a
matching eligible transcript.

The sent trace indices depend only on the first party's
data and the public information. The decoded bit depends
only on the second party's data and the public history.
After fixing all previous random choices, conditioning on
these messages again gives a uniform rectangle. Apply the
per-question bound on each such rectangle with fresh coins.
A first discrepancy on an eligible path is either a true
decoded-answer error or a simulation error. This argument
only conditions on the simulation history, never additionally
on eligibility or correctness so far. Over all depths the
total debit is at most \(\eta+23/1024\). Values that would
be queried only after a first discrepancy are immaterial.

## Numerical ceiling on the simulation

For completeness, use the [corrected sieve](prime_selector_correction.md)
with no free remainder queries and just one proposed slot.
Put
\[
 a=7500000,\quad c=4a-192,\quad
 z=\left\lfloor\frac{(l-2a-64)a}{2(a+6)}\right\rfloor
       =34024145,\qquad X=2^a,\quad Z=2^z .
\]
In the normalization of that proof the nonnegative square
\(T\) has mean coefficient one and value \(G\) at every
prime label. For \(X<p\le X^2\), the negative coefficients
\(-\lambda_p\) have total absolute value below .72.
Use dependent rounding with marginals \(5\lambda_p\)
and add
\[
     \frac15\,E_B\prod_{p\in B}p[\,p\mid N\,] .
\]
The same two-coordinate rounding preserves all marginals
and bounds joint inclusion probabilities by their products.
Now \(|B|\le\lceil5(.72)\rceil=4\), so the correction
denominators are at most \(X^8\le Z^2\). It cancels all
the indicated prime coefficients and raises the constant
to \(6/5\). All nonconstant denominators exceed \(X^2\).
The bound \(64^{\omega(q)}/q\le q^{-1+6/a}\) still holds
since the higher-order correction factors only decreased.

Every selected label at fixed slope has the form
\(C+m_0(x_i+2^l y_i)\) on its chosen anchor, with \(m_0\)
supported on primes through the wheel cutoff. Thus both
coefficients are units at every retained denominator. Freeze
the other coordinates of a leaf rectangle, apply the two
large sieves on the selected anchor halves, then average by
Cauchy–Schwarz. For the band \(2^b<q\le2^{b+1}\) this gives
the bound (6) of the corrected sieve with no remainder cost.
Summing the square roots of leaf masses costs at most
\(2^{c/2}\), including the choice of **which** anchor. For
\(2a\le b\le2z-1\) the log-base-two error per band is at most
\[
    2+c/2-b(1-6/a)+\max(0,2b+3-l).
\]
This convex function has maximum at most \(-82\) at the
endpoints. All \(2z\) bands together cost below \(2^{-54}\).
Fix the simulation coins for this argument and then average.
The prime probability of the simulated protocol is bounded by
\[
 \left(6/5+2^{-54}\right)
 \frac{1.782\,a}{z}
 \exp\!\left(\frac{1.41}{a\log2}+3\cdot2^{-42}+2^{-60}\right)
 <.47137127 .
\]
The cuts and the sign models are mathematical descriptions
of permissible information. Enumerating the graph or the
sieve is not part of the proposed search.

## Replay

Run `python3 -B prime_norm_prefix_sign.py`. The
[replay](prime_norm_prefix_sign.py) checks all 255 nonempty
trace families on three positions, 768 edge assignments
and 90 polynomial traces. The two-input example uses
\(0\le x<7,\ 0\le y<6\), eligibility
\(\gcd(127+480(x+7y),77)=1\), XOR of two signs per answer
and one changed true answer. It checks 55,232 held-out
positions, with 28 disagreements when testing errors at
the wrong index. For one fixed set of public draws all
42 cells appeared once in 26 leaves. Nine were ineligible,
28 had matching eligible transcripts, one first diverged
at the changed answer and four first diverged in simulation.
There were 36 cell visits outside the eligible true paths.
These counts check conditioning and the prediction rule.
The physical probability bound averages the simulation coins.

The rational checks give endpoint exponents \(-82\) and
\(-157.5613688\), with upper bound .493832204875 before
the true model error. The M4 run used .07 CPU seconds,
.10 wall seconds and 17,629,184 bytes peak RSS. No physical
row or sign model was evaluated.

