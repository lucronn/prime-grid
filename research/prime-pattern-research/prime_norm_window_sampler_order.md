# Random block order with four-wise independent starts

For \(B=300\) blocks of 32,767 positions, the cutoff exponent
72,000,000 and three proof attempts, **four-wise independent**
uniform block starts and an independent uniform block order give
a gross floor above .53852237. This is the probability input to
the [staged schedule](prime_norm_window_sampler_stages.md).
Execution losses, random-tape errors and calendar overflow must
still be charged. The bounded independence is between blocks.
The calculation allows dependence among positions of a block.

## Reduction to two counts

Use the [singleton rule](prime_norm_window_sampler_walk.md).
Classify the ideal block as a win if a prime is its sole mark,
a loss if it has any other nonempty arrangement of marks, and
empty otherwise. Model a loss as consuming a failed proof attempt,
even if the actual 15-bit reply would be zero or select a prime.
This can only lower success along any fixed sequence of blocks.

Write \(f\) for the mark bound, \(\rho\) for the prime lower
bound and \(w=32767\). With the [same smooth estimate](prime_norm_window_sampler_smooth.md)
and Dirichlet GRH for the progression counts, the block has
\[
 \Pr(\mathrm{win})\ge w\rho[1-(w-1)(1+2^{-20})f]
     >p=.0034732713928624,\qquad
 \Pr(\mathrm{nonempty})\le wf<q=.011546745364444.
\]
The [replay](prime_norm_window_sampler_order.py) checks these
directions at 180-bit precision and uses the displayed decimals
as exact rationals throughout the count calculation.

On auxiliary independent tapes for the proof, turn enough wins
into losses to attain \(p\), then enough empty blocks into losses
to attain \(q\). These changes never introduce a win or save an
attempt. They preserve independence of every group of at most
\(t\) blocks because each change uses only the block itself and
its independent tape. The degraded symbols have respective
probabilities \(p,q-p,1-q\).

Let \(A,F\) be the resulting numbers of wins and losses.
Conditional on the entire symbol vector, the independent uniform
order samples the first \(k=\min(A+F,3)\) nonempty blocks as a
uniform subset. Hence the conditional chance of success is
\[
 H(a,f)=1-\binom{f}{k}/\binom{a+f}{k},
 \qquad k=\min(a+f,3).
\]
This includes an empty vector since \(\binom00=1\). The formula
does not assume exchangeability of the actual block generator.
For an implementation one can reduce a fresh independent uniform
2,304-bit integer modulo \(300!\) and unrank its permutation by
successive mixed-radix divisions. The distance to uniform is
at most \(300!/2^{2304}<2^{-262}\), at 288 random bytes. The
function giving the gross bound uses ideal order.

## Exact certificates and sharpness in the abstract model

Index the basis by \((i,j)\) with \(i+j\le t\). In increasing
total degree, then increasing \(i\), take
\[
 M_{ij}(a,f)=\binom ai\binom fj,\qquad
 m_{ij}=\binom Bi\binom{B-i}j p^i(q-p)^j .
\]
The expectation of each \(M_{ij}\) equals \(m_{ij}\). Choose
disjoint sets of named wins and losses, then use independence
only on those \(i+j\) blocks. A polynomial
\(\sum c_{ij}M_{ij}(a,f)\le H(a,f)\) on all nonnegative integer
pairs \(a+f\le B\) gives a gross lower bound \(m^\mathsf{T}c\).

For \(t=4\), use denominator 294,289,380 and the following
coefficient numerators in the stated order, one row per degree.

~~~text
-16421040
16421040   310710420
-16421040  -16421040  -355785576
13136832   -14102634   61496196   285934464
-6568416    4861845    -2853616   -45199998  -129030516
~~~

For each tested degree the replay stores the interpolation points
in the list SUPPORT. Let \(M\) have rows the basis values at those
points, and let \(h\) list their exact success values. Solve both
\(M c=h\) and \(M^\mathsf{T}u=m\) over the rationals. Verify the
polynomial inequality by integer cross-products on every one of
45,451 count pairs. For each fixed \(a\) the coefficients in
\(\binom fj\) are forward differences at zero. Updating adjacent
entries in increasing order by Pascal's identity evaluates all
\(f\) with no rounding.

The second solution has nonnegative entries summing to one and
\(u^\mathsf{T}h=m^\mathsf{T}c\). Thus it gives a distribution
on count pairs attaining the same bound. To realize a law on
symbols, draw the counts and assign the symbols to positions by
a uniform random permutation. The moment identities give product
probabilities for every specification of at most \(t\) named
wins and losses. For specified empty positions expand their
indicators as one minus the win and loss indicators, so all
ternary patterns of length at most \(t\) have product probabilities.
This proves sharpness for abstract \(t\)-wise independent symbols
with the rounded marginals. The arithmetic lines may have
additional constraints.

| Independence \(t\) | Support size | Worst gross success, rounded down |
|---:|---:|---:|
| 3 | 10 | .464499336707 |
| 4 | 15 | .538522375324 |
| 5 | 21 | .547243813180 |
| 6 | 28 | .557189386027 |
| 8 | 45 | .562643143624 |

In particular, three-wise independence alone cannot certify .50
in this model. Six-wise independence suffices for a gross .55,
and even eight-wise independence alone cannot certify .571.

## Reproduction

Discovery used small floating-point linear programs on count pairs
through total 17 or 34, then on totals through 17 together with
total 300. The objective was to maximize the polynomial expectation
subject to the pointwise inequalities. Some initial fits violated
constraints outside their search grids. Only independent full
rational checks determine the reported certificates. Exhausting
all 2,187 ternary rows of length seven verified both the random-order
formula and 36 factorial moments. The five full triangles account for
227,255 pointwise checks.

Four discovery runs took 1.67 CPU seconds and 1.99 summed wall
seconds. The directed rounding probe and two exact replays took
1.61 CPU seconds and 1.69 summed wall seconds. Combined peak RSS
was 88,080,384 bytes on one low-priority M4 thread. The exact
replay uses the stored supports and requires no optimizer.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_order.py
~~~
