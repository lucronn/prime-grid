# How often can the proof ladder reject early?

## Protocol · 2026-12-19

Try to eliminate composites on the [dyadic
grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) by watching for zeros,
equalities and sign changes between any two half-traces
modulo the same candidate. Allow all indices from zero
to \(2^b-1\), plus a zero sentinel, even if the actual
ladder would only visit a short subsequence. Omit
identical integer comparisons. The [first reduction](prime_trace_feature.md)
gave an extremely small bound through 28 bits, using
the short quotient. Test the hypothesis that the
much larger menu after many more reductions can
reject a substantial share of the grid before a full
proof. Require a rigorous no-lost-prime rule. Retire
this use of early rejection if the probability of
even one rejection on a draw is below .001.

For a fixed nonzero signed difference or sum \(T\),
a collision needs \(N_e\mid T\). Counting all divisors
of each huge \(T\) separately incurs a high price.
Try four refinements. Use the known \(N_e=-1\bmod D\)
to stop recording a product of large prime occurrences
once the remaining part is below \(D\). Bound a large
smooth part once for the whole grid, across every
comparison, by selecting a subproduct just below \(D\).
Expand a small positive power of that subproduct over
its divisors with nonnegative weights. Compare a
chord estimate with a partial summation bound for
the resulting Euler product. Seek first \(b=1000000\)
and then \(b\ge9000000\), with at least 20 bits of
safety in the latter probability. Optimize the analytic
constants only, without fitting on labeled examples.

Check the signed order implication by direct modular
traces on all \(N=7\bmod24,\ 32\mid N+1,\ 31\le N<4096\)
with the exact two-part of \(N+1\), and all indices
\(0\le i<D/4\). Include actual composite rejections,
forbidden tautologies, prime zeros at the later proof
index and the effect of weakening the order cutoff.
For a separate small arithmetic replay, use trial
division on toy integers \(N=2^d c-1\) only,
\(5\le d\le10\), odd \(3\le c<128\), with cutoffs
\(4,8,16\) for smooth factors. Verify both branches,
repeated factors, unique completion by congruence,
the positive divisor identity, and the progression
cost for every compatible small divisor. Use exact
rational bounds for all physical constants. Price
the sequential ladder and state the scope of the
result for ranking and for pooled searches.

## Result for all indices through 11,060,000 bits

Freeze any rounded grid and sample the common anchor
uniformly. Write \(H=332192808,\ X=2^H,\ d=166094357\),
\(D=2^d,\ n=166096853,\ K=2^n\). Each slot has
\(N_e=A_e+ma=Dc_e-1\) with \(c_e\) odd,
\(3X/4<N_e<7X/8\), \(N_e=7\bmod24\), and
\(N_e=1\bmod p\) at every odd prime \(p\le1129\).
Here \(m\) has no prime divisors above 1129.

With \(b=11060000\), the probability of **any**
zero or signed collision anywhere on the grid among
\(U_i,\ 0\le i<2^b\), is **below \(2^{-20}\)**,
including comparisons not on the ladder. The result is
unconditional. Early rejection is rigorous but almost
never available on the specified draw. Even if the
remaining choices are arbitrary, adding the entire
vector of collision flags improves the probability of
a hit over supplying all-false flags by at most this
amount. Couple both procedures on the same input and
coins up to the first nontrivial collision.

Let \(U_i=(\alpha^i+\alpha^{-i})/2,\ \alpha=2+\sqrt3\),
and add a zero sentinel. Use every nonzero integer
\(T=\pm(U_i\pm U_j)\) from this menu. For a prime label,
the [order argument](prime_trace_feature.md) gives the
root order exact two-part \(D\). A zero at a positive
index forces that order to divide \(4i\). Equality up to
sign at distinct indices forces it to divide a nonzero
\(2(i\pm j)\). Both are impossible since \(2^{b+2}\le D\).
Same-index negation reduces to a zero, and \(U_0=1\).
Thus \(N_e\mid T\) is a valid composite flag.

### Recording only enough of a large product

Set \(L=12800000,\ B=2^L\). Separate the labels whose
\(B\)-smooth part, the product of all prime occurrences
at most \(B\), reaches \(D\). Count that event below
**once**, independently of the trace menu. Otherwise
the smooth part is below \(D\).

For one fixed nonzero \(T\) we have
\(\log_2|T|<2^{b+2}\) since \(\alpha<4\).
Thus the number of its prime occurrences above \(B\)
is at most \(2^{b+2}/L\), allowing multiplicities.
For a label dividing \(T\), record its large occurrences
in sorted order until their product \(V\) reaches
\(X/D\), or until all have been used. In the first
case \(N_e/V<D\) by the size of \(N_e\). In the second
the same inequality follows from the smooth-part
condition. The remaining part is the unique positive
integer below \(D\) congruent to \(-1/V\bmod D\).
Since \(13L\ge H-d\), at most 13 occurrences are needed.
Allowing padding gives fewer than
\[
              (1+2^{b+2}/L)^{13}<2^{13b}
\]
lists for this \(T\). This is a counting argument. No
large integer \(T\) or list of its prime divisors is
constructed.

Every resulting label fixes at most one anchor at a
given slot. There are fewer than \(2^{2b+4}\) menu
entries and \(2^{24}\) slots. The probability of any
collision on this branch is bounded by
\(2^{15b+28-n}=2^{-196825}\).

### A common bound for the smooth part

A prime-researcher suggested counting the smooth event
globally on the anchor progression. Use
\(\delta=5/L\) and the nonnegative multiplicative
weights \(J(1)=1\),
\(J(p^a)=p^{a\delta}-p^{(a-1)\delta}\) for \(a\ge1\).
Then \(\sum_{v\mid u}J(v)=u^\delta\) by telescoping.
For any fixed slot define
\[
        Z_e=\sum_{\substack{v\mid N_e,\ v<D\\
                       p\mid v\Rightarrow1129<p\le B}}J(v).
\]
Each eligible \(v\) is coprime to \(m\), so its chance
of dividing the label is at most
\(1/v+1/K\le(1+D/K)/v\). Expanding the product gives
\[
 \mathbb E Z_e\le(1+D/K)
     \prod_{1129<p\le B}\left(1+
                    \frac{p^\delta-1}{p-p^\delta}\right).       \tag{1}
\]
The use of differences of powers removes the cost
of an ordinary harmonic product at \(\delta=0\).

If the smooth part reaches \(D\), select a divisor
\(u\ge D\) of it minimal for divisibility. Every proper
divisor is below \(D\). Thus
\[
 Z_e\ge u^\delta-J(u)
       =u^\delta\left[1-\prod_{p\mid u}(1-p^{-\delta})\right].
\]
If a prime of \(u\) is at most \(2^{64}\), the bracket
is at least \(2^{-64\delta}>1/2\). Discard the event
that any \(2^{64}<p\le B\) has \(p^2\mid N_e\), at
whole-grid risk at most
\(2^{24}(2^{-64}+B/K)\), summing \(1/p^2+1/K\).
In the remaining case with no small prime, \(u\)
is squarefree and has at least 13 prime divisors
since \(12L<d\). Therefore the bracket is at least
\(1-(31/32)^{13}>1/4\). Markov's inequality now
charges at most \(4D^{-\delta}\mathbb E Z_e\) per slot,
outside the discarded event. This last improvement
over one divisor just below \(D\) came from a second
prime-researcher calculation.

### Pricing the product

Write \(Y=L\log2\), \(A(y)=\sum_{p\le y}\log p/p\),
and \(f(t)=(\exp(\delta t)-1)/t\) with \(f(0)=\delta\).
For \(p>1129\) we have \(p^{\delta-1}<1/1001\).
The natural log of the product in (1) is therefore
at most \(1.001\int_0^Y f(t)\,dA(e^t)\).
The [elementary binomial bound](digit_sieve.md)
gives \(A(B)\le Y+.4\). Also \(A(y)\ge\log y-5\)
for all \(y\ge1\). Indeed for \(h=\lfloor y\rfloor\)
\[
 h(\log h-1)+1\le\log(h!)\le
    h\sum_{p\le y}\frac{\log p}{p-1}
    \le h\left(A(y)+4\right),
\]
since \(\log m\le\sqrt m\) and
\(\sum_{m\ge2}2m^{-3/2}\le4\). Use \(\log y\le\log h+1/h\).
Partial summation with \(f'\ge0\) gives
\[
 \int_0^Y f(t)\,dA(e^t)
 \le\int_0^Y f(t)\,dt+5.4 f(Y)-5\delta,\qquad
 \int_0^Y f(t)\,dt=\sum_{j\ge1}\frac{(5\log2)^j}{j\,j!}.
\]
The [rational replay](prime_trace_collisions.py) bounds
the series by 11.78530 with ten terms and a geometric
tail. It bounds the full log product in bits by 17.020.
Retain 18 bits. A chord bound using just \(f(Y)A(B)\)
would cost up to 45 bits. That already suffices for
\(b=1000000,\ L=3000000\), with 56 large occurrences
and a smooth subproduct in \([D/B,D)\), for a grid
risk below \(2^{-99}\).

Combining both branches, \(D/K=2^{-2496}\) and
\(\delta d>64.8\) give the claimed bound
\[
       2^{-196825}
        +2^{24}(2^{-64}+B/K)
        +(1+D/K)2^{24+2+18-64.8}<2^{-20}.
\]
The argument tolerates any preassigned menu of fewer
than \(2^{2b+4}\) nonzero integers per slot with the
same size limit. Only the divisibility bound transfers.
A different menu needs its own proof that a hit rules
out primality.

## Controls and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_collisions.py
~~~

Among 43 small labels, 18 were prime by the exact
small sieve. The 1,424 early trace entries flagged
five composites and no primes. Including \(D/4\)
would have rejected three primes. Every prime gave
a zero at the full \((N+1)/4\) test. Checking a value
against itself with equal sign would flag every label.

The independent toy divisor panel covered 1,008
progressions, 1,089 large-product cases including
57 early truncations, and 45 minimal smooth divisors,
33 with repeated factors. The replay used power two
for the exact divisor identity. All physical inequalities
used rational upper or lower bounds. The run took
.04 M4 CPU seconds, .08 wall seconds and 25,870,336
bytes peak RSS.

The [sequential full-width price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
through 11,060,000 prefix bits is 41.106–53.395 T4
hours per label at two squares and four linear operations
per update, before comparison, storage and retry costs.
The larger neighboring index is still below \(2^b\)
since the leading fraction is at most \(7/8\). The
bound grants even the unvisited entries at zero cost.
It charges one grid draw. It does not bound a new
statistic of nonzero values, comparisons across
different moduli, or the final test.
