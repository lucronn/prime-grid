# Twenty-one nonlinear bits suffice to select one Mersenne candidate

Under the [December 20 independent model](grid_inspector_mersenne_budget.md),
21 binary answers are necessary and sufficient for a 50% chance
of naming a prime label. The answers can be **one parallel round
of cubic polynomials** in hit bits, or **two rounds of quadratic
polynomials**. These approaches have respective success lower
bounds of 50.3398% and 50.0891%. With 21 answers, one round of
quadratic polynomials falls short even allowing any decoder.

This saves one answer over the [adaptive parity search](grid_inspector_mersenne_packet.md)
and changes how the answers can be computed. The arithmetic below
combines exact prime indicators using one or two prefix products.
Obtaining those indicators at prize size remains open. All outputs
are candidates for independent primality confirmation.

## One coefficient vector and two short formulas

Take the \(K=2^{21}\) labels with the largest probabilities, sorted
by decreasing probability and indexed from zero. Let \(x_i\) be the
hit bit at label \(p_i\). With the [primitive series](grid_inspector_mersenne_packet.md#a-primitive-version-of-the-smaller-coefficient)
F and \(m(p)=(2^{p-5}-1)/3\), the following polynomial in s stores
these bits over the binary field.
\[
 R(s)=[z^0]F(z)\sum_{i<K}s^i z^{-m(p_i)}
     =\sum_{i<K}x_i s^i .
\]
For a local block of n indices, relabel from zero and use its R.
Let \(D=1+s+\cdots+s^{n-1}\), with multiplication truncated modulo
\(s^n\), and let \(\odot\) denote coefficientwise product. Define
\[
 Q=R\odot(DR),\qquad
 C=R+R\odot\big(D(Q+R)\big).
\]
Write \(J(V)\) for the bitwise XOR of the indices of the ones in V,
and \(P(V)\) for the XOR of its coefficients. Both are linear.
For power-of-two n the product by D is a prefix parity calculation,
using the factors \(1+s^{2^j}\) for \(0\le j<\log_2 n\).

If hit i has r earlier hits, the respective coefficients of Q and C
at i are \(1+r\) and \(1+r+\binom r2\) modulo two. Indeed Q retains
the first, third, fifth and subsequent odd-ranked hits. The inclusive
prefix of \(Q+R\) at i counts \(\binom{r+1}2\) modulo two.
Both filters vanish on every nonhit.

* **Cubic, one round.** Request the 21 bits \(J(C)\) on the whole
  block. With one, two or three hits, only the first survives.
* **Quadratic, two rounds.** Let A be the less probable half and B
  the more probable half. Request the bit \(P(Q_A)\), which is one
  exactly for hit counts one or two modulo four. Select A on one
  and B on zero. Request the 20 bits \(J(Q)\) on the selected half.
  These give the first hit of that half whenever it has one or two.

A zero index is an ordinary guess, so these procedures can name a
label even when there is no hit. Computing all of R explicitly would
already reveal the hits. The bit bounds measure the information
required from an aggregate evaluator, leaving its cost unresolved.

## Conservative probability guarantees

The [published replay](grid_inspector_mersenne_packet.md#why-21-answers-fall-short)
gives 0.509510023971 for the probability that these K labels have
a hit. Thus their total hazard \(H=\sum_i-\log(1-u_i)\) belongs to
\((0.712350,0.712351)\). The [cutoff](grid_inspector_mersenne_budget.md#selection-for-a-uniform-screening-cost)
requires \(k=2032620\) outputs to have a chance of 50%. In particular
20 binary answers can cover at most \(2^{20}<k\) labels even with
arbitrary nonlinear queries. Each of the top k probabilities exceeds
\(u=2.9867\cdot10^{-7}\).

Independently give label i a Poisson count of mean
\(-\log(1-u_i)\), marking it hit when positive. This realizes the
Bernoulli model exactly, including repeated events at one label.
A whole-block Poisson count from one through three suffices for
the cubic selector. Its probability is
\[
 e^{-H}(H+H^2/2+H^3/6)>0.503398 .
\]

Let a be the hazard of A. The most probable \(k-1\) labels have
hazard below \(\log 2\). Thus
\[
 0.313 < H-\log 2+(k-1-K/2)u \le a\le H/2<0.357.
\]
Write \(b=H-a\). For the quadratic selector, one or two Poisson
events in A suffice regardless of B. Also sufficient are zero or
three events in A and one or two events in B. With three events in A
a collision there selects A successfully, while three distinct hits
send the search to B. These disjoint events give
\[
 f(a,H)= e^{-a}(a+a^2/2)+
 e^{-H}(1+a^3/6)(b+b^2/2).
\]
For fixed a this increases in H since \(b<\sqrt2\). At
\(H=0.71235\) it is concave in a on the indicated interval.
Indeed the second derivative is
\[
 e^{-a}(-1-a+a^2/2)
 +e^{-H}\big(a(b+b^2/2)-a^2(1+b)+1+a^3/6\big)<0.
\]
The first term is below \(-0.85\) and the second below 0.59.
The two endpoint values are 0.500891145 and 0.501231669.

## Why quadratic answers need a second round

Allow any nonadaptive 21-bit vector f of polynomials of degree at
most two over the binary field, any decoding rule returning at most
one label, and any independent randomness. Fix the randomness.
Let L be all potential output labels. If \(|L|<k\), success is
at most 0.499999975521 by the cutoff. Otherwise condition on every
hit outside L. This preserves the degree bound. Write \(y_0=f(0)\)
with all remaining hits zero.

At least \(2|L|-K\) labels have exactly one decoded word, by counting
the K available words. Keep those among the top k probabilities
and discard the label decoded at \(y_0\), if any. With 2,329,787
total candidates this leaves at least
\[
 n=3k-K-1-2329787=1670920
\]
labels. Choose exactly n, writing \(c_i\) for each unique word.

For any triple of these labels denote the outputs of f when the hit
set inside L is S by \(y_S\). Vanishing of the third finite difference
gives
\[
 y_{ijk}=y_0+y_i+y_j+y_k+y_{ij}+y_{ik}+y_{jk}.
\]
Suppose all three singletons and all three pairs succeed. The singleton
words must be their unique codes, and each pair word is the unique
code of its winner. If each label wins once, \(y_{ijk}=y_0\) fails.
Otherwise the triple word is \(y_0\) plus the codes of the two-win
and zero-win labels. It can succeed only if
\(c_i+c_j+c_k=y_0\), since none of these codes equals \(y_0\).
At most \(\binom n2/3\) triples satisfy this exceptional relation,
as each pair determines at most one third code.

Thus every nonexceptional triple has a nonempty failing subset.
Charge \(u^3\) to one such subset. A failed pair absorbs at most
\(nu^3\le u^2\), and a failed singleton at most
\(\binom n2u^3\le u\), since \(nu<1\). Each failed triple receives
at most \(u^3\). These bounds are at most the respective probabilities
relative to the empty pattern in L, which are products of odds
\(u_i/(1-u_i)\). The empty pattern also fails. Its probability is
at least \(1-0.509511\). Therefore in this high-coverage case
success is at most
\[
 1-(1-0.509511)\left(1+
   \left(\binom n3-\tfrac13\binom n2\right)u^3\right)
 <0.499351 .
\]
The bounds hold after averaging over outside hits and randomness.

## Replay

The [code](grid_inspector_mersenne_groupchoice.py) uses the archived
aggregate probabilities above. It checks the primitive-series readout
against independent primality tests at seven exponents through 23,
then checks all 128 masks. It exhaustively checks both selectors on
65,536 patterns of 16 labels and runs synthetic inputs at the full
\(2^{21}\)-label width. These last checks exercise the aggregation
stage only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_groupchoice.py
~~~
