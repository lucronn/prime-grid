# Which shared Möbius calculations can recover a prime?

## Protocol · 2026-12-20

Use the [common TF25 quintic sample and two responses](prime_norm_window_jacobi.md)
at the 7,234,702-position minimum and the full two groups of
\(2^{22}\). Test the following alternatives on one low-priority
M4 thread. No search-sized draw or predictive test data.

1. Eliminate the unit indicator by summing once over the
   squarefree denominators, then try removing squarefreeness
   altogether. Compare the results to the Jacobi bit, the
   ordinary norm bit and the [power-of-two convolution](quadratic_heath.md).
   Test all labels \(7\bmod60\) through 60,000, products
   with repeated primes and proper powers. Challenge the
   net .50 crossing on the two adjacent totals by tightening
   the square-cofactor charge.
2. Do explicit large divisors cancel across slots often
   enough for a literal list? Count only surviving squarefree
   denominators of 1,024 to 105,000,000 bits for the first
   answer. A probability above .50 of exceeding a year at
   320 GB/s even for one write per denominator rules out this
   implementation. Check the gcd second moment, conditional
   lifts and repeated incidences against full small counts.
3. Give a selector the complete divisibility table up to
   a cutoff, gratis, for arbitrary processing. Include
   overlapping roots, empty cells, all wrap information
   and the rejection cost for the wheel. Try the large
   sieve with positive hits in the progression and negative
   hits in the sieve. Seek an unconditional upper bound
   below .50 even for seven nominated positions, at 34 bits
   for the minimum draw and 33 for the full draw. Check
   miniature CRT leaves and the sieve bound by enumeration.
4. At 67 bits, test the actual truncated parity and XOR
   decoder, crediting **every** prime proposal even on
   multiple hits or incorrect answers. Translate the panel
   in strides \(S\) and charge the maximum occupancy of a
   low-tag state over the translations. Re-anchor at a
   possible prime, then transfer just the boundary hits
   using the free slope. Test \(S=128,256,512\), with
   up to 880,000 boundary positions. Use isolated character
   primes above \(2^{50}\) and check all nonzero transition
   masks, including a tested prime on a boundary. Reject
   this shortcut if even free acquisition misses .50.
   Compare factorial bounds to exact miniature occupancy
   counts. Include a negative control that discards shared
   prime roots and one that treats an arbitrary initial
   state as independent.

For the physical estimates use directed arithmetic and
the existing annual reserves. Preserve the distinction
between exact arithmetic, unconditional limits on these
evaluators, conditional discovery floors and measured cost.

## Result

On the full 8,388,608 positions, the probability that the
two responses computed with a fixed common denominator
cutoff through \(2^{67}\) return a prime is **below .06281**
for every such cutoff. At exactly \(2^{67}\) it is **below
.026785**, or .023469 at 7,234,702 positions. These are
unconditional upper bounds including accidental successes.
Give the truncated sums and all subsequent work for free.
The bounds apply to the specified sampler and decoder.

For the exact sum, writing out just a middle range of its
surviving denominators once exceeds a full bandwidth-year
on over 51.89% of draws already for the first response at
minimum size. The two results leave open compressed, implicit
and differently weighted calculations.

There is a small positive correction. The cheaper ordinary
norm bit now reaches the same 7,234,702-position threshold
as the exact character bit under the existing assumptions.
This saves one position in the bound for the norm bit.

## Physical sample and actual coefficient

Use \(E=332192840=2k,\ B=2^{25}\), odd primorial \(W\)
through \(B\), and the [TF25 dyadic parameters](prime_norm_window_permutations.md).
In that notation \(H=2^{k-19}\), \(D=2^d\), \(m_0=32HW\),
\(J=2^\kappa,\ 117522239\le\kappa\le117698471\),
\(Y=m_0J\), and \(2D\mid32H\). Take a uniform \(c<m_0\)
with \(c=D-1\bmod2D\), residues \(1,2,3\) respectively
at \(3,5,7\) and units at all remaining wheel primes.
Independently draw
\[
 x_i=a+bi+2\sum_{j=2}^5 d_j i^j\bmod J,\qquad N_i=Y+c+m_0 x_i
\]
with uniform \(a\), uniform odd \(b\) and uniform \(d_j\)
modulo \(J/2\). The labels are distinct, \(7\bmod60\),
\(31\bmod96\), in \([Y,2Y)\), and admit no proper prime
powers by the [dyadic exclusion](prime_norm_window_jacobi.md).
Write \(V_R=\prod_{p\le R}(1-1/p)\). Use
\(.03240017066179<V_B<.03240017180909\)
from the [wheel calculation](prime_norm_split.md).

Let \(f(s)=[(3/s)=-1]\), additive under multiplication
of units. For any vector of binary weights \(w_i\) the
exact answer is
\[
 \bigoplus_i w_i[N_i\ {\rm prime}]
  =\bigoplus_{\substack{s\ {\rm squarefree}\\ f(s)=0}}
     \ \bigoplus_{i:s\mid N_i} w_i .                         \tag{1}
\]
Indeed the unit indicator in the window
\(2N_i/5<a<13N_i/30\) gives one term per squarefree
\(s\mid N_i\). Its parity is the floor difference
\(f(N_i/s)=1+f(s)\). This includes the term \(s=1\).
There is no endpoint approximation. Write \(M_Z(N)\)
for the right side on a single label restricted to \(s\le Z\).

### Removing the squarefree restriction

Use Dirichlet convolution in characteristic two, with
\(Z_0\) the constant one on wheel units, zero elsewhere,
and \(L=f Z_0\) by pointwise multiplication. The divisor
sum \(L*Z_0^{-1}\) is supported on prime powers, with
value \(f(p)\) on \(p^e\). This follows by differencing
the additive function over the distinct primes. At our
labels it gives (1). By [Frobenius](quadratic_heath.md),
for \(K\) a positive power of two,
\[
 L*Z_0^{*(K-1)}
   =(L*Z_0^{-1})*{\bf1}_{\text{wheel-unit }K\text{th powers}} .
\]
On these labels the left side equals \(\tau_K(N)/K\bmod2\).
A tuple of \(K\) ordered positive factors has full orbit
under cyclic rotation, since a smaller orbit would make
\(N\) a square. The sum of its first-factor bits over
the orbit is \(f(N)=1\). Thus the earlier
[rotation proof](dirichlet_lift.md) transfers. The choice
\(K=2^{24}\) is exact here since \(25K>E\). At \(K=4\)
an error needs \(q^4\mid N,\ q>B\). Over \(2^{23}\) labels
the probability of any error is below \(2^{-53}\) by
summing \(q^{-4}+(TJ)^{-1}\) through \(2^{E/4}\), where
\(T=m_0/(2DW)\) and \(TJ\ge2^{k+424}\). These identities
still require a way to evaluate a divisor sum.

At \(K=2\) dropping squarefreeness in (1) gives precisely
the ordinary norm bit. Its extra marks require \(N=p r^2\)
with \(p\) prime and \(r>B,\ (r,6)=1\). For the latter
cofactors there are two possible integers in each block of
six. A decreasing integral after the first block gives
\[
 \sum_{r>B,\ (r,6)=1} r^{-2}\le 2/B^2+1/(3B).
\]
Substitute in the [GRH cofactor calculation](prime_norm_window_permutations.md)
through \(2^{128}\), keeping the full previous error and
tail \(2^{-127}\) per slot. The debit is at most
\[
 n\left(\frac{2/B^2+1/(3B)}
 {.03240017066179(E-289)\log2}+2^{-127}\right).
\]
At the [same optimal split](prime_norm_window_jacobi.md)
this costs at most \(9.634\cdot10^{-9}\). The net floor
becomes .500000005841 at 7,234,702 and .499999979834 at
7,234,701. The exact-flag bound already excludes the
smaller totals for this credit rule. The full groups give
.52344784026. These projections require Dirichlet GRH and
timely acquisition.

## Explicit surviving denominators

Count only the set \(\mathcal S\) of squarefree wheel
units \(s\) with \(f(s)=0,\ 2^\alpha<s\le2^\beta\),
where \(\alpha=1024,\ \beta=105000000\). Set
\[
 D_i=\sum_{s\in\mathcal S,\ s\mid N_i}\log_2 s,\qquad
 M=\sum_{s\in\mathcal S}\frac{\log_2 s}{s}.
\]
This understates the number of bits in a list of full
binary denominators. The first response gives weight one
to each of the first \(n_A\) slots.

For every real \(u\ge1024\) the count through \(2^u\)
of wheel units with either prescribed sign, divided by
\(2^u\), lies within \(2^{-44}\) of \(V_B/2\).
Use the two classes modulo 12 with that sign and
Bonferroni at orders 24 and 25 over primes \(5,\ldots,B\).
Their reciprocal sum is at most \(\log(1/(3V_B))<2.34\).
The product gap is below \(2.34^{25}/25!<2^{-53}\).
There are at most \(2^{625}\) distinct squarefree products
per expansion and two rounding errors per product.
Removing repeated prime factors above \(B\) costs at most
\(1/B\) in density.

Write \(F(u)\) for the resulting count fraction before
the lower cutoff. Partial summation gives
\[
 M=\beta F(\beta)-\alpha F(\alpha)
       +\int_\alpha^\beta (u\log2-1)F(u)\,du
    \ge .005614(\beta^2-\alpha^2)-\alpha=:M_* .
\]
For a wheel unit \(g\le2^\beta,\ v=\log_2 g\), drop
restrictions on \(s/g\) except wheel survival and the
prescribed sign. The same summation gives
\[
 \sum_{s\in\mathcal S,\ g\mid s}\frac{\log_2 s}{s}
 \le \frac{A(1-v^2/\beta^2)+C}{g},\quad
 A=.005616\beta^2,\quad C=720\beta .
\]
Below \(2^{1024}\) the entire harmonic sum costs at most
711, multiplied here by at most \(\beta\). Above that
point the integral with the upper sign density contributes
at most \(A(1-v^2/\beta^2)\), with an endpoint below
\(\beta\). Including both signs gives cumulative harmonic
mass at most \(720+.02246u\) through \(2^u\).

Expand the gcd by totients, use \(\varphi(g)\le g\)
and integrate the decreasing square against this cumulative
bound. This gives
\[
 \begin{split}
 \sum_{s,t\in\mathcal S}\frac{\log_2s\log_2t}{[s,t]}
 &=\sum_g\varphi(g)
   \left(\sum_{s\in\mathcal S,\ g\mid s}\frac{\log_2s}{s}\right)^2\\
 &\le 720(A+C)^2+.02246\beta
          (8A^2/15+4AC/3+C^2)=:V .
 \end{split}                                                 \tag{2}
\]
Here \([s,t]\) denotes lcm. A label is uniform over
\(C_1J>2^{214494764}\) admissible integers, by
\(C_1J^2>2^{E+395}\) in the [sample proof](prime_norm_window_permutations.md).
For an odd wheel-coprime modulus \(q\), imposing \(q\mid N_i\)
changes the fraction from \(1/q\) by at most
\(2^{2510734}/(C_1J)\). Indeed include and exclude the
wheel primes from 11 on the progression modulo \(210D\).
The complete interval has exactly its main count before
the extra modulus, and the [wheel factor count](prime_norm_window_packets.md)
is below 2,510,734. Even \(2^{2\beta}\beta^2\) copies
cost below \(2^{-1983900}\). This controls (2) on the
actual label.

For distinct positions condition on \(c\) and their two
low words modulo \(2^{105}\). The [independent high
lifts](prime_norm_window_jacobi.md) put each conditional
mean within \(\beta 2^{\beta+105}/J<2^{-12522000}\)
of \(M\). Consequently the sum \(T_A\) of these \(D_i\)
satisfies \(\mathbb E(T_A-n_AM)^2\le n_AV+1\).
The probability of any repeated denominator in this range
is at most
\[
 \binom{2^{23}}2\sum_{2^\alpha<s\le2^\beta}
                  (1/s+2^{105}/J)^2<2^{-970}.
\]
In particular cancellation across slots does not remove
the following cost except on that event.

With \(P=320\cdot10^9\cdot8\cdot365\cdot86400\)
bits of ideal annual bandwidth, the one-sided second
moment bound gives probability at least
\[
 \frac{(n_A M_*-P)^2}{(n_A M_*-P)^2+n_AV+1}-2^{-970}
\]
of exceeding \(P\) after cancellation. Apply the squared
moment inequality to \(T_A-n_AM\) shifted by a positive
constant, using the negligible mean error above or
centering at the actual mean with the slack in \(M_*\).
At \(n_A=3483207\) this exceeds **.51898**, with
\(n_A M_*/P>2.67044\). At \(n_A=2^{22}\) it exceeds
.61184. With unit weights the corresponding lower mean
per slot is \(.011228(\beta-\alpha)-1\).
Replace \(A,C\) by \(.01123\beta,720\) and the integral
factor by \(A^2/3+AC+C^2\). At minimum size over two
trillion distinct denominators survive with probability
above .53752. These costs apply to explicit lists. A
streaming formula that computes the XOR without writing
its terms needs a separate analysis.

## A common bound for every use of a divisibility table

On an interval of a free integer word, suppose all observed
labels are affine with invertible slopes at primes in
\(B<p\le Z=2^z\). Write \(g\) for the number of labels.
At each \(p\) group equal roots together. A transcript
records either the one root hit, including every label
there, or no hit. Let \(r_p\le g\) be the number of
distinct roots. In the comparison law every root has
probability \(1/p\) and no hit has probability \(1-r_p/p\),
independently **across primes**. This keeps collisions
between labels. We may also require a prescribed wheel
with one excluded root per additional prime through \(B\).

Let \(2^h\) lower bound the original word length and allow
at most \(2^{52}\) intervals split at wrap points.
For the applications below use
\[
 R=g(z-25+.09)+30<68000000,\quad
 U=\lceil R\rceil+2^{20},\quad
 l=\lfloor(h-3U)/2\rfloor-256>0,\quad \epsilon=2^{-50}.
\]

* For any fixed score in \([0,1]\) depending on the
  transcript and wrap interval, the real mean is at most
  \(1+\epsilon\) times its comparison mean plus
  \(\epsilon\). Mix the comparison laws by interval lengths.
* Alternatively nominate one of the observed labels per
  transcript. When the nominated label is also invertible
  in slope at all primes \(p>Z\) and exceeds \(2^l\)
  throughout, the probability it is prime is at most
  \((1+\epsilon)/(V_Z l\log2)+\epsilon\).
  The same proof works if the label exceeds the largest
  prime actually used in this last sieve.

Both statements condition on the wheel when used. Its
surviving fraction must be the product of the indicated
local fractions and exceed \(1/8\) on the whole word.
There is no conditioning on new information about the
hidden word beyond that specified. A randomized decision
can first fix its independent randomness.

### Truncating products with explicit losses

By the [Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md)
the log inverse Mertens product differs from
\(\gamma+\log\log x\) by at most \(.501/\log^2 x\)
for \(x\ge B\). Integrate \(\log_2 x\) against the
log inverse product, which dominates prime weights
\(\log_2 p/p\). The endpoint errors and integral total
at most \(1.002/(25\log^2 2)<.09\). Thus
\[
                \sum_{B<p\le 2^z}\frac{\log_2 p}{p}
                         \le z-25+.09 .                      \tag{3}
\]
Wheel terms through \(B\) cost below 30 by bounding
\(\sum_{p\le B}\log_2 p/p\) by
\((\log_2 B!+\sum_{p\le B}\log_2 p)/B\).

Let \(X\) be the total bits \(\sum_p(\log_2 p)I_p\)
of a product of independent indicators of means at most
\(r_p/p\), using \(r_p=1\) on the extra wheel. Its mean
is at most \(R\). With \(\theta=2^{-14}\) and all
weights at most 67,
\[
 \mathbb E e^{\pm\theta(X-\mathbb EX)}
  \le\exp(.51\,\theta^2\,67\cdot68000000)<2^{13}.
\]
Use \(e^x-1-x\le.51x^2\) for \(|x|\le67\theta\).
The 32nd moment divided by \(2^{20\cdot32}\) is at most
\(2^{14}32!/64^{32}<2^{-59}\), by adding both signs.

The same tail bound with negligible extra error applies
to the actual hit product. Discard intervals shorter
than \(2^{h-128}\), at most \(2^{-76}\) of the mass.
Expand the 32nd power centered on the comparison mean
on each remaining interval. Every product of at most
32 centered prime indicators has the correct period
average by CRT, even with repetitions. Count at most
\(2^{67\cdot32}\) ordered tuples. Each bounded summand
has error at most twice its period divided by the length,
before weights. Thus \(2(67\cdot 2^{134})^{32}/2^{h-128}\)
suffices for the total moment error. It is below \(2^{-200}\)
here. Wheel conditioning multiplies these absolute losses
by at most eight.

### Sieve on one transcript

Fix a realized set of positive roots with product of
primes \(d\le 2^U\). In an interval of length \(L\) the
remaining variable lies on at most \(L/d+1\) consecutive
progression indices. For each nonhit prime the other
\(r_p\) classes are still forbidden, since \(d\) is a
unit there. This includes any extra wheel. For a proposed
prime add one forbidden class at each prime in
\((Z,2^l]\).

For forbidden counts \(r_p\) on this remaining list,
the [additive large sieve](https://doi.org/10.1112/S0025579300004708)
bounds the number of survivors by
\[
 \frac{L/d+1+Q^2}{G(Q)},\qquad
 G(Q)=\sum_{\substack{e\le Q\\e\ {\rm squarefree}}}
              \prod_{p\mid e}\frac{r_p}{p-r_p},
                                                               \tag{4}
\]
where only listed primes enter. To see this, use the
mean-zero function equal to \(-1\) on the forbidden
classes and \(r_p/(p-r_p)\) elsewhere. Its mean square
is \(r_p/(p-r_p)\). Products on squarefree \(e\) have
only primitive \(e\)-frequencies. Cauchy on the survivors
gives Fourier energy at least their squared count times
the corresponding summand. Sum over \(e\), including 1,
then apply the large sieve at spacing \(Q^{-2}\).

The part of \(G\) on nonhit primes through \(Z\) without
a product cutoff is \(\prod(1-r_p/p)^{-1}\). Its normalized
weights are precisely the independent product law above.
Retaining products through \(2^U\) loses a fraction below
\(2^{-59}\). In the prime-proposal case also retain
squarefree products of larger primes through \(2^l\).
Their weight obeys
\[
 \sum_{\substack{e\le2^l\\p\mid e\Rightarrow p>Z}}
     \frac{\mu^2(e)}{\varphi(e)}
 \ge\sum_{\substack{m\le2^l\\p\mid m\Rightarrow p>Z}}\frac1m
 \ge V_Z l\log2 .
\]
Group by radical for the first inequality. For the second,
decompose each integer into its small-prime and remaining
parts and bound the complete small-prime reciprocal sum
by \(1/V_Z\).

Take \(Q=2^U\) for transcript transfer, \(Q=2^{U+l}\)
for prime proposals. In either case
\(d(1+Q^2)/L\le 2^{-383}\) on the retained intervals.
The main mass of the transcript is
\(d^{-1}\prod_{\rm nonhit}(1-r_p/p)\), once for each
possible assignment of positive roots. Summing these
masses gives the wheel fraction, canceled on conditioning.
The numerator error in (4) has the same denominator,
so there is no factor for the number of transcripts.
Together the truncation and rounding losses fit in
\(\epsilon\). This is a one-sided comparison for all
bounded nonnegative scores at once.

### Application to free selection

Freeze \(b,d_2,\ldots,d_5\). The common base \(Y+c+m_0a\)
runs over a consecutive progression of step \(210D\)
before wheel restrictions at primes from 11 through \(B\).
It has \(Y/(210D)>2^{214494764}\) terms. This length is
a multiple of \(W/105\). The wheel mass is exactly
\(210V_B/48>1/8\). A slot is a fixed translate of this
base with one possible subtraction of \(Y\), so the
wrap partition has at most \(g+1\) intervals. Give the
selector the frozen coefficients, wrap interval and
entire hit table. The individual hidden base digits
are not included.

| Observed slots | Cutoff | \(l\) | One proposal upper | Seven upper |
|---:|---:|---:|---:|---:|
| 7,234,702 | \(2^{34}\) | 7,029,054 | .000008628 | .00006040 |
| 8,388,608 | \(2^{33}\) | 3,878,458 | .000015177 | .00010624 |
| 4,194,304 | \(2^{41}\) | 4,444,689 | .000016449 | .00011514 |

The last row suffices for a fixed cutoff through \(2^{41}\)
in the two-answer decoder. Allow both group tags to make
a proposal, ignoring the parity choice. Each tag by itself
uses only the corresponding group table. Their union has
probability below .00003290 of proposing a prime. For
\(2^{67}\) the whole-table exponents fail the size test.
The next argument uses far fewer observed positions.

## Does the truncated decoder actually return a prime?

Use the [two-response rule](prime_norm_window_jacobi.md).
Write \(A,B'\) for the group lengths, \(n=A+B'\).
An odd first-group parity selects the first group, even
selects the second. The proposed position in that group
is the XOR of all local positions with \(M_Z=1\), including
the possibility zero. An out-of-range tag fails. We count
any returned prime regardless of both true group counts.

### Translate, then re-anchor at a possible answer

Let \(S\) be a power of two. Compare \(m\) panels starting
at \(0,S,\ldots,u=(m-1)S\). This is a proof device.
Each panel has the original law because substitution
\(i\mapsto i+S\) is an invertible translation on polynomial
coefficients, preserving the odd slope and even higher
terms. Analyze first- and second-group success separately.
They can use different \(m\).

For a group keep a word consisting of the first-group
parity and the low \(\log_2 S\) bits of this group's tag.
In a shift by \(S\) all retained positions have unchanged
low addresses. The word changes only at the outgoing and
incoming endpoints. For the first group the boundary strips
of length \(u\) start at 0 and \(A\). For the second they
start at \(0,A,n\). The strips are disjoint as \(u\le
\min(A,B')\), and transitions use disjoint chunks in
each strip.

There are \(2S\) possible words. A nonzero binary
character of a transition uses at least \(S\) endpoints.
Indeed a nonzero address mask hits half of any \(S\)
consecutive local positions. For the first group, adding
parity complements both halves. For the second it may
complement the middle half and add the first strip. Pure
parity uses \(2S\). This holds at odd group lengths.

Fix an absolute position \(i\) in the union of this group's
translates. When that group returns \(i\), the parity and
low tag have a particular fixed value, since each shift
is a multiple of \(S\). Let the **relative** words be the
panel words XOR the initial word. Let \(L_v\) count the
number of relative words equal to \(v\). The fraction of
panels returning \(i\) from that group is at most
\(\max_v L_v/m\). This holds for every initial word,
even one chosen after all increments. Extend a boundary
position's count to all translations for this upper bound.
There are exactly \(A+u\) or \(B'+u\) positions to charge.

Now condition on \(c,x_i\) for which \(N_i\) is prime.
The slope and higher coefficients retain their uniform
law because \(a\) simply re-anchors at \(i\). Freeze the
higher coefficients and write \(b=2v+1\).
On no-wrap pieces each other endpoint \(j\) is affine
in \(v\) with slope \(2m_0(j-i)\). Here
\(0<|j-i|<2^{25}\), so all required slopes are invertible
above the wheel. At most \(1+g(n+u+1)<2^{52}\) pieces
suffice. A focal endpoint has fixed bit one and can be
removed, leaving support at least \(S-1\). Apply the
transcript bound to the maximum relative occupation with
\(h=117522238,\ z=67\), allowing the entire table through
\(2^{67}\) on these \(g\le880000\) other endpoints.
The remaining exponent \(l\) is at least 1,629,154.
This comparison uses the original quintic even when
hundreds of thousands of endpoints enter. No joint
independence of their high lifts is assumed.

### Isolated sign primes

For \(Z=2^{67}\), a prime \(2^{50}<p\le Z\) with
\(f(p)=0\) occurs only as the singleton \(s=p\) in
the truncated sum, because every other prime exceeds
\(2^{25}\). Thus its divisibility bit enters by XOR,
regardless of all smaller-prime corrections.

For a band \(e^s<p\le e^t\) used here the two positive
classes \(1,11\bmod12\) have reciprocal mass at least
\[
 H(s,t)=\tfrac12\log(t/s)
  -\frac{1/s-1/t+3/(2s^2)+1/(2t^2)}{80}.
\]
Apply [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)
to the Chebyshev sums in the two classes and integrate
against \(1/(x\log x)\). At the stated endpoints the
lower bound exceeds .14622.

On a wrap piece, two distinct endpoints \(j,l\ne i\)
have the same root at \(p\) only if
\[
            p\mid(l-i)N_j-(j-i)N_l .
\]
This integer is constant across the piece, smaller than
\(2^{E+25}\) in magnitude and nonzero since it is
\((l-j)c\bmod m_0\). For each endpoint the reciprocal
mass lost by discarding every root collision there is
at most \(880000(E+25)/(50\cdot2^{50})<.005193\).
The remaining mass exceeds .14.

In the comparison law, condition on all primes outside
the band. For a product of transition characters, let
\(w\) be the number of endpoints used after removal of
the focal position. At each band prime let \(a_p\) count
roots hit by an odd number of these endpoints. The
absolute mean of the product is bounded by
\[
 \prod_p(1-2a_p/p)
          \le \exp(-2\sum_p a_p/p)\le e^{-.28w}.
\]
The factors are positive since \(g\ll 2^{50}\). Every
retained unique root contributes once. This bound uses
independence across primes while preserving all within-prime
dependence.

### Factorial moments of the most occupied state

For \(r\) ordered times \(t_1<\cdots<t_r\), equality
of their relative words asks for zero XOR across each
of the \(r-1\) disjoint time gaps. Expand all those
constraints in binary characters. Each nontrivial
character on a gap uses at least \(S-1\) endpoints,
disjoint from the other gaps. For \(S=128,256,512\)
use \(\rho=e^{-.28(S-1)}<10^{-15}\) and
\(\pi=1/(2S)+10^{-15}\). The probability all \(r\)
words agree is at most
\(((1+(2S-1)\rho)/(2S))^{r-1}\le\pi^{r-1}\).
Consequently
\[
 \mathbb E\sum_v\binom{L_v}r\le\binom mr\pi^{r-1},
 \qquad
 \frac{\mathbb E\max_v L_v}{m}
 \le\frac1m\left(k_*+
   \frac{\binom mr\pi^{r-1}}{\binom{k_*+1}r}\right).           \tag{5}
\]
Here \(\lceil(k_*+2)/2\rceil\le r\le k_*+1\).
For an occupancy above \(k_*\) the first excess unit costs
\(\binom{k_*+1}r\), and each further increment costs at
least as much by Pascal's identity. The replay checks
a slightly restricted integer range. For the best
512-stride rows the optimum uses \(r=k_*+1\).

A single position has unconditional prime probability
at most
\[
 p_{\rm BT}=\frac{2}{.03240017066179\cdot214494764\log2}
                    <4.16\cdot10^{-7}
\]
by [interval Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
on the common progression divided by its wheel fraction.
This also covers any translated absolute position. Sum
over positions in each group's union, multiplying
\(p_{\rm BT}\) by its bound (5) with the transcript
allowance. Alternatively use the [GRH upper rate](prime_norm_window_jacobi.md)
on good \(c\) and add \(2^{-40}\) once. Translation
invariance equates each group's average success to its
untranslated probability. The two group contributions add.

| Stride | Translations A, B | Minimum panel upper | Full panel upper |
|---:|---:|---:|---:|
| 128 | 3,438 and 2,292 | .027438 | .031354 |
| 256 | 1,719 and 1,146 | .023499 | .026835 |
| 512 | 860 and 573 | .023469 | .026785 |

For stride 512 the respective maximum fractions in (5)
are below .006385 and .007784 at \((k_*,r)=(5,6),(4,5)\).
With GRH the panel upper bounds are .007577 and .008648.
The unconditional figures suffice for rejection.

### All fixed cutoffs through 67 bits

For \(2^{41}<Z\le2^{64}\) take the band
\((2^{39},2^{41}]\), and for \(2^{64}<Z\le2^{67}\)
take \((2^{42},2^{64}]\). The isolated positive mass
exceeds .024 in each. Now collision loss is controlled
**in mean** over higher coefficients and the lengths of
the slope pieces, still at fixed \(c,x_i\).

For a given pair of other endpoints, the comparison weight
of a common root is \(1/p\) if they collide, zero otherwise.
Its piece-weighted mean differs from the actual probability
of two hits by at most \(2^{52-h}\), by counting that one
residue per piece. Averaging the higher coefficients, the
actual joint hit probability is at most
\((1/p+2^{105}/J)^2\) by the three-position lift argument
conditional on the focal address. In detail, each Lagrange
pivot loses at most \(2\cdot23\) bits here as the total
extent is below \(2^{24}\). Conditioning on all three low
words still gives independent high lifts, and fixing the
focal high word preserves the other two. Average the bound
over the remaining low words.

Sum the rounding and lift errors through \(2^{64}\) for
less than \(2^{-200}\). From (3) on the dyadic bands
starting at \(j\ge39\) the error term only decreases, so
\(\sum_{p>2^{39}}p^{-2}\le\sum_{j\ge39}1.09/(j2^j)
<.056/2^{39}\).
Charge ordered pairs, covering each root of multiplicity
\(h'\ge2\) at least \(h'\) times. With \(S=512,m=160\)
and \(g\le244224\), Markov gives loss above
\(.01(S-1)\) in total across all endpoints with probability
at most
\[
 \frac{g(g-1)(.056/2^{39}+2^{-200})}{.01(S-1)}<.001189 .
\]
Outside this event the character bound for \(q\)
nonzero gaps is at most \(e^{-.028(S-1)q}\le10^{-6q}\).
Indeed the total lost mass is charged once across the
disjoint endpoints. Equation (5) with \(k_*=2,r=3\)
and \(\pi=1/1024+10^{-6}\) gives a fraction below
.016502. Adding the bad-event and transcript losses
and summing over the two position unions gives **.062808**
unconditionally, or .020278 under GRH, at full size.
This also bounds the smaller panel. Together with the
individual group tables through \(2^{41}\), it covers
every fixed common cutoff in the claimed range. Choosing
a cutoff after seeing the answers, combining many cutoffs
or changing the decoder would require accounting for
those choices.

Even the union of seven such fixed-cutoff proposals costs
at most \(7\cdot.062808=.439656\) in probability, with
arbitrary dependence between the panels provided each
individual bound applies. The same conclusion holds for
choices made from prior results before drawing a fresh
independent panel by conditioning on the past. At \(2^{67}\)
even 18 proposals have union bound .48213. These are
generous statistical ceilings, with all compute free.

## Interleaving the exact witness bits

An additional compression check came from the independent
review of (2). Keep the full set of witnesses
\((s,t)\), \(s\in\mathcal S,\ st=N_i\) for a first-group
position. At a cut \(h\) make the row the two low \(h\)-bit
words and the column the two remaining high words. Set the
entry to one exactly at the retained witnesses. This includes
the actual wheel, squarefree, character, interval and position
masks before cutting.

With probability above \(1-2^{-880}\), the matrix is a
partial permutation **simultaneously at every cut**
\(1024\le h\le105000000\).

* Repeated denominators cost less than \(2^{-970}\) as
  above. For distinct \(s<s'\) with the same low 1,024
  bits put \(s=gx,\ s'=gy,\ g=(s,s')\). Since \(g\)
  is odd, \(y=x+2^{1024}j\) for some \(j\ge1\).
  For any two slots the joint incidence costs at most
  \(4/[s,s']\), by the two lift bounds for different
  slots, and by the single-slot wheel count at the lcm
  for the same slot. Therefore the total loss is at most
  \[
    4\cdot 2^{46}\sum_{g,x\le2^\beta}\frac1{gx}
          \sum_{1\le j\le 2^{\beta-1024}}\frac1{2^{1024}j}
       < 2^{-890}.
  \]
  Hence the low \(s\) words alone distinguish the rows.
* Within one slot, distinct cofactors are separated by
  at least \(Y/2^{2\beta}>2^\beta\). Across two slots
  condition on \(c\) and both low address words. Expose
  \(x_i\) fully. For one of its divisors \(s\), there
  are at most \(2^\beta\) possible \(t'\) in the same
  high cofactor bucket. Each must be a unit modulo \(m_0\),
  so \(s'=c/t'\bmod m_0\) determines at most one
  \(s'<2^\beta+1<m_0\). Then \(s't'\) determines the
  other address. The second independent lift costs at
  most \(2^{\beta+105}/J\) for that bucket. The first
  lift has expected divisor count in this range at most
  \(1+\beta\log2+2^{\beta+105}/J<1+\beta\). Summing
  over the ordered positions gives loss below
  \(2^{-12521900}\). Thus the high \(t\) words alone
  distinguish the columns.

Longer low words preserve distinct rows and longer high
words preserve distinct columns. With probability above
.5375 the rank over any field therefore exceeds two
trillion at every one of these cuts. A dense factor even
on the active row and rank indices costs more than
\(4\cdot10^{24}\) bits at one bit per entry. The witness
matrix itself is sparse. This test charges an explicit
dense factorization, and leaves open a calculation of
just the scalar that eliminates the witnesses earlier.

## Replay and annual accounting

[Integer and directed replay](prime_norm_window_mobius.py)
on one low-priority Apple M4 thread offline.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_mobius.py
~~~

* 1,006 labels, 1,001 direct window checks and 5,030
  convolution comparisons. The error counts at orders
  2, 4, 8, 16, 32 were 47, 4, 1, 0, 0. The small
  truncations differed from the exact bit 1,664 times.
  All 90 grouped parity and tag calculations agreed
  with separate rows. There were 30 nontrivial shared
  incidences in 3,864 pairs and eight exact gcd sums.
* 506 complete CRT leaves and 540 sieve inequalities.
  Ignoring shared roots failed all 32 local checks
  against the independent empty probability. There were
  864 translated coefficient vectors and 27 conditioned
  lift checks.
* 1,350 nonzero masks, 2,700 gap comparisons and 3,264
  boundary cases. A pointwise uniform-start cap failed
  685 times. All 5,376 small independent walks agreed
  with the factorial moments and pointwise inequalities.
  Among 900 miniature decodes, 195 prime returns occurred
  with altered input marks. All such successes are
  credited in the physical upper bound. The cut check
  found 101 identity minors, plus 238 low-word and 97
  high-word collision controls outside the private cases.
* Independent prime-researcher work checked the transfer
  of the ordered factor identity on 1,255 other labels
  and 6,275 order comparisons, the cofactor debit,
  the two traffic moments, the large-sieve normalization,
  high and low bit cuts, and all three 512-stride caps.
  Independent enumeration included 3,276 increments,
  20,448 joint characters and 4,194 group-position pairs.
  Seven timed parent invocations used 2.43 CPU seconds,
  2.91 summed wall seconds and 123,174,912 bytes peak
  RSS. Independent arithmetic included a .04 CPU-second
  replay and untimed scalar checks. No GPU, cloud,
  production-size labels or predictive holdout use.

There are zero prior exclusions. Under Dirichlet GRH
the [sample supply](prime_norm_window_permutations.md)
exceeds \(2^{166096821}\) eligible prime anchors per
initial wheel class and slot. Use the [same stream and
calendar](prime_norm_window_jacobi.md) for exact acquisition.
The packed draw takes below 179,991,907 bytes in expectation,
capped at 6,311,815,746. Six state words precede workspace.
The deterministic primary and independent signed replay
each cost up to 546,863,815 T4 squares at .0066899224
seconds plus 761,534,824 linear steps at zero to .001
seconds. After 75 reserve days, three setup hours, 60
input seconds and nine .001-second actions per slot, the
minimum panel has 16,140,005–17,663,074 seconds for the
wheel, CRT, rejected draws, extra setup, acquisition,
transfer, recovery, retries and all remaining work.
The full panel has 16,129,619–17,652,689. The literal
denominator pass fails even the larger full-year allowance.
The truncated evaluator misses the discovery probability
before compute charges. Neither earns a direct-search
speedup.

The next calculation to test is a sparse scalar sum in
which the cofactor is eliminated before constructing any
bit-cut matrix. Pair complementary divisors using the
ordinary norm bit, then compare ranges near the moving
square-root boundary with complete miniature XORs. Require
a price for the boundary, residual intervals and recovery
of the actual position.





