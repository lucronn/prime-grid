# How much state can the actual prime bit require?

## Question · 2026-12-19

Use every input in the original [near-square family](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md),
\[
 U=2^{2040},\quad 0\le u<U,\quad b_*=7\cdot2^{2045}+3,\qquad
 N(u)=(1+2^{166094356}(b_*+6u))^2-2 .
\]
Write \(A(u)=[N(u)\ {\rm prime}]\). This is also the
positive primitive \(x^2+3y^2=N(u)\) count modulo two.
Test whether an exact transition in the bits of \(u\),
or a constant-coefficient recurrence in \(u\), can
supply this coefficient using at most \(2^{74}\)
explicit registers. Allow arbitrary preprocessing.
For the scalar results assume only
\[
                 \delta=U^{-1}\sum_u A(u)\ \ge 2^{-26}.     \tag{1}
\]
This is weaker than the lower endpoint of the
[raw density hypothesis](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md).
It remains unproved. No assumption on gaps, local
prime counts or independence of the prime bits is
used. A separate selector result below uses no
density hypothesis.

At a cut \(0<j<2040\) form the matrix
\[
         A_j(x,y)=A(x+2^jy),\quad
    0\le x<2^j,\quad 0\le y<2^{2040-j}.
\]
The middle cut has **rank above \(2^{171}\) over every
field**, and **above \(2^{973}\) over the reals**.
The whole finite scalar sequence has **recurrence
order at least \(2^{2021}\)** over every field.
The proofs concern the actual integer interval,
including its two ends.

## A triangular minor over any field

Put \(M=2^{1020}\). For each \(p=\pm1\bmod8\),
\(p\ge7\), in the construction below, \(N(u)\) has
two roots modulo \(p\). Choose just one \(r_p\).
Every hit is composite since all labels exceed \(p\).

Take the first 202 such primes. For each independently
draw \(x_p\) uniform modulo \(p\), and set
\[
       y_p=(r_p-x_p)M^{-1}\pmod p .
\]
For each binary word \(\sigma\) of length 202 with
101 zeros, constrain the low coordinate \(X_\sigma\)
only at its zero positions, to \(x_p\bmod p\).
Constrain the high coordinate \(Y_\sigma\) only
at its one positions, to \(y_p\bmod p\).
Let the two complementary products be \(Q_0,Q_1\).
Use words with both products at most \(2^{1016}\).

In the order of the words, if \(\sigma<\tau\), the
first differing bit forces \(X_\sigma+M Y_\tau=r_p\bmod p\).
Thus every entry strictly above the diagonal is zero.
On each diagonal the two CRT residues are independent
uniform residues since they use disjoint primes.
Lift each uniformly among its representatives below
\(M\), using independent coins. For any specified
integer in this interval its coordinate probability
is at least
\[
 \frac1{Q_i\lceil M/Q_i\rceil}\ \ge\ \frac1{M+Q_i}.
\]
This uses the ceiling even for the longer residue
classes. Each diagonal entry therefore has probability
at least \((16/17)^2\delta\) of being one on the
actual finite interval. No independence between
different diagonals is needed. Keep the rows and
columns at the nonzero diagonal entries. They must
be distinct on each side, since otherwise an upper
zero would duplicate a diagonal one. The retained
triangular matrix has determinant one over every field.

For the number of usable words, the two finite prime
list checks required are
\[
   \sum_{p}\log_2 p<1992,\qquad
   \sum_{p}(\log_2p-10)^2<506 .
\]
The list ends at 2857. These inequalities can also
be reproduced with integer bounds by replacing
\(\log_2p\) by the lower and upper multiples of
\(1/8192\) from the bit length of \(p^{8192}\).
For a uniform 101-subset, \(\log_2 Q_0\) has mean
less than 996. Its variance is
\[
 \frac{202}{4\cdot201}\sum_p(\log_2p-\overline{\log_2p})^2
      \le\frac{202}{4\cdot201}\sum_p(\log_2p-10)^2<128
\]
by sampling without replacement. The complementary
sum has exactly the opposite deviation. A single
Chebyshev bound at distance 20 leaves more than .68
of the words. Finally \(\binom{202}{101}>2^{202}/19\),
since \(\sqrt m\binom{2m}{m}/4^m\) increases from
\(m=2\) by the consecutive ratio. The expected
dimension retained is greater than
\[
          .68\,\frac{2^{202}}{19}\left(\frac{16}{17}\right)^2
                   2^{-26}>2^{171}.
\]
This proves existence without constructing a large
matrix or computing an individual target bit.

A coarser bound also works at every cut
\(516\le j\le1524\). Take 168 of the 274 active
primes through 4096. Use \(\lfloor j/12\rfloor-1\)
zeros in each word, between 42 and 126. Replace
\(M\) in the slope by \(2^j\). Each product fits
its corresponding coordinate length, so the diagonal
probability is at least \(\delta/4\). There are at
least \(\binom{168}{42}\ge2^{168 H_2(1/4)}/169\)
words, by the largest term of the binomial law,
where \(H_2\) is binary entropy. The rank is above
\(2^{100}\) throughout this range.

## A stronger real rank bound at every cut

For \(T=2^{510}\) use the weighted hit count
\[
            Z(u)=\sum_{\substack{7\le p\le T\\p=\pm1\bmod8}}
                         p\, [p\mid N(u)] .
\]
The constant in its complete Fourier expansion is
\(\mu=2\#\{p\}\). The [explicit theta estimate](https://arxiv.org/pdf/1802.00085#page=5)
gives
\[
    \mu\ge \frac{T(1-1/(40\log T))}{\log T}>T/355 .
\]
Every nonzero frequency has a single prime denominator
and coefficient of magnitude at most two. As in the
[communication bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.md),
multiplication of the frequencies by \(2^j\) permutes
the reduced residues at each odd denominator. On
each side the circular separation is at least \(T^{-2}\).
The two [additive large sieves](selector_sieve.md)
bound the operator norm of the oscillating part in
normalized counting measure by
\[
 \epsilon_j\le 2\sqrt{(1+T^2/2^j)(1+T^2/2^{2040-j})}
                     \le4\cdot 2^{|1020-j|/2}.
\]
The complete constant need not equal the finite mean.

Pointwise \(A Z=0\). Pairing \(A_j\) with \(Z-\mu\)
therefore gives absolute value \(\mu\delta\).
On the other hand a singular value decomposition
bounds this by \(\epsilon_j\sqrt{\delta\,{\rm rank}(A_j)}\)
since the squared normalized Frobenius norm is
\(\delta\). Hence
\[
         {\rm rank}_{\mathbb R}(A_j)
            \ge \delta\mu^2/\epsilon_j^2
            > 2^{\min(j,2040-j)-47}.                         \tag{2}
\]
Here \(1420^2<2^{21}\). The same result holds over
the complex numbers. A small density costs its
actual factor in (2), because the pairing uses the
indicator itself. The real singular value argument
alone would give no such bound over a binary field.

## The whole sequence in ordinary order

First ensure a nonzero bit beyond the possible
unrestricted prefix of a recurrence. Let \(J=2^{2021}\)
and \(z=2^{960}\). Sieve the first \(J\) actual inputs
using the two forbidden residues at each active prime
through \(z\). Write \(\mathcal D\) for squarefree
\(d\le z\) supported on these primes, including one,
and define multiplicatively
\[
      r(p)=2/p,\qquad g(p)=2/(p-2),\qquad
      G=\sum_{d\in\mathcal D}g(d).
\]
The [Selberg square argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnarrow.md)
gives at most
\[
           J/G+z^2(1+\log z)^2                              \tag{3}
\]
survivors. For details use weights
\[
 \lambda_d=\frac{\mu_{\rm Mob}(d)}{G}
       \prod_{p\mid d}(1+g(p))
       \sum_{\substack{m\in\mathcal D,\ m\le z/d\\(m,d)=1}}g(m)
\]
where \(\mu_{\rm Mob}\) is the Möbius function.
Then \(\lambda_1=1,\ |\lambda_d|\le1\) by counting
all products of \(m\) with a divisor of \(d\).
Majorize survival by \((\sum_{d\mid N(u)}\lambda_d)^2\)
over this support. The main quadratic form
\(\sum_{d,e}\lambda_d\lambda_e r([d,e])\) equals
\(\sum_a(\sum_{a\mid d}r(d)\lambda_d)^2/g(a)=1/G\),
by divisor inversion. The rounding error is at most
\((\sum_{d\le z}2^{\omega(d)})^2\le z^2(1+\log z)^2\)
since each prime contributes two CRT choices.

For an elementary lower on \(G\), let
\(\chi(n)=(2/n)\) on the odd integers and zero
otherwise. The partial sums of \(\chi(n)/n\) are
nonnegative and exceed .55 from cutoff seven onward.
Indeed the low point at thirteen is above .55 and
the nonzero signs then repeat \(+,+,-,-\) with
decreasing weights. Thus
\[
 \sum_{n\le z}\frac{(1*\chi)(n)}n
   \ge .55\log(z/7).
\]
In the nonnegative sum on the left group by the
radical \(d\) of the split part. At each \(p\mid d\)
the sum over positive exponents is
\((1-1/p)^{-2}-1\le g(p)\). The prime two costs
at most two, and the other nonsplit factors at most
\(\prod_{p\ {\rm odd}}(1-p^{-2})^{-1}=\pi^2/8\).
Dropping the restrictions on powers therefore gives
an upper \(\pi^2 G/4\) and \(G>145\). The error in
(3) divided by \(J\) is below \(2^{-80}\).
Consequently the prefix contains fewer than \(J/128\)
primes, whereas (1) guarantees at least \(J/128\)
on the whole interval.

Choose 2021 different active primes below \(2^{18}\),
avoiding the field characteristic. The [small-range
theta bound](https://arxiv.org/pdf/1802.00085#page=8)
gives total log weight at least
\(2^{17}-2\cdot2.072\cdot2^9\) in the two classes,
more than enough even after deleting a prime.
For each prime one residue class of \(u\) consists
entirely of zero bits. If a homogeneous forward
recurrence had order \(r<J\), each such progression
would have at least \(r\) consecutive terms after
skipping the first \(r\) inputs, since \(U=2^{2040}\).

Apply the [noncyclic recurrence lemma](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontransfer.md).
For completeness it extends to every field here.
Extend the sequence by its companion matrix. The
nilpotent part disappears by index \(r\). A zero
run of length \(r\) on a progression of step \(p\)
continues indefinitely by the recurrence for the
matrix power. Over an algebraic closure, suppose a
contributing nonzero root \(\lambda\) were alone
among roots with its \(p\)-th power. Work on the
contributing generalized eigenspaces. Projection to
that block is a polynomial in the \(p\)-th matrix
power by coprime primary factors. On this block
the original matrix is also a polynomial in its
\(p\)-th power, since the coefficient of the linear
term at \(\lambda\) is \(p\lambda^{p-1}\ne0\).
Equivalently invert the truncated power series
successively on the nilpotent part. The block's
scalar output must then vanish at the starting
index and every later index. Invertibility also
forces vanishing back to \(r\), a contradiction.

Thus for each chosen \(p\), each contributing root
needs another root differing by a nontrivial \(p\)-th
root of unity. In any occupied coset of the product
of these root groups, every nonempty coordinate
line contains at least two points. Successively
slicing off the last coordinate proves that such
a coset contains at least \(2^{2021}\) roots. The
witness outside the prefix ensures an occupied coset.
This contradicts \(r<J\). No wraparound is imposed.

## A selective reader with few false positives

Here drop (1). On the original contiguous start
allow one slot \(0\le i<2^{26}\) or abstention.
Let \(B_i(x,y)\ge0\) be the selection probabilities
at the middle cut, \(\sum_i B_i\le1\), and
\(R_*=\sum_i{\rm rank}_{\mathbb R}(B_i)\).
Suppose the unconditional probability of selecting
a prime is at least .5 and that of selecting a
composite at most .002002. This last condition
concerns attempted labels, a stronger requirement
than correct reporting after an exact proof.

At each slot let \(Z_i\) count active prime divisors
between \(2^{372}\) and \(2^{403}\) of \(N(u+i)\).
By the [same partial summation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.md)
the complete constant satisfies
\(.079<\mu<.081\) using \(\log(403/372)=\log(13/12)\).
Each oscillating coefficient has magnitude at most
\(2^{-371}\), so the normalized operator norm is at
most \(2^{-371}(1+2^{-214})\).
On the actual start interval, for the falling
factorial of order five,
\[
 \mathbb E(Z_i)_5\le\mu^5+2^{5(403+1)-2040}<.0000045 .
\]
Each ordered distinct prime tuple costs at most
\(2^5/U\) in CRT rounding. For an integer \(v\ge0\)
we have \((v-12)_+\le(v)_5/50000\), by bounding
\((v)_5\ge(v-4)^5\) above 12 and maximizing
\((v-12)/(v-4)^5\) at 14. Thus
\[
   \mathbb E\sum_i B_i Z_i
   \le 12\cdot .002002+2^{26}\cdot .0000045/50000<.031 .
\]
The large sieve pairing instead gives at least
\(\mu/2-2^{-371}(1+2^{-214})\sqrt{R_*}\), using
\(\sum_i\|B_i\|_2^2\le1\) in normalized measure.
It follows that **\(R_*>2^{728}\)**. In particular
a two-party protocol with at most 702 transcript
bits and a private 26-bit final choice cannot meet
both requirements. For random coins apply the
pairing to each fixed-coin protocol and average
the linear inequalities. A mixture need not
itself have low rank.

## Consequences and scope

At the middle cut a deterministic bit reader must
have more than \(2^{973}\) distinct states, since
otherwise the table has at most that many different
rows or columns. A linear transition over any field
followed by a linear output needs dimension above
\(2^{171}\), by factoring the table through the
intermediate vector. Affine maps add a single
constant coordinate. This remains prohibitive for
an explicit \(2^{74}\) registers even allowing
26 binary coordinates per register. Multiplying
the prime bit by a nonzero geometric tag in \(u\)
only rescales rows and columns.

These are bounds on separate input halves in an
exact scalar reader or on ordinary forward recurrences.
The selector conclusion has its own false-positive
budget. The arguments allow arbitrary computation
outside those models, including a method that
combines the halves early or reads a joint block
without ever producing the scalar table. No training,
production powers or speedup were used in the paper
argument. The [direct price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
remains 202,319–232,562 modeled single-T4 years
for half odds.
