# Predicting a root from a short lattice vector

Let \(p\) be a prime of the [Riesel block](proof.md), \(t\) uniform
modulo \(p\), \(z=t^2\bmod p\), and \(y=Az\bmod p\) for any fixed
nonzero multiplier \(A\). The task is to predict the distance
\(\|t/p\|\) to the nearest integer within **0.01**. The predictor
gets no sampled root.

For a convergent \(a/q\) of \(y/p\) put \(r=qy-ap\). Omit the
terminal \(r=0\). Exact reconstruction when both \(q\) and \(|r|\)
are squares is [very sparse](rational_roots.md). The following
bounds address approximate reconstructions.

* Even allowing **every** vector with \(q>0,\ 0<q|r|<p\),
  the probability that both coordinates are within \(p^{1/5}\)
  of integer squares is below \(2^{-33219000}\). Here and below
  the square test on the second coordinate uses \(|r|\).
* At any one predetermined denominator scale \(Q\le q<2Q\),
  \(Q\ge2^{20}\), the probability that **any** of the guesses
  described below succeeds is less than **5.546%**. The selector
  may inspect the full continued fraction to choose among those
  guesses.
* Pooling the convergents from **all** draws and counting each
  nonterminal record once, fewer than **8.0001%** can receive
  correct guesses. On the smaller set \(2q|r|<p\), the number
  correct is at most 4% of the number answered plus \(2^{-900}p\),
  even with selective abstention.

The allowed guess for each vector may depend arbitrarily on the sign
of \(r\), which coordinate is larger, the exact smaller magnitude
\(v\), and \(\lfloor\sqrt w\rfloor\) for the larger magnitude \(w\).
Within each square interval \(j^2\le w<(j+1)^2\), allow up to
\(2^{1000}\) further contiguous pieces, with both guesses and
abstentions chosen separately. This includes rounding either square root,
testing an error tolerance, and arbitrary arithmetic on those rounded
values. A different table can be used for each multiplier.
The bounds leave open joint decoding of many records or selection
across unrestricted scales. A record-weighted percentage and a
percentage of independent draws use different denominators.

## Counting near squares

For \(X\ge1,\ E\ge0\) at most \(3(2E+1)\sqrt X\) integers in
\([1,X]\) lie within \(E\) of a square. For \(E\le X\), count
the squares up to \(2X\) and allow \(2E+1\) choices per square.
For \(E>X\) the interval length suffices. At \(Q\le q<2Q\) apply
this bound with \(X=2Q\) and \(p/Q\). For each positive pair
\(q,|r|\), exactly one sign gives a square \(r/(Aq)\) because
\(p\equiv3\bmod4\), and that sign gives two roots. There are
fewer than \(2^{29}\) dyadic scales. The probability is therefore
at most \(18\sqrt2\,2^{29}(2E+1)^2/\sqrt p\). With \(E=p^{1/5}\),
this is below \(2^{38}p^{-1/10}<2^{-33219000}\).

## A distribution bound on the lattice

Consider all primitive pairs \(\gcd(q,r)=1\) with
\(q>0,\ 0<q|r|<p\), or restrict to \(2q|r|<p\) or a fixed
denominator range as above. Count a record once per root \(t\)
satisfying \(Aqt^2=r\bmod p\). Let \(T\) count records with an
answer and \(C\) those answered correctly. Then
\[
                        C\le T/25+2^{-900}p.                 \tag{1}
\]
The proof first bounds complete moments and then averages over
short shifts of the larger coordinate. All shift lengths refer to
the proof, with no such enumeration required by the replay.

### A complete moment on two parameters

Fix a nonzero Fourier frequency \(c\bmod p\), \(\epsilon=1\) or
\(-1\), and set
\[
 U(x)=\sum_{t^2=x^\epsilon} e^{2\pi i ct/p}.
\]
For the reciprocal at zero set \(U(0)=0\). Each trace is real by
negating the roots and \(|U|\le2\). Take \(H=2^{8000000}\).
We claim
\[
 \sum_{\alpha\bmod p,\ \beta\ne0}
 \left|H^{-1}\sum_{h=1}^H U(\alpha+\beta h)\right|^{128}
 \le 2^{600}p.                                               \tag{2}
\]
Expand the even power. Tuples with all shifts of even multiplicity
admit a pairing, so there are at most \(128^{64}H^{64}\).
They cost at most \(2^{576}p^2/H^{64}\le 2^{576}p\).

For each remaining tuple write \(\alpha=\beta x\) and
\(\beta=\nu b^2\) with \(\nu\in\{1,-1\}\), \(b\ne0\), counting
each \(\beta\) twice. For fixed \(x,\nu\) away from the at most 128
exceptional values \(x=-h_i\), substitute \(t_i=b^\epsilon u_i\)
with \(u_i^2=(\nu(x+h_i))^\epsilon\). The sum over \(b\ne0\)
is \(-1\) unless \(\sum_i u_i=0\), when it is \(p-1\).

There are fewer than \(2^{264}\) exceptional \(x\)'s for each \(\nu\),
including these zero-sum cases. To see this, take distinct shifts \(j\)
and radicals \(Y_j^2=\nu(X+j)\). Their square classes are independent
in \(\overline{\mathbb F}_p(X)\) by the distinct simple zeros. For each
of at most \(2^{128}\) sign choices on the tuple, grouping equal shifts
gives \(\sum_j c_jY_j^\epsilon\). Some \(c_j\) is odd and nonzero
modulo \(p\) since the corresponding multiplicity is odd. Flipping
that radical proves the expression is nonzero. In the reciprocal case
clear denominators with \(\prod_jY_j\). The product over independent
radical flips is then a nonzero polynomial in \(X\), since only even
powers of each radical survive. Its degree is at most \(128\cdot2^{127}\).
Taking the union of the possible zero sets gives the stated bound.
At each exceptional \(x\) allow the trivial \(2^{128}p\) bound.
This proves (2), including the normalization by the number of tuples.

### Moving the larger coordinate

For fixed sign and ordering of \(q,|r|\) the trace to be summed is
\(U(\gamma w/v)\) for a fixed nonzero \(\gamma\). Use the reciprocal
version when the denominator \(q\) is the larger coordinate. Resolve
ties in one fixed direction. Let \(f(v,w)\) be a weight of magnitude
at most one, constant on the allowed pieces and zero outside the
chosen range. For a fixed \(v\), subtracting or adding interval
endpoints for the range costs at most two additional pieces.
The total number of pieces is at most \(2^{1003}p^{3/4}\) from
\[
               \sum_{v\le\sqrt p}\big(1+\sqrt{p/v}\big)\le3p^{3/4}.
\]

Insert \(\sum_{d\mid v,w}\mu(d)\) for primitivity and write
\(v=dV,w=dW\). Terms with \(d>2^{1000}\) contribute at most
\(2p(1+\ln p)2^{-1000}\) in absolute value by counting
\(VW\le p/d^2\). For each remaining \(d\), average the trace
over \(W\mapsto W+h\ell\) with \(1\le h,\ell\le H\). Translating
the weights back changes at most \(2H^2\) places per interval,
each costing at most two. Thus the error is below
\(2^{1010}H^2p^{3/4}<2^{-67000000}p\) per \(d\).

Split \(V\) into \(D\le V<2D\) with \(D\) a power of two. Write
\(m(\alpha,\beta)\) for the number of triples \(V,W,\ell\) in
this piece with \(\alpha=\gamma W/V,\ \beta=\gamma\ell/V\bmod p\).
Then
\[
       \sum m\le2pH,\qquad \sum m^2\le20pH(1+\ln p)<2^{35}pH.
\]
Indeed \(1\le W\le p/D\). Distinct rational slopes \(W/V\) reducing
to the same \(\alpha/\gamma\) are separated by at least \(p/(4D^2)\)
as their cross determinant is a nonzero multiple of \(p\).
All lie in \([0,p/D^2]\), so at most five occur. If an ordinary
rational slope occurs \(j\) times or more, its reduced numerator and
denominator are at most \(p/(Dj)\) and \(2D/j\). Hence the sum of
squared ordinary multiplicities is at most
\(\sum_{j\le p}2j(2p/j^2)\le4p(1+\ln p)\).
For fixed \(V,W\) the \(H\) choices of \(\ell\) give distinct \(\beta\).
Thus at each \(\alpha\) the sum of squared weights over \(\beta\)
is at most \(H\) times the squared number of pairs at \(\alpha\).
Cauchy over the five slopes proves the claim.

Hölder applied to the shifted averages in (2) now bounds the sum
on this piece by
\[
 \frac1H(\sum m)^{126/128}(\sum m^2)^{1/128}(2^{600}p)^{1/128}
                       <2^{-62490}p .
\]
There are at most \(2^{29}\) pieces in this dyadic split and at
most \(2^{1000}\) small divisors. This leaves the discarded
large-divisor estimate as the dominant error.

### From a weighted sum to accuracy

For a fixed guess, success restricts \(t/p\) to at most two intervals
of combined length at most \(1/25\). Expand their indicator on the
\(p\)-grid. The constant coefficient is at most \(1/25+4/p\).
For \(c\ne0\) the coefficient is bounded by \(1/|c|\) in centered
representatives by geometric summation. After dividing by this bound
the coefficient as a function of \(v,w\) is an allowed weight \(f\).
Abstention makes it zero. Summing the errors over the four signs and
orderings costs a factor four, and the sum of the Fourier bounds is
below \(2^{30}\). Since \(T\le2p(1+\ln p)\) and \(1+\ln p<2^{29}\),
the total error including the grid rounding is below \(2^{-900}p\),
proving (1).

## Which records are convergents?

Every nonterminal convergent is in the outer set \(q|r|<p\),
and every primitive pair in \(2q|r|<p\) gives a convergent by
Legendre's theorem. In fact \(a=(qy-r)/p\) is integral, coprime to
\(q\), and \(|y/p-a/q|=|r|/(pq)\).

At one predetermined scale \(Q\le q<2Q\), even the full outer
set has at most \(2p\sum_{Q\le q<2Q}1/q\) records over all \(t\).
This uses the single possible sign for each \(q,|r|\).
For integer \(Q\ge2^{20}\), (1) and
\(\sum 1/q\le\ln2+1/Q\) give the 5.546% bound by counting every
correct guess before selecting one.

For all scales put \(X=p-1\), and let \(D(x)\) count ordered
positive coprime pairs of product at most \(x\). The outer and inner
sets have \(2D(X)\) and \(2D(X/2)\) records, respectively. For these
two arguments,
\[
  \left|D(x)-\frac{6}{\pi^2}x\ln x\right|\le7x.
\]
Indeed the unrestricted count \(\sum_{j\le x}\lfloor x/j\rfloor\)
differs from \(x\ln x\) by at most \(x\). Insert Möbius inversion
at \(x/d^2\), using \(\sum d^{-2}<2\),
\(\sum(\ln d)/d^2<2\), and
\(\ln x\sum_{d>\sqrt x}d^{-2}<1\) at these sizes.
Since \(6/\pi^2>1/2\) and \(\ln X>200000000\), the ratio
\(D(X)/D(X/2)\) is below \(2(200000000+14)/(200000000-15)\).
Bound correct guesses by (1) on the outer set and the number of
convergents from below by the inner set. This proves the pooled
8.0001% limit. The estimates apply separately to each fixed
nonzero multiplier and hence add over predetermined lists.

## Small checks

The [replay](bin_lattice.py) used \(p=127,383,1279,5119\) and
\(A=1,4\). It tried the modular ratio of the nearest integer roots
of \(|r|\) and \(q\), divided by \(\sqrt A\), folding to the
centered distance. This hit 4,380 of 100,336 nonterminal records,
including all 1,348 exact square pairs. Among 72,832 inner records
it hit 3,328. These small counts include exact roots at a much higher
density than the large-prime bound permits at prize size.

Independent primitive-pair enumeration checked both inclusions.
The fourth-moment controls used two counts of zero-sum quadruples
and a direct complex Fourier sum at three primes for the ordinary
and reciprocal traces. Separate checks formed the actual slope
multiplicities in each dyadic piece. [Counts and constants](bin_lattice.json)

The final replay took 0.063 seconds on a low-priority CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --python 3.12 python -B bin_lattice.py
