# The cost of hiding bits from the first parity query

## Model and a cell estimate · 2026-12-19

Use the [paired-anchor protocol](prime_project_arms.md).
Take the first full arm of size \(n=2^{22}\) and
write \(Z(a)\) for its prime count at anchor \(a\),
\(O(a)=[Z(a)\ {\rm odd}]\). All bounds in this note
assume Dirichlet GRH. The predictor knows the entire
rounded grid of displacements. It has arbitrary
private coins and computation. It sees only the
specified information about the uniform anchor
\(0\le a<K=2^{166096854}\). Probabilities average
over both grid and anchor. We work before the
distinct-denominator coupling and charge it once
on the final bounded payoff.

First let it read the top \(t\) bits and adaptive
remainders of the anchor with path lcm \(R\) and
\(2^t R\le2^b\). At any attainable transcript the
anchor is uniform on one progression of at least
\(K/2^b-1\) terms. The same holds if the prefix
length is learned one bit at a time. Each label
is in a class of modulus \(mR\), with \(m\) the
original wheel step. A nonunit class has no primes
since the labels exceed the modulus. For \(b\le397\)
we still have \(mR<\sqrt X\).

In the [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
use \(\log(mR)<\frac12\log X\) and
\(X/2<y<X\). Direct substitution gives a combined
endpoint cost less than \(2^{26}\sqrt X\). Integrate
from one step before the first term to the last.
At most \(\lfloor b/20\rfloor\) new distinct primes
occur in \(R\), each greater than \(2^{20}\).
An upper bound on the conditional prime probability
of any one slot is therefore
\[
 u_b=p_+\frac{H}{H-1}
    \left(\frac{2^{20}}{2^{20}-1}\right)^{\lfloor b/20\rfloor}
   +(1+2^{-100})2^{b+26-449},
 \qquad H=332192808 .
\]
The last exponent conservatively uses \(K\ge2^{H/2+449}\).

The one-proposal success probability after 22 further
arbitrary binary replies is at most \(nu_b\) by
counting the possible output indices in the cell.
This gives .449788, .465419 and .481044 as upper
bounds at \(b=74,395,396\). The conservative bound
exceeds half at 397. A parity guess using only that
cell has true error at least
\[
 EO+(1-2nu_b)\Pr(\text{guess one})
\]
because a positive parity requires at least one prime.
Through 396 bits, therefore, the best prediction of
the true parity is identically zero. The ordinary
parity can differ on the charged extra-mark event.

## One arbitrary bit omitted, all others supplied

Fix the bit \(i\) independently of the draw and pair
\(a\) with \(\tau(a)=a\mathbin{\rm xor}2^i\).
The prediction is the same at both anchors with
the same coins. Thus its error on \(O\) satisfies
\[
 \Pr(\text{error})\ge\frac12\Pr(O(a)\ne O(\tau(a)))
       \ge EO-E[Z(a)Z(\tau(a))].                       \tag{1}
\]
The second inequality uses \(O\le Z\).
The [degree-six sign estimate](prime_project_arms.md)
on the first arm alone gives
\(EO\ge(1-S_6(n))/2-2^{-35}>.29655154\).
This uses the exact empty-union sign one.

Let \(l=(1-2^{-25})p_-\), \(h=(1+2^{-25})p_+\)
and \(\epsilon=2^{-42}\) for the [rounded shift](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
On any two different slots choose a separating bit.
Freeze the other shifts. Orient the two positions
so the second uses this shift \(\Delta\), changing
variables to the second anchor \(b\) as necessary.
The product is
\[
                     f(\tau^{-1}(b))g(b+\Delta).
\]
The marginal mean square of the first function is
at most \(h\) on \(K\) starts, since \(\tau\) is a
permutation. The second mean square is at most \(h\)
on \(K+U\) starts, with \(U<K\) the shift length.
The corresponding intervals still give labels
between \(X/2\) and \(X\). With a uniform shift,
count the second indicator first for each \(b\),
then the first indicator. Their joint expectation
is between \(l^2\) and \(h^2\). Parseval bounds the
rounded shift cost by \(\sqrt2 h\epsilon\). All
off-diagonal terms together cost at most
\[
 C_1=n(n-1)(h^2+1.415h\epsilon)<.202307799 .
\]
This step applies to any fixed permutation independent
of the sampled shifts, using its inverse for the
other orientation.

For the diagonal sum keep both possible signed
lags and drop the bit restriction for each. Apply
the [two-form interval sieve](prime_cube_joint.md)
on the full \(K\) starts. Put \(A=32.01p_+^2\).
This covers the coefficient \(2(H/83047000)^2\)
and its tiny endpoint error. For a fixed nonzero
lag \(\delta\) the pair upper bound is \(A R(\delta)\)
where \(R(\delta)\) is the product of
\((1-1/p)^{-1}\) over primes above \(2^{20}\)
dividing \(\delta\). At \(\pm2^i\) the product is
one. Even the enlarged intervals stay inside
\((X/2,X)\) since \(mK<X/128\). The diagonal
contribution is at most \(2nA<.000003088\).

Charge .000001 for ordinary extra marks, more than
the entire grid's bound. Using (1) the average error
on ordinary parity is **above .0942396** for every
predetermined missing bit. An exact reader on the
random input must address all these bit positions
in some instances. More quantitatively, let an
adaptive predictor query individual anchor bits,
with average error \(\delta_0\). On paired inputs
a disagreement in ordinary parity forces at least
one endpoint error or a query of the flipped bit.
The paths agree up to that query. By summing the
result over all bits, the expected number of distinct
anchor bits read is at least
\[
 166096854\,\max(0,2\cdot.0942396-2\delta_0).
\]
This is an information bound. Reading even the whole
anchor is cheap relative to one proof test.

### Arbitrary fixed period and two separating shifts

Fix \(t,d\) independently of the draw, now allowing
\(2^t d\le K/2\). On each top-bit interval cycle
the anchors with the same residue modulo \(d\).
All cycles have at least two elements. At most
three nonzero signed lags occur, \(d,-(s-1)d,-sd\)
with \(s=\lfloor K/(2^t d)\rfloor\). For any lag of
magnitude below \(K\), \(R(\delta)<1.5\). Indeed,
through \(2^{28}\) use the [product bound](quadratic_line_radius_strip_square_budget.md)
divided by the original ratio above 24.69. Above
that point there are at most \(166096854/28\)
prime factors and the log contribution is at
most \(166096854/(28(2^{28}-1))\).

For a sharper off-diagonal calculation, when two
differing coordinates have the same orientation,
the second slot depends on their sum. Denote their
independent rounded laws by \(\mu_i\) and uniform
laws by \(U_i\). For the convolution use
\[
 \mu_1\mu_2=U_1\mu_2+\mu_1U_2-U_1U_2
                     +(\mu_1-U_1)(\mu_2-U_2).
\]
Each of the first three terms has a uniform shift.
Their signed total is at most \(2h^2-l^2\).
The last term has Fourier norm at most \(\epsilon^2\);
use Parseval on length \(4K\), since \(K+2U<3K\).
The change is at most \(2h\epsilon^2\).
If no two such coordinates exist, the Hamming
distance is at most two in the 22 free bits.
Consequently all off-diagonal terms together cost
at most
\[
 C_2=n(n-1)(2h^2-l^2+2h\epsilon^2)
       +253n\cdot1.415h\epsilon<.202307216 .
\]
In particular \(C_2-(nl)^2<3.75\cdot10^{-11}\).
Equation (1) with the three-lag charge now gives
ordinary parity error above **.0942363**.

This includes any function of the complete grid
and the anchor modulo a fixed period at most \(K/2\).
It includes simultaneous binary cyclic linear
recurrences of orders through \(K/2\) on the
[dyadic orbit](prime_project_arms_reader.md), even
with coefficients and initial conditions selected
from the grid. Their minimal polynomials divide
a power of \(1+x\). If their degree is at most
\(K/2\), they divide \(1+x^{K/2}\), so they share
that fixed period. A general finite-interval
recurrence need not have a power-of-two period.

## Independent completions and many missing bits

For \(b\) fixed hidden bits, draw two independent
completions conditional on the visible data.
Write \(z\) for the conditional mean count. Then
\(Ez^2=E[Z(a)Z(a')]\). The off-diagonal bound applies
by conditioning on the XOR of the two completions,
which is independent of the first anchor and grid.
For the diagonal, equality costs \(nh/2^b\).
For the other lags there are at most \(3^b-1\)
possible signed differences. Each ordered pair
within a cell has weight \(1/(K2^b)\). Dropping
restrictions at each lag gives the diagonal cap
\[
 D_b^{(0)}=n\{h+(3^b-1)1.5 A\}/2^b .
\]
For \(m_0=nl<1/2\),
\[
 (2z-1)_+\le\frac{(z-m_0)^2}{2(1/2-m_0)},\qquad
 E(z-m_0)^2\le C+D_b-m_0^2 .
\]
The first inequality follows by completing the
square, the second by \(Ez\ge m_0\). The expected
positive part bounds the improvement on true
parity over guessing zero. With \(C_1,D_b^{(0)}\)
the strongest of the 20 tested elementary bounds
uses 12 bits, giving error above .292459.

The [independent common-shift argument](prime_project_arms_hidden.md)
takes the one shift shared by every label in this
arm. It applies the lag sieve first over that shift,
then charges the restricted anchor set only in the
Fourier error. Its average singular product bound
at 32 hidden bits is below 1.05845. For a conservative
replay use
\[
 D_{32}\le n\{h/2^{32}+1.05845 A+
                    \epsilon\sqrt{3A}\,1.208^{32}\}
                 <1.636\cdot10^{-6}.
\]
Use the unrounded singular estimate in the code.
With \(C_2\), the improvement on true parity is
at most .00001628. The ordinary error is above
**.2965342** after the .000001 debit, even if all
but 32 predetermined anchor bits are revealed.
Revealing additional bits extends this lower bound
to any larger fixed missing set. This does not give
a bound for a predictor that chooses which bits to
hide after inspecting the displacements.

### Controls

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_project_flips.py
~~~

The [checks](prime_project_flips.py) used 212 cells
and mask panels with 15,888 unordered paired
comparisons. There were 159 permutation and 53
two-shift convolution comparisons. Ignoring the
flip changed 137 of the first group. The physical
results use the analytic bounds, with no inference
from toy prime frequencies.

