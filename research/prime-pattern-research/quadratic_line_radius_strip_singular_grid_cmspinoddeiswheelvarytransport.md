# A Frobenius cycle of the twist and the two translated endpoints

## Test · 2026-12-19

Use equation (4) of the [one-word construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md).
Test whether returning the twist after 56 binary sections
also returns its Jacobi series, or allows the ordinary
sections at the two endpoints to be merged. Check the
ordinary *values* on the finite production sampler as well
as formal power series. The finite estimates below use
Dirichlet GRH and the full wheel \(B=2^{23}\).
All identities involving only formal series are unconditional.

Write \(n=2^{22},\ T_k=k(k+1)/2,\ W=w^2,\ \beta=\alpha^{24}\),
\(\alpha=z^{17}\), and use the field \(\mathbb F=\mathbb F_{2^{56}}\).
Let \(P=8V,\ r=(A_0-V)\bmod P\), with \(A_0,A_1\) the sampled
centers. Put
\[
 H_j=(A_j-VW-r)/P,\quad H_+=\max H_j,\quad d_j=H_+-H_j,
 \qquad U(s)=\sum_{l\ge0}O(r+Pl)s^l ,
\]
where \(O(N)=[q^N]\mathcal X^7=\tau(N)/2\bmod2\) on the
positive progression. The required word is
\[
  \alpha^3[s^{H_+}]\, U(s)(s^{d_0}+zs^{d_1})K(s),
  \qquad K(s)=\sum_{k\ge0}\beta^{T_k}s^{WT_k}.              \tag{1}
\]
At both endpoints exactly \(0\le k<n\) can contribute by
the [clip](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md).
The slot tag is \(z^{j+51(2k+1)^2}\).

## Exact Jacobi children

Use the coefficient-linear section
\(\Lambda_{b,D}\sum c_l s^l=\sum c_{b+Dl}s^l\) with
\(D=2^\ell\) **local to this calculation**. A semilinear
Cartier operator additionally applies inverse coefficient
Frobenius \(\ell\) times. The two agree when \(56\mid\ell\).
For \(0\le a<D\) put \(b_a=WT_a\bmod D,\ e_a=\lfloor WT_a/D\rfloor\).
Then
\[
 \boxed{\displaystyle
 \Lambda_{b_a,D}K
   =\beta^{T_a}s^{e_a}
     \sum_{t\in\mathbb Z}
       (\beta^{D}s^{W})^{2Dt^2+(2a+1)t}.}                  \tag{2}
\]
Indeed \(D\mid T_k-T_a\) exactly when \(2D\) divides
\((k-a)(k+a+1)\). Only one factor is even, hence
\(k=a,-a-1\bmod 2D\). Reflection \(k\mapsto-k-1\)
preserves \(T_k\), so \(a+2Dt,\ t\in\mathbb Z\), represents
every nonnegative solution once. Expansion gives (2).
The \(b_a\) form a permutation because \(W\) is odd and
the two congruences distinguish all \(a\) in this interval.

At \(\ell=56\) the inner twist returns to \(\beta\). After
removing the leading scalar and monomial the first gap
is \(W(2D-2a-1)\), attained at \(t=-1\). The next gap
from the constant is \(W(2D+2a+1)\), attained at \(t=1\).
These ordered gaps distinguish the normalized shapes
at different depths too. A smaller first gap cannot
be taken as evidence of a return of the series.

More strongly the \(D\) children at each depth are
independent over \(\mathbb F(s)\). Clear denominators
and compare any two different monomial shifts of children.
An intersection requires
\[
                W(T_k-T_{k'})=b_a-b_{a'}+D(h'-h)
\]
for the chosen shifts \(h,h'\). The right side cannot
vanish unless the two shifts and children are identical.
A nonzero difference has only finitely many solutions,
by \((k-k')(k+k'+1)=2(T_k-T_{k'})\). Thus each shifted
child has infinitely many private coefficients against
any finite list of others. This also excludes a relation
equal to a polynomial. For the two-shift kernel in (1),
multiplication by \(s^{d_0}+zs^{d_1}\) is invertible over
\(\mathbb F(s^D)\) in the degree-\(D\) extension
\(\mathbb F(s)\). Indeed its \(D\)-th power is a nonzero
rational function of \(s^D\). Its action on the \(D\)
sections therefore preserves this independence.

Frobenius of the *entire* kernel gives
\(K(s)^{2^{56}}=K(s^{2^{56}})\).
At the required endpoints \(H_j<WT_n<2^{56}W\), so the
right side truncates to one. This can invert one copy
of the kernel by the other \(2^{56}-1\) powers. The
identity supplies no coefficient of \(U\).

## The ordinary sections also have full formal rank

For the ordinary series \(U\), at every depth its \(D\)
sections are independent over \(\mathbb F(s)\). To see
this, clear denominators. At all sufficiently high
indices \(v\), a relation would give a constant linear
combination of bits at distinct affine forms
\[
          PDv+c,\qquad c=r+P(b-Dh),\qquad 0\le b<D ,
\]
where \(h\) is a monomial shift. Their constants are
distinct and each is a unit modulo the slope, since
the slope uses only two and three. Choose any one form.
For each other form choose a different prime \(p=5\bmod6\)
not dividing the slope or its constant difference from
the chosen form. Impose valuation exactly one on this
other form by fixing \(v\bmod p^2\). These conditions
leave the chosen form a unit at every new prime. CRT
and Dirichlet's theorem therefore make the chosen form
prime infinitely often. Each other bit is zero, since
an odd ordinary mark in this progression has the form
\(q u^2\) with a prime \(q=1\bmod3\). This isolates
each coefficient of the proposed relation.

The clipped kernel \(K_n=\sum_{k<n}\beta^{T_k}s^{WT_k}\)
is a nonzero polynomial. By the same invertible
multiplication argument all \(D\) sections of
\(U(s)(s^{d_0}+zs^{d_1})K_n(s)\) are independent as
formal series. This proof permits arbitrary heights.
The following separate argument keeps both endpoints
inside the actual sampling box.

## A finite test with 100 cycles of common low bits

Take \(h=5600\), and write \(J=G/8\) for the number of
possible high indices \(u_j\). A fiber fixes all shared
variables of the tagged sampler, the **exact** signed
difference \(\delta=u_1-u_0\), and \(u_0\bmod2^h\).
It leaves only a common high translation free. Both
\(H_j\bmod2^h\), both \(d_j\), \(U\) and \(K\) are then
fixed, since \(H_1-H_0=M\delta\) and increasing both
indices by \(2^h\) increases both endpoints by \(M2^h\).
The residual slot functions on this finite fiber are
\[
             X_{jk}(u_0)=[s^{H_j-WT_k}]U(s),
                     \qquad j=0,1,\quad 0\le k<n .         \tag{3}
\]
At any depth \(\ell\ge22\) the \(n\) triangular
addresses in a row are distinct modulo \(2^\ell\), by
(2). Across rows, conditional on the shared variables,
\(M\delta\bmod2^{56}\) is uniform because \(M\) is odd
and \(J\) is a power of two larger than \(2^{56}\).
Thus the probability of **any** collision between rows
modulo \(2^{56}\) is at most \(n^2/2^{56}=2^{-12}\).
Outside that event (3) uses \(2n\) different ordinary
Cartier children at every depth from 56 through 5600.
Explicitly let \(a_{jk}=H_j-WT_k\bmod2^\ell\) be the
least nonnegative residue. Then (3) reads
\(\Lambda_{a_{jk},2^\ell}U\) at
\(\lfloor(H_j-WT_k)/2^\ell\rfloor\). The residual carries
are included. No coefficient at a negative index enters.

### Uniform upper on a prime coordinate along the fiber

We detail why conditioning on the difference and 5600
low bits is affordable for this estimate. Given \(\delta\),
the free \(u_0\) lies uniformly in an interval of length
\(J-|\delta|\) before the low restriction. Discard
\(J-|\delta|<J2^{-128}\), costing at most \(2^{-255}\)
by the triangular distribution. The remaining fiber
has \(J'\ge J2^{-h-129}\) points. Fix \(\delta\), the low
restriction and the multiplier index \(t\) of the
[averaged sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md).
They are independent of \(A_*,w_*,\kappa\). At one
specified position the progression has step
\(m'=8L2^h<X\) and length \(J'\).

The probability of any residue modulo \(m'\) is at most
\(2^{40}/(8F^2 M)\) by reduction modulo \(8L\) and the
shifted-residue estimate of the [tagged proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md).
For each row let \(u_{\rm first}\) be its first index on
this fiber. For its original signed \(i\), replace the
first progression value by
\[
 A_{\rm ref}-V(4i+1)^2(w_0+2Mt)^2+8Lu_{\rm first}.
\]
Use an interval of length \(m'J'\) with this as its
left endpoint and compare to the actual progression,
allowing a one-step endpoint convention. The reference
endpoints are common to all remaining random classes.
They stay in \([X/2^{35},X]\) by the clip and the
negligible one-step extension. The displacement is
below \(2^{52}LR\) since \(w_*-w_0\le2M\),
\(A_*-A_{\rm ref}<L\) and \(0\le\kappa<8\).
Endpoint movement and conventions cost at most
\(2^{85}R\) in log weight per class, by dividing the
displacement by \(m'\) and using \(\log X<2^{28}\).

Apply the [simultaneous character bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
at these common endpoints. The root mean square error
in average log-prime weight from \(Q=m'/\varphi(m')\)
is at most
\[
  \frac1{J'}\left(2^{125}\sqrt{X/(8F^2M)}+2^{85}R\right)
       < 2^{h+130}2^{-19000}<2^{-13000}.
\]
The middle inequality uses the tagged proof's estimate
at length \(J\). Applying Markov at \(2^{-1500}\) and
union over \(2n\) positions costs less than \(2^{-11000}\).
Thus outside the discarded fibers every position has
conditional prime probability at most
\(b=1.2302620\cdot10^{-7}\), by the same log endpoints
and [directed rounding](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md).
This uses the second moment over residue classes for
one prime sum. No prime-pair bound is conditioned on a
particular multiplier, center class or difference.

### Singleton evaluations witness a large rank

Before fixing the difference and the 5600 low bits,
condition only on the shared data as in the tagged proof.
Write \(p_0,p_1\) for the conditional zero and one prime
probabilities in a row. On its good shared classes,
\(p_0\ge1-nb\) and
\(p_1\ge na-2\mathbb E[\binom{W_1}2\mid{\rm shared}]\),
where \(W_1\) is the row's prime count and
\(a=1.2302618\cdot10^{-7}\). The two rows are then iid.
The averaged pair bound is \(x=\binom n2b^2\). Thus the
probability of exactly one prime across both rows is at least
\[
             2(1-nb)(na-2x-2^{-17000}).
\]
Use \(nb<.51602,\ na>.51600,\ x<.13314\).
Discard every draw with any ordinary false mark
(below \(1.31\cdot10^{-7}\) by the tagged proof), a
low-residue collision or a failed fiber estimate.
The remaining probability still exceeds **.241**.
Each remaining draw gives a row vector in (3) with
exactly one entry one, whose candidate is prime.

For a fixed retained fiber let \(m_f\) be the number
of different coordinates attained this way, taking
zero on discarded fibers. A given coordinate accounts
for conditional probability at most \(b\), since it
must be prime. Conditioning and then averaging yields
\[
                 \mathbb E m_f>.241/b>1950000.             \tag{4}
\]
Thus on some fibers **more than 1,950,000 columns**
of the actual ordinary-bit matrix (3) have private
singleton rows. Since \(m_f\le2n\), the probability
of more than one million such columns exceeds .12.
This is a rank witness over any field, simultaneously
for every depth between 56 and 5600. It rules out
expressing any witnessed column by the remaining columns
using coefficients fixed on the fiber. In particular an
exact scalar formula that simply retags a subset of (3)
must retain every witnessed coordinate, even if arbitrary
functions of the fixed metadata choose that subset.

## Frobenius of the answer

On a fiber attaining (4) the actual output values include
more than 1,950,000 distinct singleton tags. Every
unordered pair has a distinct nonzero sum by the
norm-one decoder. If a nonzero affine linearized polynomial
\[
                    c+\sum_{i=0}^d c_i Y^{2^i}
\]
vanished on all outputs there, its linear part would
vanish on every such pair sum. There are more than
\(2^{40}\) of them, so \(d\ge41\). This also allows
coefficients chosen separately for that fiber.

For a recurrence independent of the entire draw a
short rank test sharpens the result to the full cycle.
For a specified position the probability
it is the only prime in its row is at least
\(a-(n-1)b^2\) by the individual averaged pair bounds.
The probability it is the only prime in **both** rows
is therefore at least
\[
      (1-nb)(a-(n-1)b^2-2^{-17000})>2.8\cdot10^{-8}.
\]
These events are disjoint over the \(2n\) possible
positions. The total false-mark charge is below
\(1.31\cdot10^{-7}\), so at most five positions can
fail to occur as ordinary singleton words somewhere in
the legal sample space. The zero word also occurs since
the chance of two empty prime rows is at least
\((1-nb)^2(1-2^{-17000})\) before the false-mark charge.

**Finite control.** The [independent replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydissect.md)
split the first 768 first-row tags \(z^{51(2k+1)^2}\)
into six disjoint blocks of 128. All six had binary
rank 56 in the decoder's field representation. The
untwisted constant tag gave rank one. At least one
complete block occurs as singleton outputs. The legal
outputs then span the field over \(\mathbb F_2\).
Any universal affine Frobenius relation must vanish on
zero and on a binary basis. Reducing Frobenius powers
modulo 56 leaves a polynomial of degree at most \(2^{55}\)
vanishing everywhere, so every reduced coefficient is
zero.

These are obstructions to linear identification of
sections, fixed-coordinate deletion and closing a scalar
recurrence from its Frobenius conjugates. A direct
evaluation of a weighted combination with access to the
high translation may avoid individual coordinates. The
argument gives no running-time lower bound for that
problem. This note used no arithmetic jobs and makes no
change to the acquisition or proof budget.
