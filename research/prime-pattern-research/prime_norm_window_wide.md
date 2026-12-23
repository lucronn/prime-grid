# Isolating whole frequency classes using wider arithmetic gaps

## Protocol · 2026-12-20

The [whole-class experiment](prime_norm_window_twist.md) gave
a known coefficient of the desired count at narrow support.
Try to keep a profile of **unit width on each side** and
remove unwanted rational offsets simultaneously. A second
experiment spends the same residue budget on an ordinary
integer window. Compare both after including frequency scaling.

* Use positive integers \(G=2p^2\) with \(p\) prime and three
  modulo four near 1,440. Try the difference of the two complete
  filters on multiples of \(p^2\) and \(2p^2\). Target one
  class modulo \(G\), with no zero mode, and **no** unmeasured
  fractional corrections. Require the proof for every slot
  of the [three-row draw](prime_norm_window_turns.md). For the
  alternative, target a guarded integer half-width of at least
  four million. This would shrink the number of radial shells
  up to the same scaled cutoff by more than 110,000 relative
  to the symmetric half-width 6,032. Price the remaining work
  before assigning any gain in discovery time.
* New construction to test: force the center to agree locally
  with a small negative integer while staying a unit on the
  entire wheel. Use a nearby inert prime so the unavoidable
  missing prime at the center is easy to account for. Cover
  the exceptional congruences at three, seven and any primes
  in the scale, also the case where the negative surrogate
  contains the omitted prime away from zero. Verify the
  physical period cost, all nonzero offsets and preservation
  of the fixed primality proof. Try \(K=2^{166100000}\)
  with the same ratio of slope to anchor lengths, requiring
  less than 6,350,000 added period bits over the original
  unguarded wheel. Do not combine this residue with the old
  guard primes automatically. Recheck the error terms and
  costs with the new draw.
* Test the translation formulas, signed combinations, CRT
  exception list and candidate selection on exact miniatures.
  Compare a rapidly decaying Fourier sum with independent
  spatial evaluation. Check missing guards, the two valuation
  boundaries, a split prime used in place of an inert one,
  nonconstant signs and the zero frequency. No large labels
  or predictive data. Use small offline single-thread CPU
  replays and count diagnostics.
* Investigate the cost after combining arbitrary signed
  rational twists and profiles. Seek an absolute-mass bound
  even when the least common multiple of all denominators is
  too long for the usual complete-period argument. Try a
  truncated test function on the squared frequencies to
  recover the coefficient at zero. Require numerical and
  exact arithmetic checks of the test function, multiple
  labels, phase separation assumptions and alias controls.
  Separate the cost of literal truncation from collective
  evaluation or a different method of finding the parity.

## Outcome

Two different legal draws give exact evaluations as infinite
series. Their candidate distributions share the same probability
bounds. For each label \(M\) put \(R(M)=r_2(M)\), the full
signed ordered count, and write
\[
 A_f(\rho)=\pi\int f(s)J_0(2\pi\rho\sqrt{M+s})\,ds,
 \qquad G=4,210,802=2\cdot1451^2 .
\]
Use compact \(C^2\) profiles supported on the indicated interval,
with \(f(0)=1\). The profiles may be signed. The statements are
linear in the labels as well.

* On the first draw, for every such profile on \([-1,1]\),
  \[
    R(M)=G\sum_{k\equiv G/2\bmod G}r_2(k)A_f(\sqrt k).
                                                        \tag{1}
  \]
  The constant term disappears. Only one class out of
  4,210,802 remains, including all corrections at rational shifts.
* On the second draw the ordinary unweighted sum over all
  \(k\ge0\) gives \(R(M)\) for every such profile on
  \([-G,G]\). This is the cheaper of the two explicit lists.
  At the same certified accuracy the number of squared-frequency
  **indices** in the full cutoff falls by a factor of about
  **487,312** relative to the symmetric width 6,032 on the
  earlier [binary draw](prime_norm_window_binary.md).
  Even just perfect squares below the new cutoff number more
  than \(2^{166096427}\). These comparisons price an index
  range. They give no improvement in the direct discovery ETA.

The [truncated projection below](#a-test-for-combined-filters)
gives a further limitation. Even after mixing rational twists,
profiles, positions and all vectors at the same squared radius,
an enormous absolute mass must remain for the stated normalization
and individual denominator bound. The proof does not require
the common period to fit into the measured interval.

## Constructing both gaps

Keep \(H=332192840,\ X=2^H,\ Y=8\cdot3^{209590327}\),
\(D_3=3^{69863450}\), and the original wheel
\(m_0=8D_3\prod_{5\le p\le2^{25}}p\), over primes.
For this calculation take \(K=2^{166100000}\), slope length
\(K/2^{66}\), and the same widths, placement and proof as in
[the three-row scheme](prime_norm_window_turns.md). Start
with this base wheel separately for each line of the table.
The older auxiliary prime squares are replaced.

| scale \(g=\eta p^2\) | \(\eta\) | \(p\) | prime \(a\) | \(A=\eta a+G-1\) |
| ---: | ---: | ---: | ---: | ---: |
| 4,210,802 | 2 | 1,451 | 2,178,203 | 8,567,207 |
| 1 | 1 | 1 | 4,341,923 | 8,552,724 |

The required local identity is
\[
             r_2(gM+d)=0,\qquad 0<|d|<G.                 \tag{2}
\]
Use the small **negative** substitute \(-\eta a\) for
\(gM\). Put \(n=\eta a-d\). Then \(1\le n\le A\), and
the local substitute for \(gM+d\) is \(-n\). The negative
sign matters. It gives a contradiction between the binary
and odd-prime tests for representation.

1. Impose \(M=-a/p^2\bmod 2^{\lfloor\log_2 A\rfloor+2}\).
   Since \(a=3\bmod8\) and \(p\) is odd, \(M=5\bmod8\).
   After removing the power of two from \(gM+d\), its
   odd part is the negative of the odd part of \(n\)
   modulo four. Any nonzero sum of two squares has odd
   part one modulo four. Thus a surviving \(n\) must have
   odd part **three** modulo four.
2. For each prime \(\ell=3\bmod4\) through \(A\) other
   than \(3,p,a\), impose
   \(M=-\eta a/g\bmod\ell^{E_\ell}\), where \(E_\ell\) is
   the smallest even integer at least \(\lfloor\log_\ell A\rfloor\).
   Every odd valuation of \(n\) at this prime is strictly
   below \(E_\ell\), so it transfers to \(gM+d\) and
   excludes a representation. The prescribed class is a
   unit. At seven it is two modulo seven by the choice of
   \(a\). No conditions from split primes are needed here.
3. Keep \(M=1\bmod D_3\). Both choices have
   \(v_3(a+p^2)=6\). Thus odd valuations 1, 3 and 5
   at three transfer as well. To see all remaining cases,
   the odd part of \(n\) being three modulo four forces
   an odd number of inert primes with odd valuation. Only
   \(3,p,a\) can remain, omitting the entry 1, and all
   three together would require \(n\ge3^7pa>A\).
   Consequently \(n=b u\) where
   \(b\in\{3^7,p,a\}\), omitting 1, and \(r_2(u)>0\).
   Here \(u\le A/b\). This gives a short exact list
   from a small grid. Discard \(d=0\) and sites outside
   the requested interval. Some candidates for an extra
   guard can already be excluded by further congruences.
4. In ascending order of those offsets take distinct
   inert primes \(\ell>A\) in increasing order and impose
   \(gM+d=\ell\bmod\ell^2\). Each is already in the wheel.
   Its class is a unit because \(|d|<\ell\) and \(d\ne0\).
   This forces odd valuation one. Take residue one at all
   unused wheel primes and combine by CRT.

Every check is on the progression, independently of how many
positions the draw requests. The center remains a unit on
the entire wheel. Omitting the prime \(a\) is essential for
this last property. At the center \(r_2(gM)=R(M)\) since
multiplication by two preserves the count and a prime three
modulo four dividing a two-square norm divides both coordinates.

### Verification and cost of the congruences

The [first implementation](prime_norm_window_wide.py) sieved
every offset by odd valuations independently of the square-grid
exception list. The two lists matched. It also checked all
individual residue inversions before any full-size construction.

| Scale | Nonzero offsets | Ordinary odd lifts | Extra primes | Upper bound on added bits |
| ---: | ---: | ---: | ---: | ---: |
| \(G\) | 8,421,602 | 287,824 | 2,758 | 6,245,529 |
| 1 | 8,421,602 | 287,385 | 1,122 | 6,197,703 |

These conservative bit bounds use each lift divided by
the prime already in \(m_0\), integer bit lengths of
128-factor products, and the increase at two. An independent
odd-only sieve toggled the multiples of every power of each
small prime, and handled the larger primes by co-multiplier.
The first exception list comprised 1,120 from \(3^7\), 1,637
from 1,451 and one from \(a\). The other comprised 1,122
from \(3^7\). The two prime ranges used for the last step were
8,567,219–8,653,811 and 8,552,771–8,588,207. The separate
96-bit interval log calculations, in groups of 512, put the
ceiling of the extra log base two at 6,244,403 and 6,196,582.

## Signed filters on the common rational grid

Let \(f\) be supported on \([-1,1]\). For \(q=p^2,2p^2\)
on the first line define
\[
 B_q=q\sum_{q\mid k} r_2(k) A_f(\sqrt k)
     =\sum_{d\in\mathbb Z}r_2(qM+d) f(d/q).
\]
Indeed \(r_2(qk)=r_2(k)\), and Poisson summation on the
square lattice scaled by \(1/\sqrt q\) gives the second
expression. This also follows by summing the
[rational twists](prime_norm_window_twist.md).
The common grid is in units of \(1/G\). At its even indices,
\(r_2(GM+2j)=r_2(p^2M+j)\). Thus the exact combination is
\[
 2B_{p^2}-B_G
     =\sum_{d\in\mathbb Z}(-1)^d r_2(GM+d) f(d/G).
\]
It gives (1) by (2). No evaluation of an individual
fractional offset is needed for this identity. The zero
frequency cancels identically. For a split prime in place
of \(p\), the equality of multiplicities can fail.
On the second line apply ordinary Poisson summation and (2)
directly. The two complete evaluations remove all neighboring
terms at their own spatial scales.

## Comparing complete cutoffs at certified accuracy

Use \(w=1,G,6032\) for the first, second and reference
calculations, respectively. Choose
\[
 f(s)=(1-s^2/w^2)_+^\nu,\qquad \nu=2^{28},\qquad
 D=\sqrt X,\qquad L_w=2^{30}D/w .
\]
For \(t>0\) an order-\(\nu\) primitive of
\(J_0(2\pi\rho\sqrt t)\) is
\((\sqrt t/(\pi\rho))^\nu J_\nu(2\pi\rho\sqrt t)\),
by the Bessel derivative identity. Integrate by parts
\(\nu\) times. The endpoint terms vanish and Rodrigues'
formula gives
\(|f^{(\nu)}|\le 2^\nu\nu!/w^\nu\) inside the interval
since the Legendre polynomial has modulus at most one there.
Using \(|J_\nu|\le1\) and \(M+w<X\) yields
\[
       |A_f(\rho)|\le 2\pi w
                   \left(\frac{\nu D}{w\rho}\right)^\nu .
\]
Outside \(L_w\), dyadic annuli of vector radii starting at
\(2^j L_w\) contain at most \(25\cdot4^j L_w^2\) lattice
points each. Bound the bracket by \(2^{-2-j}\). Even allowing
all vectors, multiplier \(G<2^{23}\), up to \(2^{23}\)
slots and weights below \(2^{6030}\) from the
[packed read](prime_norm_window_binary.md), the tail is below
\[
   2^{H+60+10+23+6030+23+23-2\nu}=2^{-204671903}.
\]
For exact integer recovery use enough precision on the
retained terms too. This tail calculation grants their
evaluation for free when comparing list lengths.

The ordinary lists through \(L_w^2\) have lengths
\(1+\lfloor 2^{H+60}/w^2\rfloor\), so the ratio of
the old to the new differs from \((G/6032)^2=487311.853448\ldots\)
by less than \(2^{-100}\). The first draw uses
\(2^{H+60}/G\) indices up to rounding, a factor of \(G\)
more than the second. This is an index comparison at one
specified certified cutoff, before removing absent shells.
Perfect squares alone give at least \(\lfloor L_G\rfloor\)
positive represented indices on the second list. On the
first list all squares of odd multiples of 1,451 survive.
None of these costs has been converted into a saving on an
already executable search.

For address recovery take \(R(M)/8\bmod2\) at each
position. Sum the marks modulo two and XOR their one-based
addresses per row. Use the first odd row among the first
two, otherwise the third, and reject an empty address.
The same operations can be obtained by rounding subset sums.
Singletons suffice for the stated lower bound. The arithmetic
cost of reading the sums remains the bottleneck.

## A test for combined filters

Write \(e(t)=\exp(2\pi i t)\). In the two constructions the
coefficient of a shell with index \(k\) can be expanded using
rational phases \(e(\theta k)\). For (1) the expansion has
\(G\) terms \((-1)^j e(jk/G)\) for \(0\le j<G\). Allow
arbitrary finite combinations, signed or complex, with profiles
that can be selected after the draw. Use the following scope.

* Each phase \(\theta=a/b\) is reduced and
  \(b\le2^{332000000}\). There is no bound on the least
  common multiple. Use distinct labels \(M_i\) in one draw,
  coalescing repetitions. Let \(R_i=\sqrt{M_i}\).
* Each \(f_{i,\theta}\) is \(C^2\), supported in
  \([-2^{23},2^{23}]\), with all weights included.
  Let \(A_{i,\theta}\) denote its radial transform about
  \(M_i\). Require
  \(\sum_{i,\theta}(\|f_{i,\theta}\|_1+
  \|f''_{i,\theta}\|_1)\le 2^{2048}\).
* Normalize the largest absolute **central** coefficient to
  one. This means the coefficient of \(r_2(M_i)\) after
  applying the [translation formula](prime_norm_window_twist.md)
  at offset zero:
  \[
    C_i=\sum_{\theta=a/b}g_b(a,0) D_b(M_i) f_{i,\theta}(0),
    \qquad \max_i|C_i|=1 .
  \]
  Here \(D_b(M)=r_2(b^2M)/r_2(M)\) where defined, extended
  by the local product in that formula at zero counts. This
  normalization applies to the two actual masks, including
  subset sums and packed weights after dividing by the largest
  coalesced weight. For the polynomial profiles,
  \(\|f\|_1\le2w\) and \(\|f''\|_1\le 8\nu^2/w\).
  Auxiliary rules that separately know the arithmetic value
  of other offsets could go beyond this center test.

Put \(Z(k)=\sum_{i,\theta}e(\theta k)A_{i,\theta}(\sqrt k)\).
The following two inequalities price a literal list after
all cancellations **inside** each shell:
\[
 \begin{aligned}
  \sum_{k\in I}r_2(k)|Z(k)|&<2^{-83000000}
       &&(I\subset\mathbb Z_{>0},\ |I|\le2^{67}),\\
  \sum_{k\ge1}r_2(k)|Z(k)|&>2^{165990000}.
 \end{aligned}                                                   \tag{3}
\]
The first follows immediately from the
[individual Bessel bound](prime_norm_window_shell.md), with
\(|A_{i,\theta}(\rho)|\le2^{12}\|f_{i,\theta}\|_1/\sqrt{\rho D}\)
at \(\rho\ge1\) and \(r_2(k)\le2^{1026}k^{1/8}\).
For the second, the challenge is to retain a lower bound
after the different twists have been summed.

### Recovering the center without working modulo the common period

Fix a label \(M=M_*\) with \(|C_*|=1\). For any periodic
function of \(k=u^2+v^2\), use \(\mathbb E\) to denote
the mean over a complete period of both \(u,v\). For a
single reduced phase this is \(g_b(a,0)\), by the two
quadratic sums. We will build an auxiliary **test function**
\(\Psi_T(k)\) with Fourier support only at denominators
at most \(T=2^{8192}\). It is used for a proof, never
constructed at this size. Its response satisfies
\[
 \mathbb E\Psi_T(k)e(ak/b)=g_b(a,0)D'_b,\qquad
 1\le D'_b\le D_b(M),\quad D'_b=D_b(M)\text{ for }b\le T.       \tag{4}
\]
This avoids completing any sum at the full common period.

Only split primes \(p=1\bmod4\) need correction. Write
\(\alpha=p/(p-1),\ \lambda=1/(1+v_p(M))\), and define
\(B_t=t(t+1)/(t+\alpha)\), \(B_0=0\),
\(c_t=B_t-B_{t-1}\), and
\(\ell_t=(\alpha-1)(t-1+2\alpha)/(t-1+\alpha)\).
For \(t\ge1\) take
\[
 \Delta_{p,t}(k)=\lambda\left(
 c_t[\,p^t\mid k\,]-\ell_t[\,v_p(k)=t-1\,]\right).
\]
Here \(0<c_t\le1\), \(0<\ell_t<1\). Indeed
\(c_t=t(t-1+2\alpha)/((t+\alpha)(t-1+\alpha))\)
and \(1<\alpha\le5/4\). For uniform \(u,v\bmod p^t\)
the squared norm is the product of two independent uniform
residues by an invertible linear change using a square root
of minus one. Thus
\[
 \Pr(p^t\mid k)=p^{-t}(1+t/\alpha),\qquad
 \Pr(v_p(k)=t-1)=t p^{1-t}/\alpha^2 .
\]
This gives \(\mathbb E\Delta_{p,t}=0\).

Test against a phase of reduced denominator \(p^j\).
The untwisted test function one has response \(p^{-j}\).
After dividing by that response the contribution of the
correction is
\[
 \begin{cases}
 0 &j<t,\\
 \lambda(2t-B_{t-1}) &j=t,\\
 \lambda c_t &j>t .
 \end{cases}
\]
For \(j<t\) the phase is constant one on the support.
For \(j=t\), the mean of the phase on all sites divisible
by \(p^{t-1}\), counting the indicator in the average,
is \(p^{-t}\). This follows by expanding that indicator
in characters of lower denominator. On multiples of \(p^t\)
the phase is one. Subtraction and the two displayed probabilities
give the middle entry. For \(j>t\), every Fourier shift of
\(\Delta_{p,t}\) leaves the denominator \(p^j\) unchanged,
so its response is the value at zero times \(p^{-j}\).
All three contributions are nonnegative. Summing them for
\(1\le t\le j\) yields \(2\lambda j\), exactly the correction
in \(D_{p^j}(M)\).

Now take
\[
 \Psi_T(k)=\sum_{\substack{d\le T\\p\mid d\ \Rightarrow\
                                  p=1\bmod4}}
                         \prod_{p^t\parallel d}\Delta_{p,t}(k).
\]
For fixed \(b\), only \(d\mid b\) contribute by CRT.
The correction factors multiply with the same common phase
\(g_b(a,0)\), including its possible zero at twice an odd
denominator. This proves (4). Each summand has period \(d\)
and modulus at most one. The loose bounds
\(\|\Psi_T\|_\infty\le T^2\) and Fourier coefficient absolute
sum \(\le T^3\) suffice, using the sum of the individual
finite expansions. The test is meaningful even if there
are exponentially many unrelated denominators.

### Locating a large Fourier coefficient of the profile

Form \(F(s)=\sum_{\theta=a/b}g_b(a,0)D'_b f_{*,\theta}(s)\).
At split \(p\), \(1+2t\le3^t\le p^{.7t}\). Hence
\(|g_b|D_b\le2b^{-.3}\) and also \(|g_b|D_b\le1\)
by the local factors. A compact \(C^2\) profile satisfies
\(\|f\|_\infty\le\|f\|_1+\|f''\|_1\), by comparing to
a point in the next unit interval and integrating the
derivative. Thus (4) gives \(|F(0)-C_*|<2^{-400}\).
With \(\widehat F_+(t)=\int F(s)e(ts)\,ds\), Fourier
inversion supplies a signed \(t_0\) with
\[
   2^{-2100}\le |t_0|\le2^{2100},\qquad
   |\widehat F_+(t_0)|\ge2^{-2104}.
\]
Indeed below that band the omitted integral is at most
\(2^{1+2048-2100}\), and above it the same bound follows
from two integrations by parts. The two middle intervals
would otherwise contribute at most one eighth.

### Incomplete averages on a frequency square

Set \(\sigma=\operatorname{sign}(t_0)\),
\(\rho_0=2R_*|t_0|\), and \(L=D2^{-40000}\).
Use the square of \(L\) consecutive integers on each axis
starting at \(\lceil\rho_0/\sqrt2\rceil\). Throughout,
\(\rho=\sqrt{u^2+v^2}\) differs from \(\rho_0\) by less
than \(3L\), with
\(D2^{-2114}\le\rho_0\le D2^{2101}\).
Two mean estimates suffice.

* For \(e(\beta k)\) with reduced denominator
  \(q\le2^{332000000}T\), the square mean differs from
  the complete mean by less than \(2^{-104000}\). In one
  coordinate every normalized quadratic Gauss coefficient
  is bounded by \(\sqrt{2/q}\) by squaring and summing
  shifts. For nonzero frequencies \(j\) the normalized
  interval coefficient is at most
  \(q/(2L\min(j,q-j))\). Thus the one-axis error is
  at most \(\sqrt{2q}(1+\log q)/L\). Multiplying the two
  axes, the error is at most
  \(4(1+\log q)/L+2q(1+\log q)^2/L^2\). The claim uses
  \(1+\log q<2^{28}\). This is where the individual
  denominator bound matters. At much larger \(q\),
  \(e(k/q)\) can be nearly constant on the box even though
  its complete mean is tiny.
* For \(e(\beta k+\delta\rho)\), any real \(\beta\) and
  \(2^{-8000000}\le|\delta|\le2D\), the mean has modulus
  below \(2^{-200000}\). Freeze \(v\), difference once
  in \(u\) with \(1\le h\le J=2^{110000000}\), and omit
  \(h<2^{109000000}\) by the trivial bound. Their fraction
  is below \(2^{-1000000}\). The second derivative of the
  differenced quadratic is zero. That of the radial phase
  has absolute value within a factor 64 of
  \(\mu=h|\delta|/\rho_0^2\), using
  \(-3\delta v^2u/(u^2+v^2)^{5/2}\) before integrating
  over the shift. Here \(\mu<2^{-56000000}\) and
  \((L-h)^2\mu>2^{1000000}\). The
  [second derivative estimate](prime_norm_window_shell.md)
  bounds the normalized differenced sum by
  \(2^{20}(\sqrt\mu+1/((L-h)\sqrt\mu))\).
  The square of the initial mean is bounded by \(2/J\)
  plus four times the average absolute differenced sum
  by the shift inequality. This proves the stated bound.
  The omission of small shifts is needed for small
  \(|\delta|\).

### Pairing with a single selected label

The [Bessel expansion](prime_norm_window_shell.md) gives
\[
 \sqrt{\rho D}\, Z(k)=
 \frac12\sum_{i,\theta,\,s=\pm1}
     \sqrt{D/R_i}\,\widehat f_{i,\theta,+}(s\rho_0/(2R_i))
        e(\theta k+s(\rho R_i-1/8))+E,\qquad |E|<2^{-37800}.
\]
The sign variable here indexes the two traveling waves.
For complex profiles their coefficients need not be conjugate.
To check the error, the derivative of each positive-sign
transform has modulus at most \(2^{26}\|f_{i,\theta}\|_1\).
Freezing the argument costs at most \(3L/(2R_i)\) times
this derivative and the amplitude \(\sqrt{D/R_i}<2^8\).
The remaining relative errors, before the profile norms
and amplitudes, are bounded by
\(10((\rho R_i)^{-1}+2^{23}/R_i^2+\rho 2^{46}/R_i^3)\)
from the square-root expansion and Bessel remainder.
Both bounds fit after summing the declared norm budget.

Multiply by \(\Psi_T(k)e(-\sigma(\rho R_*-1/8))\) and
average over the square. All unmatched radial terms have
\(|sR_i-\sigma R_*|\ge2^{-8000000}\), since distinct
labels differ by at least \(m_0>2^{158730940}\). They
meet the second estimate. The first estimate replaces
the matched terms by the complete average in (4).
Even multiplied by \(2^{2048+8}T^3\), the two mean errors
are below \(2^{-70000}\) together. The expansion error
times \(T^2\) is below \(2^{-21000}\). The remaining term is
\(\frac12\sqrt{D/R_*}\widehat F_+(t_0)\). Thus the original
paired mean has modulus above \(2^{-2106}\).
Dividing by \(T^2 D2^{1053}\) and multiplying by \(L^2\)
gives the second bound in (3). All vectors at the same
radius have the same coefficient, so passing from this
square to complete shells is valid.

Consequently even an adaptive list of \(2^{67}\) positive
frequencies cannot correct a constant-term error of \(1/4\)
in these normalized units by literal summation. For the
zero-mode-free formula (1), one prime gives an integer
contribution of eight. The bound is on absolute mass and
truncation. Further cancellation **across** radii by an
independently evaluated identity remains possible.

## Replay and charge

Use one low-priority offline M4 thread per invocation.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wide.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_dual.py
~~~

* The [gap replay](prime_norm_window_wide.py) includes
  102 signed profile comparisons using
  \((1-s^2)^3(1+s-9s^2)\) at normalized distance \(s\).
  Both omitting the corrections without the guards and
  dropping the alternating sign broke all 102. Using a
  split prime broke 14 center checks. A separate scan for
  miniature gaps through 65,000 at scale 18 and width
  \(1/2\) found 20 panels. All matched direct enumeration,
  with nine odd answers and 20 failures of widening to one.
  The rows in the separate selection check use isolated
  centers and test the two dilations against direct counts.
  They cover 1,056 sites on 96 panels, branches 48, 23,
  25, with 60 small proofs confirmed by trial division,
  16 rejects and 20 empty results.
* For a check independent of the compact interpolation take
  the radial Gaussian \(\exp(-\pi t|x|^2)\). The spatial
  difference is \(\sum_{j\ge0}(-1)^jr_2(j)\exp(-\pi tj/g)\)
  and the dual side is \(g/t\) times the sum of
  \(r_2(k)\exp(-\pi k/t)\) in class \(g/2\bmod g\).
  Take \(g=2p^2\), \(p=3,7,11\), and
  \(t/p^2=1/2,1,2,3\). Truncating both lists at 100,000
  costs below \(10^{-300}\) by \(r_2(k)\le 9k\) for
  \(k\ge1\) and the differentiated geometric sum.
  All 12 floating checks matched to \(10^{-11}\) and the
  wrong class failed all 12. At the initial fixed temperatures
  only two signals exceeded \(10^{-9}\), so the replay scales
  the temperatures. Separately, 16 ball integrals of the
  Legendre form at degree three overlapped the Bessel
  polynomial primitive, with radii below \(2^{-48}\).
* The [projection replay](prime_norm_window_dual.py) compared
  the local correction with 3,891 exact density entries and
  102 integer polynomial identities modulo cyclotomic
  polynomials covering 10,335 primitive phases. It includes
  nonunits and unequal phase and test conductors. A mixed
  period of 325 gave 7,800 Fourier comparisons including
  5,920 truncated responses below the full correction.
  All 1,341 interval completions passed. A near-zero phase
  outside the assumed size range missed the complete mean
  by more than .99. The radial controls used 48,960 points
  at four box sizes with complex asymmetric amplitudes.
  Omitting split corrections failed all four boxes. Four
  near-coincident controls retained the unwanted cross term.
  The small numerical tests check formulas. The inequalities
  above give the physical scale estimates.
* Two parameter scans, two gap invocations and one projection
  replay used 4.83 CPU seconds and 5.08 summed wall seconds,
  peak RSS 125,435,904 bytes. Independent verification used
  .33 CPU seconds and .37 wall seconds with peak RSS
  109,461,504 bytes. There were also independent analytic
  checks of the local corrections and differencing argument.
  No cloud, GPU, predictive holdouts or production search.

### Physical supply and discovery price

With the larger of the conservative added period bounds,
the [old base-wheel estimate](prime_norm_window_turns.md)
gives \(mK<Y2^{-104471}\) since
\(450000+5900000-6245529=104471\). The slope and placement
bounds still give \(0<nS-Y<mK\). The unit ratio
\(\varphi(m)/m\) and the prime support of every pair step
are unchanged. Both \(m\) and \(mZ(j-i)\) in absolute
value are below \(X\). Use the same
[conditional endpoint estimate](quadratic_line_radius_strip_grh.md).
At the new length, the pair error exponent
\(H/2+31+66-166100000=-3483\) is below \(-180\).
The composite-mark endpoints through \(2^{128}\) have
exponent \(H/2+30+128-166100000=-3422\), and
\(\sqrt X/K=2^{-3580}\). Thus all three bounds in the
[original probability calculation](prime_norm_window_turns.md)
apply. Under Dirichlet GRH, there are more than
\(2^{166099973}\) prime starts at each slot and spacing,
with zero prior exclusions. No independence assumption on
the prime values within a row is needed. The conditional
floor after the original execution losses is
\(0.5137469193955497\ldots\) **if the arithmetic arrives
on time**. This uses the individual mark and address route,
without relying on an overflow estimate for the old packed
distribution.

The three independent row draws require 124,574,976
byte-aligned input bytes. Keep 120 seconds for input, three
setup hours, 75 reserve days, .001 seconds per position
and the seventh-root primary and independent replay costs
of 652,514,127 and 664,385,680 equivalents at .0066899224
seconds each. The remaining 16,226,733 whole seconds must
cover wheel construction, CRT assembly, all acquisition,
rounding, address recovery, retries and handoffs. Only
the prime and residue lists were built for the physical
guard check. No throughput for full-width CRT assembly
is assumed. At 320 decimal GB/s, even a single bit for
each of the perfect squares through \(L_G^2\) costs over
\(2^{166096360}\) years. Retire direct list evaluation.
The [independent direct model](prime_near_stream_order.md)
still gives 138,830–159,129 T4-years, with 150,971–173,427
in the [clustered model](prime_near_affine_trials.md). The
separate [dense affine calculation](prime_norm_window_affine.md)
uses its own proof and setup prices.

### Next calculation

Integrate all radii together using the Mellin transform of
the new integer gap and \(4\zeta(s)L(s,\chi_4)\).
Test the functional equation, both endpoints, the pole
and an explicit remainder against small guarded integer
windows. Test if a contour assembled from analytic pieces
can avoid traversing heights on the scale \(M/G\).
Charge the evaluation of each piece and the extraction
of a position from the combined rows. Reject a reader
that requires the unknown coefficient in its own remainder.
