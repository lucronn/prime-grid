# Reading the Gaussian rows by modular theta evaluation

## Protocol · 2026-12-20

Use the [three-row law](prime_norm_window_turns.md) and the
[shifted bin result](prime_norm_window_caps.md), TF25, zero prior
exclusions, the original deterministic certificate and independent
replay. The desired improvement is in the price of obtaining the
answers. No new predictive data or prime-rate fitting. Tiny exact
integer and certified numerical CPU tests, one low-priority offline
thread, no production labels, GPU or cloud. Count failures and
independent reviewer work separately.

* First contract the prefix sums analytically, including both endpoints.
  Test the mixed first differences on the reachable matrix. Try
  matching the reviewer's \(6n-2\) distinct paired prefix evaluations
  with \(2n+3n\) unary endpoints. Also test a shift of bin width to
  \(n/(n+1)\), with \(2n+1\) endpoints per side. Verify the threshold
  at each bin edge, including the terminal partial bin. Distinguish
  the pointwise calculation from the scalar after summation.
* Exchange the sum over magnitudes with the diagonal extraction.
  Use the unrestricted complex theta square, with exactly eight
  orientations on each desired level. Test a single integral with
  all three rows combined by geometric digit weights. Replace the
  field position code by the bits of the one-based address. Credit
  only singleton successes and charge all false marks. Keep both
  flags and the complete last code. Pack the integer counts in
  radix \(2^{90}\) at physical size. Bound the overflow probability
  on the actual law with an elementary first moment before claiming
  a success floor. Price the actual recovered integer and algorithm.
* At \(L\) equally spaced points with radius \(2^{-a/L}\), test
  whether lower turns disappear by integer divisibility and upper
  turns by an absolute tail bound. Include \(L=1\), nontrivial
  aliases of both signs, negative indices, the origin, and the last
  slot at both widths. Use FLINT complex balls for the actual
  modular theta values. Require equality after rounding and
  extraction with independent positive counts. Deliberately use
  too few radix bits, insufficient damping and shortened precision.
  Test several small contours and individual evaluations at growing
  bit lengths before pricing the minimum storage and precision of
  a direct absolute-precision implementation. No speed projection
  from timing one sample.
* Test whether sparse angular sampling avoids this tradeoff.
  Allow the entire input in choosing arbitrary nodes and nonnegative
  weights, then one fresh uniform common rotation. Seek a lower
  bound on the actual mean-square error with the whole row weight,
  for every radius in the open unit interval on a successful draw.
  Use the coefficients at a prime slot \(N\), the half triangle
  below \(N\), and a signed tilt to make the real centered Fourier
  transform nearly nonnegative. Check the dyadic and odd local
  factors, all prime powers, the truncation and square mean, broad
  and narrow arcs and the unreflected control. Target variance above
  \(N/2^{400}\) with \(2^{67}\) nodes. Limit conclusions to the
  stated numerical estimators. Test the physical constants by
  inequalities and require exact local histograms or enclosed
  numerical decisions. Preserve the earlier proof and replay costs.

### Tail and costs before numerical runs

Compare deterministic damping for \(L\le X=2^{332192840}\)
with a shorter choice using the actual random start. Use
\(L=1\), fixed \(L\le 2^{67}\), or a multiple of \(m\) fixed
given just the spacings. For small \(L\) use
\(\gcd(N+kL,m)\le56(1+kL)\) in a divisor first moment,
and for \(m\mid L\) use the unit bound. For the carry on the
central packet try the signed first moment at the wheel,
before any prime-density hypothesis. Aim for less than
\(2^{-60}\) joint numerical alias and carry loss with
\(a\le6300\) for these choices, allowing no contamination
from the origin. No advance is credited for reducing this
parameter without reducing the bit cost of recovering the
requested digits. Check the zero angle, then individual
magnitudes over the whole circle and the actual positive
average.

### Exact rational phases after the first contour tests

The 27 small contour tests passed, but an individual modular
evaluation at height 1,024 failed the absolute radius target
at the initially chosen \(2h+6430\) precision. A repeat with
\(3h+6430\) passed through height 4,096. Compare instead
\(\tau=(r+ig)/L\) for integers \(r,g,L\). Use exact integer
translations and inversions to ensure imaginary part above
one fifth at the transformed point. Track the three possible
theta constants and the fourth root of unity on the square.
Reduce the row phases with integer remainders before any ball
operation. Seek near half-height precision plus packet bits
for ordinary angles and a uniform full-height bound on the
size of the answer. Check every angle in small periods against
the library, the imaginary axis, angles of small denominator,
the three possible images and omitted multipliers. At physical
parameters take \(L=2^H,\ g=2^{27}\) so no lower alias occurs
and every upper alias is damped deterministically. Charge the
number of nodes and the work of their transformations.

### Common rotations and importance sampling

The integer phase version passed the original direct-node
controls. Count the modular orbits at a full dyadic grid, even
if the three transformed theta constants and conjugation are
free. Test whether a nonuniform probability density adapted to
the entire input can fix single-node sampling. Bound the mean
absolute integrand, using subharmonicity at a smaller radius
and the gap before the next nonzero address. Keep the real
part for the separate common-rotation variance estimate. For
the tilt, truncate by \(D=2^{1000000}\), use prime cutoff
\(2^{256}\), and test major arcs of size \(2^{10000000}\).
Compare single-node, positive multisample, and standard
uniform-grid costs. Verify the integral and all normalizations
on finite histograms and exact residue counts. Aim for bounds
on the estimator's second moment, without inferring a fixed
probability of success from variance.

### Can a biased draw of the common rotation fix the variance?

After the complete local tests, try a stronger bound on the
real output of the entire weighted quadrature. Let \(N\) be a
prime slot, \(h=m-N<0\), use the truncated centered tilt
\(W_D(m)\) and now multiply by
\[
      B(m)=\sum_{Q<q\le2Q,\ q\ \rm prime}
            \chi_{-4}(q)\big(q[q\mid m]-1\big),
      \qquad Q=2^{6000000}.
\]
At the target each new local average should exceed one half.
At any shifted or reflected slot it should be \(-1/q\)
unless \(q\) divides a specified difference or sum. Use
the weight \(1+h/N\), reciprocal damping, and the aperture
of the positive quadrature as Fourier coefficients of a
test function on the rotation. Bound its supremum by
separating all distinct fractions with these prime
denominators, then correlate against the actual real
answer. Enlarge the major arcs to \(2^{40000000}\) and
include any exceptional primes in the denominator. Seek
a mean absolute error above \(2^{2000000}\) even after
choosing the node geometry from the entire draw. Test
the new local identity, both real branches, the test
polynomial bound, the cross terms, the optimum density
and the failure of using the displaced argument \(h\)
in the new factor. Price the estimator and distinguish
a large moment from a lower bound on the probability
of a wrong decision.

To cover the square of even the worst central value before
a carry test, increase the auxiliary powers to \(Q=2^{29000000}\),
\(T=2^{100000000}\). Use only the elementary \(D^3\) bound on
the expanded additive weights. Target a mean absolute
integrand above \(2^{25000000}\) for the real common rotation,
giving a mean-square bound on every draw with a prime,
including a possible overflow. Also test what averaging
ordinary samples from the variance-minimizing density can
return before any modular postprocessing.

## Result

One real number rounded to an integer and reduced modulo
\(2^{6033}\) suffices to read **all three rows**. For a single
evaluation the necessary absolute precision is unaffordable.
Alternatively one can compute individual values of the integrand
using modular transformations, without listing the squares.
The largest test evaluated one 16,384-bit point at 14,542 bits
of precision in .091 CPU seconds, compared with 1.77 seconds
for a direct high-precision check. No end-to-end gain follows.
The contour with moderate precision needs far too many points.

There is also a limit on replacing the full contour by a small
positive average. Even allowing the node positions and weights
to depend on the entire input, a fresh common random rotation
has real mean-square error greater than \(N/2^{400}\) whenever
one slot is a prime \(N\). Even importance sampling that rotation
with an arbitrary positive density has variance above
\(2^{49999998}\). These results allow up to \(2^{67}\) nodes,
including coincident nodes. They concern the specified unbiased
numerical estimators. A symbolic coefficient calculation, signed
weights, or a different nonlinear estimator remains open.

## The prefix calculation

Use the [shifted bins](prime_norm_window_caps.md) with normalized
squares \(z=nx/(2Y),w=ny/(2Y)\). On every relevant residue
\(z+w=n+j+e,\ 0\le e\le e_0=1/(8n)\). With ordinary cumulative
sums \(U(t)\) for \(z<t\), \(V(t)\) for \(w\le t\), left-closed
first bins of width \(h=1-1/(4n)\) give the products
\[
 (U((i+1)h)-U(ih))(V(2n-1+e_0-ih)-V(n-(i+1)h)),
 \qquad 0\le i<2n.
\]
The same formula holds inside the cyclic coefficient at the
target, with the original unary weights. Over characteristic
two it is the result of first summing the common prefix nodes.
The top boundary uses \(4n-1\) paired prefix products. The
bottom uses \(2n-1\), since only \(i<n\) have positive lower
endpoint. The two sets are disjoint. There are \(2n\) first
and \(3n\) second endpoints.

For common-origin prefix factors this **\(6n-2\)** count
is sharp on the original pointwise problem. Restrict to the
[reachable square matrix](prime_norm_window_turns.md), with the
nonzero common unary weights divided out. An endpoint pair gives
an initial rectangle. The coefficients of these rectangles are
uniquely the mixed first differences of \(M_{ij}=[n\le i+j<2n]\)
with zero extension on the high side. In the interior their
nonzero diagonals are \(i+j=n-2,n-1,2n-2,2n-1\). The two
terminal corners give the remaining two. Reversing both
axes gives the same count, and reversing just one gives
\(6n-1\). Thus even this optimal direct prefix expansion
asks for 25,165,816 paired scalars at \(n=4194303\).

For fewer distinct one-variable endpoints, instead use
\(h=n/(n+1)\), \(0\le i\le2n\), with an upper endpoint
\(H_i=2n-1+e_0-ih\) and lower \(L_i=H_i-n\).
At a wanted hit, \(z<(2n+1)h\) and in its bin
\(w+ih>n-h>n-1+e_0\), with \(w+ih\le2n-1+e_0\).
Both rejection inequalities follow by the same slack.
Now \(L_i=H_{i+n+1}\) for \(i<n\) and the other lower
endpoints are nonpositive. This uses \(2n+1\) distinct
endpoints on each side and \(6n\) paired terms.

### Why one more endpoint on both sides helps

The independent reviewer obtained a matching total of
\(4n+2\) for common-origin prefixes with arbitrary linear
combination of their products. Here the thresholds may
depend on spacing but must serve all anchors on the row.
Write \(L=2n,\ S=m\Delta\),
\(J=\lceil4\Delta/K\rceil,\ \beta=o+mK/4-nS\) as in the
[original sampling law](prime_norm_window_turns.md).
On both axes round square roots of
\(2(i+t/J)S+\beta\) down to the original fixed classes
modulo \(2m\), then square. Use \(0\le i<L,\ t=0\)
and \(0\le i<L-1,\ 1\le t<J\). These centers are
positive, lie below \(4Y\), and remain strictly ordered
because \(2S/J\) exceeds the rounding loss
\(4m\sqrt{4Y}\). For a pair of offsets \(t,r\) with
\(t+r=0,1,J,J+1\) the resulting anchor is in the
permitted interval. Before rounding it is \(K/4\) or
\(K/4+\Delta/J\), after subtracting a whole turn when
necessary. The forced matrices are respectively
\(M_0,M_0,M_1,M_1\), where
\(M_\nu(i,j)=[n\le i+j+\nu<2n]\).

At least \(L\) prefixes on each side are necessary by rank.
If the first side has exactly \(L\), the \(L\) nonempty states
are all used, in order, at \(t=0\). At each \(t>0\) the
sample for \(i\) uses state \(i\) or \(i+1\), since it lies
between these two. The \(L-1\) states must be distinct by
the full rank of \(M_1\) on the smaller square against
\(r=J-t\). Thus they skip exactly one state \(h(t)\), i.e.
\(i\) is shifted precisely for \(i\ge h(t)\).
The matrices at offsets \((1,0)\) and \((0,1)\) force
\(h(1)=L-1\) and \(h(J-1)=0\). For the latter, every
second-axis sample at \(r=1\) has the same column against
all baseline first states as the corresponding \(r=0\)
sample. The relation at \((J-1,1)\) then forces the shift.

The skip position is nonincreasing and drops at most one
per step. A drop by two would give the same state to
\(i,t+1\) and \(i+1,t\) for some \(i\), yet these have
different rows against \(r=J-t\) in the two copies of
\(M_1\). For \(0\le j<n\), put \(i=n-1-j\), and take
\(i<h(t)\le i+n-1\). On the second side at \(j,J-t\),
the baseline state \(j\) fails against first state \(i\)
and state \(j+1\) fails against first state \(i+n\)
from sample \(i+n-1,t\). Hence an extra column state is
needed between \(j,j+1\) for every such \(j\). This costs
at least \(3n\) prefixes on the second side. Exchanging
axes gives the other case. This argument concerns the
pointwise gate before the requested scalar is taken.

## Replacing all the endpoints by one integral

Use the [three Gaussian rows](prime_norm_window_turns.md)
with widths \(n_i=2^{d_i}-1,\ (d_i)=(22,21,21)\).
Write \(M_{ij}=A_i+jS_i\) for \(0\le j<n_i\);
\(2^{H-30}<Y\le M_{ij}<2Y<X=2^H,\ H=332192840\).
Every label is five modulo eight, one modulo
\(3^{69863450}\), two modulo seven and a unit on the TF25
wheel. All labels in all rows are congruent modulo the
same \(m\). Draw the original six words with zero prior
exclusions. Denote by \(r_2(M)\) the number of ordered
signed integer pairs of sum of squares \(M\), including
the origin at zero and zero for negative arguments.
The positive count of \(x^2+4y^2=M\) at a label is
\(r_2(M)/8\). Neither an axis nor the diagonal can occur.

Put \(B=2^{90}\), \(b_i=\sum_{s<i}(d_s+1)\). For the
one-based position \(j+1\) let
\[
 w_{ij}=B^{b_i}
   \left(1+\sum_{k<d_i}B^{k+1}\operatorname{bit}_k(j+1)\right),
 \qquad C=\sum_{ij} w_{ij}r_2(M_{ij})/8.
\]
The three rows use 67 ordinary digits, \(P=6030\) bits.
If each row's total positive count is less than \(B\),
every digit fits. Taking just the low bit of each digit
gives the parity and the XOR of the one-based indices of
all odd slots. Use the first odd row among rows one and
two, or row three otherwise. Propose the decoded nonzero
index, failing at zero. A singleton always decodes to
the correct slot. The earlier probability argument credits
only singleton selections and therefore works with this
code, including multiple marks and collisions.

For \(|z|<1\) let
\(\Theta(z)=\sum_{u\in\mathbb Z} z^{u^2}\).
At \(z=\rho e(t),\ e(t)=\exp(2\pi i t)\), integrate
\[
 F(t)=\tfrac18\operatorname{Re}
       \left(\Theta(z)^2\sum_{ij} w_{ij} z^{-M_{ij}}\right)
\]
over one period. Absolute convergence gives exactly \(C\).
For a row set \(y=z^{-S_i}\). Start with \(U=1,V=0\);
at bit \(k\) set \(s=y^{2^k}\) and update simultaneously
\[
 U\gets (1+s)U,\qquad V\gets (1+s)V+B^{k+1}sU .
\]
Its entire contribution to the weight is
\(B^{b_i}z^{S_i-A_i}(U-1+V)\). The subtraction removes
address zero. All 8,388,605 positions use just 64 such
updates and one theta square per angle.

### Carry and damping estimates

A fixed slot at fixed spacing samples \(K=2^{172000000}\)
consecutive terms in a reduced class modulo \(m\).
Writing \(\chi=\chi_{-4}\), the Gaussian divisor identity
and pairing below the square root give
\[
 r_2(M)/8=\sum_{d<\sqrt M,\ d\mid M}\chi(d).
\]
For each \(d\) coprime to \(m\), among the starts with
\(M>d^2\) the condition costs \(1/d\) with counting error
at most one. Thus the expectation equals the mean of
\(\sum_{d<\sqrt M,(d,m)=1}\chi(d)/d\) up to \(\sqrt X/K\).
By inclusion-exclusion each inner sum has absolute value
at most \(\prod_{p\mid m}(1+1/p)\), since the partial
alternating harmonic sums on odd integers are in \([0,1]\).
The [wheel bound](quadratic_line_radius_strip_grh.md)
gives \(m/\varphi(m)<32\) with slack. Markov on all
slots together gives carry probability below \(2^{-62}\).

On the grid \(t=j/L\) use \(\rho=2^{-a/L}\) with integral
\(a\ge P+3\), and average **eight times** \(F\).
Root-of-unity filtering gives the real number
\[
 R_L=\sum_{ij} w_{ij}
       \sum_{k\in\mathbb Z} r_2(M_{ij}+kL)\,2^{-ak}.
\]
Every negative \(k\) contributes an integer multiple of
\(2^{P+3}\), including the possible origin. The central term
is \(8C\). Whenever the positive tail is below \(1/4\),
round to the nearest integer, reduce modulo \(2^{P+3}\),
then divide by eight. In particular \(L=1\) is valid.
The precision cost is crucial.

* For \(1\le L\le X\), \(r_2(M+kL)\le4((k+1)X+1)\).
  Taking \(a=P+H+32\) suffices deterministically.
* For \(L\le2^{67}\) fixed independently of starts take
  \(b=\lceil\log_2 L\rceil\). For \(m\mid L\le X\)
  given the spacings take \(b=0\). The common divisor
  of \(M+kL\) with \(m\) is at most \(56(1+k2^b)\)
  in the first case, since \(M=1\bmod (m/56)\),
  and one in the second. By the divisor hyperbola,
  \(r_2(M+kL)\) is at most eight times the number of
  divisors through \(\sqrt{(k+1)X}\). For each possible
  divisor \(d\) the probability is at most
  \(56(1+k2^b)/d+1/K\), since a solvable congruence
  requires \((d,m)\mid M+kL\). Thus
  \[
    E r_2(M+kL)\le 8\left[56(1+k2^b)
        (1+\log\sqrt{(k+1)X})+\sqrt{(k+1)X}/K\right].
  \]
  For \(k\ge1\) this is below \(2^{39+b}(k+1)^2\).
  Take \(a=P+140+b\le6237\). Summing over the fewer
  than \(2^{23}\) weights, each below \(2^P\), with
  \(\sum_{k\ge1}(k+1)^2 2^{-ak}<8\cdot2^{-a}\),
  bounds the probability of tail at least \(1/4\)
  below \(2^{-70}\). No prime-density assumption is
  used for either numerical loss.

### Why the one-point shortcut fails in absolute precision

Suppose a prime slot \(N\) exists and \(L\le2^{67}\).
Reduce a representing pair modulo \(L\) to least absolute
residues. Their squared sum is at most \(L^2/2<N/2\).
Thus \(R_L\ge2^{aN/(2L)}\), since every term in this
grid identity is nonnegative. A successful, carry-safe
recovery also has a nonzero residue among the low \(P+3\)
bits. Even at unit damping, representing the absolute
average to a fraction of a unit by one ordinary contiguous
mantissa needs over \(2^{332192742}-P-4\) bits. A separate
floating exponent cannot preserve both ends. Powers of two
in the high terms could be omitted by a direct modular
calculation, but the analytic evaluation above needs the
low bits of the result of the multiplication.

Individual nodes at this length also have extreme size.
Coalesce repeated labels. The greatest exponent dominates
all smaller terms in the weight, since the gaps are at
least \(m\) and \(2^{6053}\rho^m<1/2\). The Jacobi product
gives \(\log|\Theta(z)|\ge 3\sum_{j\ge1}\log(1-\rho^j)
\ge-\pi^2/(2(-\log\rho))\) by expanding the logarithm and
using \(e^x-1\ge x\). The resulting exponent loss is
\(O(L/a)\), tiny compared to \(aN/L\) at these lengths.
This charges a direct absolute evaluation. An algorithm
for the distant digits alone would be a different result.

## Evaluating a single angle with integers and complex balls

Write \(\tau=(r+ig)/L,\ z=\exp(\pi i\tau)\) with \(r=2j\)
and positive integral \(g\). In this convention \(\Theta(z)\)
is the Jacobi constant \(\theta_3(\tau)\). Keep two Gaussian
integers and a fourth root of unity. The invariants are
\[
 u=\frac{U+iag}{V+icg},\quad aV-cU=L,\qquad
 \theta_3(\tau)^2=i^s\frac{L}{V+icg}\theta_\ell(u)^2 .
\]
Initially \((U,a,V,c,s,\ell)=(r,1,L,0,0,3)\).
Choose the nearest integer \(k\) to \(U/V\) and stop if
\(V=0\) (before dividing) or \((a-kc)^2 g>L\).
Otherwise translate \(u\) by \(-k\), subtracting \(k(V,c)\)
from \((U,a)\). On index 2 add \(k\) to \(s\), and on
indices 3 and 4 interchange them for odd \(k\). Now replace
the numerator and denominator by the negative denominator and
the numerator. This is \(u\mapsto-1/u\), adding one to \(s\)
and interchanging indices 2 and 4. These are the translation
and inversion identities for the squared Jacobi constants.

The absolute real denominator at least halves on each pass
until zero. We always have \(c^2 g\le L\). At a nonzero stop,
\[
 L=|(a-kc)V-c(U-kV)|
 \ge (|a-kc|-|c|/2)|V|>\tfrac12\sqrt{L/g}|V|.
\]
Thus \(V^2+(cg)^2<5Lg\) in either case and
\(\operatorname{Im}u>1/5\). Reduce the real numerator of
\(u\) modulo four times its denominator and the numerator
of each original row phase modulo \(2L\) before conversion
to balls. The continued fraction and the large integer
products for the phases are part of the cost.

At \(L=X,\ g=2^{27}\) the effective damping
\(\pi g/\log 2\) exceeds \(H+P+32\). It need not be an integer
because all labels are below \(L\), so no negative turn occurs.
Now \(\pi gM/L<\pi\) and the Gaussian integral gives
\(|\Theta(z)|^2\le(1+\sqrt{L/g})^2\) uniformly. The faster
single angles below use a smaller synthetic height and only
claim the precision observed on those angles.

### Can modular symmetry reuse the angles?

Two points of the same imaginary part related by an integral
modular transformation must satisfy
\[
 (cr+dL)^2+(cg)^2=L^2
\]
for its bottom row \((c,d)\). When \(L\) is a power of two,
descent modulo four forces one summand to vanish. With \(c=0\)
the new real numerator is congruent to \(r\bmod L\).
Otherwise \(cr+dL=0,\ |c|g=L\), so \(g\mid r\).
The \(L/4\) representatives \(0\le r<L,\ r=2\bmod4\)
are therefore inequivalent at the stated height. Allowing
complex conjugation still leaves at least \(L/8\) classes.
This counts orbits only. It leaves open identities combining
different orbits.

## Cost of sampling the angle

The following bounds concern actual successful inputs in the
sense that some slot is a prime \(N\). In fact the argument
only needs one such slot even if the decision rule fails.
Index the labels and weights by a single subscript \(j\).
Allow any \(0<\rho<1\), any \(s\le2^{67}\) points \(t_i\)
and nonnegative weights \(\omega_i\) summing to one. These
choices can use the entire input. With a fresh rotation \(t\)
write
\[
 A(t)=\sum_i\omega_i F(t+t_i),\qquad
 P_h=\sum_i\omega_i e(ht_i),\qquad \mu=C.
\]
In particular \(|P_h|\le1\). For \(h<0\) the coefficient is
\[
 \widehat A_h=\frac{P_h}{16}\sum_j w_j
   \left(r_2(M_j+h)\rho^h+r_2(M_j-h)\rho^{-h}\right).
\]
Both terms are required because the returned value is real.

For orientation, the single complex sample before taking its
real part already has a large absolute first moment. Factor
out \(z^{-M_*}\) at the greatest label and apply monotonicity
of radial integral means to the remaining analytic product at
\(r_0=\min(\rho,\exp(-7000/m))\). Equal labels combine and the
rest of the polynomial has absolute value below
\(2^{6053}\exp(-7000)<1/2\). The mean absolute value of the
complex sample is at least
\(\rho^{-M_*}\sum_u r_0^{2u^2}/16\) by orthogonality.
For \(\rho\ge\exp(-7000/m)\) the sum alone is of order
\(\sqrt{m/7000}\). Otherwise the prefactor exceeds
\(\exp(7000M_*/m)\). The real average needs a separate argument.

### A signed weight on squared distances

In this section only use \(D=2^{1000000}\) for the cutoff,
\(z_0=2^{256}\) and \(\chi=\chi_{-4}\). Define
\[
 f_p(l)=2[p\mid l-N]-[p\mid l]-[p\mid l-2N],\qquad
 W_D(l)=2[l=1\bmod4]\sum_d\prod_{p\mid d} f_p(l).
\]
Sum over squarefree \(d\le D\) composed of odd primes up to
\(z_0\), including 1. The partial sum may be negative. Use
the full product only for evaluating complete local means.
The absolute value and the sum of absolute additive Fourier
coefficients are each at most \(2\sum_{d\le D}4^{\omega(d)}
\le2D^3\), where \(\omega(d)\) counts distinct prime divisors.

For independent uniform \(x,y\) modulo an odd prime \(p\),
the number of pairs with \(l=x^2+y^2\) in a given nonzero
class is \(p-\chi(p)\). This follows by counting solutions
of \(u^2-v^2=a\ne0\) and using the quadratic character of
\(-1\). At zero it is \(p+(p-1)\chi(p)\). Each unit solution
lifts with one free variable per additional digit. Thus at
modulus \(p^k\) a unit has probability
\((1-\chi(p)/p)/p^k\). For \(p\le z_0\), \(N\) is a unit.
Multiplication by \(1+f_p\) gives zero at 0 and \(2N\),
three at \(N\), one elsewhere. The local mean is
\(1-\chi(p)/p\). Relative to this mean, the centered harmonic
\(e(a(l-N)/p)\) at a primitive frequency contributes
\[
 \frac{2-2\cos(2\pi aN/p)}p .
\]
Higher primitive powers give zero by uniform lifting. At two,
\(2[l=1\bmod4]\) has norm-distribution mean one. Conditional
on one odd and one even coordinate, the norm is uniform on
\(1\bmod4\) at every higher precision. Indeed odd squares
are uniform on \(1\bmod8\) by their four roots per residue,
and the even square is equally often zero or four modulo eight.
The centered factor is one through denominator four and zero
at higher powers. For an uncovered odd prime power \(p^k\)
the absolute factor is \(p^{-k}\), by squaring the normalized
quadratic Gauss sum. Its modulus follows by differencing and
orthogonality since two is invertible there.

Write \(S=\sum_{3\le p\le z_0}1/p\). By bounding the Euler
product at \(1+1/\log z_0\),
\(S\le e\log(1+\log z_0)<15\).
Thus \(\nu=\prod_{3\le p\le z_0}(1-\chi(p)/p)\) lies between
\(\exp(-3S/2)>2^{-33}\) and \(\exp(S)\). The full centered
mean at a rational frequency is real nonnegative unless an
uncovered odd prime occurs, in which case the absolute value
is at most \(e^{15}2^{-256}\). The truncation error in these
complete means, even after an additive twist, is bounded by
\[
 D^{-1/256}\prod_{3\le p\le z_0}(1+5p^{1/256}/p)<2^{-3600}.
\]
Indeed the norm-distribution mean of \(|f_p|\) equals
\((4+\chi(p)(1-4/p))/p\); apply the product bound after
multiplying omitted terms by \((d/D)^{1/256}\).

For the square mean over ordinary integers, distinct \(d\)
terms are orthogonal on their joint periods. The dyadic mean
of \(4[l=1\bmod4]\) equals one, and \(f_p\) has mean zero
and mean square \(6/p\). In replacing complete periods by an
interval, sum the errors over the contributing residue classes.
The total absolute weight per \(d\) on one period is
\(2\cdot4^{\omega(d)}\), so the error for every pair together
is at most \(4D^6\). Consequently
\[
 \sum_{0\le l<N} W_D(l)^2
 \le N\prod_{3\le p\le z_0}(1+6/p)+4D^6<2^{132}N .
\]

### Passing from complete means to the actual shell

Use \(Q=2^{29000000},\ T=2^{100000000}\).
Throughout let \(-N\le h<0,\ v(h)=1+h/N\).
The sums below have norm count \(r_2(M_j\pm h)\), phase
\(e(h\alpha)\), tilt \(W_D(N+h)\) and either \(v(h)\) or
\(v(h)\rho^{-2h}\). The latter occurs on the reflected side.
Both weights increase from zero to at most one. Optionally
include one factor \(\chi(q)c_q(N+h)\) for a prime
\(Q<q\le2Q\), where \(c_q(l)=q[q\mid l]-1\).
For bounds without the factor use \(q=1\).

On a major arc write \(\alpha=a/b+\beta\) in lowest terms
for the rational part, \(b\le T,\ |\beta|\le T/(bN)\).
For each \(d\), tile the plane of \((x,y)\) at period
\(R=\operatorname{lcm}(4,d,q,b)\le4dqb\).
The main term is the periodic mean over this square times
\[
 \pi\int u(h)e(\beta h)\,dh
\]
over the stated \(h\)-interval clipped to \(M_j\pm h\ge0\),
where \(u\) is the relevant weight. The norm is at most
\(3N\), so every subinterval is a disk or annulus of radius
at most \(2\sqrt N\). Boundary squares lie within distance
\(2R\) of either boundary, hence together with the area
error cost at most \(2^{12}\sqrt N R\) times the maximum
weight of the periodic factor, since \(R<\sqrt N\).
The latter weight is at most \(2dq\). Partial summation
costs at most \(2+2\pi N|\beta|\). Using
\(b(1+N|\beta|)\le2T\) and summing over \(d\) gives error
\[
 2^{100}\sqrt N D^3 Q^2 T <2^{-5000000}N .
\]
These are per-slot, per-prime bounds, uniform in rotation.

Off all such arcs, expand the periodic factor in additive
phases of denominator dividing \(4dq\), with total absolute
coefficients at most \(2D^3q\) across the expansion.
Approximate each shifted frequency by a reduced fraction
of denominator \(r\le U=\lceil4dqN/T\rceil\) and error
at most \(1/(rU)\) by Dirichlet approximation. Necessarily
\(r>T/(4dq)\), since undoing the shift would otherwise
give a major arc at denominator at most \(4dqr\).

For a consecutive \(x\) interval inside the disk the
quadratic exponential sum \(S_x\) satisfies
\[
 |S_x|^2\le 2^{30}(N/r+\sqrt N+r)\log(4N).
\]
Indeed difference the square, then bound each off-diagonal
geometric sum by the smaller of the length and the inverse
distance of twice the frequency times the difference to an
integer. In blocks of length \(\lfloor r/8\rfloor\) these
frequencies are separated by at least \(1/(2r)\), since the
reduced rational after doubling has denominator at least
\(r/2\) and the approximation error is at most \(1/r^2\)
before doubling. Each block costs \(O(\sqrt N+r\log(4r))\)
by the harmonic sum, with the displayed constant ample
also for the diagonal. Sum over \(y\) and use monotonicity
to include the radial weight by partial summation. After
the expansion, a bound is
\[
 2^{100}N D^3 Q\sqrt{DQ/T+N^{-1/2}}<2^{-2000000}N .
\]
Here \(\log(4N)<2^{29}\) and \(N>2^{332192810}\).
These estimates retain the dependence on \(b\) and apply
to the entire truncated weight, including its negative terms.

### Uniform rotations

First omit the extra prime. At \(M_j=N\) on the forward
branch put
\[
 G(\alpha)=\sum_{-N\le h<0}v(h)r_2(N+h)W_D(N+h)e(h\alpha).
\]
The real part of the integral on any major arc is
\(\pi N(\sin(\pi N\beta)/(\pi N\beta))^2/2\) by reflection
of the half triangle, taking the continuous value at zero.
The complete means and the two arc estimates give
\[
 \operatorname{Re}G(0)>2^{-33}N,\qquad
 \inf_\alpha\operatorname{Re}G(\alpha)>-2^{-200}N .
\]
On averaging at \(\alpha=t_i-t_k\) with weights
\(\omega_i\omega_k\), the diagonal mass is at least \(2^{-67}\).
Hence
\[
 \sum_{-N\le h<0}v(h)r_2(N+h)W_D(N+h)|P_h|^2>N/2^{103}.
\]
By Cauchy with the integer square mean,
\(\sum_{-N\le h<0}r_2(N+h)^2|P_h|^2>N/2^{338}\).
The contributions inside the bracket in \(\widehat A_h\)
are nonnegative, \(w_j\ge1\), and \(\rho^h\ge1\).
Parseval therefore gives \(\int(A-\mu)^2>N/2^{400}\).

### Nonuniform rotations

Let \(\mathcal Q\) be the primes in \((Q,2Q]\), with
\(J=|\mathcal Q|\ge2^{28999970}\). To see this, start with
\(\log\binom{2Q}{Q}\ge2Q\log2-\log(2Q+1)\).
Primes through \(\sqrt{2Q}\) contribute at most
\(\sqrt{2Q}\log(2Q)\) by the floor formula for valuations.
Each larger prime contributes at most once and those between
\(2Q/3\) and \(Q\) contribute zero. The remaining small-prime
contribution is at most
\(\vartheta(2Q/3)\le(4Q/3)\log2+O(\log^2 Q)\), by summing
the halving bounds from central binomial coefficients
(with at most one extra endpoint per step). Divide the
remaining lower bound by \(\log(2Q)\) to obtain the claim.

Use a test polynomial \(K(t)\) with coefficients supported
on \(-N\le h<0\) given by
\[
 \widehat K_h=P_h v(h)\rho^{-h}W_D(N+h)
       \sum_{q\in\mathcal Q}\chi(q)c_q(N+h).
\]
To bound its maximum, expand \(P_h\) and \(W_D\), and use
\(c_q(l)=\sum_{a=1}^{q-1}e(al/q)\).
All these fractions are distinct and spaced by at least
\(1/(4Q^2)\) modulo one. For a fixed shift the monotone
weight \(v(h)\rho^{-h}\) gives a geometric sum bounded by
\(\min(N,1/(2\|\cdot\|))\) by Abel summation. The nearest
fraction costs at most \(N\), and the others together cost
at most \(16Q^2(1+\log(4Q^2))<N\) by spacing. Consequently
\(\|K\|_\infty\le8ND^3\).

Pair against \(A\) with the conjugate of \(K\). The forward
radial factor cancels. The reflected factor becomes
\(\rho^{-2h}\). On putting \(l=x^2+y^2=M_j\pm h\), the
argument \(N+h\) equals \(l+N-M_j\) or \(-l+N+M_j\).
Call the additive displacement \(b_0\). For each auxiliary
prime coprime to the major denominator the new local mean is
\[
 \mathbb E_{x,y\bmod q}\chi(q)c_q(\pm l+b_0)
       =[q\mid b_0]-1/q .
\]
This follows from the two norm counts above, and is
independent of the tilt period. Combine all forward weights
at \(M_j=N\) first. This target has zero displacement,
so each good prime multiplies its complete mean by \(1-1/q\).
At any fixed phase there are at most four primes dividing
the major denominator. Each other displacement is nonzero,
including every reflection, with at most twelve auxiliary
prime divisors by its size. For exceptional primes use the
bound \(6D^3\) on the whole coupled mean, since a given
residue of the norm occurs with probability at most \(2/q\)
and \(\mathbb E|c_q|\le3\). All other nontarget means have
absolute value at most \(2D^3/Q\).

For clarity, relative to summing \(J\) copies of the forward
target, the errors for a target or nontarget, per unit weight
and per \(JN\), are bounded by
\[
 2^{10}D^3(1/J+1/Q)+2^{-1999990}.
\]
This covers the integral of length at most \(N\), the lost
target multipliers, all exceptions and both arc errors.
It is below \(2^{-1000000}\), even after multiplication by
\(2\sum_j w_j<2^{6054}\). Apply the diagonal estimate for
\(G\) to the combined target with its positive weight at least
one. Including the factor \(1/16\) gives
\[
 \operatorname{Re}\int A(t)\overline{K(t)}\,dt>JN/2^{110}.
\]
Since \(K\) has mean zero, either \(A\) or \(A-\mu\) gives
the same pairing. Dividing by the supremum yields
\[
 \min\left(\int|A|,\int|A-\mu|\right)>2^{25000000}.
\]

Even with carry overflow, \(1\le\mu<2^{23000000}\).
Indeed \(r_2(M)\le4\tau(M)\), with at most 65,536 small
primes contributing at most \(2^{29}\) each to the divisor
count, and at most \(H/16\) larger prime occurrences
contributing at most two each. Include all weights.
For any density \(f>0\) almost everywhere the score
\(A(t)/f(t)\), sampled from \(f\), has second moment at
least \((\int|A|)^2\) by Cauchy. Its variance exceeds
\(2^{49999998}\). At the optimal density proportional to
\(|A|\), the scores are exactly \(\pm\int|A|\). The average
of at most \(2^{67}\) such scores is zero or has magnitude
above \(2^{24999933}\). Neither rounds to the correct positive
integer before any modular postprocessing. For general
densities the moment bound alone gives no fixed probability
of a wrong answer. This argument leaves other estimators
and exact arithmetic open.

## Replays and measured costs

[Certified complex arithmetic and packing](prime_norm_window_heat.py)
and [boundary and Fourier controls](prime_norm_window_heat_checks.py)
ran on one low-priority M4 thread. Reproduce from this directory.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_heat.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_heat_checks.py
~~~

* All 27 binary-damping contours certified the exact integers
  at 1,614 nodes using 825 theta calls by conjugation. The
  answers included 2,928 nonzero lower turns and 45 origin
  terms. Short precision left all 27 unresolved. Weak damping
  failed on all 27 and the wrong division rule on six. The
  rational-height version recovered nine more panels in 3,357
  samples. Independent direct series checks covered 36 small
  rows, 132 labels, 1,392 nodes, 1,832 nonzero lower terms,
  21 origins and 13 failures of the wrong division rule.
* On 1,820 toy positions the 140 selection paths reached the
  three branches 68, 32 and 40 times. Small deterministic proofs
  agreed with trial division on 67 primes and 49 rejections.
  There were 24 empty outputs. Too little carry space changed
  125 decisions. These counts test decoding and proof logic.
* The modular transformations matched 2,284 direct values,
  including 872 images on index 3, 593 on 4 and 819 on 2.
  Omitting the phase caused 2,040 failures. All 492 direct
  weight controls passed, and the orbit test checked 744
  dyadic exclusions.
* The prefix tests checked 122,088 boundary cases including
  32 uses of the last bin, 16 orientations and 1,188 state
  conflicts. Independent checks covered 184,720 boundary cases,
  68 in the final bin, with the same orientation and conflict
  counts.
* Local tests covered 24,876 frequencies, 1,440 uncovered
  frequencies, 45 failures of the unreflected tilt and 225
  square means including 3,240 negative weights. A separate
  implementation checked 144,180 Fourier coefficients on
  170 panels, including 117,228 zeros, plus 7,960 additional
  local cases and 48 exact second moments.
* There were 81 real variance checks, 27 optimal density
  checks, 1,420 local twists and 42 dual pairings. All 42
  required the reflection and shifting the amplifier argument
  changed 36. Independent tests checked 558 local identities
  and 1,578 histograms with 118,008 coefficients (maximum
  error \(5.57\cdot10^{-16}\)), plus 316 further means and
  2,200 terms on 40 five-slot panels. Eighteen of the latter
  toy pairings were negative. The positivity result uses the
  physical scale bounds. Floating FFT comparisons check the
  formulas only. Early diagnostics caught a wrong symmetry
  assumption at uncovered primes, a negative-array-index
  wrap on nonexistent norms and a dyadic square-mean error.

The following CPU seconds are for one synthetic point per
height, with all three physical row widths, 90-bit digits,
\(g=8192\), \(L=2^h\), and a real coordinate near
\(\sqrt2-1\). The direct check used \(3h+6430\) bits after
\(2h+6430\) failed the radius goal at height 1,024. All final
pairs of complex balls overlapped with both radii below
\(2^{-20}\). Precision differs between implementations.

| Height \(h\) | Reduced precision | Reduced seconds | Direct seconds |
| ---: | ---: | ---: | ---: |
| 64 | 6,382 | .00229 | .00252 |
| 256 | 6,478 | .00230 | .00390 |
| 1,024 | 6,862 | .00274 | .01065 |
| 4,096 | 8,398 | .00666 | .08802 |
| 16,384 | 14,542 | .09112 | 1.76728 |

The final two scripts took 2.62 and .81 CPU seconds. Nine
timed main runs including probes and stopped controls cost
**9.98 CPU seconds**, 10.39 summed wall seconds, peak RSS
76,496,896 bytes. Independent checks were additional, with
at least 3.08 timed CPU seconds and peak RSS 397,459,456
bytes. No GPU, Colab, production labels or predictive holdouts.

## Discovery cost and next test

The [three-row supply and certificate](prime_norm_window_turns.md)
give more than \(2^{171999973}\) prime starts per spacing and
position under Dirichlet GRH. On 8,388,605 positions the gross
success floor exceeds .51574895. Deduct the composite mark
bound \(3.367\cdot10^{-8}\), the earlier execution allowances
\(.002002+2^{-60}\) and an additional \(2^{-60}\) for carries
and damping. The result exceeds **.5137469 conditional on
timely exact acquisition**. The calculations here do not
meet that condition.

Use a 365-day budget with 75 reserve days, three setup hours,
120 seconds for 128,999,976 input bytes, .001 second per slot
and .0066899224 seconds per T4 square equivalent. The primary
seventh-root trace and independent difference replay cost up
to 652,514,127 and 664,385,680 equivalents. That leaves
16,226,733 whole seconds for preparation, acquisition, extra
arithmetic, recovery, transfers and retries. The independent
and clustered direct medians are still
[138,830–159,129](prime_near_stream_order.md) and
[150,971–173,427](prime_near_affine_trials.md) T4-years.
No qualifying prime was obtained.

The next test is whether the desired residue of the rounded
one-point value can be obtained directly with exact arithmetic.
Start at reduced sizes with the full integer as an oracle,
account for contributions on both sides of the requested digits,
and require a bound on the work needed to construct all inputs.
Reject an implementation that first builds a contiguous mantissa
or expands all the contributing squares. The rotation argument
also leaves signed subtraction of exactly integrable terms open.
