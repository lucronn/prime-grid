# Reusing each inert guard at a second band

## Protocol · 2026-12-19

The [first-discrepancy formula](prime_scalar_depth.md)
introduces the true parity at \(A+(s+i)s\), far above
the low row. Aim to remove that entire band while
retaining both full-clip guard and row guarantees.
Keep the [full census](prime_shared_inverse.md) and
step-seven slope sampler. For guard \(g=l+i\) at
prime \(p_g\), change the CRT conditions to
\(s=l,\ A=-gl\bmod p_g\). Require valuation one
at both \(A+gs\) and \(A+(s+i)s\). Predict that
after acceptance the ordinary coefficients in
degrees \(s,\ldots,s+l-1\) are zero for the true
norm and \(\Psi\), are \(P_i+[i>0]\) for the
aligned sum, and are simply \([i>0]\) for the
aligned sum divided by \(1+X^s\).

Audit the new conditional law at every slope and
the pair bound averaged over slopes. Include all
duplicate exclusions and zero slope coefficients.
Require both old schedules to keep a net floor
above half without increasing the proof lengths.
Budget two guard checks per proposal and charge
all CRT work, retries and memory to acquisition.
This is useful for the one-year goal only if the
constrained coefficient can be read cheaply.

Replay the stronger [depth construction](prime_scalar_depth.md)
at the actual public field order on surrogates
with \(v_2(A+1)=64\) and \(v_2(s)=65,66,127,128,129\),
testing all three functions and both parities near
the quarter-stride limit. Test the ordinary formula
through the band \(s+i\) at small \(l=3\) using all
positive steps \(s=96u,\ 1\le u\le256\) with
no guard prime dividing \(s\). Use three distinct
inert primes above the assigned indices from
\(5,11,17,23\) where possible. Find anchors by CRT
from \(31\bmod96\), require \(0<A<s\), retain
\(A\) coprime to the small base and \(A\ge l^2\).
Compare guard checks and all four band formulas
to direct positive norm counts. Include bad
valuations, missing the second rejection, and
the old guard law as controls. Cap the series
work at the first eight distinct accepted rows
and eight adverse examples. For the new exclusion
counts test all local \((x,\Delta)\) classes
at the toy primes, including a zero coefficient,
and check the physical endpoints with directed
arithmetic. No production coefficients.

The small upper limit is below the first compatible
\(s\) for several triples. Keep that search, then
extend the CRT enumeration to \(96\cdot 10000\)
if necessary. For shorter independent controls
also allow \(s=0,\ A=7\bmod24\), which gives the
same oriented positive norm parity. Use the smallest
eligible steps first. Test the band entries directly
by counting the single-coordinate rays and the
solutions of the two-coordinate linear lift equation.
This avoids materializing all coefficients below \(s\).

### Reversed positions

Also try assigning the second positions in reverse.
Use \(s=2i+1,\ A=-(l+i)(2i+1)\bmod p_{l+i}\).
The next index is \(s+l-1-i\). Predict this removes
every vanishing second slope coefficient on the
physical design. Verify the progression at all
local residue pairs for toy \(l=3\), using the
ordered primes 11, 17 and 23. Check the next
intercept for every prime. Price this variant
by removing the single exceptional coefficient
from the collision allowance. For the old one-band
control use the first eight accepted \(A,s\) in
the original \(96\)-unit CRT progression at the
same primes and check whether at least one high
valuation or high-band parity remains. Use direct
divisor parity for these controls.

## Two exact bands using the same guards

Keep the [previous full wheel](prime_shared_inverse.md),
including its \(l=2097151\) distinct inert primes
\(p_i\) assigned to \(g_i=l+i,\ 0\le i<l\).
Keep the original base primorial, proof residues,
\(m=2^{d+1}W,\ d=111070071\), uniform anchor
index \(0\le a<K\) and \(s=m\Delta-t\).
Use the [step-seven option](prime_shared_scalar.md)
with \(J/8\) allowable slopes, so \(l\mid s\).
Let \(\sigma_i\) be a permutation of the row and
\(b_i=g_i-\sigma_i\). Choose
\[
 t=-b_i,\quad A_0=-g_i b_i\bmod p_i .
\]
As before \(t=0\bmod 2^{d+1}W_0\) and the actual
anchor is \(A=A_0+ma\). With either of
\[
 \sigma_i=i,\quad b_i=l,\qquad\text{or}\qquad
 \sigma_i=l-1-i,\quad b_i=2i+1 ,
\]
we have \(0<b_i\le g_i<p_i\). All interior labels
are units at \(p_i\) since \(A+j s=(j-g_i)b_i\bmod p_i\).
Both target guards are exact multiples of \(p_i\):
\[
 N_{s+\sigma_i}=N_{g_i}+s(s-b_i),\qquad N_j=A+j s.
\]
Require valuation exactly one of both labels at
that prime. The two bands have no positive norm
representations, by inertness, including partial
diagonals. The second band only supplies identities
and is outside the prize-candidate population.

Write \(P_g=\prod p_i\), and use the old CRT integer
\(G=g_i\bmod p_i^2\). Put \(B=l\) in the first case
and \(B=2G-2l+1\) in the second. Compute
\[
 Z_0=(A+Gs)\bmod P_g^2,\quad
 Z_1=(Z_0+s(s-B))\bmod P_g^2 .
\]
The test is \(\gcd((Z_0/P_g)(Z_1/P_g),P_g)=1\).
The second offset is fixed for the whole slope.
This uses the same guard list, the same CRT integer
and one more precomputed modular offset, with two
quotients and a product before the gcd. It does
not require forming the high label at full width.

For the first assignment one also has a density
statement. For each accepted anchor the entire
band at indices \(l+u(s-l)+i\) is representation-free
on at least \(\prod_i(1-1/p_i)>.89623498\) of
the \(u\bmod P_g\) classes. Indeed its label is
\(N_{g_i}+u s(s-l)\). If \(p_i^2\mid s-l\) then
the original valuation persists. Otherwise just
one \(u\bmod p_i\) fails. This concerns translated
bands with that offset, with no independence or
short-prefix claim.

## Exact ordinary identities

Let \(P(X)=\sum_{i<l} f(N_i)X^i\), with \(f\) the
ordinary norm parity. The [extended cut proof](prime_scalar_depth.md)
now gives, for \(0\le i<l\),
\[
\begin{aligned}
 [X^{s+i}]D(X)&=[X^{s+i}]\Psi=0,\\
 [X^{s+i}]\Psi_{\min}&=P_i+[i>0],\\
 [X^{s+i}]\frac{\Psi_{\min}}{1+X^s}&=[i>0].
\end{aligned}
\]
Here \(D(X)\) denotes the true oriented divisor series.
The field evaluation in the **second aligned band
alone** is \(P(T)+1\), since \(T\ne1,\ T^l=1\).
The two bands added at the same residues in the
normalized aligned series give this same value.
The higher terms of the complete rational function
must still be controlled. In particular the
[deep pair erasures](prime_scalar_depth.md) apply
to the new sampler as well.

## Probability with two forbidden classes

Assume Dirichlet GRH as in the [shared stopping
proof](prime_row_shared.md). Write \(B_*=l+1\),
\(S=\sum 1/p_i<.110,\ \eta=\prod(1-1/p_i)\).
At each slope the two forbidden anchor classes at
one prime coincide precisely for \(s=b_i\bmod p_i^2\).
Combine duplicates before applying inclusion and
exclusion. The true acceptance \(e_\Delta\) differs
from the resulting product by at most \(P_g/K<2^{-300}\).
A uniform lower bound is
\[
 a_*=\eta_-^2\left(1-S_+
              \frac{B_*+1}{B_*^2}\right)-2^{-300}
          >.8032371067 .
\]
Indeed \((1-2/p)/(1-1/p)^2=1-1/(p-1)^2\).
Use the directed census endpoints. Four caps of
64 proposals lose less than \(2^{-145}\).
The first marginal can use the actual product at
each slope, so its relative lower and upper errors
are bounded by \((2S)^6/(720a_*)\) and
\((2S)^5/(120a_*)\) respectively, plus the old
endpoint allowances.

For the joint numerator of slots \(j<k\) fix
\(x=a+j\Delta\) with first label prime. In the
two forbidden congruences at \(p_i\), the slope
coefficients, up to common units, are
\(g_i-j\) and \(g_i+b_i-j\). The quadratic term
in \(s^2\) disappears modulo \(p_i^2\) since
\(p_i\mid m\). The first coefficient is always
a unit. For the straight assignment at most one
second coefficient vanishes for each \(j\).
Indeed \(0<g_i+l-j<2p_i\) and \(p_i-i\) increases
strictly. Drop that one restriction for an upper
bound. For the reversed assignment
\(g_i+b_i=l+3i+1<p_i\) because
\(p_i\ge l+106+6i\). This uses the initial
prime and spacing of these inert primes modulo
six. No coefficient then vanishes.

At every other \(p_i\), the bad slopes coincide
at exactly one \(x\bmod p_i\). To see this, first
solve \(s=b_i\bmod p_i^2\) for the slope parameter,
then solve the first congruence for \(x\).
The factor seven in the slope step is a unit
at every guard. Each coincidence increases the
complete-period upper density by at most \(1/p_i\).
Sum its interval weight over first-prime \(x\)'s
by returning to each fixed slope. The exceptional
class has step \(mp_i\) and is reduced. Writing
\(E=2^{29}\sqrt X,\ \rho_+=mH/(\varphi(m)(H-27)\log X)\),
its total first-prime weight is bounded by
\((J/8)(K\rho_+/p_i+E)\). Thus the extra pair
inflation, apart from negligible endpoints, is
at most
\[
        \delta=\frac{\mathbf1_{\rm straight}+S_+}
                         {(B_*-1)a_*}.
\]
This uses \(e_\Delta\ge\prod(1-2/p_i)-2^{-300}\)
when dividing the joint numerator. The same gap
multiplier one holds since the gap is below \(B_*\).
The raw endpoint errors through orders five and
four stay below \(2^{-260},2^{-250}\) respectively
using \(\sum_{i=0}^j\binom{2l}i\) per interval,
including the shortened slope interval. The extra
single-residue endpoint terms cost at most
\(S E/K\) in the first-prime rate. These errors
fit the old \(2^{-180}\) relative allowances.

Substitute \(2S_+\), \(a_*\) and the new pair
inflation into the previous shared schedule.
The [directed replay](prime_scalar_bands.py) gives
a mean bracket .26347447784–.26347592999, a
second factorial moment upper .06941924773 for
the straight assignment or .06941920652 for the
reverse, and at most .000000156411 ordinary extra
marks per accepted read. Each slot at every slope
still has more than \(2^{k_0+374}\) accepted prime
anchors with \(k_0=H/2\), by the uniform lower rate
times \(a_* K\) and the proof-distance allowance.

| Net conditional lower, rounded down | Straight | Reversed |
|---|---:|---:|
| Three 21-bit reads | .44024780 | .44024789 |
| Four 21-bit reads | .51778057 | .51778068 |
| Two 42-bit reads | .39525336 | .39525339 |
| Three 42-bit reads | .51935075 | .51935079 |

These include zero prior exclusions, .002002
execution loss, cap and proof-distance errors.
The existing per-path maximum of 553,315,605
squares and 774,438,373 linear operations covers
the proof and the same maximum covers independent
signed replay. The acquisition allowance remains
16,096,586–17,645,511 seconds after reserves and
the projected T4 proof costs. Charge both guard
quotients, CRT setup, memory, validation and retries
to that allowance. There is no measured acquisition
price for this construction.

## Replays

The [same script](prime_scalar_bands.py) verified
8,601 local conditions for straight assignment,
including ten first-coordinate classes with zero
second slope coefficient. For the reversed version
2,817 checks passed with all nine expected single
collision classes. The initial \(96u\) range through
\(u=256\) gave no compatible row. The extended
96-unit sweep found 421 CRT rows, 201 passing both
tests and 97 passing only the first. The 24-unit
sweep, which includes the 96-unit cases, gave
6,619 rows, 3,197 passing both and 1,424 passing
only the first. All eight selected accepted rows
matched the ordinary formulas. One of eight
first-only rows had a nonempty high band, as did
one of eight accepted controls with the old
one-band rule. The small sample verifies identities,
not a probability estimate.

The same replay constructed the deep panels for
five dyadic valuations \(65,66,127,128,129\) at
\(d=64\), under the physical field order. Each
of the 15 binary ranks was 84. The first altered
degree in each panel was between .2499389 and
.25 of the stride. All three valuation regimes
were covered. Commands are in the [lift note](prime_scalar_lift.md).




