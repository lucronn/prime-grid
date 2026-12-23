# A fixed short-period stride and translated starts

## Protocol · 2026-12-20

Use the [64-bit window](prime_norm_half_lottery_window.md)
with \(n=7{,}900{,}000\) and a single proof proposal.
Predict that retaining the original TF25 wheel in
the stride prevents a short common binary period
even with a power-of-two multiplier. Exhibit 16
distinct prime pairs \(\ell,2\ell+1\) above \(2^{20}\)
inside the wheel to test a \(2^{320}\) period threshold.
Compare the earlier [pure dyadic construction](quadratic_line_radius_strip_singular_grid_cmspinoddeispure.md)
which uses a different family and proof.

Try a rectangular set of TF25 labels at widths
2, 4, 10, 16, 32, 64, 79, 100 and 125. Give each
row a translated start using the shared uniform anchor and an odd
affine multiplier of a second uniform word. Use a
fixed stride whose odd Euler part contains the
primes from five through the width, retaining five
also at width four. Require a pure binary stride at
width two, reduced residues and trace-three eligibility
on every core label, distinct rows and the same
64 scalar coefficients for the whole rectangle.
Charge within-row pairs by the fixed-gap large sieve
and between-row pairs by the two-endpoint estimate.
Force two inert primes above \(2^{24}\) per guard
offset. Charge any remaining guard contamination
on all rows. Check the .50 threshold after all
debits without extrapolating any toy prime rates.

* Verify the wheel period witnesses and 126 guard
  primes by small integer arithmetic. Check the
  endpoint margins, overlap, odd part, dyadic depth,
  carry interval and number of section targets at
  every width. Compare a single fixed row using the
  same sieve upper, and the loss from unprotected
  translated guards. Price repeated visits, mask
  construction, input, proof and independent replay.
* For a small control use \(A=127+480a,\ 0\le a<4\),
  three row origins translated by \(480i(2b+1)\)
  for \(0\le b<3\), and Euler strides 256 and
  \(5\cdot128\) with widths two and four respectively.
  Test all 64 physical register bits against independent
  positive counts, including actual guard terms.
  Compare clipped frozen-index pair counts with direct
  FLINT labels. Check omission of the guard terms and
  reversal of the origin weights. Verify the two-prime
  guard rule by enumeration at small inert primes.
  The last toy origin can exceed 256. Include its
  preceding term and test omitting it. This toy
  progression checks the Euler identity, including
  a residue at five ineligible for trace three.
  Reject each identity on any mismatch.

The first replay stopped at the divisibility check
for width 64. Use 7,900,032 positions at that width
only, recomputing the entire projection bound at
the actual length. All other comparisons use the
original length.

## Result

With **3,950,000 starts and two core labels per
start**, a pure power-of-two Euler stride gives a
conditional net floor above **.50019812**. All 64
answers come from one scalar series. After 332,192,826
binary sections their indices are just 1 through
64. The remaining unknown cost is constructing the
section of the numerator. Direct expansion involves
3,950,000 distinct residues of the seventh Euler
power at that depth.

At width ten the odd Euler factor is 35 and its
binary period is 12. At width sixteen they are 5005
and 60. These require 790,000 and 493,750 starts.
The [earlier dyadic design](quadratic_line_radius_strip_singular_grid_cmspinoddeispure.md)
used independent starts, a different mark and a
56-bit decoder. Here the labels retain the TF25
sieve and the [64-bit projection](prime_norm_half_lottery_window.md)
including its unit-seed and tie debits.

### A limit on one long row

If \(w\) consecutive terms \(A+jS\) all avoid the
wheel primes, every wheel prime \(p\le w\) divides
\(S\). Otherwise the first \(p\) terms cover every
residue. At length 7,900,000 this forces the odd
part of \(S/24\) to contain all sixteen primes
\(p=2\ell+1\) in the following test. Starting at
\(2^{20}+1\), take the first sixteen odd primes
\(\ell\) for which \(p\) is also prime. The last
\(\ell\) is 1,051,499. Since \(2^2\ne1\bmod p\),
the order of two at \(p\) is divisible by \(\ell\).
The order at the whole odd part is consequently
greater than \(2^{320}\) for **every** such long
row, including a smooth or sparse multiplier.
An explicit binary extension containing a primitive
root for that full odd part would need degree above
\(2^{320}\). Reading even one dense general element
exceeds the annual allowance. This leaves separate
small extensions and implicit arithmetic open.

## Geometry and residue choices

Use \(H=332192840=2k,\ X=2^H,\ K=2^{k+400}\),
\(J=K/2^{32}\) and the [low-origin parameters](prime_norm_prefix.md)
\(D=2^d,\ m=2DW_0\), with \(W_0\) the odd primorial
through \(2^{25}\). Write \(R=n/w\). Choose
independent uniform \(0\le a<K,\ 0\le b<J\).
For each width set
\[
\begin{aligned}
 P_w&=\prod_{5\le p\le w}p\quad(p\text{ prime}),\qquad P_4=5,\\
 c&=14\quad(w=2,4),\qquad
 c=\operatorname{bits}(24P_w(w+63))\quad(w\ge10),\\
 v&=H-c,\qquad g=P_w2^v,\qquad S=24g,\qquad B=2b+1,\\
 A_0&=m\lceil X/(2^{27}m)\rceil+Dc_0-1,\qquad
 A_i=A_0+m(a+iB),\\
 N_{ij}&=A_i+jS,\qquad 0\le i<R,\quad 0\le j<w+63 .
\end{aligned}
\]
Here \(P_2=1\). The first \(w\) positions of each
row are core labels. Choose the unique odd
\(0<c_0<2W_0\) by CRT for the following residues
of \(A_0\).

* Use one at three, two at five and three at seven.
  At width two, \(S=1\bmod5\) and \(S=3\bmod7\),
  giving residues \(2,3\) at five and \(3,6\) at
  seven. At width four, the step is zero at five
  and one at seven, giving \(3,4,5,6\) there.
  All wider choices retain both initial residues.
  Any three consecutive positions of a step
  invertible at five would have three distinct
  residues, exceeding the two nonresidues available.
* Use one at the other primes dividing \(P_w\).
  At each other wheel prime \(p>7\) use \(S\bmod p\),
  subject to the guard choices below. The core
  residues there are \((j+1)S\), units since \(p>w\).
* Assign the first 126 primes \(p>2^{24}\) with
  \(p=2\bmod3\) in successive pairs to the 63 guard
  offsets \(h=w,\ldots,w+62\). The largest is
  16,781,357. At both primes of each pair set
  \(A_0=-hS\bmod p\). Every core index has
  \(0<h-j<p\), hence remains a unit there.

Because \(2RJ<K,\ mK/X<2^{-56}\), every start lies
strictly between \(X/2^{27}\) and
\(X(2^{-27}+2^{-54})<S\). The starts strictly
increase, so even the guards are all distinct.
The replay verifies the last label below \(511X/512\).
Every core label is \(31\bmod96\), with \(N+1\)
having exact two-part \(D\). Both residues two
and three at five give \((5/N)=-1\) by reciprocity.
The [trace-three proof](prime_cube_certificate.md)
therefore applies on every core slot including the
second member of a pure binary pair. The odd
cofactor of \(N+1\) at fixed \(b\) still runs
uniformly through the odd classes modulo \(D\)
as \(a\) varies. Use the original distance charge.

### Guard contamination

If an inert prime \(p>3\) divides \(4x^2+3y^2\),
then \(p\) divides both coordinates since \(-3\)
is a nonsquare there. Thus an ordinary mark at
guard \(h\) needs divisibility by \(p^2q^2\) for
its two assigned primes \(p,q\). With \(b\) fixed,
the anchor step contains each prime exactly once,
so this requires one class of \(a\bmod pq\). A
union bound over **all** rows and guards costs
\[
       G_w=63R(2^{-48}+2^{-400}),
\]
using \(1/K<2^{-400}\). The worst case at width
two costs less than .000000885. Even without
reading any guard separately this suffices.

For comparison, dropping the dedicated primes
leaves at least one wheel-unit guard per row.
Take \(h=2\) at width two, \(h=w+1\) for even
\(w\ge4\), and \(h=w\) for odd widths. For
\(w\ge10\) the even integer \(h+1\le w+2\)
has all prime factors at most \(w\), so the
unassigned large-prime residues are units.
The two small widths can be checked directly.
Charging just these guards by the sum of their
prime probabilities already costs at least
\(RU/L>.008\), above every margin here. The
replay also prints the hypothetical debit if all
63 offsets had the core unit bound. Some unprotected
offsets can be nonunits. This comparison concerns
the union-bound method.

## Prime counts and the projected word

Assume Dirichlet GRH and zero prior exclusions.
Use \(L=2^{21},\ U=.2811038975,\ V=.2811039304\)
and \(C=.0790194197\). Each core slot at each
fixed \(b\) has prime probability between \(U/L\)
and \(V/L\), and more than \(2^{k+377}\) eligible
prime anchors after the proof guard. The [single
and cofactor estimates](prime_norm_prefix.md) use
only the reduced class, step \(m\), endpoints and
anchor length. Use \(8.4\cdot10^{-9}/L\) per core
slot for ordinary marks on composites.

For \(i<i'\) at any \(j,j'\), freeze
\(z=a+i(2b+1)\). Its range has fewer than \(2K\)
integers and the clipped \(b\)'s form an interval.
The second label varies at step \(2m(i'-i)\).
Every prime of that step is on the wheel, and
the second label is a unit there by construction.
The offset \((j'-j)S\) need not be a multiple of
the entire wheel. Summing the main terms back at
fixed \(b\) and bounding the second errors by
\(2^{k+30}/J=2^{-338}\) gives the original
upper \(C/L^2\) on each such pair.

Within one row apply the [fixed-gap large sieve](prime_norm_prefix_message.md)
at \(Q=2^{83048000}\) over the \(K\) consecutive
anchor values. Each prime \(2^{25}<p\le Q\)
forbids two different classes because every prime
factor of \((j-j')S\) lies on the wheel. This
removes the extra gap factor in the harmonic-sum
estimate and gives the pair upper
\[
    \eta=\frac{2\cdot31^2(1+2^{-820})}
                  {(83048000\cdot .69314)^2}
             <5.81\cdot 10^{-13}.
\]
The argument needs only the two distinct forbidden
classes at each sieving prime. The labels need
not coincide modulo \(m\).

Number core labels by \(iw+j\). Use the
[window collision calculation](prime_norm_half_lottery_window.md)
on all \(n\) positions with the same 69-bit seed,
64-bit independent tie draw and one proposal.
Let \(F_n\) be its packed net floor including
execution, ordinary, seed, tie, short-alias and
distance debits, and \(\gamma=1/2-t_{64}/3\)
its quadratic pair coefficient. The within-row
ordered count is \(n(w-1)\), hence the new net is
\[
      F_n-\gamma n(w-1)(\eta-C/L^2)-G_w .
\]
For the packed mask drop \(G_w\). At the common
length each extra same-row neighbor costs
.000001939703 rounded up. At full length in one
fixed row this sieve alone gives a negative lower
bound. The trade is to keep the prescribed stride
and move the randomized displacement to the starts.

| Width | Starts | Dyadic depth \(v\) | Period of two at \(P_w\) | Protected floor |
|---:|---:|---:|---:|---:|
| 2 | 3,950,000 | 332,192,826 | 1 | .50019812 |
| 4 | 1,975,000 | 332,192,826 | 4 | .50019468 |
| 10 | 790,000 | 332,192,824 | 12 | .50018331 |
| 16 | 493,750 | 332,192,816 | 60 | .50017173 |
| 32 | 246,875 | 332,192,793 | 27,720 | .50014075 |
| 64 | 123,438 | 332,192,754 | 240,360,120 | .50007872 |
| 79 | 100,000 | 332,192,729 | 240,360,120 | .50004962 |
| 100 | 79,000 | 332,192,709 | 19,709,529,840 | .50000889 |
| 125 | 63,200 | 332,192,675 | 88,791,431,929,200 | .49996040 |

At modulus one the period entry uses the empty
lcm convention. These are directed probability
bounds with the reader price still conditional.

## One translated numerator

Let \(e_i=(A_i-7)/24\), and use the register
\(\mathcal R,T,D^*,B_r\) from the window proof.
The required full word before projection is
\(\sum_{i=0}^{R-1}\sum_{j=0}^{w-1} f_{ij}T^{n-1-iw-j}\).
Put \(r_i=rT^{w(R-1-i)}\). At the 64 indices
\(e_{R-1}+(w-1+l)g,\ 0\le l<64\), read
\[
     E(z)^7
     \frac{\sum_{i=0}^{R-1}z^{e_{R-1}-e_i} B_{r_i}(z^g)}
          {D^*(z^g)} .
\]
The \(i\)-th summand uses precisely the \(i\)-th
origin, since the shift subtracts \(e_{R-1}-e_i\)
from the requested index. Its register output is
the projected core contribution plus
\(\sum_{j<l} f_{i,w+j}\ell(T^{l-1-j}r_i)\).
There is no earlier term since \(e_i<g\). Summing
the contributions gives the original word whenever
the guards are unmarked.

For the dyadic section write \(e_i=2^v\nu_i+\rho_i\)
with \(0\le\rho_i<2^v\) and let
\(F_i=\Lambda_{\rho_i,2^v}E^7\), where
\(\Lambda_{a,Q}F=\sum_{t\ge0}F_{a+Qt}z^t\).
After sectioning at \(\rho_{R-1}\) the series is
\[
     \frac{\sum_i z^{\nu_{R-1}-\nu_i}
                    F_i(z)B_{r_i}(z^{P_w})}
          {D^*(z^{P_w})}.
\]
Read at \(\nu_{R-1}+(w-1+l)P_w\).
All \(\rho_i\) are different. Indeed the valuation
of \(e_i-e_{i'}\) is \(d-2+v_2(i-i')<v\), since
\(B\) is odd and \(R<2^{22}\). The carries are
zero at widths 2, 4, 10 and 16, and 43,690 at
width 32. The replay bounds them at every width
from the full start interval.

At width two an explicitly supplied \(F_i\) needs
only degrees zero through 64. If the guard debit
is taken and the core projected directly, just
degrees zero and one suffice. The [section
independence proof](prime_norm_half_lottery_sections.md)
also applies to these distinct infinite continuations.
This leaves open any method that directly computes
the desired combination on the short prefix.
The translated-start increment \(mB/24\) still
depends on the long random word. Small \(P_w\)
controls the common register stride only.

## Price and controls

The packed input is \(2(k+400)-32+69+64\) random
bits, or 41,524,218 bytes. To generate the masks
in reverse row order, start from \(B_r\).
One step updates a register numerator \(B_*\) to
\((B_*+B_*(0)D^*)/z\), a fixed shift and xor.
Use \(w\) steps between records. Allow \(n+R+69\)
mask actions including one offset and numerator
record per row. Full-size origins can be streamed
by addition. Charge .001 seconds per mask action
and per slot visit as a sensitivity price. The
packed version uses \(n\) visits, the shared guard
pass \(n+63R\), and separately summing all scalar
terms \(64n+\binom{64}2R\).

Allow 16–80 seconds input, 10,800 setup seconds,
75 reserve days and the [primary and signed
verification](prime_cube_compact.md) each at
546,863,877 squares priced .0066899224 T4 seconds
and 761,534,917 linear actions at zero to .001
seconds. At width two the mask allowance covers
11,850,069 actions. The remaining annual seconds
are rounded down.

| Accounting | Width 2 | Width 10 | Width 100 |
|---|---:|---:|---:|
| Packed | 16,185,346–17,708,480 | 16,188,506–17,711,640 | 16,189,217–17,712,351 |
| Shared guards | 15,936,496–17,459,630 | 16,138,736–17,661,870 | 16,184,240–17,707,374 |
| Repeated terms | 7,724,446–9,247,580 | 14,098,166–15,621,300 | 15,532,253–17,055,387 |

All remaining wheel and CRT construction, address
generation, section acquisition, data movement,
decoding and retries must fit these allowances.
At width two the shared guard price leaves about
four seconds per start at the slow endpoint. No
timing for acquiring a physical section is available.
The [direct projection](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4
thread and one T4 under the original assumptions.

Run [the replay](prime_norm_half_lottery_slope.py)
with the [single-thread command](prime_norm_half_mix.md)
using this script name. All 1,536 small scalar
outputs and 60 clipped prime-pair sums agreed
with the direct controls. Dropping the guard terms
changed 726 bits, reversing the row seeds changed
743, and omitting a real predecessor changed 33.
Ignoring the slope clip changed 17 prime-pair sums.
At 55 labels divisible by both five and eleven
the unique possible square class gave the sole
mark \(79\cdot55^2\). The two runs including the
divisibility stop used 1.28 M4 CPU seconds, 1.38
summed wall seconds and 52,035,584 bytes peak RSS.
No training, production labels, GPU or cloud run.
