# Carry arithmetic for five shared octet fields

## Protocol before the first denominator search · December 21, 2026

The [new product axes](gfn_aligned_octet_supply.py) use
\(B=512S,\ S=xy\) with five transform primes in S and
the remaining six fixed primes in T. Compare two exact
reductions with the ordinary eleven-row quotient. Eliminate
the four-factor scheme's correction dot and reciprocal.
Try using a signed 32-bit slope on every admitted radix
with the [interior rounding](gfn_midpoint_guard.md) already
analyzed on the prior grid. The previous denominator was
tuned to different fields. A worst-case coefficient error
bound based on independent half-unit errors looks too high.

* Use the complete left and right axes. Try
  \(D=2^{60}+u2^{32}\), integer \(|u|\le16,384\).
  Rank by the sum over the six fixed fields of upper
  bounds on the coefficient errors. Take the best 128
  and charge each for its worst right pair. For each
  left triple choose the best remaining denominator.
  Require the total normalized error below
  \(1.19\cdot10^{-9}\) for every admitted combination,
  then check the actual rational rounding budget.
  If this sufficient certificate fails, try permitting
  different choices by right pair before giving up.
  Charge the search and plan storage.
* Use centered carry terms and both multipliers. Predict
  that removing the diagonal and forwarding six prior
  field words will give the same quotient residue once
  restored. Also test including the diagonal locally and
  forwarding eleven ordinary words only. Require a single
  sparse six-term dot plus scalar per unshared field,
  no output scaling and no divisions at runtime. Check
  all word and accumulator bounds including arbitrary
  legal inverse representatives, wrap and both signs.
* Compare independent modular calculations at the two
  admitted radix extremes, the worst certified left
  triple with an admissible right pair, and the smallest
  variable field. Use 128 random guarded coefficients
  with Random(20261221911), both edges, zero, three
  representative masks, multipliers one and three,
  extreme midpoint draws and negative wrap. Require
  failure on removing the diagonal from the predecessor,
  taking the wrong wrap or omitting the small remainder.
  Exercise actual short-ring squares at lengths 4 and 16
  on random, half-digit and negative-unit starts.
  Require exact decoded modular equality throughout.
  Virtual counts and native timings are separate tests.

## Lift and rounding certificate

Use \(n=2^{21}\), \(Q=ST\), \(R=2^{32}\),
\(M_j=Q/q_j\) and \(M_*=Q\). The lower and upper bounds
on the product S imply \(10953\le Q/B^2<13199\).
The inverse word x represents \(c(n/8)R^{-5}\) modulo q
with \(|x|\le q\). For each field take the centered
weight \(w=R^6/(M_j(n/8))\bmod q\).
Then \(t_j=\mathrm{Mont}(xw)\) represents \(c/M_j\)
and has absolute value at most
\(L_j=\lfloor(qR+q^2)/(2R)\rfloor\). The Montgomery
inverse is \(2-q\bmod R\) since \(2^{19}\mid q-1\).

For each denominator D the [exact search](gfn_aligned_octet_carry.py)
charges each field
\(\lceil L_j\min(D\bmod q_j,-D\bmod q_j)/q_j\rceil\)
integer units before dividing the sum by D. Products,
sums and the ceiling numerators fit signed 64-bit integers.
The fixed-field rank uses these integer units with ties
in increasing D. Taking the maximum over the entire
right axis includes even clipped pairs. The selected
4,600 entries use 108 different offsets u. A signed
16-bit lookup indexed by triple needs 9,200 bytes.
The worst certified relative error at zero-based row
3,750 is below \(1.044941\cdot10^{-9}\). Use the looser
predeclared bound \(E=1.19\cdot10^{-9}\) below.

Set \(H=\sum t_j\operatorname{round}(D/q_j)\),
\(h=\lfloor(H+2^{59})/2^{60}\rfloor\) and \(t_*=-h\).
As in the [32-bit predecessor](gfn_ring_arithmetic.md#rounding-and-signed-range),
the denominator mismatch and projection cost at most
\(E+|H||D-2^{60}|/(D2^{60})<.000432\).
So \(|c|\le.495Q\) implies \(\sum M_jt_j=c\), including
the star. Even off guard the biased H fits a signed
64-bit word and \(|h|\le7\). On the slope row pair
the first two large S columns and all six T columns.
Use scalar products on the remaining three. At the
smallest q of 564,658,177 the reciprocal coefficient
fits signed 32 bits individually.

Pass \(s=\lfloor(H-hD+2^{28})/2^{29}\rfloor\).
For \(a\in\{1,3\}\) use
\(K=\operatorname{round}(aQ2^{76}/(DB^2))\) and
\(P=\lfloor(\pm s_{\rm prev})K/2^{17}\rfloor\).
Negate at the wrap. The bounds are
\(|s|\le1074659328,\ K\le2595187390\).
The unsigned K is widened before multiplying by
signed s. The normalized predecessor term is \(P/2^{30}\).

For \(A_j=\operatorname{round}(aM_j/B)\) project
\(aM_j/B-A_j\) on a \(2^{-54}\) grid, split into
30 high and 24 low fractional bits as before. Exactly
five entries need this projection. For every T entry
and the star the fraction is exactly \(a/512\) since
all the fields are one modulo 512. Compute
\[
 a\sum_{j\in T,*}t_j=512p+\delta,\qquad -256\le\delta<256.
\]
Let \(\kappa'\) be the floor of the five projected terms
plus \(\delta/512+P/2^{30}+U\) with midpoint draw U.
The exact implemented quotient is
\(Z=\sum A_jt_j+\kappa'+p\). Right-shifting the signed
low dot by 24 before adding the integer high part and
shifting by 30 preserves that floor by Euclidean division.

Write \(D_-,D_+\) for the extremes and \(L=\max L_j\).
Including the tail of the exact inverse coordinate, the
absolute error in the argument of the floor is at most
\[
 3\cdot13199(E+2^{28}/D_-)
 +.501D_+/2^{77}+2^{-30}+5L/2^{55}+10^{-10}
 < .000060274 < 4/65536.
\]
The tail costs at most \(3\cdot13199/(B-1)\).
The [midpoint argument](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
therefore gives \(|a c_i-BZ_i\pm Z_{i-1}|\le B\)
for guarded inputs. The existing conditional guard risk
bounds apply with fresh midpoint sampling on each frozen
start. The result makes no claim about a failed guard.

## The two shortened rows

On each of the five S output fields, use the ordinary
twelve terms with correction \(\kappa'+p\).
For any of the other six fields q, the coefficient
\(A_j\) for \(j\in T,*\) equals \(a(M_j/S-1)/512\).
It reduces to \(-a/512\) except for its own diagonal.
Consequently modulo q,
\[
 \bar Z_q=\kappa'+\sum_{j\in S}A_jt_j+\delta(q-1)/512,
 \qquad Z_q=\bar Z_q+\lambda_qt_q,\qquad
 \lambda_q=a(T/q)512^{-1}.
\]
The plus sign on \(\delta(q-1)/512\) implements
\(-\delta/512\) in the field. Pair the fifth S term
with the small remainder. Restoring the diagonal
locally before Montgomery reduction requires only
the eleven ordinary words in the exchange. Alternatively,
\(B\lambda_qt_q\equiv ac\bmod q\). Omitting the diagonal
and the current raw term together leaves just
\(-B\bar Z_q\) and the signed previous full quotient.
Forward six previous source words to restore that
quotient, negating both terms at the wrap. Both plans
emit the original digit scaled by \(R^{-2}\).

The bounds on \(|\kappa'|\) and \(|\kappa'+p|\) are
1,970,580,546 and 1,998,291,556. The high and low dots,
paired common products and signed pre-reduction results
fit 64 bits. The paired expansion accumulates modulo
\(2^{64}\). The maximum quotient numerator bound is
5,316,338,707,319,456,356 and a reduced word has magnitude
at most 1,850,961,380. In either emission at most one
raw or previous source product, one cancellation product
and one quotient word occur. With z the reduced bound,
\(L+z+2z/\min q<R\), giving a signed output strictly
between \(-q\) and q.

## Exact checks

Across the four prespecified radices, 6,288 guarded
positions and 192 connected steps gave 90,288 output
comparisons. Both emissions, the full residues, floor
intervals and digit limits passed. Omitting the remainder,
dropping the incoming diagonal, and reversing the wrap
changed 44,850, 45,444 and 1,854 checked residues.
The denominator pilot, auxiliary setup, first full run
and repeated run with direct local emissions and floor
interval checks used 5.16 M4 CPU / 5.89 wall seconds,
peak RSS 87,179,264 bytes. The last run took 1.63 / 1.71.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_carry.py
~~~

## Protocol before compilation

Generate the ordinary full, locally restored and forwarded
quotients on the same four plans. Compare multiplier one
and three on 4,096 positions each using the independent
GMP host fixture under Clang undefined-behavior checks.
Require paired and scalar dot agreement, both guard edges,
random signs, midpoint endpoints, correct wrap and rejection
of the wrong scale. Exercise generated vector transfer tags
and require the same two barriers without virtual local
storage or calls. Compare virtual sm_75 bodies with the
same 32-bit slope and packed records on the old fields.
Also reproduce the original 770-instruction anchor.

For a timing experiment to be worth considering, require
the shortened carry to reduce instructions against the
same-family full rows at every tested endpoint. Compute
the whole-step effect against the historical pair and
against a common octet transform. Include any surcharge
from weaker fields. Compare against the [two-density prices](gfn_aligned_octet_price.md#matched-cost-thresholds)
including the 3.389% primary paired hurdle. No timing
credit for the proxy, and no device allocation.

## Independent arithmetic and generated code

An independent prime-researcher used Random(20261221973)
and right indices 1, 296, 752, 1399, 1700, 2123 and
2399 with a random admissible triple for each. On
32-word rings, four evaluations of the octets, a
Montgomery square and scaling by \(n/32\) matched
4,928 inverse words. The independent inverse-coordinate
check evaluated
\[
 y=a\sum_{j=0}^{31}J^jc\,B^{31-j}/(B^{32}+1)
\]
with signed cyclic shift J. At both guard edges and
on random and midpoint-tie cases all 1,792 coordinates
met the bound, with maximum observed error below
.000018416. Rounding differed from the exact floor 139
times. All 19,712 restored outputs and 10,752 additional
forwarded T outputs were in range and correct. This
separate check used 1.63 CPU / 1.81 wall seconds,
peak RSS 87,080,960 bytes.

The [kernel generator](gfn_aligned_octet_kernel.py)
places the star in slot five to align the six fixed
terms for pairing. Global word order stays S then T.
The [GMP fixture](gfn_dither_device_test.cpp) uses the
physical inverse scale and matching midpoint endpoints
in all three variants. Reconstruct the quotient from
the exact floor and its adjustment in the first S field,
check the floor interval and all eleven quotient residues,
then check every emitted digit independently. All
\(4\cdot3\cdot2\cdot4096=98{,}304\) position checks passed
under UBSan, including 1,081,344 output residues.
The corrupted scaling and wrap controls fired for
every plan. Packed transfer tags on the first, interior
and last blocks agreed.

Clang 22 for sm_75 gave the following counts per
256-thread carry kernel body at all four radices.
Every path has two block barriers and no virtual
local access or call. The reference using the original
two-word slope reproduced 770 on both physical controls.

| Version | Multiplier 1 | Multiplier 3 | Words exchanged after slope |
| --- | ---: | ---: | ---: |
| Incumbent fields, compact slope | 720 | 721 | 11 |
| New fields, full rows | 700 | 701 | 11 |
| Local diagonal | 650 | 652 | 11 |
| Forwarded sources | 641 | 643 | 17 |

The last two methods save 1.192–1.216% and 1.410–1.435%
of the ordinary octet step against the same-family full
rows. Against the incumbent with a common octet and
32-bit slope the reductions are 1.670–1.694% and
1.888–1.912%. Against the original 9,094,660,608 count
the last arm saves 5.774–5.820%, including improvements
available to the control. The latter comparison cannot
isolate this family. Use the [transform study](gfn_aligned_octet_transform.md#compiler-comparison)
and [matched sensitivity](gfn_aligned_octet_frontier.md#from-instruction-counts-to-rates)
for the actual timing hurdle. A 17-word transfer in
the 512-thread cooperative grid would exceed the
32 KiB allowance if all 544 slots held all 17 words.
A feasible ring still needs a different exchange
or the local diagonal. Timings and a production
connected replay remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_kernel.py
~~~

The compiled check took 15.53 M4 CPU / 19.57 wall
seconds, peak RSS 162,856,960 bytes. No device run
or target test in these checks.
