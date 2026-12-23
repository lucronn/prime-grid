# Can six smaller fields make the full-length cube cheaper?

**The carry works with six smaller primes. The tested schedule
loses its small price advantage when the prefix folds are
included.** For one trit, prices at the two endpoints are
1,839.25 against 1,833.90 and 2,034.75 against 2,029.64. These
are weighted operation counts at matched exponent length.
There is no device timing or change in the campaign estimate.

The [new moment bound](gfn_discovery_trit_envelope.md) cuts the
full-length raw cube envelope by a factor above 237. A separate
calculation using an exponential generating function reproduces
the bounds. In the bank tested here, the six new fields need 42
corrections across their octet transforms, down from 114 in the
old price model. One small prime also lets us absorb a
signed correction into a single word with one multiply-add.

[Carry and short-ring replay](gfn_discovery_trit_narrow.py)
· [Layer and cost replay](gfn_discovery_trit_narrow_price.py)
· [Changing all twelve free primes](gfn_discovery_trit_narrow_cap.py)

## Field and recoding conditions

Write \(n=2^{21}\), \(P=B^n+1\), \(J^n=-1\), \(H=B-J\).
Use the [existing grid](gfn_discovery_parity_grid.md) with
\(B=d_0S_0\), where \(S_0\) is the product of five primes.
Let F be the product of the six largest primes in that grid's
field bank. Keep \(S_0F\ge5450 B^2\) and
\(B\le U=\lceil2^{332825253/n}\rceil\). Append six primes.

| Added q | Plain rounding unit | Corrections for width 8 | Corrections for width 4 | Side |
| ---: | ---: | ---: | ---: | :--- |
| 270,532,609 | \(2^{28}\) | 4 | 4 | T |
| 274,726,913 | \(2^{28}\) | 4 | 4 | S |
| 447,741,953 | \(2^{29}\) | 8 | 8 | S |
| 463,470,593 | \(2^{29}\) | 8 | 8 | S |
| 469,762,049 | \(2^{29}\) | 8 | 8 | S |
| 576,716,801 | \(2^{29}\) | 10 | 10 | S |

Transfer 1,102,053,377 from F to S. Thus S has eleven primes
including the five in \(S_0\). T has six primes. All are below
the existing sieve depth, so they are units modulo P on the
screened population. The five in \(S_0\) use signed rotations
in place of a full terminal division. The new bank gives
\[
 Q=ST=S_0 F\prod_{\rm added} q,\qquad
 Q/B^3\ge5450\prod_{\rm added}q/U>38,274,508 .
\]
The previous Fourier allowance would require more than
7.26 billion here for an untagged lift.

The argument uses independent uniform 13-bit midpoint draws
across coordinates and pre-draw exact trajectories, with
reuse allowed over up to \(n+683\) states. The setup and
each subsequent segment require this hypothesis and valid
initial recoding. The [independent calculation](gfn_discovery_trit_narrow_price.py)
forms the moment bound from
\[
 (2m)!\,[z^m]\exp\left(\sum_{r=1}^m b_r z^r/(2r)!\right).
\]
Expanding by component multiplicity gives the same labeled
partitions as the recurrence in the proof. Using 224-bit
ball arithmetic and direct exponentials gives the respective
full and half bounds 7.298112 and 6.771241 times \(nB^3\),
rounded upward with n interpreted at the appropriate length.
The risks are below \(1.083\cdot10^{-11}\) and
\(1.559\cdot10^{-11}\) per segment. Use \(7.5nB^3\) below.

## One projection dot and one adjusted word

Let \(c=x^3\) in the negacyclic ring, \(S_i=S/s_i\) and
\(T_j=T/q_j\). As in the [full trit](gfn_discovery_full_trits.md),
form
\[
 u_i=\operatorname{center}_{s_i}(H^{-1}c/S_i),\quad
 k=\sum_i S_i u_i,\quad d=(c-Hk)/S,\quad e=ad-Hh,
 \qquad a=1,3,9 .
\]
Then \(|d|/T \le 7.5nB^3/Q + 11(B+1)/(2T)<.410951\)
at each coordinate. Set \(R=2^{32}\), \(M=2^{15}\).
Let \(\mathcal M_q\) be signed Montgomery reduction by R
and brackets with subscript q denote centered constants.
In T use
\[
\begin{split}
 p_j&=\mathcal M_{q_j}\left(\sum_i u_i[R^2 M S_i/(ST_j)]_{q_j}\right),\\
 t_j&=[-RM c/(ST_j)]_{q_j},\\
 v_j&=\operatorname{center}_{q_j}\big(\mathcal M_{q_j}
    ([B]_{q_j}p_j-Jp_j+t_j)\big).
\end{split}
\]
This gives \(v_j=-Md/T_j\bmod q_j\). Since \(q_j=1\bmod M\),
\[
 \alpha=\operatorname{center}_M\left(\sum v_j\right),\qquad
 Md=T\alpha-\sum v_jT_j.
\]
Indeed the correct integer is \(Md/T+\sum v_j/q_j\). Its
magnitude is at most 13,469, so the signed low bits suffice.

Round \(aTR/(BM)\) to an integer \(R g+f\) with centered f.
Round each \(-aT_j2^{48}/(BM)\) to \(\psi_j\). With a midpoint
draw U' in units of \(2^{-48}\), use
\[
 h=\alpha g+\left\lfloor
 \frac{\alpha f+\lfloor(\sum\psi_jv_j+U')/2^{16}\rfloor}{R}
 \right\rfloor .
\]
The nested floors give the same answer as one floor.
For \(B_{\min}\) the [radix floor](gfn_discovery_parity_check.py)
and \(\mu=9T/B_{\min}\), the error before the draw, including
the inverse tail, is bounded by
\[
 \frac{\sum\lfloor q_j/2\rfloor}{2^{49}}
 +\frac{13469}{2R}+\frac{\mu}{B_{\min}-1}
 <6.678\cdot10^{-6}<2^{-14}.
\]
This closes the inverse-error hypothesis of the moment proof.
The maximum absolute bounds for p, the slope weights and h
are 1,109,924,400, 253,824,310 and 3,285,132 respectively.
The input mass 4,343,988,224 can exceed R. Bound p directly
before the next reduction, whose resulting magnitude is
strictly below its modulus in each field. Final numerators
fit signed 64 bits. Paired dots permit unsigned intermediate
wrap and match the direct signed final dots.

Emit T first, using three terms with weights
\(8aR/M,\ 8RB/T_j,\ -8R/T_j\) in the field on \(v_j,h,Jh\).
Center after Montgomery reduction to obtain
\(w_j=-8e/T_j\bmod q_j\). The integer
\[
             \ell=(8e+\sum w_j T_j)/T
\]
has \(|\ell|\le3\) by \(|e|\le B\), \(8B<T\).
It equals the centered low three bits of \(\sum w_j\).
Change only the copy of the first word used for S,
\(w'_1=w_1-\ell q_1\), keeping all others. Then
\(-\sum w'_j T_j/8=e\) exactly. The adjusted word has
magnitude at most 946,864,131, leaving 648,806,397 units
to the signed boundary even after adding a centered weight.
The exit mass is at most 3,688,103,939, below R.
The [earlier six-term exit](gfn_discovery_full_trits.md#dropping-the-correction-column)
needed to select up to three words by sign. This version
needs a single fixed word, with the powers of eight absorbed
into the constants. T keeps its original centered output.

At B each step satisfies \(S e(B)=a x(B)^3\bmod P\).
The [block reset](gfn_discovery_trits.md#exact-power-and-block-correction)
still multiplies by \(S^{(3^m-1)/2}\) after m trits.
The public d = 484 and 538 runs agreed with direct modular
powers over 96 steps at lengths 2, 8, 16 and 32. There were
1,392 coefficients, 15,312 S outputs and 627 adjustments.
Dropping the wrap sign changed all 96 tested positions.
Unsigned lifting changed 300 answers by T and all 32 damaged
resets failed. Another 120 emissions covered the outer draws,
opposite carry limits and all multipliers. Manufactured words
covered every correction from −3 through 3.

## Correction counts and terminal work

Let L be \(R/2\). With incoming magnitude m use
\(W(m)=\lfloor(qL+m\lfloor q/2\rfloor)/R\rfloor\) for the
weighted arm. For plain input x a correction with unit K returns
\(x-q\lfloor(x+K/2)/K\rfloor\). With
\(j=\lfloor(m+K/2)/K\rfloor\), the exact absolute bound is m
for \(j=0\), otherwise the maximum of
\[
 K/2,\quad K/2+(j-1)(K-q),\quad K/2+j(q-K),\quad m-jq .
\]
These are the endpoints of the last bin and the extremes
of the completed bins, accounting for opposite tie directions.
The checker also clips every bin directly on \([-m,m]\).

Track the smallest reachable radius for each correction count,
adding W to the corrected radius or to m. Discard radii at
least L. The two maps are nondecreasing, so a larger radius
cannot help at equal cost. Forward starts at q. The first
inverse join receives centered terminal words and uses one
correction. The next bound is \(\lceil3q/2\rceil\) including
same-type joins. Subsequent joins assume opposite child types
as in the [physical binary exchanges](gfn_skip_layers.md#signed-range-certificate).
Count a final correction and check the word bounds separately.
This is a scalar scheduling calculation. Centering, matching
the physical ordering for a cube and actually supplying the
desired scaled coefficient at each exit may require more work.

The terminal check used 176 combinations of field, root sign,
radix and available width. Ordered cubes, split cubes, division
and the nonrotation preweight \(B^i\) with wrap \(\beta/B^D\)
agreed. Changing the wrap sign or dropping the preweight's
root change failed. The cost grants free input weighting in
the output constants and the [second final root](gfn_discovery_direct_short.md#two-ways-to-remove-the-recoveries)
for a net one product per nonrotation field over the plain
fold. This allows the inverse to undo \(B^{i+1}\) and set the
desired modular scale. Rotation scales are granted free. The
replay tests the terminal and carry separately.

## Matched price gate

Use the [shifted product prices](gfn_discovery_smooth_twist.md#price-audit).
The wide price w ranges from 1 to 2 and an add costs .5. Put
\(g_r=\min(2rw,(r+1)w+r)\), the cost of two columns for r rows.
The [15-bit binary projection](gfn_discovery_even_one.py) uses
one residual dot sharing the six v words with five exit rows.
The resulting binary allowance per trit is
\[
 \log_2(3)\left[11(1099+72w)/16+198+
             53+19w+6g_6+g_5\right].
\]
Compared with the earlier direct binary carry, remove one
six-term dot and one wide scalar and add six narrow products.
The trit carry is \(65+25w+6g_6+3g_{11}\). This charges 58
ordinary reduction products, the whole-slope and adjustment
products, ten additions for the two low sums, seven wide
scalars, a direct six-term residual dot and the three groups
of dimensions 6 by 11, 11 by 6 and 6 by 3.

For width D equal to 2, 4 or 8 use \(l=21-\log_2 D\).
The field price before scales, mixing or division is
\(4l+C/2+4+(w r+3t)/D\) for C corrections and raw/weight
counts \((r,t)=(4,1),(14,2),(52,6)\). Keep \(C=l+1\) on
the eleven large fields. Require \(2n/D\mid q-1\) and take
the minimum separately per field. Add \(3/D\) for a rotation
or \((3+(2D-1)/2)/D\) for a [prefix division](gfn_skip_divide8.md)
in addition to the twelve second roots.

* **Three sums** charges three narrow mixing additions per
  terminal pair and gives prefix folds free.
* **With folds** charges one additional product per word on
  each of the six prefix fields. This uses the explicit
  every-prefix fold schedule, with shifts free.
* **Mixed** also prices the three additions as double-width
  sums on the six large fixed primes, each above \(2^{30}\).
  Other fields retain the favorable narrow price. Alternative
  mixing and prefix schedules would need a separate comparison.

| w | Legacy binary allowance | 15-bit allowance | Three sums | With folds | Mixed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,835.486 | 1,833.901 | 1,828.750 | 1,834.750 | 1,839.250 |
| 44/37 | 1,882.713 | 1,879.029 | 1,877.475 | 1,883.475 | 1,887.975 |
| 6/5 | 1,884.778 | 1,881.608 | 1,879.913 | 1,885.913 | 1,890.413 |
| 5/4 | 1,894.327 | 1,891.157 | 1,889.688 | 1,895.688 | 1,900.188 |
| 2 | 2,037.568 | 2,029.644 | 2,024.250 | 2,030.250 | 2,034.750 |

Both concrete bases have three rotations supporting quartets.
With folds the proposal loses at both bases. Even granting
unrestricted widths on all five rotations, the mixed schedule
loses by at least 1.356 units. These statements cover the
whole interval. The short allowance is affine between switches
at 6/5 and 5/4, and the trial is concave as a minimum of affine
prices. Check endpoints on each piece. A separate count agreed
on the two endpoint prices and 44/37, including all-wide mixing
costs of 1,841.50, 1,890.225 and 2,037.00 in increasing w order.

## How much can a different bank save?

For a more favorable design change all twelve nonrotation
primes. Their product A must satisfy \(Q=A B/d_0\). Using
the \(7.5n\) envelope and requiring the raw contribution
alone to be below half T imposes \(A>15n d_0 B^2\) in this
certificate. Compare two relaxations.

1. Allow \(A>15n\cdot344 B_{\min}^2\) on every job. Even the
   five largest possible variable factors force \(d_0\ge344\).
2. Use the fixed-bank sufficient-volume criterion
   \(A>15n U F/5450\) derived from the grid condition. This
   second comparison restricts the bank by that design rule.

Both ignore the remaining lift margin. Use all 225 primes
through 1,103,626,241 with \(q=1\bmod 2^{19}\). Permit the
best power-of-two fold unit at every step of the recurrence.
Also grant the old correction count above the original bank
floor. Give the five rotations unrestricted terminal widths
at their old correction count. Ignore collisions with the
chosen rotations. Give all fields narrow mixing, allow any
partition of the twelve and price each prefix at the octet
minimum plus one fold per word. Count the twelve second roots.

For each cardinality and exact price keep the largest product,
discarding any product available for less. Process each prime
once with descending cardinality. This gives the exact minimum
price under the relaxations. As a check, for each
\(\lambda=1/4,2/4,\ldots,16\) subtract \(\lambda\log_2 q\)
from each field price, sum the twelve smallest, then add
\(\lambda\log_2 A_{\min}\). This independent lower bound
came within one price unit in every case.

| w | Any job, price floor | Maximum saving | Fixed criterion, price floor | Maximum saving |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,814.000 | 1.086% | 1,820.000 | 0.758% |
| 6/5 | 1,864.300 | 0.920% | 1,870.800 | 0.575% |
| 5/4 | 1,874.375 | 0.888% | 1,880.875 | 0.544% |
| 2 | 1,999.625 | 1.480% | 2,006.125 | 1.159% |

Concavity and positivity of the piecewise-affine allowance
again suffice between these points. These are upper bounds
on savings within the stated cost and range model. They give
no wall-time bound. Actual feasibility needs the partition,
representation, arithmetic, occupancy and integrated checks.
An alternative that reduces the two large conversion matrices
could move outside this limit.

## Reproduction and scope

Use the [previous Python environment](gfn_discovery_full_trits.md#reproduction)
with one low-priority M4 thread. The bound-only replay uses
the standard library.

~~~sh
nice -n 19 python3 -B gfn_discovery_trit_envelope.py
nice -n 19 python -B gfn_discovery_trit_narrow.py
nice -n 19 python -B gfn_discovery_trit_narrow_price.py
nice -n 19 python -B gfn_discovery_trit_narrow_cap.py
~~~

| Final replay | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Moment bound | 0.14 | 0.17 | 20,660,224 |
| Carry | 1.04 | 1.07 | 78,118,912 |
| Terminals and comparison | 1.10 | 1.22 | 79,036,416 |
| Alternative fields | 1.40 | 1.48 | 84,901,888 |

Pilots and earlier runs are extra. No GPU, Colab or new labels.
The source comparison already loses before additional centering,
orientation, traffic, setup, the 8,192-trit resets, checkpoint
conversion, recovery and independent proof replay. Keep the
[existing candidate and delivery model](gfn_family_intervals.md)
with 3,603,715 distinct 42-bit survivors. There is zero validated
campaign saving from this experiment.

## Protocol · December 23, 2026

Keep all five variable prime factors of the radix B and the six
largest primes in the existing 64-field bank. Replace the six extra
S fields of the [full trit](gfn_discovery_full_trits.md) by smaller
primes. The new [moment estimate](gfn_discovery_trit_envelope.md)
suggests a coefficient envelope \(7.5nB^3\), \(n=2^{21}\). The
original Fourier bound needed nearly eight more bits. The smaller
fields might allow four or more butterfly levels between corrections.
A pilot at \(q\) near \(2^{29}\) allowed five levels with a
rounded plain fold by eight. Check all of the following before
assigning any speed credit.

* Keep the five rotations in S. Move one large T field into S and
  one small field to T. Lift the unmultiplied cube with scaled
  cofactors using \(M=32768\), one residual dot and a wrapped sum.
  Emit \(w_i=-8e/T_i\) in T. Test whether the signed low three
  bits of the sum permit changing a single small word to eliminate
  the extra column in all eleven S outputs. Verify a full range
  bound over the selected grid and both signs of wrap. Include
  all trit multipliers, arbitrary centered representative signs
  and wrong-lift, sign and scaling controls. Use only the two
  published d = 484, 538 inputs for concrete examples.
* Compare signed range schedules using rounded power-of-two
  reciprocal bins and generic worst-case root errors. Check a
  second recurrence or literal integer inputs. Price the existing
  17-field calculation and a matched 15-bit binary control as
  well as the historical shifted control at wide price 1 and 2
  and addition fee .5. Include the extra trit mixing, prefix
  division, lift, exit and field scaling. Give explicit favorable
  omissions where the proxy does not price a full kernel. If
  the schedule loses even there, stop before compilation. A
  favorable operation count needs further validation against
  the measured program, with resets, conversion, recovery,
  proof and verification charged at matched discovery odds.
* Use single-thread low-priority CPU checks, no new outcome
  data or device allocation. Retain the actual prime family,
  proof exponent and conditional budget.

## Extension after the price test

The first bank passes the carry checks but loses the operation
comparison. A pilot giving the twelve nonrotation fields arbitrary
new primes left about 1% room before checking the six-field split.
Quantify the maximum under the same tariff. Test every prime
through 1,103,626,241 with an octet root, retaining five rotations
but granting them their cheapest width. Let the twelve others
freely mix terminal widths and use centered folds by powers of
two with the generic half-modulus twiddle bound. Permit a
different shift at every correction. Also grant the historical
alternating schedule in its field range. Relax the choice of
which six fields supply the exit, give cheap mixing to all and
charge only the octet prefix minimum plus one prefix fold per
word. Include the twelve second final roots.

Test the necessary volume with the lowest possible radix and
multiplier and separately the sufficient product target used
for this fixed-bank study, ignoring additive lift errors in
both relaxations. Keep the \(7.5n\) guard. Optimize by exact
products and rational costs, and check with a second bound.
The limits apply to these source prices and range certificates.
They cannot limit all ways of computing a cube.
