

# A two-way conversion for the generalized Fermat square

## Protocol · December 21, 2026

Keep every original candidate, physical length, 14-bit draw,
guard and witness of the [unconditional exchange](gfn_skip_wings.md).
The [earlier packing bound](gfn_packing_floor.md) keeps a
dense quotient with 11 rows and 12 terms including the lift.
Instead keep each mathematical value scaled by the product S
of the first six primes. Use the remaining five with product T
to lift the next signed digit. The oversize S exceeds the
radix C by a factor above two million. The smaller T is below
C by a factor of 343–478. Try using the large group's estimated
quotient to locate the right period in the small group.

* Replace the 66 paired wide products in the main matrix
  with two rectangular conversions of 15 and 18. Charge both
  extra reductions, two short projections, predecessor traffic,
  startup and division by C−X inside every S terminal. Check
  whether this still cuts work on the entire arithmetic path.
  Require a separate comparison of production-shaped code
  and timings before assigning any speedup.
* Test the [original fields and endpoints](gfn_skip_slope.py)
  with the two actual timing bases and both multipliers. Prove
  the S inverse exists on every eligible base or account for
  exceptions. Verify lift uniqueness under the original .995Q
  guard, bounds on signed words and both projections, fresh
  draws and the scaled-state invariant. Use a deterministic
  ordinary path for proof and independent verification.
* Check the integer identity and a separate CRT and polynomial
  oracle on signed, half-radix, exceptional negative-unit and
  randomized trajectories, including both signs of wrap. Use
  Random(20261221191) and 14-bit midpoint draws. Include guard
  edges on independent coefficients. Damage the lift parity,
  the preceding sign, the small correction and the scale.
  Retire for any uncorrected discrepancy. A separate test
  checks the cost and correctness of the terminal operation.
  No GPU or campaign timing credit from host checks.

## Result · December 21, 2026

The [integer replay](gfn_skip_scale_split.py) passed. The paired
matrix falls from 66 wide products to 33. With the two projections,
row reductions, emission and [terminal division](gfn_skip_divide8.md)
included, the preweighted square saves **2.515–2.592% of source
products** at one unit per multiply. Charging two units for a
wide product gives 6.027–6.093%. Both use the existing
[unconditional exchange](gfn_skip_wings.md) as control. This is an
operation count. The device implementation and its elapsed time
are open.

### Scaled invariant

Let \(n=2^{21}\), \(M=C^n+1\), \(X^n=-1\), \(H=C-X\). Write
\(Q=ST\) with S the first six primes multiplied together and T
the product of the remaining five. Write \(S_j=S/q_j\) and
\(T_j=T/q_j\) on the corresponding sides. Each S prime has
\(2^{22}\nmid(q_j-1)\). A root of \(C^n=-1\bmod q_j\)
would have order \(2^{22}\), so S is a unit modulo M for every
C and H is invertible in every first-group polynomial ring.
The [terminal recurrence](gfn_skip_divide8.md#algebra) has a
separate rotation if C is zero in a field.

Represent a mathematical input z by digits evaluating to Sz
modulo M. Take their signed square c before the multiplier a.
Use the first six terminal divisions to obtain
\(u_j=H^{-1}c/S_j\bmod q_j\). Put

\[
 k=\sum_{j<6}u_jS_j,\qquad d=(c-Hk)/S .
\]

Every coefficient of d is integral. For any integer vector h,
\(e=ad-Hh\) evaluates at C to \(a(Sz)^2/S=aSz^2\bmod M\).
This preserves the scale even on a multiply by three because
the lift occurs before that multiplication. The two ends of
each protected calculation must agree about the scale. A start
at three can use the two digits of \(3S\). A general bridge
must form \(Sz\bmod M\) and a conventional export must apply
\(S^{-1}\bmod M\), or perform an equivalent checked conversion.
Keep ordinary deterministic proof and independent replay.

### Short projections and unique lift

Use the signed previous coordinate \((Xk)_i\), with a minus
sign at zero. The following equations are coordinatewise. Let
\(x=\sum u_j/q_j=k/S\). On the other five fields compute
\(v_j=d/T_j\bmod q_j\). Put \(y=\sum v_j/q_j\). The sole
unknown integer is

\[
 \lambda=d/T-y=-y-(C/T)x+c/Q+(Xx)/T.
\]

Since C is even and all primes are odd, its parity is the
diagonal bit of c XOR the previous k parity XOR all the v
parities. Previous k parity is the XOR of the previous u
parities. The sign at zero disappears modulo two. Given
\(|c|\le .995Q\), a projection of \(-y-(C/T)x\) with error
below \(.005-4.5/T\) determines the unique nearest integer of
that parity. Select the floor or the floor plus one. With
\(|u_j|,|v_j|\le3q_j/4\) we have \(|x|\le4.5,\ |y|\le3.75\).
The full strip has \(343<C/T\le477.626965\). It gives
\(|\lambda|\le2154\).

For each group dot the signed words with \([2^{60}/q_j]\)
and shift right 33, flooring signed values. Denote the results
by \(x_{27},y_{27}\). The error in either unscaled value
is bounded by
\(\sum_j\lfloor3q_j/4\rfloor|1/q_j-[2^{60}/q_j]2^{-60}|+2^{-27}\).
These are below \(8.509\) and \(8.475\) in units of \(10^{-9}\).
Use

\[
 l=\left\lfloor\frac{-x_{27}[2^{22}C/T]-2^{22}y_{27}}{2^{49}}\right\rfloor,
 \quad
 m=\lfloor y_{27}/256\rfloor+2^{19}\lambda,\quad
 h=\left\lfloor\frac{m[2^{37}aT/C]+2^{40}U}{2^{56}}\right\rfloor,
\]

where \(\lambda\) is l or l+1 and U is an integer of the form
\(4j+2\) for \(0\le j<2^{14}\). Truncate y before adding
the lift. Forming \(y_{27}+2^{27}\lambda\) in a signed 32-bit
word can overflow. Both final multipliers fit signed words,
at most 2,003,312,687 and 1,201,404,399. Use wide products for
the dot accumulations and both projections. The two dot magnitudes are at most
5,188,146,766,751,465,472 and 4,323,455,639,145,676,800.

Write \(e_x,e_y\) for the two error bounds, \(b=.995+
4.5(C_{\max}+1)/T\) and \(f=e_y+2^{-19}\). The first error
including the previous term is at most
\(e_y+C_{\max}e_x/T+(4.5+e_x)2^{-23}+4.5/T<4.609\cdot10^{-6}\).
The last floor argument differs from the exact
\(aH^{-1}d+U/65536\) by at most

\[
 3Tf/C_{\min}+(b+f)2^{-38}
   +3bT/(C_{\min}(C_{\min}-1))<2.457\cdot10^{-8}.
\]

The last term bounds every omitted predecessor in the inverse
series. Thus \(|h|\le14\). The error is below \(2/65536\).
The [midpoint residual argument](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
gives \(|e_i|\le C\). The true scaled trajectory is fixed
before sampling the table. The fractional part of its exact
inverse coordinate is independent of the representative,
because any two differ by an integral H carry. The earlier
[first-failure calculation](gfn_skip_slope.md#interior-thresholds-and-retries)
therefore applies with a fresh independent table at each start
or retry. Replaying the 14-bit bounds at 5,443 gives
\(2.368\cdot10^{-12}\) by positive parts and
\(1.797\cdot10^{-11}\) by Bernstein, both below the per-span
allowance. The seeded arithmetic checks do not measure entropy.

### Two rectangular residue conversions

Set \(R=2^{32}\), write brackets with subscript q for a
centered field constant and use signed Montgomery reduction
\(\mathcal M(z)=z/R\bmod q\). The final inverse roots absorb
the [terminal scale](gfn_skip_divide8.md) and the factors
\(R^5/((n/8)S_j)\) in the first group and
\(R^6/((n/8)ST_j)\) in the second. The second group returns
\(t_j=Rc/(ST_j)\bmod q_j\). For each second-group field compute

\[
 p_j=\mathcal M\left(\sum_i u_i[R^2 S_i/(S T_j)]_{q_j}\right),
 \qquad
 v_j=\mathcal M(t_j+p_j[-C]_{q_j}+Xp_j).
\]

The first conversion uses five paired rows of length six.
For each first-group output take the length-six dot of
\((v,\lambda)\) with the centered constants
\((aT_j/R,aT/R)\) in that field. In each second-group
output only its own term survives. Add the paired dot of
\((h,Xh)\) with \((-C/R,1/R)\) before a final reduction.
This yields \(e/R^2\) in each field. The next digit parity
is the diagonal XOR the previous k parity XOR the previous h
parity. The two exchanges require five p words with one parity,
then one h word, versus the prior slope, eleven quotient words
and parity. Both stages need the correct preceding row at entry.

The new roots use the general [three-quarter cap](gfn_skip_root_lift.md#recovering-the-signed-coefficient).
Rounding and the paired additions stay within signed word
bounds. Use unsigned wrap for paired intermediates. The first
matrix numerator is bounded by \(\sum |u_i|\lfloor q/2\rfloor\),
giving \(|p_j|\le1,166,569,200\). The next numerator has
magnitude at most \(3q/4+|p|_{\max}(1+\lfloor q/2\rfloor)\),
using the per-field p cap. This gives \(|v_j|\le690,025,669\)
and the three-quarter cap in every field. The last row's total
absolute weight is at most 4,015,130,758, below R. Hence the
final reduction input has magnitude below \(Rq/2\) and its
output is strictly between −q and q. These bounds cover guarded
inputs. A production port still needs defined handling of
damaged scratch words and the protected restart controls.

### Product accounting

Each column counts products per ring position across all eleven
fields. A wide product is a 32 by 32 multiplication retaining
the wide result. Other products use one high or low word.

| Carry work | Prior wide | Split wide |
| --- | ---: | ---: |
| Shared input pairs for matrix and projections | 6 | 6 |
| Reciprocal or fractional dots | 18 | 6 |
| Main residue matrices | 66 | 15 + 18 |
| Scalar projections | 1 | 2 |
| Five p times −C, five direct output terms | 0 | 10 |
| Output correction including shared pair | 22 | 12 |
| Total | 113 | 69 |

The old carry has 22 reductions and one low lift product by
2,147,288,247. The new one has 5+5+11 reductions. Charge 45
and 42 ordinary products. The common transform per 16 words
per field uses 504 forward and 528 inverse products, 24 half
folds, 24 wrap products, 32 reduction products and three root
decodes, plus 72 wide square terms. The new preweighted terminal
adds 34 ordinary products and the first split adds 24. At a
single lane the first split can skip the unit weight one time
in eight. The current warp mixes those lanes with others, so
charge all eight products at three instructions each. Compressed
correction constants add two more decodes. Using standalone
postweighting instead costs 76 extra ordinary products per 16.

| Charge per wide product | Prior | Full roots | Compressed roots | Standalone with full roots |
| --- | ---: | ---: | ---: | ---: |
| 1 | 974.0625 | 948.8125 | 949.5625 | 955.5625 |
| 2 | 1,136.5625 | 1,067.3125 | 1,068.0625 | 1,074.0625 |

The full-root version adds 12 MiB per square in logical terminal
reads for six fields, the compressed version 6 MiB. Charge
1,572,864 correction factors per prepared radix plus changed
outer roots. The uniform cost model omits additions, indexing,
outer loads, dependencies, barriers, bootstrap lanes, register
pressure and conversion time. Its product ratio for preweighted
full roots is 1.02661× or 1.06488×. The [device history](gfn_skip_wings_history.md)
shows why a time estimate requires a paired run.

On the [serial budget](gfn_skip_slope_price.py), add each second
of incremental preparation per job and retry at .148835 / .150337
T4-years, nominal / .99 density. Each additional ms per draw
costs 10.593288 / 10.700162 T4-years locally, and per export
10.609210 / 10.716245. A uniform 1% elapsed gain against the
frozen rates would save 1,080.436 / 1,091.361 T4-years before
these charges. Apply measured fees on every affected operation
and reprice both whole schedules before taking credit.

### Replay and decision

Run the [terminal reproduction command](gfn_skip_divide8.md#reproduction)
with gfn_skip_scale_split.py as the script. For the probability
replay run check_risks() in gfn_skip_slope.py.

The 32-word test used the four physical radix values and both
multipliers. Across 8,448 coefficients it checked 216 connected
squares, 48 signed guard panels, the polynomial division, all
eleven Montgomery outputs and integer evaluation after removing
the scale. Wrong lift parity changed every tested first lift.
Wrong first-stage wrap broke 216 divisibilities, wrong final
wrap changed 163 outputs and stale scaling changed 192 connected
results. The remaining cases include zero. Changing h consistently
by three preserved evaluation and violated the digit range on
every tested panel. A separate implementation with the exact
inverse checked 7,440 coefficients and 320 signed square updates
at lengths 2 through 32. The [terminal test](gfn_skip_divide8.md)
separately checked 350,208 joined words. The final M4 carry
replay used 1.88 CPU / 1.91 elapsed seconds and 74,416,128 bytes
peak. The first replay used 2.03 CPU / 2.27 elapsed seconds.
Independent carry checks used .60 CPU seconds. No GPU requests.

Next compile the combined carry and terminal on the same
sm_75 schedule as the unconditional exchange. Require actual
full-width output, parity, bridge and restart checks and a
benefit after loads and occupancy. The existing paired trial of
the unconditional exchange against the original cooperative
ring still needs device measurements at both shifts.
