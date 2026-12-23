# Full-length cubing on the 42-bit population

## Decision rule before the replay · December 22, 2026

Check the [earlier ternary proof chain](gfn_discovery_trits.md) at
\(n=2^{21}, B=C\) on the original grid. Moving from 33 half-length
fields to 17 full-length fields doubles the rows per field. It could
still reduce conversion work since each conversion matrix is smaller.
The number of field words per binary step would change by the factor
\(17/(11\log_2 3)\), about .975. Count the work before extrapolating.

* Use the existing height cap and the six fixed fields for T. Test
  the 11 next largest fields for S and alternatively the five factors
  of C with the largest six still available. Check the all-half
  input and the earlier independent midpoint envelope with 16
  directions, mean allowance 256, excess 6,400 and energy .255n.
  Require a lift margin after projection, a rounding error below
  half a draw bin, and a first-loss bound below the existing
  \(2\cdot10^{-11}\) per segment of up to \(n+683\) states.
* With seed 20261222701 check the two archived bases, both field
  choices, ring lengths 2, 8 and 32 and trits 0, 1, 2 in two
  blocks. Compare with exact modular powers and reject a damaged
  reset. Exercise the short output row with the three-bit lift.
  Use only archived inputs and seeded arithmetic controls.
* Compare the shifted binary proxy and the prior cube terminals
  at wide costs 1 and 2, add cost .5, with zero-cost adds as a
  sensitivity check. Allow the faster choice of direct and paired
  dots. Favor the cube with free terminal division, mixing, low-bit
  corrections, draws, resets and extra setup. Stop the candidate
  schedule before a device trial if it loses at both primary prices
  even with those allowances. A static saving would require a
  complete matched implementation and independent timing.
* Replay the nominal campaign price from the archived phase sums
  with the fixed quota at 1, .99 and .95 relative yield. Check
  the reported sensitivity near 50%. Use one low-priority offline
  CPU thread. Keep the original 43-bit outcomes and reserves sealed.

## Follow-up to the first price check

The compact row misses by 6.764 and 6.932 units at the two main
prices. Test an exception suggested in independent review. Spread
the signed correction over output residues of the opposite sign
and drop the seventh input to each of 11 rows. Give selection,
low bits, division and output scaling zero cost. Require each
adjusted word to fit inside its field modulus in absolute value
and reproduce the exact digit. Check paired operand widths and
the total dot range. Charge just the three explicit mixing sums
per terminal pair from the original cube schedule. Enforce the
six fixed fields' root constraints and grant all widths to the
other eleven. Check the two main prices and the point at which
the binary paired and direct prices cross. Retire this variant
if the favorable estimate still loses over the full interval.

## Result

Retire these schedules at the primary operation prices. The
[offline replay](gfn_discovery_full_trits.py) found an exact
way to eliminate eleven multiplications per digit, but that
saving falls short even with free selection and terminal division.
The estimate for the full search receives zero time savings.

### Campaign sanity check

Using the [archived phase sums](gfn_discovery_resident_price.py),
1,591,069 primary jobs and 3,169,437 retry grants give
**95,750.485438 T4-years**. With 322,930,246,719 windows,
the [assumed rate](gfn_discovery_parity_depth.md#matched-cost-results)
is \(1.781072417990198(44+\log_2 W)/333192839\), about one
prime per 2,274,945 deep survivors. Independent draws at that
rate give 50.311068% gross discovery. Supply, recovery and other
delivery allowances reduce this to 50.008899%. Fixed-quota
scores at .99975, .99974, .99 and .95 relative yield are
50.000210%, 49.999863%, 49.660167% and 48.240593%.

The [screened inventory](gfn_discovery_prefix42.md) reaches
42 bits. The model uses 82.232432 bits. The [connected T4 check](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
covered 6,364 of 332,504,890 steps on one known composite.
The budget assumes sustained speed, deep survival and prime
odds. Prize priority and publication lie outside that score.

### Range for the unmultiplied cube

Use the [same recurrence](gfn_discovery_trits.md#exact-power-and-block-correction)
with \(B=C\), \(P=B^n+1\), \(H=BI-J\) and \(Q=ST\).
Take the centered auxiliary vector k with
\(Hk\equiv c=x^3\bmod S\) in the negacyclic ring. Each of
its 11 cofactor terms contributes less than \(S/2\) in
magnitude. All field primes are coprime to P on the screened
grid. For \(d=(c-Hk)/S\) this gives
\[
 |d_i|/T \le |c_i|/Q + 11(B+1)/(2T).
\]
The three multipliers \(a=1,3,9\) apply after the lift.
The output \(e=ad-Hh\) has value \(a x(B)^3/S\bmod P\).
Restore the result after m trits by multiplying by
\(S^{(3^m-1)/2}\bmod P\). The proposed block length remains
8,192. Building that power still costs 12,983 binary squares
and 6,458 products, plus one reset product per full block.

The constant \(B/2\) vector attains \(n^2B^3/16\) at index
\(n/2-1\) in absolute value. Even granting 17 copies of the
largest field prime at the smallest B gives \(|c_i|/Q>5.7851\).
This defeats the uniform half-digit bound even with the earlier
mod-three tag. It leaves other recodings open.

With independent 13-bit midpoint draws, freeze the exact
residues before the draw. Write \(x/B=(I-J/B)w\). The
[midpoint envelope](gfn_midpoint_guard.md#independent-pairs)
bounds the expected largest allowed signed residual by
\(1/8192\) in either direction and the expected largest
squared residual by \(1/4+2^{-26}\). The first bound follows
because shifting the threshold by half a bin and rounding to
a grid probability together change the probability by at most
one bin. Use 16 evenly spaced directions at each negacyclic
frequency. The direction weights have squared sum \(n/2\),
absolute sum at most n, and nearest-direction cosine above .98.
Hoeffding's inequality with excess 6,400 above the mean bound
256 and energy cutoff \(.255n\) gives a first-loss bound
\[
 (n+683)\left(16n e^{-4\cdot6400^2/n}
     +e^{-2n(.005-2^{-26})^2}\right)<8.285\cdot10^{-21}.
\]
This union uses independence across coordinates and allows
reuse across the fixed segment. Each new segment requires a
valid initial recoding under the same hypothesis. The bound
covers this range event only. The seeded replay checks arithmetic.

By Parseval, the maximum Fourier magnitude times the energy
bounds the inverse cube. Thus
\[
 |c_i|/B^3\le (1+1/B)^3(6656/.98)(.255n).
\]
Let U be the upward rounded \(2^{332825253/n}\) and write
\(p_1,\ldots,p_{11}\) for the eleven largest variable fields
in descending order. Use the six fixed fields in T. Choosing
all eleven \(p_i\) gives \(Q/B^3\ge T\prod p_i/U^3\).
Alternatively take the original five factors of B and the
largest six available variable fields. The [grid constraint](gfn_discovery_parity_grid.md)
ensures T times the original five-factor product is at least
\(5450 B^2\). At worst the five largest fields were taken,
so \(Q/B^3\ge5450\prod_{i=6}^{11}p_i/U\). The five factors
allow inverse signed rotations since H reduces to \(-J\).

| Choice of S | Lower bound on \(Q/B^3\) | Upper bound on \(\max_i \lvert d_i\rvert/T\) | Lift margin after errors |
| --- | ---: | ---: | ---: |
| Fixed eleven | 13,818,339,013 | .262848 | > .237118 |
| Five rotations | 10,850,667,443 | .334737 | > .165229 |

The [two-word projection](gfn_discovery_direct_gain.md#a-two-word-projection)
with \(L=2^{24}\) uses centered v in the six T fields and
\(d/T=\sum v_j/q_j+\lambda\). The integer lift has
\(|\lambda|\le3\). Using \(T/U\le\mu=aT/B\le9T/B_{\min}\)
and \(D=\sum\lfloor q_j/2\rfloor\), set
\(F=1+D/(2L)+D/(2L^2)\). The lift error is at most
\(F/\mu+(3\mu+F)/(2L^2)<.000033936\).
Final inverse-coordinate error including the tail is bounded by
\(D/(2L^2)+3/(2L)+\mu/(B-1)<.000005938<2^{-14}\),
so \(|e_i|\le B\) by the interior midpoint argument.

### Dropping the correction column

Let \(T_j=T/q_j\) and \(w_j=e/T_j\bmod q_j\) centered.
Write \(e=\sum w_jT_j+\ell T\). Since \(B<T/2\) and there
are six terms, \(|\ell|\le3\). As all T primes are 1 modulo 8,
\[
 \ell=\operatorname{center}_8\big(a(\sum v_j+\lambda)
                  -Bh+Jh-\sum w_j\big).
\]
If \(\ell>0\), the sum of \(w_j/q_j\) is below \(1/2-\ell\).
With fewer than \(\ell\) negative words it would be at least
\(-(\ell-1)/2\), a contradiction. Negating handles negative
\(\ell\). Pick \(|\ell|\) opposite-sign words and add
\(\operatorname{sgn}(\ell)q_j\) to each. This adds \(\ell T\)
exactly and keeps each word smaller than its modulus in absolute
value. It removes one term in each of eleven S rows. With
\(q_{\max}=1103626241\), word plus centered weight fits in
signed 32 bits and \(6q_{\max}\lfloor q_{\max}/2\rfloor<2^{63}\).
A production kernel would also need reduction, scaling and
intermediate-width checks.

### Work comparison

Use [the shifted binary proxy](gfn_discovery_smooth_twist.md#price-audit).
For wide price w and add fee f the binary allowance per trit is
\[
 \log_2(3)\left(11(1099+72w)/16+396f+47+
                    \min(108w,71w+88f)\right).
\]
Each carry has 59 ordinary products and eight wide products
outside the four dot groups. Row counts and lengths are
\((6,11),(2,6),(11,7),(6,3)\). For r rows each pair of
columns costs \(\min(2rw,(r+1)w+2rf)\), with rw for an
unpaired column. The shorter exit changes \((11,7)\) to
\((11,6)\). For terminal widths 2, 4, 8 use the
[prior raw and weight counts](gfn_discovery_trits.md#work-per-packed-digit)
with 21 in place of 20 in the transform formula.

The seven-term column below gives every field its cheapest
width and omits mixing. The six-term column adds \(17\cdot3f/2\)
for mixing and uses the actual six T fields. Three of them
require octets. At w = 2 and f = .5, this adds 6.75 units
compared with free width choice. Both estimates omit division,
recoding, low-bit recovery, selection, reset, transfer and setup
costs. The columns have different allowances for omitted work.

| w | f | Binary allowance | Seven terms | Six terms including mixing and T roots |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .5 | 1,835.486 | 1,842.250 | 1,844.000 |
| 44/37 | .5 | 1,882.713 | 1,894.723 | 1,894.392 |
| 2 | .5 | 2,037.568 | 2,044.500 | 2,042.000 |
| 1 | 0 | 1,463.019 | 1,469.000 | 1,458.750 |
| 2 | 0 | 1,654.007 | 1,646.500 | 1,634.250 |

At f = .5 the binary allowance is affine on each side of
\(44/37\). The proposed costs are sums of minima of affine
functions, hence concave. On both intervals the excess is at
least its minimum over the endpoints. This excludes a win
throughout \(1\le w\le2\) at the specified add price. With free
adds the six-term variant can win on paper. Measured device
prices and elapsed savings remain open. A future test would
need a different operation schedule or evidence of favorable
overlap on hardware.

### Reproduction

The [check](gfn_discovery_full_trits.py) matched modular powers
for 72 updates, 1,008 coefficients and 451 nonzero corrections.
All 24 damaged resets failed. Seven manufactured edge rows
exercised every correction from −3 to 3. An independent count
recovered the initial carries of 240 and 370 and a separate
calculation checked the three main price differences. The
final run used 1.66 CPU seconds, 1.79 wall seconds and
80,674,816 peak resident bytes on one low-priority M4 thread.
Zero GPU requests and Colab charges.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_full_trits.py
~~~
