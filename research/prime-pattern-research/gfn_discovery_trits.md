# A ternary proof chain on the screened generalized Fermat grid

## Protocol before the connected arithmetic replay · December 22, 2026

For the same screened \(P=C^{2^{21}}+1\) and the same base-three
proof exponent E, take a step \(x\mapsto 3^b x^3\) for each trit
\(b=0,1,2\). Each trit covers about 1.585 binary steps. Cube
before carry at length \(n=2^{20}\) with \(B=C^2\). A geometry
pilot found 33 feasible fields. In units of \(2^{21}\) words
the control uses 11 per bit and the proposal uses 16.5 per trit,
about 5.36% less per bit. The extra arithmetic and the larger carry
could erase the entire saving.

* Follow the [binary split](gfn_skip_scale_split.md) with
  22 fields in S and 11 in T. Allow the scale to change at every
  trit. Restore it with a cached constant once per block. Verify
  that block concatenation, a short block and mixed multipliers
  recover the literal base-three power, including all original
  side exponents. Check the two archived physical inputs by
  outward logarithms. Test short rings with physical moduli
  and separate small primes and composites. Freeze seeds
  20261222611 and 20261222612. Reject a wrong wrap, omitted scale,
  corrupted trit or carry alias. Use only public arithmetic fixtures.
* The independent random-draw proposal uses the largest 33 of
  the [existing fields](gfn_discovery_parity_grid.py). The
  deterministic proposal substitutes 1,093,926,913 for the
  smallest and uses the original 11 largest in T. Use the measured
  [height cap](gfn_discovery_height_blocks.py) of 332,825,253
  bits on 41-bit survivors, also valid after further screening.
  Prove a sharp signed cubic bound by grouping four summands
  at a time. Check the mod-three diagonal, two-limb quotient
  projection, extreme signs, directed guard margins, and the
  original 33-field control. Exhaust all sign triples at short
  lengths and check a length-\(2^{20}\) extremum algebraically.
* Use the [shifted parity price](gfn_discovery_smooth_quadratic_cost.py)
  for the two rectangular conversions. Charge one and two units
  per wide product, half an ordinary product per addition,
  and test sensitivity to free additions. Price quadratic,
  quartic and octet terminals. Give the challenger free division,
  extra mixing, scale corrections, trit transfer and recentering
  first. Calculate the allowance for those costs. Stop a proposed
  implementation if even this favorable comparison loses at
  both primary wide prices. Static work gives zero elapsed credit.
  Include the cost of building and applying the reset constant
  separately. Keep the original search, recovery and verification
  budget pending measured savings.
* One low-priority CPU thread, offline, zero GPU requests. Keep
  the original 43-bit outcomes and reserved five-set labels sealed.

## Decision

Retire this implementation of ternary powering. The shorter loop cuts
the main update count by **36.907%**. The first paired carry exceeds
the specified binary work allowance by **0.422% or 2.849%**. A second
carry described below recovers a small favorable margin at the cheaper
wide price until explicit correction, mixing and division are charged.
At zero cost for additions the sign can reverse. These are operation
counts for specific schedules. The [campaign estimate](gfn_discovery_join.md#cost-audit)
remains 95,750.485438 conditional T4-years at 50.008899% modeled
delivery, including recovery and verification. Time saving credited
to the ternary proposal is 0%.

## Exact power and block correction

Let \(B=C^2,\ n=2^{20},\ P=B^n+1\) and take the same
\(E=(P-1)/(2W)\) as the binary certificate. Use the signed shift
\(J^n=-I\) and \(H=B I-J\). With \(Q=ST\), T contains the first
11 fields. S contains fields 12 through 32 and 1,093,926,913.
The screened grid excludes divisors of P this small. In each
q dividing S choose centered coefficients of
\(u_q=(S/q)^{-1}H^{-1}c\bmod q\), with \(c=x^3\bmod(X^n+1)\)
before any trit multiplier. Then

\[
 k=\sum_{q\mid S}(S/q)u_q,\qquad d=(c-Hk)/S,\qquad
 e=ad-Hh,\quad a=3^b,\quad b\in\{0,1,2\}.
\]

The sums over q use prime factors. The determinant of H is P, so the
first inverse exists and d is integral. Evaluation at B kills H
modulo P. The update therefore gives \(e(B)=a x(B)^3/S\bmod P\).
After m trits the scale exponent satisfies \(s_0=0,\ s_{j+1}=3s_j+1\).
Multiplying by \(S^{(3^m-1)/2}\bmod P\) restores the exact power.
Use a short binary prefix and cache this correction for m = 8,192.

| Archived input | Binary updates | Trit updates after leading trit | Full blocks | Binary prefix square cap |
| --- | ---: | ---: | ---: | ---: |
| d = 484 | 332,504,890 | 209,787,228 | 25,608 | 10,291 |
| d = 538 | 332,716,829 | 209,920,947 | 25,625 | 1,502 |

These counts compare pure encodings. The hybrid uses only 8,192
times the full block count as cube updates. Preparing the constant
by binary powering takes 12,983 squares and 6,458 products per job.
Each block adds a constant product and any needed format conversions.
Generating the trits, prefix work, restarts and verification also
require time. The full proof continues to use the original side powers.

## Signed range and the extra trit

For any three real negacyclic inputs of even length n, every product
coefficient has magnitude at most \(n^2/2\) times the product of
their maximum magnitudes. Normalize to unit boxes and take sign
vertices by multilinearity. For output position r, group each pair
of indices i,j with their shifts by \(n/2\). Write \(m=r-i-j\)
and \(\sigma(t)=(-1)^{\lfloor t/n\rfloor}\). The four wrap signs are
\(\sigma(m),\sigma(m-n/2),\sigma(m-n/2),-\sigma(m)\). Each input
sign occurs twice, so the four signed terms have product −1 and
sum ±2. There are \(n^2/4\) groups. All ones attain \(-n^2/2\) at
\(r=n/2-1\), by subtracting the upper half of their square from
the lower half. This argument includes a self-cube.

The [41-bit inventory](gfn_discovery_height_blocks.py) gives
\(B\le\lceil2^{332825253/n}\rceil\). For
\(|x_i|\le(1/2+2^{-15})B\), the bound gives
\(|c_i|/Q\le1.466626920\). Since \(|k_i|\le11S\),
\(|d_i|/T\le1.468211802\). The original 33 fields fail this
particular uniform bound at the synthetic high endpoint. The
replacement field requires an octet terminal.

A stronger obstruction applies to **32 fields** capped at 1,103,626,241.
Take the all-half residue. By the [integer carry lattice](gfn_packing_floor.md)
all encodings are \(x=(B/2)\mathbf1+Ht\) for integral t.
With \(z=t+\mathbf1/2\), orthogonality of J gives
\(\|x\|_2\ge(B-1)\|z\|_2-\sqrt n/2\ge\sqrt n(B/2-1)\).
For the unnormalized transform on the n roots of \(X^n=-1\),
Parseval and convexity yield
\[
 \|c\|_2^2=n^{-1}\sum_j|\widehat x_j|^6\ge\|x\|_2^6,\qquad
 \max_i|c_i|\ge n(B/2-1)^3.
\]
Even at the lowest B the last bound exceeds the maximum 32-field
product by 70.71×. This excludes a uniform raw range of \(3Q/2\)
with those fields under any integral recoding. A fallback, additional
information or a restriction on reachable inputs could change the test.

For each coefficient let \(T_j=T/q_j\), use centered
\(v_j=d/T_j\bmod q_j\) and write \(d=\sum_jv_jT_j+\lambda T\).
Cubing modulo three gives
\(c_{3i\bmod n}=(-1)^{\lfloor3i/n\rfloor}x_i\bmod3\), a permutation.
Together with Hk this gives d modulo three and hence the class of
\(\lambda\bmod3\). Choose the nearest member of that class to
\(-y=-\sum_j v_j/q_j\).

The [two-word projection](gfn_discovery_direct_gain.md#a-two-word-projection)
uses \(L=2^{24},\ \mu=aT/B,\ D=\sum_j\lfloor q_j/2\rfloor\).
Split the rounded weights \([L^2\mu/q_j]\) into a nearest high
limb and a signed low limb. If A is the high dot, then
\(\left|\lfloor A/L\rfloor-\mu y\right|\le F=1+D/(2L)+D/(2L^2)\).
Multiplying the floored dot by \([L^2/\mu]/L^2\) gives error at most
\(F/\mu+(5.5\mu+F)/(2L^2)\), bounded above by 0.025774588.
The lift margin is greater than 0.006013610 and \(|\lambda|\le6\).
Use both dots for h, rounding only the fractional part of
\(\lambda\mu\) via the stored slope. Signed floor operations preserve
the nested floor. The error before rounding \(ad/B\) is at most
\(D/(2L^2)+6/(2L)<0.000010782\). Thus \(|h|\le139315\)
and the output including Jh satisfies the original digit bound.

### Independent midpoint alternative

The [second implementation](gfn_discovery_trits_check.py) uses
separate 48-bit slopes and also checks an untagged route using
the original 33 fields. The latter assumes independent
[13-bit midpoint draws](gfn_midpoint_guard.md#independent-pairs)
with true residues fixed before drawing. In \(x/B=(I-J/B)w\)
the inverse rounding error including the preceding terms is
below \(2^{-14}\). For each projected component the largest
permitted signed residual has mean at most \(1/8192\) before
direction weighting, since moving the threshold by half a bin
and discretizing cost at most one bin together. Its range has
width at most one. This envelope allows table-dependent errors.

For 16 directions at each negacyclic frequency the sum of squared
direction weights is \(n/2\). Use mean bound 128 and Hoeffding
excess 4,352. The nearest direction has cosine above .98.
For the energy use mean at most \(1/4+2^{-26}\) per coordinate
and threshold \(.255n\). A union bound over \(n+683\) states gives
\[
 (n+683)\left[16n\exp(-4\cdot4352^2/n)
 +\exp(-2n(.005-2^{-26})^2)\right]<1.86\cdot10^{-17}.
\]
The maximum transform amplitude times the energy bounds the
inverse cube by \((1+1/B)^3(4480/.98)(.255n)B^3\).
This yields \(|c_i|/Q<.062882951\) and \(|d_i|/T<.064903759\).
The bound concerns a fixed segment with the stated random draws.
The seeded small tests establish arithmetic consistency only.

## Work per packed digit

Use the [shifted binary accounting](gfn_discovery_smooth_twist.md#price-audit)
with wide price w and operand add price f. The allowance is
\(2\log_2(3)\) times the following cost because n is halved.

\[
 11(504+512+83+72w)/16+71w+47+f(88+36\cdot11).
\]

For a terminal \(X^D=\beta\), write \(Y=X^2,\ x=U(Y)+XV(Y)\),
\(P_0=U^2,\ R_0=YV^2\) modulo \(Y^{D/2}-\beta\). The result is
\(U(P_0+3R_0)+XV(3P_0+R_0)\). Share wrapped left operands in
the two squares and two products. The [counted loops](gfn_discovery_trits_price.py)
use 4, 14, 52 raw products and 1, 2, 6 preweights per block for
D = 2, 4, 8 respectively. At each field minimize
\[
 (20-\log_2 D)(3.5+2f)+.5+4+(w\,\text{raw}+3\,\text{weights})/D
\]
over \(q\equiv1\bmod 2n/D\). At w = 1, f = .5 all 33 use octets.
The other three prices choose 32 quartets and one octet.

The first carry charges 11 shared pairs, 121 first matrix products,
11 radix products, five shared v pairs, 12 slope products, two
scalar projections, two extra shared pairs, 154 S products and
22 T products. This gives 340 wide, 111 ordinary and
\(242+20+308+22=592\) operand adds.

| w | f | Allowance | Transforms | Carry | Total excess | Shorter carry | Shorter excess |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .5 | 3,693.161 | 2,961.75 | 747 | +0.422% | 708 | −0.634% |
| 2 | .5 | 4,075.137 | 3,104.25 | 1,087 | +2.849% | 1,031 | +1.475% |
| 1 | 0 | 2,926.039 | 2,392.75 | 451 | −2.812% | 434 | −3.393% |
| 2 | 0 | 3,308.015 | 2,511.25 | 791 | −0.174% | 757 | −1.202% |

### Follow-up after the paired estimate

Emit T first with centered \(w_j=e/T_j\bmod q_j\). Then
\(e=\sum_jw_jT_j+\lambda'T\) with \(|\lambda'|\le5\) since
\(|e|/T<1/2\). All the T primes are one modulo 16, so recover
\[
 \lambda'=\operatorname{center}_{16}
 \left(a(\sum_j v_j+\lambda)-Bh+Jh-\sum_j w_j\right).
\]
Taking eight positive near-half residues and three zeros, or their
negatives, gives opposite corrections ±4 and the same low three bits.
Four bits suffice. The S rows now have 12 terms instead of 14.
Save 22 wide products and 44 operand adds, but add five net shared
products because the new words need six fresh pairs. The result
costs 323 wide, 111 ordinary and 548 adds before the low-bit work.
This assumes the T outputs can be supplied in the indicated scale.

At w = 1 and f = .5, unpaired dots reduce the direct and shorter
costs to 729 and 685. Removing the seven common products from
the binary control also reduces its allowance to 3,670.971.
The shorter carry has room for **24.221** units. Charge the
following explicit octet schedule.

* Form \(G=P_0+R_0,\ G+2R_0,\ G+2P_0\) with free shifts and three
  narrow additions per pair, costing 24.75 across the fields.
* Charge 22 additions and two low multiply-adds for the low bits,
  costing 13 before extraction.
* Give up to five S fields dividing C the zero-base rotation.
  In the other 17 use [prefix division](gfn_skip_divide8.md) with
  seven prefix sums, eight correction adds and one fixed product.
  The total charge is \((17(15f+3)+5\cdot3)/8=24.1875\).

With 61.9375 extra units this schedule exceeds the matched allowance
by 37.716 units or **1.027%**. It also misses the original paired
allowance by 15.527 units. Folds, recentering, trit tags, scale
changes, memory traffic, spills and reset overhead still get free
treatment. Different fusions or prices can change the comparison.
A future proposal needs a cheaper transform or conversion schedule
before a device trial. The historical binary proxy differs from
the timed K implementation.

## Validation and resources

* The [integer replay](gfn_discovery_trits.py) checked 4,160 sign
  triples and six synthetic endpoint aliases without the tag.
  Directed logarithms and an outward integer enclosure agreed on
  the first 81 trits of both archived inputs. With those prefixes,
  physical radices and lengths 2 through 16, 688 steps checked
  5,160 lifts and exit corrections, including 3,120 nonzero exit
  corrections. Wrong tags failed at every lift. Signed wrap changes
  were visible 586 times. Changing the last trit or omitting the
  reset was detected in all 88 blocks of length seven.
* Separate complete small powers with \(W\) equal to the square
  of the odd part of C checked the sign and all odd prime divisor
  equations for \(P-1\). All 22 primes passed the full order check
  and all 107 composites failed. Full-size exponentiation remains open.
* The independent checker ran 300 steps and 3,720 coefficients
  per variant at lengths 2 through 32 with blocks 4, 4 and 2.
  Midpoint, tagged original T and tagged sorted T detected 267,
  261 and 259 nonzero damaged wraps, and all 90 skipped resets
  each. Both tagged variants detected every damaged lift.
* The price script checked 504 terminal cubes against ordered
  triples with seed 20261222613. Wrong wrap roots and swapped
  square terms failed in every case. Multiplication by \(B-X\)
  recovered the inputs after 600 prefix and 84 rotation divisions.

Final separate M4 runs used one low-priority CPU thread each.

| Script | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| gfn_discovery_trits.py | 3.16 | 3.81 | 79,134,720 |
| gfn_discovery_trits_check.py | 3.18 | 3.54 | 74,235,904 |
| gfn_discovery_trits_price.py | 2.51 | 5.84 | 77,496,320 |

Run each from the project directory with the following command,
replacing the script name for the separate checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_trits.py
~~~

No GPU requests or new search outcomes. Reserved five-set tags 7–15
and the original grid's 43-bit outcomes stayed sealed.
