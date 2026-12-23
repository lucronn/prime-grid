# Uniform bounds for centered middle splits

## Protocol · December 21, 2026

Check two alternatives to the [physical path test](gfn_carry_mid.md).
Use the same signed 32-bit operations and 11 transform fields, with
a worst-case twiddle error at every node. Test all centered forward
depths 1 through 17. Require the original signed terminal, inverse and
even-basis conversion ranges. The controls are the current fields and
the .995Q clean coefficient guard. Use exact integer bounds throughout.

* Minimize the maximum folded plain magnitude over a single common
  rounding bias for each modulus. Test both outer transitions, then
  check the cost and width of a sign-dependent bias.
* Test the largest available 11 primes below the two fields failing
  the uniform bound, with order divisible by 2^19 and no factor 2^22
  in the first six field orders. Compare Q/B^8 and the 14-bit midpoint
  span risk on both timing inputs, the retained campaign endpoint
  and the full base strip. Require a certified risk below 2e-11 on
  any advertised domain. Check the six-five split and projection
  limits before recommending a field set. Reject full-strip use if
  the certificate only covers part of it.

Use only one low-priority local thread. No hardware credit from
arithmetic or operation counts.

## Result

The [integer replay](gfn_carry_mid_fields.py) certifies centered
corrections in both directions on the retained shift-four grid
using the following sorted indices for \(q=1+2^{19}k\).

~~~text
S   2097 2090 2084 2081 2070 2067
T   2049 2015 2010 2006 2001
~~~

Trial division of every odd field candidate for \(2001\le k\le2105\)
gives these eleven primes plus the two rejected controls, 2105 and
2102. This replaces two primes, moves two between groups and preserves
the branch at the minimum first-group field. The [retained base
cap](gfn_wave_seeds.py) lies just inside the new certificate. The full
strip extends beyond it.

### Why a fixed bias fails

Write \(R=2^{32}, K=R/4, q=K+\delta\) for either control field.
For \(h_b(x)=x-q\lfloor(x+b)/K\rfloor\), any \(b\ge K/2\) gives
a multiplier at least two at \(x=3K/2\). Every smaller b gives a
multiplier at most minus two at \(x=-3K/2\). Thus the maximum
absolute value on any symmetric range including these inputs is
at least \(K/2+2\delta\). The existing bias attains this lower bound.
The control forward peaks with worst-case twiddles are 2,161,154,905
and 2,154,220,407. These are range bounds, with no assertion that a
transform realizes both extrema together.

Choosing \(b=K/2-\delta\) on nonnegative inputs and \(K/2+\delta\)
on negative inputs gives \(K/2+\delta\) by checking each bin endpoint.
The peaks fall to 2,121,712,363 and 2,116,869,905. This needs a
sign-dependent addend in the high product, potentially a compare
and select at each corrected site, against a prospective one-issue
saving. The replacement fields need only the original constant.

### Width

Use \(P=K/2+2|q-K|\) and
\(D(M)=\lfloor(qR/2+M\lfloor q/2\rfloor)/R\rfloor\). The [column
identity](gfn_carry_center.md) gives \(P+D(M)\) at each corrected
stage and \(M+D(M)\) at each skipped stage. Start forward at q
and skip the even depths. Use the [terminal division](gfn_skip_divide8.md)
in S and the original half-folded negative octet in T. All six S
fields exceed K and lack divisibility of \(q-1\) by \(2^{22}\).
Every [grid base](gfn_shift_four.md) is \(16xy\) with both factors
smaller than q, so the preweights are invertible. For the two timing
bases the replay checks them directly.

The depth-17 terminal join stays biased. Start the inverse at
\(q+2\lceil q/4\rceil\), with the subtraction of q at depth 16.
Use the centered recurrence on even depths 16 through 2, alternating
with skipped depths 15 through 1. Each subsequent join pairs a plain
and a weighted output by the [inverse orientation](gfn_carry_center_back.md).
The resulting depth-zero inputs fall at least 46,053,058 below
\(2q\), and the final rounded products fit \(3q/4\).

| Magnitude | Largest bound |
| --- | ---: |
| Forward | 2,142,675,316 |
| Terminal input | 1,412,209,668 |
| Input half fold | 562,561,025 |
| Raw octet | 1,193,436,194 |
| Terminal join | 1,764,753,414 |
| Inverse | 2,142,675,288 |

Reapplying the [even-basis inequalities](gfn_carry_even.md) up to
the retained maximum gives \(365.8260<C/T<489.5537\).
The absolute lift cap rises from 4,303 to 4,410. The lift error is
below \(5.839\cdot10^{-6}\) and the final floor error below
\(4.739\cdot10^{-8}\), within the earlier \(4.907\cdot10^{-8}\)
budget. The two projection caps are 892,411,944 and 643,095,446.
The emission mass 3,964,014,962 remains below R. The replay checks
the signed narrow and wide arithmetic for the amended constants.

### Guard

Retain the existing [14-bit independent midpoint assumptions](gfn_skip_slope.md#interior-thresholds-and-retries)
and union over \(2n(2^{20}+683)\) signed slots. At the retained
endpoint the rational Bernstein bound rises to \(1.348\cdot10^{-10}\).
The 192-bit positive-part comparison passes.

| Input | \(Q/B^8\) | Span risk upper bound |
| --- | ---: | ---: |
| Shift one timing | 8077.6684 | 1.072e−40 |
| Shift four timing | 5500.7889 | 7.365e−13 |
| Retained maximum 896,520,550,016 | 5340.7657 | 1.815e−11 |
| Strip maximum 905,348,067,328 | 4938.1114 | 3.858e−8 |

The 512-term comparison crosses \(2\cdot10^{-11}\) between integer
bases 896,624,003,633 and 896,624,003,634. This is a cutoff for that
upper bound. The underlying positive-part expectation decreases with
the threshold, so the passing endpoint covers all smaller retained
bases. An independent check of the same majorant starts at the
binomial mode with weight \(2^{192}\), rounding both directions down
for 5,000 terms for a lower normalization. It rounds the right-hand
weights up for the numerator, then bounds every omitted weight by
the last one and each squared excess by the endpoint square. The left
side has zero excess. This gives \(1.81468081855\cdot10^{-11}\)
at the retained maximum. Both methods use the same moment assumptions.

Changing the fields requires regenerated root, scale, conversion and
checkpoint constants. The next test for this fallback is a joined
host replay against exact integer squares, including the changed
representatives and scaled entry and exit. The current lists, screening,
proof, independent replay and [campaign prices](gfn_skip_weave.md#campaign-sensitivity)
retain 112,524.879600 / 113,642.206628 T4-years with zero savings
credited. No ranking, training or inference is involved.

Run gfn_carry_mid_fields.py with the [offline one-thread prefix](gfn_wave_bisect_price.md#reproduction).
Final M4 replay used .73 CPU seconds, .74 elapsed and peak 75,776,000
bytes. Two probes and both complete replays used 2.13 CPU seconds
total, peak 76,087,296 bytes. No GPU or cloud use.
