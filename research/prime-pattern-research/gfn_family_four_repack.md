# Changing the arithmetic layout at a fixed fourth-power target

## Protocol before the comparison · December 23, 2026

Keep the [published 40-bit census](gfn_family_four_even_census.md),
$P=(4z^4)^{2^{21}}+1$, all odd proof components, base three,
candidate order, delivery target, 84.375-bit cost scenario,
sum of retry and primary arithmetic, checks, independent
verification, setup and screening. Do not change the set
of targets to make a coefficient divide the radix. Use
one low-priority host thread, no new labels or device.
Test whether changing layout changes the proof schedule and
whether fewer operations per square could reopen a device trial.

* Recheck the digest, seven valuations and radix equivalence on
  all 4,093,353 entries. At $s=20,21,22$ set $B^{2^s}=P-1$.
  Reproduce the first 1,048,577 proof exponent bits of the public
  balanced composite with directed bounds in each layout. Compare
  sign, odd sides, final power and counts in short rings for both
  public controls and each valuation, including a changed plain
  tail. Derive any change to the campaign cost at identical rates.
* Count the signed fields with the [current cap](gfn_discovery_parity_check.py)
  and the wider fields below $2^{31}$ for each octet transform.
  Require two independent prime inventories. For 21 fields at
  $s=20$ count how many narrow fields can be retained at each
  observed z, using the ratio-7620 comparison and a separate
  independent-midpoint test with parity, $0.995Q$ and half the
  original positions. At $s=20,22$ test a deterministic alternative
  with 22 or 6 signed fields respectively. Bound the centered
  carry and worst lift over the public endpoints before any
  cost projection. Check 20 or 5 ideal 32-bit fields against
  the all-half lower bound. Check the $s=21$ control too.
* For the wide butterfly test pre-negating the modulus, using a
  direct multiply-add and reading the two-word root with no
  narrowing. Compare the earlier [wide implementation](gfn_discovery_wide_grid.md)
  on 16-word, one- to four-level register tiles. Require identical
  residues, unsigned range, forward and inverse agreement with a
  direct polynomial test, and rejection of damaged roots under
  UBSan. Count actual sm_75 PTX sites including modulus preparation
  and root conversions, equal lane loads and stores, separately
  counting high products. Require a strict reduction in both
  directions before proposing use in a new layout.
* For the complete operation estimates use the shifted binary
  [product and operand-add prices](gfn_discovery_trits.md#work-per-packed-digit).
  Keep the same charges for all terminal and nonterminal arithmetic
  common to the two sides. Give the new schedules favorable
  bounds on carry overhead, including a comparison without any
  cost for the extra radix rotation. Also compare a fully dense
  product implementation to the paired rows, on both sides.
  Report the room for extra work and the crossover against
  the current control. A tile gain alone gives zero campaign
  credit. Require a credible full-path gain including both wide
  product prices before considering hardware. Preserve all
  primary, proof, screen and incident fees.

### Deterministic carry before the endpoint check

For 22 signed fields at $2^{20}$ and six at $2^{22}$ use
the largest allowed fields assigned alternately to T and S.
Use the [rotated recurrence](gfn_discovery_rotated_carry.py)
with centered $u_i,v_j$, a deterministic balanced-digit bound
$0.505 B$ and nearest rounding. Try to remove the second
projection row, random draw and parity by sharing one
$2^{57}$ fixed-point dot. Reconstruct the centered remainder
to 31 fractional bits and multiply by the nearest signed
15-fractional-bit representation of $aT/B$ for $a=1,3$.
Check every finite guard at the height extremes. A failed
lift retires this guard outside the certified interval.
Test at each fitting endpoint using 8- and 16-digit rings,
including zero, negative unit, half digits and random states
with seed 20261223954. Require all emitted residues and
reduced powers to agree for eight consecutive steps, and
reject an incorrect scale and a reversed wrap. Keep earlier
checkpoint, retry, reference replay and fault provisions
even if a deterministic carry might also change their cost.

