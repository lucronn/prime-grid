# Windowing the independent base-three GFN replay

## Protocol · December 21, 2026

A researcher proposed grouping twelve bits at a time in
the independent ordinary replay for the [doubled proof](gfn_doubled_order.md).
The current tariff charges a product at every mixed bit.
The fixed small base makes a compact exact table feasible.
Two independent price checks suggest about 15 T4-years
saved across 164 paid powers. Keep this width for the
primary test. All aggregate price results are conditional
on transferring the archived rates to the packed replay.

* Generate all 4,096 powers of three in balanced digits
  in radix \(R=(256D)^2\) at both closed endpoints. Require
  at most 82 digits, exact reconstruction, agreement with
  a separate power for each compact six-field row, and
  detection of corrupted representations. Require an
  8 MiB table and at most one mutable full row in addition
  to ordinary product scratch. Check the coefficient bound.
* Compare window powers with direct integer powers for
  odd prefixes of all lengths through 13 bits and residues
  at unrelated small moduli. Include zeros inside a chunk,
  all partial lengths, a negative wrap, a corrupted row
  and a misplaced short window. Compare the full proof
  conditions at small doubled-grid analogues covering
  zero and positive valuation, composite and prime, empty
  and nonempty W. Check 413-bit physical exponent prefixes
  against the independent interval routine and the streaming
  split at every possible window alignment. No full power.
* Keep the two original joint-cut quotas and all costs
  except the 164 independent base-three powers. Charge
  setup, three terminal copies, every square, one ordinary
  product plus conversion and comparison per table entry
  and per mixed window, the original 10% arithmetic premium,
  and a further hour per generic power for table preparation.
  Require at least 14 modeled years saved at both rates,
  positive savings at double product, conversion and
  comparison cost, and report the extra per-window time
  at break-even. Keep the original bill when the base
  is unrestricted.
* For the separate [one-year price sensitivity](gfn_class_screen.md)
  allow 15 primaries in a single nonzero class modulo
  \(2^{18}\), one independent windowed confirmation, actual
  shared valuation and all 53 retries, paying the same
  10,800 s fixed. Bound the effect of excluding the zero
  class. Require every valuation through 17 to fit and
  check 16 jobs in the most favorable case. Report the
  failure point under additional materialization cost.
  An unimplemented selector and unmeasured timing receive
  no measured search credit.

### Follow-up after price confirmation

The zero class can take 14 jobs at the conservative maximum
valuation. Compare that fallback with simply skipping it.
Use a fresh exact progression product through 45 on the
measured 40-bit grid, since the 44/b extrapolation has
little slack at 99% density. Check 46 as a sensitivity
and time one direct synthetic base through that depth
as a screen-cost control. Keep the full census capped at
40. Require the 15-job model still to clear its charged
threshold including the lost final draw. The one-class hint
is a counterfactual and receives no predictor credit.

## Replay identity and representation

Write \(D=2^a d\) with d odd, \(B=256D\), \(N=B^L+1\),
\(L=2^{23}\). For the fixed representation \(D=xy\),
form the same W from the odd prime divisors of x. The
independent confirmation recomputes
\[
 H=3^{m2^T}\bmod N,\quad m=d^L/W,\quad T=(8+a)L-1.
\]
Here m is a positive odd integer. Recreate x,y,W and m
independently and verify divisibility and the exact identity
\(2Wm2^T=N-1\). Start with state 3. For each chunk of r
remaining bits of m, taken in order after the leading one,
square r times and multiply by \(3^j\), where j is the
unsigned value of the chunk. If the accumulated prefix is u,
this replaces \(3^u\) by \(3^{2^r u+j}\). Use the **actual**
r on the final partial chunk. After T plain squarings the
state is H. Check all the [original terminal conditions](gfn_doubled_order.md#proving-primality-with-the-odd-part-of-one-axis)
again. Keep three terminal copies. This argument applies to
composites and inconclusive side conditions as well as primes.

The largest constant \(3^{4095}\) has 6,491 bits. With
\(R=B^2\) even, use digits in \([-R/2,R/2)\).
At the smallest R, \(2\cdot3^{4095}<R^{82}\). More
precisely the maximum positive number in 82 positions
is \((R/2-1)(R^{82}-1)/(R-1)\). The constant fits at
the smallest R by the direct digit calculation. This
maximum increases with R. Generate the next row by
multiplying the previous balanced digits by three and
propagating the small carry, including its sign. Store
all six ordinary residues per digit. A full dense
4,096-row table would require 412,316,860,416 bytes.
The compact table uses **8,060,928 bytes**, with one
1,968-byte row expanded into a zero-filled 100,663,296-byte
device-local operand for each multiplication. The same
operand space can be reused after the product consumes
its two inputs. Materializing and checking all the zero
padding is part of the timing assumption.

For the six ordinary primes of the [product engine](gfn_product.md)
with product Q, the [packed carry bound](gfn_doubled_carry.md)
uses \(K=R+2^{24}\). An ordinary negacyclic coefficient
has magnitude at most \(2^{22}K^2<Q/2\) even at the
largest R. The table digits are smaller. Comparison must
use the full packed radix including the low word, which
can be nonzero. The archived conversion and equality rates
are proxies for these operations. A compact table alone
cannot validate the physical replay or a separate engine's
fault behavior.

## Direct controls

The [host check](gfn_window_replay.py) compared every
balanced row in each ordinary field with repeated division
of the direct integer power at both closed endpoints. All
8,192 matched, including rows reaching the last digit.
Changing a single field in a padding digit, an interior
digit or the most significant position was detected on
both endpoints. SHA-256 in order by ascending endpoint,
row, field and increasing digit, little-endian uint32

~~~text
8c53b4a7679ff1eefad0fe72411151135f15a899cf7f80a7ce1beb212cb04ea2
4be5285391175f82bcc6cbea29e0fce445d11d58d59968c9e2034dc98b2a6d3e
~~~

All 12,294 direct powers matched, including both zero
windows and every final length. Padding the last window
incorrectly changed 3,291 results. A negative wrap used
\(3^{128}=-1\bmod257\). For 162 small proofs with
\(B=32xy\), \(L=4,8,16\) and W the odd radical of x,
all window states and decisions agreed with direct powers.
Of 25 certified primes 16 passed and nine had inconclusive
sides. No composite passed. These toy W values are far
smaller than the target thresholds. The control does not
estimate the target inconclusive rate.

At D=3,256,033,660 and 3,536,515,844 the [413-bit
prefixes](gfn_packed_schedule.py) yielded 35 chunks
after the leading one. The first three values were
(2183,292,2335) and (1116,1980,2147), respectively,
with four final bits valued 14 and 6. All 24 alignment
extensions with Random(20261221988) matched direct powers
at a small modulus. A second implementation checked
1,194 cases including 1,074 partial windows and 36 zero
windows. Moving the tail by one failed in 1,193 cases.
Those checks and the exact row tests use no target label.

## Charging the complete search

Use the [same archived prices](gfn_product.md#full-width-trial)
in seconds. Each ordinary square costs .006885231. Each
product plus one conversion and comparison costs
\(.011020750+.000917122+.000803926=.012741798\).
Charge this even for zero chunks and every table entry.
With \(F_a=266083974-aL\) and
\(U_a=4096+\lceil F_a/12\rceil\), the replacement bill is
\[
 G(a)=8225+1.10[333192837(.006885231)+
                U_a(.012741798)+3(23.796211)] .
\]
The 8,225 s includes the original 4,625 s setup and an
extra hour. The maximum is at zero valuation, with
22,177,761 product charges. The independent power falls
from 5,753,913.594922 to **2,842,667.148645 seconds**,
50.596% less, or 2.0241×. The old price treated every
mixed bit as a product. The comparison is against that
conservative accounting bound. No replay speed has been
measured at target scale.

Under the [joint plan](gfn_joint_seeds.md) all
\(82+2\cdot41=164\) independent powers are for the same
fixed-base proof. Keep the quotas, screen, checks, retry
limits, 41 wide runs, execution debits and 100 years for
proof and independent audit. For a different witness or
a replay without a suitable implementation retain the
old price on that power. No probability change is credited.

| Prime rate | Previous years | With window, T4-years | Relative saving | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 101,059.751757 | **101,044.622457** | .014971% | 1.000150× |
| 99% | 102,061.630590 | **102,046.501290** | .014824% | 1.000148× |

The 15.129301-year gain passes the 14-year test. Doubling
the entire product, conversion and comparison cost leaves
13.513897 years. Uniform extra cost can reach 119.335206 ms
per charged product before losing the whole gain, with
the premium still applied. These savings assume a reliable
independent implementation and sustained rates. The short
ordinary timings used a different packing and shift.

## A smaller conditional experiment

In the [shortlist sensitivity](gfn_class_screen.md#charging-an-independent-verification)
only one winner is replayed. The reduced policy stops on
dispute. Within a nonzero residue class modulo \(2^{18}\)
every candidate has the same \(a\le17\). The primary at
maximum length costs
\[
 C(a)=1856849.260236305+aL(.005554901164078655-.005390360982187437)
\]
seconds including checks and protected boundaries. With
53 retries at 11,723.830834 seconds each, setup and screen
10,800 s and one independent replay, the largest of
\(15C(a)+53R_{\rm retry}+10800+G(a)\) occurs at a=17.
Using unrounded inputs gives 31,512,972.241378 s,
**.998586 T4-years**. The remaining 44,627.76 s must cover
selection and any overrun. Spending it all on materialization
leaves just 3.941236 ms extra per product before premium.
At 16 primaries, even shortest inputs and free replay
products cost 32,814,909.76 s. The 15-primary Bernstein
and overload bounds are .000463061 and .000193714.

For the zero class the worst primary has a=28 while the
most expensive possible independent replay uses a=18.
At 14 primaries with 51 retries the bill is 29,811,973.48 s.
Allow the same hint, taking only 14 in that class. Success
lost requires a prime at its precommitted 15th survivor,
so the unconditional loss is at most the per-survivor
probability p, even though the hint depends on prime labels.
Dropping the entire class would cost at most 15p. The order
within each class must be independent of hidden locations.

Using all 267,050 additional progression primes after
40 through 46 bits gives the following expected chances
on the 5,197,025 measured inputs, including a separate
99% density case. These are exact *products of local
rates* under the independent model. The only complete
candidate census ends at 40. The reported slack subtracts
p and the charged threshold .504091771761 from gross.

| Bits | Rate | Product after 40 | Gross | Slack at 14 in zero class | Fraction of ideal success needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 45 | Nominal | .888679869341 | .507812433105 | .003720423100 | .992674 |
| 45 | 99% | .888679869341 | .504505577362 | .000413569739 | .999180 |
| 46 | Nominal | .869381314136 | .512747356459 | .008655341165 | .983120 |
| 46 | 99% | .869381314136 | .509420380951 | .005328368093 | .989540 |

Direct powers of the synthetic base \(2^{40}\) at those q
took .26716 M4 CPU seconds, XOR 62,790,110,830,544.
Linear extrapolation to 505 bases gives 135 s, within
the extra screening hour. The timing excludes predictor
generation. The model still requires a near-perfect
identifier of a prime-bearing class. Computing the
[dyadic symbols](gfn_dyadic_panel.md) only gives each
input's class. No such identifier has been demonstrated,
and no one-year discovery probability is claimed.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_replay.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_replay.py --shortlist
~~~

Two low-priority M4 runs including the repeated 40-bit
census used 6.58 CPU / 6.67 wall seconds, peak RSS
335,872,000 bytes. Independent arithmetic and price audit
1.51 CPU / 1.57 wall seconds, peak RSS 67,944,448 bytes.
The initial proposal and threshold follow-ups took an
additional .97 CPU seconds. No new accelerator or cloud
work. Next bound what a predictor can achieve from imperfect
prime-count estimates, with a false-positive rate measured
per class and the full screening costs included.
