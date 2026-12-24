# Resetting the cubic orientation between register blocks

## Protocol before the signed range comparison · December 23, 2026

Use 18 levels of the [cubic transform](gfn_discovery_trit_orientation.md)
at terminal width eight. Start from raw input magnitude q. Require
centered Montgomery root constants and strict signed 32-bit outputs.
Compare natural orientations, two-level resets starting at 0 or 1,
and a fixed rule repeated at depths 1–4, 5–8, 9–12 and 13–16.
Keep the root and the last join natural for the repeated four-level
test. Seek fewer plain corrections with no data-dependent or
group-dependent branches. Include the seven prefix fields and both
public 17-field banks. Separate individual schedules, field-wide
uniform schedules and the cost of applying different root choices.

1. Derive the admissible four-bit words by exact division by three.
   Optimize the fold schedule in both directions using integer
   endpoints. Test how much matching plain arms cost, and whether
   a modified fixed flag rule can recover the alternating schedule.
2. Check all orientation paths of the selected finite rule, each
   fold certificate and an independent small-ring cube against
   literal convolution. Exercise changed flags and missing folds.
   Use seed 20261223389. Keep the previous numerical interfaces.
3. Limit the result to this signed-range model. Use one low-priority
   CPU thread and existing public arithmetic cases. Leave candidate
   labels, accelerators and the campaign price outside this test.

### Integration check after the first comparison

The scalar pilot used a common post-terminal envelope of
$\lceil3q/2\rceil$. Refining by coefficient position allowed
one skipped correction per four depths with paired flags. For
the [octet implementation](gfn_discovery_trit_octet.md), replace
that starting assumption by the exact interface below. Fold the
plain arm at depth 17. At depth zero weight both outputs. Test
the proposed fixed masks on all 70 primes, with the first four
depths after the root natural and the next three runs paired.
Also try rules with no dependence on the entering group bit.
Require independent recomputation of all selected signed paths
and an optimality witness for each common shift class. Any
improvement covers range corrections only.

## Result

The [integer replay](gfn_discovery_trit_pairing.py) certifies
**320 plain-arm fold layers per 17-field cube** using one mask
per shift and a natural first four-layer run. The cheapest tested
repeated four-layer rule independent of the entering group bit
needs 357. Each layer covers $2^{20}$ butterflies, so this removes
38,797,312 plain-arm corrections. The signed range proof includes
the largest intermediate sum inside each run. The largest radius
is 2,143,111,520, with 4,372,128 units to the signed boundary.

### Masks for the integrated transform

Index the following strings from the left by global depth
0 through 17, including the terminal pair. Read the inverse
from right to left when executing it. A one folds the plain
arm. A zero leaves it alone. W uses a centered weight on each
output at depth zero. This includes the final scale in the
constants and contributes no plain fold.

| Shift | Forward | Inverse | Forward maximum | Inverse maximum |
| ---: | --- | --- | ---: | ---: |
| 28 | 000000000010000000 | W10010001000100001 | 1,965,548,821 | 1,680,776,195 |
| 29 | 000010001000100010 | W01010100100101001 | 2,022,784,398 | 2,134,748,724 |
| 30 | 010110101101011010 | W11110111011101111 | 2,140,759,214 | 2,143,111,520 |

Use $(S,P)=(0,0)$ on depths 0 through 4 and 17, with S the
inverse flag and P the forward flag. At odd depths 5 through
15 take $(g\bmod 2,0)$ for group g. At even depths 6 through
16 set both flags to $\lfloor g/2\rfloor\bmod2$. The exact tables
are FORWARD and INVERSE and the function orientation returns
the flags in this order. In the last three four-layer runs
write t for the low bit of the entering group and v for the
low bit at the third layer. The S word is $(t,t,v,v)$ and the
P word is $(0,t,0,v)$. Every pair starts at cubic remainder
zero, takes remainder t or v and returns to zero by
$2r+S=3P+r'$. The [orientation identity](gfn_discovery_trit_orientation.md#cubes-require-a-different-orientation)
therefore gives the ordinary cubed output at the root. The
terminal pair can use the ordinary octet formulas.

The correction decisions are constant across groups. The paired
orientation needs the entering bit. A register implementation
can place the selected plain and weighted arms by fixed exchanges
and orient the stored roots before the launch. Its address,
instruction and register costs require a separate check.

## Signed bounds and the position that determines the maximum

Let $R=2^{32}$, $L=R/2$, $K=2^{\mathrm{Shift}}$. The two
magnitude maps for an input of absolute value at most m are

$$
C(m)=\max_{|x|\le m}|x-q\lfloor(x+K/2)/K\rfloor|,\qquad
D(m)=\left\lfloor(qL+m\lfloor q/2\rfloor)/R\right\rfloor.
$$

For C use the [signed-bin endpoints](gfn_discovery_trit_narrow.md#correction-counts-and-terminal-work)
or clip every bin to the interval and evaluate both ends. The
implementation can use two arithmetic shifts around an increment
and a low-word multiply-subtract. For D, a centered Montgomery
constant contributes at most $m\lfloor q/2\rfloor$ and the signed
low-word correction contributes at most $qL$. The rounded high
product with residual at most $\lfloor q/2\rfloor$ satisfies
the same envelope. All weighted results are bounded by q when
$m<L$. Use $F(m)=C(m)$ or $m$ according to the selected flag.

Forward starts at q. Each layer gives $F(m)+D(m)$ because
every output combines one of each type. Reject any radius at
least L. The [octet checker](gfn_discovery_trit_octet.py)
accepts the full signed range. Its two children enter the first
inverse butterfly with sum and difference bounded by $2q$ at
shifts 28 and 29, and $2\cdot791031423$ at shift 30.

For inverse work propagate the bound **before** each fold or
weight, including the unscaled sibling sum and difference.
An ordinary level with two like children gives
$2\max(F(m),D(m))$. At a paired reset let $F_2$ denote the
later depth, which is executed first, and $F_1$ the earlier.
Within each branch the later children choose the same S. This
gives two distinct radii

$$
a=2F_2(m),\qquad b=2D(m).
$$

Reject if either reaches L. The two branches have the **opposite
order** of a and b. Their first-layer outputs have radii
$(F_1(a),F_1(b),D(a),D(b))$ and
$(D(b),D(a),F_1(b),F_1(a))$. Thus the next sum or difference
has radius

$$
\max\{F_1(a)+D(b),\ F_1(b)+D(a)\}.
$$

Replacing both a and b by the larger radius before this join
loses the saving at the largest primes. The formula is exact
for the stated magnitude model. All entries are nondecreasing
in m. Once both branches have consumed the entering bit, the
same vector of bounds applies to every outer group. Taking its
maximum at this point therefore preserves the worst subsequent
bound. The replay also propagates sixteen separate positions in
each four-layer run, using the independently clipped C formula.
Both methods agreed on all 70 moduli.

At $q=1103626241$ the first join gives 1,510,149,958 after
the depth-17 fold and weight have been combined into the
depth-16 inputs. The succeeding four run boundaries, visiting
the deepest first, have radii 2,137,742,404, 2,143,066,356,
2,143,111,520 and 1,488,149,008. The last radius enters the
two weighted outputs at zero.

## Optimality within the range model

Keep the smallest possible radius at each fold count after a
single natural level or a complete paired block. Enumerate both
choices for a plain arm, requiring the depth-17 fold. The maps
are nondecreasing, so a larger bound at equal cost cannot improve
any continuation. The inverse ends when both root weights fit.
The largest prime of each class gives the following lower bounds.
The integrated masks above attain the first and last cost columns
on every prime of the corresponding class.

| Witness q | Forward | Natural inverse | Pairs from 1 | Pairs from 0 | Integrated inverse |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 274,726,913 | 1 | 6 | 4 | 4 | 5 |
| 576,716,801 | 4 | 9 | 7 | 7 | 7 |
| 1,103,626,241 | 10 | 17 | 13 | 13 | 14 |

Pairs from 1 leave depths 0 and 17 natural. Pairs from 0 have
an initial zero bit and hence depth 1 natural, followed by
pairs 2–3 through 16–17. That option permits a swapped terminal
orientation. The integrated choice keeps the first register run
and the terminal natural, at the cost of one fold on two classes.

| Bank | Individual forward | Natural inverse | From 1 | From 0 | Integrated inverse |
| --- | ---: | ---: | ---: | ---: | ---: |
| d = 484 | 116 | 235 | 168 | 168 | 184 |
| d = 538 | 115 | 235 | 170 | 170 | 186 |

These are sums of separate minima for each field. Using a
single mask per shift on either bank requires 128 forward and
192 inverse folds in the integrated layout. Uniform natural
orientation requires at least 363 total. The off-device costs
of selecting more schedules depend on the generated code.

### No entering bit

Returning from remainder zero to zero in four layers requires
the four-bit S number to be one of 0, 3, 6, 9, 12 or 15. Its
P number is one third as large. Equivalently $S_1+S_3=S_2+S_4$.
If the entering group bit t is unavailable, the first flag is a
constant. For each of the two next branch bits u, choose the
second flag. If it equals the first, the third flag may be any
of four functions of the next bit v, and the fourth repeats it.
If it differs, the third and fourth are forced. This gives
$2\cdot5^2=50$ causal reset rules. The decision at the fourth
layer cannot use its own sibling bit since valid prefixes force
the last flag. The exact sixteen-position recurrence tests the
same rule repeated four times, keeping all layer fold flags free.

On the largest shift-30 prime all 50 rules require all 17
inverse folds. At shift 29 eight need eight and 42 need nine.
At shift 28 the split is 28 needing five and 22 needing six.
The following two rules use the same forward masks as above.
The first attains the three minima on the entire classes.

| Shift | $S=(0,0,v,v)$ | $S=(0,u,u,0)$ |
| ---: | --- | --- |
| 28 | W10001000100010001 | W10001000100010001 |
| 29 | W01010101010101001 | W10101010101010101 |
| 30 | W11111111111111111 | W11111111111111111 |

With t available, the alternative nested word $(t,u,u,t)$ gives
$P=(0,t\mathbin{\&}u,t\mathbin{\mathrm{xor}}u,t)$.
It ties the paired rule at each witness prime. Its selection
logic is more involved. The search over 50 rules concerns
repeated blocks without t. Other permutations, different
incoming remainders and actual twiddle-dependent bounds may
give different costs.

## Verification and reproduction

The [script](gfn_discovery_trit_pairing.py) checked all 262,143
orientation nodes, the octet interface, and every selected
plain-arm and root bound. Removing any one of the 38 optional
folds across the three integrated masks exceeded the bound
on the corresponding witness. These are interval failures.
The arithmetic control uses 1,024 positions, a natural first
four-layer block, one paired block and a final natural level
with scalar cubes. Twelve seeded sparse inputs on the fixed
and auxiliary fields matched all 12,288 coefficients of direct
ordered convolution. Dropping the forward inheritance at depth
6 broke all twelve. The control isolates the orientation identity.
The [full transform](gfn_discovery_trit_wings.md) checks the
physical mapping. Device timing remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_trit_pairing.py
~~~

The final M4 run used 1.71 CPU seconds and 1.83 wall seconds,
with peak resident memory of 78,282,752 bytes. Earlier pilots
and the first integration replay are additional. No GPU time
or campaign speedup is credited.
