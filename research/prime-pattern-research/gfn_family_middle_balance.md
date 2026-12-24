# Can shorter butterfly dependencies speed up the T4 prime test?

## Protocol before compilation · December 24, 2026

The [paired Mac square](gfn_family_four_sign_connected.md)
reduced time on two full-size prefixes. On the T4 the
[priced kernel B](gfn_family_column_middle.md) already
combines four layers per register run. Try to reduce the
dependency depth **inside** each run. Work on the
[archived B program](gfn_family_packet_stream.py) and
the [chained terminal C](gfn_family_dot_link.md). The
latter already saved 16 instructions and 11 encoded spacing
units per middle warp in the linked program. Keep both
controls in the same build.

For an odd field q with $2^{19}\mid(q-1)$ and $R=2^{32}$,
$q(2-q)=1-(q-1)^2=1\bmod R$. Keep the rounded quotient
of each root w and precompute $w'=w(2-q)\bmod R$ in
its low slot. Form the weighted leg independently of the
plain leg before the first output. Try both polarities
of the new root and a third version with two outputs
formed independently using a complement. In contrast to
the [earlier full centering](gfn_discovery_centered_pair.md),
keep the original alternating schedule, high products
and exact signed representatives.

* Use both four-layer groups at bases 512 and 8192.
  Test forward depths 0 and 2 together, inverse depth 1
  alone and all three together. Leave inverse depth 3
  alone because it shares slots with an unmodified forward
  step. Use the same 2,831,232 bytes per field, one extra
  unsigned product per changed constant at setup, identical
  relative root offsets and the same two block barriers. Cross
  the three choices with three arithmetic versions and two
  terminals. Keep the full set, including failures.
* Test signed edges, half ties and negative controls at
  64 fields against direct arithmetic. Check the packed
  changes against the original root indices and the signed
  words of the generated four-layer runs. Any candidate
  recommended for hardware timing also needs a dense
  connected host replay, the two independent full-size
  square checks and a separate linked binary audit.
* Compile the middle arms with the pinned offline sm_75
  toolchain. Require identical hashes on B and C to their
  published controls, compare both disassemblies with the
  machine image and count resource use, root traffic,
  instructions through exit, encoded spacing and wait sites.
  Require at most 80 registers with zero spills or stack,
  the same shared bytes and no increase in root traffic.
  Advance a change only if it beats **both** B and C on
  spacing, has at most C's instruction and wait counts,
  and improves spacing over its own terminal control.
  Rank by spacing, then instructions and waits. Check
  the resource and interval effects before crediting any
  outcome. These are static comparisons. Timing and
  confirmation remain necessary for search repricing.
* Use a temporary one-core Linux compiler and low-priority
  Mac checks. No GPU time, Colab expenditure or new
  candidate labels.

## Follow-up after the eighteen comparisons

The shortest code by encoded spacing used positive
preconditioning at all three sites on B. It saved 41
units, with six more wait sites. With C the joint
change saved 19 spacing units with two more waits.
The two polarities gave equal counts in all three C
comparisons. The complemented output increased the
number of low multiplies. None qualified.

Test all subsets of the **six** sites on C with positive
preconditioning, covering both bases independently. In
each three-bit group, bits 0, 1, 2 select forward 0,
forward 2 and inverse 1 respectively. The low group is
base 512. Repeat the three original nonempty masks and
the controls to catch changes due to the generator.
Use the original qualification rule. Choose the best
qualifying arm for the connected check, or the lowest
spacing spill-free arm as an arithmetic control if none
qualify. Break any remaining ties by lower mask. Stop
the subset sweep here. Check whether changing the kernel
build or linking alters the winning code before
recommending any device work.

## Linked comparison and wait sensitivity

Mask 26 alone qualified out of 63 nonempty masks.
It saved two encoded spacing units per warp over C and
tied both other counts. Require all three middle instruction
images in the linked build to equal their small builds.
Check both existing interval schedules with the archived
launch recorder, the existing two-direction native audit
and one successful poll. Compare the independently prepared
mask 26 root bank byte for byte on all fields.

As a sensitivity check, apply the [single-warp wait model](gfn_family_middle_pairs.md#wait-result-and-exact-threshold-in-the-delay-model)
at its original 400 delay settings. Verify each path by
both a forward and a reverse recurrence. Count gains,
ties and losses against B and C. Check separately the 80
equal global delay settings. If every setting favors the
change, investigate whether its advantage holds between
those points. If the results reverse, retain the exact
counterexamples and investigate the delay class responsible.
Require a majority of wins against both controls on both
grids to prioritize this particular change for scarce
device time. This is a triage rule on synthetic scenarios.
The settings have no probability weights.

## Local lower bound proposed before the root audit

After the two fixed floor computations, count single-output
affine gates on $a,b,j,h$ modulo $2^{32}$, allowing offsets,
repetitions and signs. A cheap gate adds up to three signed
words or combines $\pm 2^k u\pm v$ for $0\le k\le31$.
A charged gate computes $d u\pm v$ for any constant d.
Test whether a depth-two circuit using **four gates in total**
can reproduce both exact words with only three charged gates.

Use the actual packed forward depths 0 and 2 and inverse depth
1 at both bases in field 1,103,626,241. Report coverage by site.
Require at least one obstruction per site. Test the coefficient
conditions for cheap final gates and the helper constraints
from the two-output minor on a and h. Check both constructive
four-gate options, and check whether allowing a fifth gate
restores the three-product depth-two solution. Require the
quotients to be independent as affine functions by the
five-point test below. Count any root that fails a sufficient
condition as unresolved. This question fixes the representative,
input domain and available operations for one butterfly.

## Result

One of the 63 placements qualified for the linked comparison.
It saved **0.029215%** of the encoded spacing of a full
1,584-step interval against the previous best C. Waiting for
loads reversed its advantage in 214 of 400 delay settings.
The change failed the device-trial criterion. The comparison
used a local compiler and host arithmetic. Device timing,
reliability and T4 savings remain unmeasured.

### Arithmetic identity

Write $K=2^{30}$, $c=(q-1)/2$, and let t be the nearest integer
to $Rw/q$ for the signed root w. For the original inputs let

$$
j=\lfloor a/K\rfloor,\quad h=\lfloor bt/R\rfloor,\quad
x=a-qj,\quad y=bw-qh.
$$

The required words are $S=x+y-q$ and $D=y-x$. Work modulo R.
Both $q(2-q)=1$ and $cq=c$ follow from the divisibility of
$q-1$ by $2^{19}$. Store $w'=w(2-q)$ in the low word of each
chosen root and retain the original high approximation t.

B already adds $1-c$ to each quotient. Then
$X=a-q(j+1-c)=x-c-1$. Form $p=bw'-(h+1-c)$ independently
of X. This gives $qp=y-c-1$ and hence

$$
D=qp-X,\qquad S=2X+1+D.
$$

Storing $-w'$ instead allows $p=b(-w')+(h+1-c)$ with final
multiplier $-q$. Both schedules move the weighted low product
off the dependency through X. They take three affine stages
after the quotients, down from four.

For two independent outputs use quotient offset c instead.
Set $X=q(j+c)-a=c-x$ and $p=bw'-(h+c)$, so $qp=y-c$.
Now $D=qp+X$ and $S=qp+\mathord{\sim}X$, since bitwise
complement is $-X-1$. This version issues a product for
each output. All versions preserve the low 32 bits. The
original signed range guarantee then identifies each word.

### Can two affine stages retain three low products?

**Four gates at depth two require four charged products** on
all 60,928 audited positions in field 1,103,626,241, in the
model above. The [verifier](gfn_family_middle_balance_bound.py)
reads the packed roots from the compiled host templates.
Positions include reflected uses of the same stored root.

1. With arbitrary constant offsets the four linear coefficients
   are determined by $(0,0),(\pm1,0),(0,\pm1)$. Subtract the
   origin and use columns $a,j,b,h$. Both two-by-two blocks
   have determinant $-1$ because $0<|t|<R$. The target rows
   in the order $a,b,j,h$ are therefore exactly
   $(1,w,-q,-q)$ and $(-1,w,q,-q)$ modulo R.
2. Each output needs four sources, hence a second-stage gate.
   At most two first-stage helpers remain. Each can introduce
   an arbitrary or shifted magnitude on at most one source.
   At least one coordinate among b, j and h therefore has
   magnitude at most three in each helper. A final signed
   ternary sum gives magnitude at most nine on that
   coordinate. A final shift and add gives $2^k u+v$ with
   $|u|,|v|\le3$. The latter set also covers all integers
   from −9 to 9. The verifier excludes q and w and both
   negatives from this set. Both outputs need a charged gate.
3. A final product gate taking a raw source would need one
   helper covering the three remaining sources. That helper
   must be a ternary sum with three unit coefficients. If
   unscaled it fails on a large coefficient. If scaled, only
   a could be the raw unit input, forcing w to equal q up
   to sign. This too is excluded. Both outputs thus consume
   the same two helpers. The first output alone needs at
   least three gates, so three total gates cannot deliver
   both words even with unrestricted depth.
4. Write the two target rows as $T=MU$ with U the two
   helper rows. The minor on a and h has determinant $-2q$,
   so $\det M$ has at most one factor of two. Apply the
   adjugate of M and use both column relations of T. Each
   row u of U must satisfy

$$
u_j+qu_a=0,\qquad qu_b+wu_h=0\pmod {2^{31}}.
$$

Some helper must have odd a and some helper odd h.
These cannot be the same row since that would require four
nonzero coordinates, using $w\ne0\bmod2^{31}$. Among 2,281
integer rows for cheap helpers, including repeated inputs and
omissions, the first equation and the odd-coordinate test
leave only rows with odd h. The second then allows 62 possible
residues of w. All tested roots avoid those residues. Both
helpers therefore also require products.

| Base | Forward 0 | Forward 2 | Inverse 1 | Exceptions |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 512 | 2,048 | 1,024 | 0 |
| 8,192 | 8,192 | 32,768 | 16,384 | 0 |

Allow a fifth gate and the obstruction disappears. With
$X=q(j+c)-a$, $H=-q(h+c)$ and $W=bw$, two ternary adds give
$W+H+X$ and $W+H+\mathord{\sim}X$. The verifier checked the
three constructions on 304,640 determining points each.
This bound fixes the two quotients, signed representatives
and single-output affine gate set. A joint transform across
pairs, a restricted input domain, wider operations or a
different quotient convention could change the answer.

## Screens, host checks and linked code

The [generator](gfn_family_middle_balance.py) tested 18 initial
configurations. None passed. Dual output increased low IMAD
counts from 418 to 434, 450 or 466. On C, positive and negative
storage gave the same three sets of counts. In the subsequent
63-subset study, 30 improved spacing over C, eight matched or
beat its wait count, 35 tied its visits and 28 added one visit.
Only mask 26 met all requirements. The three repeated masks
27, 36 and 63 reproduced their instruction images.

| Middle per warp | Visits through exit | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B, archived | 1,286 | 2,746 | 55 |
| C, chained | 1,270 | 2,735 | 54 |
| A, C with mask 26 | 1,270 | 2,733 | 54 |
| Mask 58, lowest spacing | 1,271 | 2,698 | 61 |

A prepares forward depth 2 at both bases and depth 0 at
8,192. It changes 25,600 low words per field, costing
281,600 setup products across eleven fields. The three-arm
comparison uses an extra 31,143,552-byte bank for A because
B and C need the ordinary roots. Each arm uses one table
during execution. The checked middles use 80 registers,
17,408 shared bytes, two block barriers, 42 requested root
sectors and 440 bytes per lane, with zero spills or stack.

* The [direct arithmetic check](gfn_family_middle_balance.cpp)
  covered 64 fields, 7,680 root positions and 960,000 input
  pairs. It included 169,004 half ties and 169,004 integral
  products. Wrong polarity was visible in 677,960 pairs per
  sign, exactly matching the predicted aliases. All 960,000
  missing-complement faults were detected.
* The [generated runs](gfn_family_middle_balance_runs.cpp)
  matched 167,116,800 root reads including 26,148,864
  preconditioned reads, plus 178,257,920 signed outputs
  across 640 cases. The independent linked setup reproduced
  all 64 banks byte for byte.
* The [full-width host replay](gfn_family_quartet_exact.py)
  on the known d = 484 composite checked 23,068,672 geometric
  words and the same number after each inverse and each carry
  of two connected squares at width $2^{21}$. Multipliers
  were 1 and 3. All 115,343,360 signed words and 4,194,304
  parity bits agreed with B. Both independent square checks
  passed. The host builds used undefined-behavior checks.
* The [launch recorder](gfn_family_dot_preflight.py) traced
  2,098,476 launches at width 1,584 and 2,098,012 at 2,442
  per method. It rejected a final multiplier of two and
  caught a flipped final exponent bit. The [linked audit](gfn_family_middle_balance_link.py)
  recovered the same three instruction images as the small
  compilations. A's text SHA-256 was
  `e404cb41276c8335b8d602819c562be12aa8b21c0bbd71f0b1777399454e31f5`.

| Sum over 1,584 steps | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| C | 229,272,987,710 | 488,574,728,850 | 13,146,671,787 |
| A | 229,272,987,710 | 488,431,991,442 | 13,146,671,787 |

Relative to B this gives A 0.495584% fewer visits,
0.189593% less spacing and 0.539934% fewer waits. Over
1,048,576 steps, summed and busiest-block spacing fall
0.189593% and 0.179512% at width 1,584, or 0.189592% and
0.179509% at 2,442. These include the common exterior and
one successful poll. They fall short of the earlier 0.5%
device gate.

## Why the timing advantage can reverse

The [wait model](gfn_family_middle_pairs_waits.py) assigns
constant delays to root loads, image loads, shared loads
and release or register moves. Forward and reverse path
counts agreed. All settings have equal standing in this
sensitivity check. Hardware frequencies, warp scheduling
and cache variation are outside it.

| A compared with | Shorter | Tied | Longer |
| --- | ---: | ---: | ---: |
| B, 400 settings | 285 | 11 | 104 |
| C, 400 settings | 176 | 10 | 214 |
| B, 80 equal global delays | 50 | 4 | 26 |
| C, 80 equal global delays | 31 | 0 | 49 |

At delays (64, 32, 8, 16), costs B/C/A are 2,867 / 2,873 /
2,904 model units. At (256, 512, 64, 1) they are 3,414 /
3,409 / 3,298. For a continuum check use delays $(r,64,8,1)$
with $32\le r\le512$. Each path cost is the maximum of
$kr+c_k$ over zero-based k with these intercepts.

| Arm | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 2746 | 2713 | 2588 | 2334 | 1993 | |
| C | 2735 | 2702 | 2589 | 2322 | 1938 | |
| A | 2733 | 2716 | 2496 | 2221 | 1886 | 1448 |

A beats B exactly for $r>128$. It beats C only for
$127<r<490$, tying at costs 2,843 and 3,898 at the two
endpoints. Its first root-dependent term costs 14 extra
units against C. At high latency a fifth serial root delay
dominates. Intersections partition the interval into
linear pieces. The reverse recurrence checked each arm's
own intersections and every pairwise interval midpoint.
Retire this configuration for standalone timing.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with sympy 1.14.0 added. For the builds use the
[archived source and pinned guest toolchain](gfn_family_dot_link.md#reproduction).
The [source loader](gfn_family_dot_link.py) uses the local B
confirmation archive when available. A fresh checkout can
rebuild the inputs offline from the [reverse trial](gfn_family_column_middle_confirm.py).
Both paths produced byte-identical sets of 41 original,
23 miniature, 68 subset and 41 linked source files. An
incomplete existing archive failed its manifest check.
This comparison took 3.00 CPU / 3.12 wall seconds. The
root proof and host checks use the generated host layout.
Choose a fresh trial_dir.

~~~sh
probe gfn_family_middle_balance_bound.py
probe gfn_family_middle_balance.py stage "$trial_dir/mini"
probe gfn_family_middle_balance.py stage "$trial_dir/subsets" --subsets
~~~

In the one-core guest, copy the two folders and the
[small builder](gfn_family_dot_nvcc.py) into /var/tmp.
Run from that directory with toolkit set to the
absolute path of its gfn-cuda installation.

~~~sh
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B gfn_family_dot_nvcc.py mini "$toolkit"
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B gfn_family_dot_nvcc.py subsets "$toolkit"
~~~

Copy both built folders back under trial_dir. Run on the host.

~~~sh
probe gfn_family_middle_balance.py screen "$trial_dir/mini"
probe gfn_family_middle_balance.py screen "$trial_dir/subsets" --subsets
probe gfn_family_middle_balance.py host "$trial_dir/subsets" --arm mask26
probe gfn_family_middle_balance.py dense "$trial_dir/subsets" --arm mask26
probe gfn_family_middle_balance_link.py stage "$trial_dir/combined"
~~~

Copy combined and the [full builder](gfn_discovery_byte_nvcc.py)
to the guest, then return the built directory to the host
for the audit.

~~~sh
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B gfn_discovery_byte_nvcc.py build /var/tmp combined --toolkit "$toolkit"
~~~

~~~sh
probe gfn_family_middle_balance_link.py audit "$trial_dir/combined"
~~~

| Low-priority M4 check | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| Root obstruction | 2.06 | 2.36 |
| Initial native screen | 1.26 | 1.51 |
| Subset screen | 1.53 | 1.78 |
| Host comparisons | 10.02 | 10.73 |
| Full-width host replay | 12.63 | 12.99 |
| Linked staging and launches | 7.68 | 9.35 |
| Linked audit and wait paths | 1.84 | 1.86 |

The guest builds took 5.58 / 5.72, 21.36 / 21.57 and
8.56 / 8.74 CPU / wall seconds respectively. Peak build
RSS was 777,304 KiB. Development and publication replays
are extra. Zero GPU hours or cloud credits were used.
