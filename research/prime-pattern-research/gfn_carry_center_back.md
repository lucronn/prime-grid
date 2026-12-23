# Centering the inverse column joins

## Protocol · December 21, 2026

The [forward proof](gfn_carry_center.md) allows all four
corrected depths in the physical columns. The inverse
enters its groups in the opposite order. At depths 8,
6, 4 and 2 replace the asymmetric plain and weighted
reductions by a centered half fold and rounded root
product. Now the following sums lose their subtraction
by q. Fuse the weighted term into the next sum. The
associated difference is twice the plain term minus
the sum, with the sign dictated by operand order.
The [existing cross join](gfn_skip_butterfly_scout.md)
already uses this on eight of 24 internal joins per
four-level group. The additional 32 sites per warp
in both groups could remove another 1,441,792 visits
at the original multiplicities.

* Use physical root errors and walk all sixteen registers
  at each of the two and 32 starts. Require each sum and
  oriented difference to fit before both high products,
  including the exchanges at depths four and zero.
  Reset the bounds between four-level groups using
  the largest plain and largest weighted outputs of
  the preceding group. Keep the original middle,
  terminal and full input envelope. Reject centering
  on any failed signed bound. Test unpaired root errors
  and a same-type exchange as negative controls.
* If the bounds pass, generate the fused run for the
  internal packed columns. Compare every output to
  the original signed arithmetic modulo q under Clang
  with undefined-behavior checks. Include edge pairs,
  both subtraction orders and deterministic random inputs
  at each start. Check against an unfused centered run
  for exact words. Require a failing stale-bias control.
  Preserve ordinary exits, the existing forward study,
  root addresses and the cost of any extra loads.
* Replay the combined sensitivity at 8, 16, 24 and 32
  sites per direction, charging the held inverse and
  both parts of the scratch release. Price the middle
  and carry at the packed control, then separately
  assess the [five-word carry](gfn_carry_even.md).
  No hardware timing or prime-selection credit. Use
  only small single-thread M4 checks.

### Compiler follow-up

After the arithmetic checks, use the project's local
Clang sm_75 frontend with matching hardware intrinsics
for handoffs. Compile the packed and joint column
bodies, then include the even-basis carry. Check the
two isolated cooperative directions, regular pipeline
bodies for multipliers one and three, ordinary columns
and the middle. Require identical synchronization and
image accesses for the columns, zero calls and no PTX
local memory. Count raw instructions and changes in
opcode mix. The virtual lowering can charge a different
price for high products with a constant rounding addend.
Retain any unfavorable outcome. Require native counts
and occupancy before considering a timing experiment.

### Isolating rounded high products

Clang emits 16 additional virtual instructions in the
forward loop and eight additional in the inverse. Per
direction it adds 32 signed 64-bit additions and the
same number of wide multiplications. Test a common
explicit signed wide multiply-add with rounding bias
\(2^{31}\) in both builds, preserving the C++ arithmetic
on the host. Inspect both isolated loops and the two
pipeline bodies. Count moves and any added extraction
instructions. Retain the original counts and distinguish
the diagnostic from native arithmetic. Test shift one
first. Repeat on four if both isolated loops improve.

## Result

The [fused generator and range replay](gfn_carry_center_back.py)
and [independent inverse audit](gfn_carry_center_back_audit.md)
agree at all nine depths. The largest joined magnitude is
2,141,218,952. The final pair is bounded by 2,056,461,851.
With explicit rounded multiply-adds, the two new isolated
column loops use 7.4873% fewer virtual instructions combined.
Ordinary C++ expressions instead give 1.4652% more.
Native code and elapsed tests are open.

### Fusing three adjacent joins

Number local depths 3, 2, 1, 0 in execution order. The
first group handles global depths 8 through 5, the second
4 through 1. Local depth 3 gets the sum and the prescribed
oriented difference of its inputs. Apply the [centered
half fold](gfn_carry_center.md#rounded-products-at-both-inputs)
to the sum. Keep the other child as a signed difference
and a root for a pending rounded product. At every
subsequent join precisely one input is plain P and the
other is such a deferred product D. Compute
\[
 s=P+D,\qquad P-D=2P-s,\qquad D-P=s-2P .
\]
Start the weighted low multiply-add chain at P to
produce s directly. Select the
required difference by the original operand order and
swap convention. The source emits the signed differences
via unsigned low-word operations. Defer the new weighted
term until the next consuming join. At depth 1 half-fold
s before it becomes P. At depth 0 return eight plain
terms and materialize the last eight weighted terms.
The swap and root signs are independent of the new
representatives. Omitting the previous q subtraction
is required after centering.

The generator emits 24 fused joins across three local
boundaries, including the existing eight between depths
2 and 1. Across two groups this adds 32 opportunities
to form the sum inside a weighted low product. The
root loads still use one header and seven further
pairs per group. This revision applies to cooperative
inverse columns including the held inverse. The ordinary
inverse stays on its earlier schedule.

### Signed bounds and controls

For each physical start, use the true error of each
encoded root. The [original middle bound](gfn_skip_layers.md#signed-range-certificate)
after global depth 9 supplies the magnitude at depth 8
for both the sum and the oriented difference. At local
depths 3 and 1 the plain output is bounded by
\(2^{29}+2|q-2^{30}|\). At the other depths it is
bounded by the incoming sum limit. The weighted term
uses the [rounded product cap](gfn_carry_center.md#rounded-products-at-both-inputs)
on the incoming difference limit. A join adds the two
caps. At the inter-group and final exchanges take the
maximum plain plus the maximum weighted cap. Using
two plain maxima would exceed signed width in all
fields. Treating every root error as a half modulus
also fails in the largest two fields.

The [second implementation](gfn_carry_center_back_audit.py)
checks the actual compiled root slots and follows the
generated expressions through all four levels. Per
shift, all 11,264 inverse slot pairs and 352 exit roots
matched. Every damaged exit sign failed. Wrong middle,
scratch and lane masks damaged 8,192, 4,096 and eight
type comparisons. The original final factors give
792,258,697 and 807,290,314 maximum scaled magnitudes
on the two shifts. The three-quarter bound also holds
with an arbitrary correctly encoded final factor,
including the [even-basis factors](gfn_carry_even.md).

The [host replay](gfn_carry_center_back.cpp) exercises
all 34 starts and eleven fields with 64 vectors per
start at both timing inputs. Each adjacent pair starts
within its bound for both sums and differences. These
are synthetic arithmetic inputs. On each shift all
382,976 signed words matched separately materialized
centered joins. All 381,952 in the old input envelope
matched its residues, including 101,767 changes in
representative. The other 1,024 use the larger second
entry bound on one field. Leaving the old q subtraction
in the centered sums would underflow 777 times. Reversing
the last weighted sign would damage 191,488 residues.
The matching inputs on both shifts share shallow roots.

### Price sensitivity

Give each direction the same number of saved visits
per warp. Count 45,056 warps in each direction including
the held inverse in the forward role's setup. Apply half
of each reduction before the forward slot release or the
inverse reuse wait. Use the [same 352 placements](gfn_skip_bank_critical.md)
and successful first polls as the packed control.
The independent path excludes middle and dispatch.
Paired peak prices include the middle.

| Assumed visits removed per direction | Aggregate reduction | Independent path reduction | Paired peak reduction |
| ---: | ---: | ---: | ---: |
| 8 | .530517% | 1.554011% | .895221–.907031% |
| 16 | 1.061034% | 3.108021% | 1.790442–1.814062% |
| 24 | 1.591551% | 4.662032% | 2.685663–2.721093% |
| 32 | 2.122068% | 6.216042% | 3.580883–3.628124% |

All four joint scenarios improve all 352 placement types.
Adding eight hypothetical visits removed on each carry
warp to the last scenario gives 2.507899% aggregate and
6.228089% path reductions and the same paired range.
This assumes no register, setup, spill, wait or load
penalty. Actual native visits are unknown.

### Virtual instructions

The [PTX checker](gfn_carry_center_ptx.py) uses the same
Clang frontend on each generated source set. Compile
the two cooperative directions in isolation as well as
the two complete pipelines and ordinary transform bodies.
The comparisons cover all static sites once, including
both regular and held inverse bodies in the pipeline.
Both shifts passed the opcode-count checks. Those
checks cover barrier, shuffle, vote and global memory
opcodes. The compiler reported no calls or PTX local
storage. This cannot determine physical registers or spills.

Both shifts and multipliers gave these counts. The
joint column variant includes the forward change in
the ordinary forward columns. The last column adds
the five-word carry and its root constants.

| PTX sites | Packed | Both directions centered | With even basis |
| --- | ---: | ---: | ---: |
| Default forward | 822 | 838 | 838 |
| Default inverse | 816 | 824 | 824 |
| Default pipeline | 3666 | 3698 | 3680 |
| Default ordinary forward | 911 | 991 | 991 |
| Default ordinary inverse | 921 | 921 | 921 |
| Default middle | 2082 | 2082 | 2082 |
| Explicit forward | 791 | 736 | 736 |
| Explicit inverse | 785 | 722 | 722 |
| Explicit pipeline | 3542 | 3361 | 3343 |
| Explicit ordinary forward | 864 | 873 | 873 |
| Explicit ordinary inverse | 874 | 874 | 874 |
| Explicit middle | 1964 | 1964 | 1964 |

The default form computes the high word of
\(xy+2^{31}\) with a signed 64-bit expression.
Each isolated centered direction adds 32 wide signed
products and 32 signed 64-bit additions among other
changes. The explicit diagnostic uses PTX mad.wide.s32
with signed addend \(2^{31}\) in **all three arms**.
The exact sum fits because \(|xy|\le2^{62}\). The new
forward and inverse arms each add 64 such multiply-adds
and remove 32 conversions, 32 long low products and
32 signed plain shifts. Extra 64-bit moves number
42 and 52 respectively. Both explicit and default runs
save a further 18 sites with the even basis, consisting
of 12 XORs, two masks and two shared reads and writes.
The isolated explicit sum falls from 1,576 to 1,458.
The explicit static pipeline falls 5.1101% from the
matched control and 5.6183% including the even basis.
The normal expression instead increases the same static
count by 32 and 14 sites respectively. A compiler can
fold the addend directly or expand the constant-four
case, as in the [earlier native comparison](gfn_skip_middle_scout.md#native-comparison).
The instruction differences give no elapsed credit.

### Accounting and next test

Keep 1,562,424 / 1,578,221 jobs and 112,524.879600 /
113,642.206628 T4-years for 50.008836246% / 50.008867697%
conditional discovery and proof odds under the
[full grant model](gfn_skip_weave.md#campaign-sensitivity).
Include the same screening, launch, storage, recovery,
independent powers, deterministic proof and audit fees.
No ranking or supply changes. Credited saving 0%, 1×.

The next native check should price identical compiled
controls with ordinary and explicit rounding, including
the original packed control, both centered directions,
and the even-basis variant. Compare complete internal
visits, the ordinary boundary and spill-free occupancy
at both multipliers. Reject a regressing ordinary
forward arm if keeping the original at that boundary
wins. Require the full joined arithmetic with the signed
alias changes allowed by the new proof, both timing
inputs, restart controls and a matched device trial.
Use a fresh independent timing allocation before repricing.

### Reproduction

Use the [one-thread prefix](gfn_wave_bisect_price.md#reproduction)
for gfn_carry_center_back.py, gfn_carry_center_back_audit.py,
gfn_carry_center_ptx.py and the last script with --explicit.
Use the [local Clang PTX environment](gfn_dither_columns_ptx.py)
for the last two. The host range, source and arithmetic
tests used 3.69 M4 CPU seconds, 4.14 elapsed, peak
133,775,360 bytes. The inverse audit used 4.42 CPU,
5.51 elapsed, peak 113,754,112 bytes. The two PTX runs
used 12.55 CPU, 13.07 elapsed, peak 198,344,704 bytes.
No accelerator or cloud computation.

Fingerprints below are the centered columns, the same
with the even basis, and the explicit rounding joint
builds respectively, each in shift-one then shift-four order.

~~~text
7dc54b40ff2545e057d1a3605d1fd9490c4956a1195b143216bb1fa16e25c54c
7ffe676094f7a558505e5f1c16f8368abc2e6b376beae2ec49e4e16c119baeeb
e5a397cd2a93d946d2aa2ac8b594e36d28726c3c8c71b43d982c104a1cf557a9
d897af3de82ba89b8b5f2617160943fcfa9b0ad72be9710eef0a230aa71baf67
6f3b06c007d92a91b4f82a79a300f67b06541bb7d2cf5bc4bf908aa3c9522779
d3a3920bd9eeb87eab7cf93929a335d81beeb3f320924df6e518a9e69e454287
~~~
