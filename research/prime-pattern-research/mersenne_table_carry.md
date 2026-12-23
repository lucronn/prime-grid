# One random table for a Mersenne trajectory with redundant high digits

At \(N=10\cdot2^{20}\) the eight-bit table covers **440,256**
archived exponents through 391,377,238 in the
[December 20 window](mersenne_radix_five.md#checked-base-3-intervals).
It uses the two primary fields alone. The upper bound on at
least one insufficient coefficient range is
\(2^{75}e^{-128}<9.72\cdot10^{-34}\) under the table, queue
and arithmetic conditions below. The [CPU replay](mersenne_lane_energy.cpp)
at 389,151,821 matched GMP and both archived T4 digests.
The [staged CUDA trial](mersenne_table_patch.py) has CPU
and offline compiler controls. Device timing remains open.

This adapts the [random carry idea for reciprocal candidates](prime_norm_window_wheel_randomcarry.md).
Here the value wraps modulo \(2^p-1\). The fused carry
chooses the high recoding **before** the previous pair's
carry is available. The resulting digits depend on earlier
uses of the same table, even with a fixed true residue.
The interval argument below covers all such representations
simultaneously. It also covers unequal products using the
same table on both sides.

## Value preservation

Let \(e_i=\lceil ip/N\rceil\), \(B_i=2^{e_{i+1}-e_i}\),
\(w=\lfloor p/N\rfloor\) and \(H=2^w\) with \(35\le w\le38\).
At each digit use an independent uniform midpoint
\(\theta_i=(2t_i+1)/2^{k+1}\), \(0\le t_i<2^k\).
Indices wrap and \(2^{e_N}=1\bmod(2^p-1)\).

For the pair starting at even index \(l\), \(h=l+1\),
split the scaled raw coefficients into balanced digits
\(b_l,b_h\) and an outgoing carry \(t\), starting with
zero incoming carry. Use the ordinary balanced remainder
in \([-B_i/2,B_i/2)\).

1. Set \(a_h=\lfloor b_h/B_h+\theta_h\rfloor\).
   Send \(t+a_h\) in the existing carry channel.
2. With \(I=t_{\rm prev}+a_{\rm prev}\), split
   \(b_l+I=x_l+qB_l\) into a balanced low digit and carry.
   Set \(x_h=b_h+q\) and \(a_l=\lfloor x_l/B_l+\theta_l\rfloor\).
3. Emit \(x_l-B_l a_l,\ x_h-B_h a_h+a_l\). At a materialized
   entrance use balanced digits \(y_i\) and emit
   \(y_i-B_i a_i+a_{i-1}\), with the shift chosen on \(y_i\).

In the fused case put \(y_l=x_l-a_{\rm prev},\ y_h=x_h\).
This pair represents the same residue as the unmodified
carry process. Each emitted digit has the form
\(y_i-B_i a_i+a_{i-1}\), and every added multiple of
\(B_i\) cancels at the next place, including the wrap.
Keep canonical checkpoint comparisons and recode both
operands at every fresh entrance. A materialized input
needs access to its predecessor's shift. The [stock fused code](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/carryfused.cl#L2394>)
has an unsigned low-word optimization. The first proof
uses the balanced split. The native extension follows below.

For \(P_j=2^j-1,\ Q=P_{31}P_{61}\), assume the true
raw coefficient is within \(\lfloor Q/2\rfloor-8P_{31}\).
In particular its magnitude is below \(2^{91}\).
Allow a subsequent scale of one or three. The low partial
carry magnitude is at most \(3\cdot2^{91}/H+1/2\), so
\[
 |t|\le 3\cdot2^{91}(H^{-1}+H^{-2})+1/2+1/(2H),\qquad
 |q|\le 1+(|t|+1)/H < 3\cdot2^{91-2w}+2 = R .
\]
Consequently every \(|y_i|<B_i\). For the fixed canonical
unsigned digits \(d_i\) of the true residue, there are
\(c_i\in\{-1,0\}\) such that
\(y_i=d_i+B_i c_i-c_{i-1}\).
Indeed the signed sum has absolute value strictly below
\(2^p-1\), so start the wrap with zero for a nonnegative
sum and −1 for a negative one. Successive unsigned digit
reductions carry only zero or −1 and end with the chosen
wrap. The base bound includes the zero residue.

## Bounding all carry histories at once

Write \(\alpha_i=d_i/B_i,\ \rho=R/H,\ \epsilon=2^{-k-1}\).
Use \(\rho<\epsilon\), enforced by truncating an available
table to at most \(11+3(w-35)\) high bits per entry.
With \(h_i=a_i-c_i\), both the fused and direct recodings obey
\[
 \lfloor\alpha_i+\theta_i-\rho\rfloor\le h_i\le
 \lfloor\alpha_i+\theta_i+\rho\rfloor .
\]
The low offset before division by the base is
\(a_{\rm prev}-c_{l-1}\), of magnitude at most two.
The high offset is \(-q-c_{h-1}\), of magnitude at most
\(R\). A balanced entrance has offset \(-c_{i-1}\).
Both endpoint floors are zero or one. The emitted digit
divided by its base is
\(\alpha_i-h_i+h_{i-1}/B_i\). Omitting the final term
changes a normalized product by at most
\(\delta=2/H+1/H^2\).

For a single digit write \(Z\) and \(D\) for midpoint and
radius of the interval of possible \(\alpha-h\). These
are functions only of the fixed digit and its own random
threshold. Each endpoint rounding probability differs from
\(\alpha\pm\rho\) by at most \(\epsilon\) by counting
midpoints, including the clipped edges. The uncertainty
interval has length below the spacing, so at most one
midpoint is ambiguous. Thus
\[
 |E Z|\le\epsilon,\qquad E D\le\epsilon,\qquad
 E|Z|\le\sqrt{1/4+\epsilon^2}\le1/2+\epsilon^2.
\]
The last bound uses the range of length one. The larger
squared endpoint has expectation at most
\[
 \alpha(1-\alpha)+|1-2\alpha|(\rho+\epsilon)
 \le \nu=1/4+(\rho+\epsilon)^2.
\]
For \(\alpha\le1/2\) take the larger floor to maximize
the square. For \(\alpha>1/2\) take the smaller floor.

For a nonfixed pair of distinct indices, maximize or
minimize the product over the two intervals. The deviation
from \(Z_i Z_j\) is bounded by
\(|Z_i|D_j+|Z_j|D_i+D_iD_j\). Independence across indices
bounds the absolute mean of either extreme by
\(\mu=\epsilon+2\epsilon^2+2\epsilon^3\) and its second
moment by \(\nu^2\). In an unequal product the two
orientations can share thresholds. Averaging their
separate extremes preserves both bounds by convexity.

## Coefficient tail

Assume \(\gcd(p,N)=1\). At output \(k_0\), for each
ordered input \(i\) set \(j=k_0-i\bmod N\) and let
\(v_i=B_i B_j\) times the one-bit multiplier. Write
\(t=-p(k_0+2)\bmod N\), \(v=2^{\lfloor(2p+t)/N\rfloor}\).
The [width identity](mersenne_radix_five.md#conditional-range-calculation)
gives \(t+1\) weights \(v\) and \(N-t-1\) weights \(2v\).
Hence \(S_1=v(2N-1-t)\), \(S_2=v^2(4N-3(t+1))\)
are the sum and squared sum. Let \(V\) be the maximum.

Optionally repeat the table \(J\) times with period \(N/J\).
Use independent entries within one period. Group terms
by unordered pairs \(\{i,j\}\) modulo the period. Different
groups depend on disjoint threshold classes. At most two
self-paired classes cost \(2JV\) deterministically. Other
groups contain at most \(2J\) terms. Cauchy–Schwarz gives
variance sum at most \(2J\nu^2 S_2\) for either extreme
and centered increment bound \(2J(1+\mu)V\). Put
\[
 T=\lfloor Q/2\rfloor-8P_{31}-(\mu+\delta)S_1-2JV.
\]
If \(T>0\) and
\[
 T^2\ge128J\left(4\nu^2 S_2+
              \tfrac43(1+\mu)VT\right),
\]
two-sided Bernstein bounds the probability of any choice of
prior carries causing this coefficient to leave the allowed
interval by \(2e^{-128}\). The [exact rational calculation](mersenne_table_carry.py)
checks \(t=0\) and \(t=-2p\bmod N\). Between jumps in
\(v\), \(S_1,S_2,V\) are nonincreasing in \(t\). As \(p\)
grows inside a width, the \(t=0\) values step upward. At
the other branch start \(t\) decreases until the weight
doubles, when the \(t=0\) values cover the previous peak.
Each width is checked separately.

Fix the candidate list, schedules, operands and arithmetic
branches of the ideal run independently of the table. Use
a union bound over the true inputs before any first range
error, including any alternate scheduled operations.
The interval proof covers even table-dependent representations
of the same true residues. It avoids conditioning on success
of earlier steps. At most \(2^{20}\) candidates, \(2^{30}\)
operations per candidate and fewer than \(2^{24}\)
coefficients give the stated bound including both tails.
Random verification inputs must be independent of the table
or use trusted arithmetic separately. Arbitrary hardware
faults or adaptive inputs chosen after inspecting the
table require other checks. Retain independent replay and
the deterministic proof on a hit.

### Fusing the bias into the native split

Keep the unsigned first split used by FFT3161. Let \(A_l,A_h\)
be the scaled coefficients, \(C=3\cdot 2^{91}\), \(L=C/H^2\)
and \(R=L+2\). Write \(A_l=u+B_l m\). The initial split
retains \(w+1\) bits, so \(0\le u<2B_l\) even for a little
digit. Form
\[
 S=A_h+m,\quad T=\lfloor S/B_h+\theta_h\rfloor,\quad
 F=u+T_{\rm prev},\quad q=\lfloor F/B_l+\theta_l\rfloor .
\]
Send \(T\) through the stock shuttle. Emit
\(v_l=F-qB_l,\ v_h=S-TB_h+q\).
The weighted pair equals \(A_l+B_l A_h+T_{\rm prev}-B_lB_hT\).
The last two terms telescope in the cyclic sum.

Since \(|m|<C/H+2\), the outgoing magnitude satisfies
\(|T|<C/H+L+1+2/H<C/H+R\). Hence
\(|T_{\rm prev}|/B_l<L+\rho\). Because \(\epsilon>\rho\),
the argument of the low floor is strictly between \(-L\)
and \(L+3\), giving \(-L\le q\le L+2\). The emitted digits obey
\[
 |v_l|\le B_l-\epsilon B_l,\qquad
 |v_h|\le B_h-\epsilon B_h+R .
\]
Both are integers of magnitude below their base. The low
bound gives strict slack even against \(B_l-1\). At a fresh
entrance, allow any signed \(|y_i|<B_i\), covering the extra
unit left by the materializing carry. With
\(a_i=\lfloor y_i/B_i+\theta_i\rfloor\in\{-1,0,1\}\),
the emitted magnitude is at most \(B_i-\epsilon B_i+1<B_i-1\).

For either path let \(V=\sum_i v_i2^{e_i}\). Then
\(|V|<2^p-1\). Canonicalize the emitted digits with initial
carry \(-1\) for \(V<0\) and zero otherwise. Each new carry
is zero or \(-1\), and the last is
\(\lfloor(V+\text{initial carry})/2^p\rfloor\), equal to the
initial carry. Its negation at each digit gives
\(v_i=d_i-B_i h_i+h_{i-1}\), \(h_i\in\{0,1\}\).
Substitution into the fused floors yields
\[
 h_l=\lfloor\alpha_l+\theta_l+h_{l-1}/B_l\rfloor,\qquad
 h_h=\lfloor\alpha_h+\theta_h+(h_l-q)/B_h\rfloor .
\]
For the entrance the offset is \(h_{i-1}-a_{i-1}\).
All three offsets have magnitude at most \(R\), so the
same interval and coefficient proof holds. At zero all
the floors vanish. An entrance needs the **signed**
predecessor shift. With just the last digit at negative
half a base and its threshold below one half, the first
digit must receive \(-1\).

At the trial width \(w=37\), \(|F|<2^{56}\), so
\(\lfloor F/2^{b-9}\rfloor\) and the added \(2t+1\) fit
a signed 32-bit word at either bit width \(b=37,38\).
The [shared implementation](mersenne_table_native.cuh)
uses this shift for both the low word and the entrance.
For the 96-bit high coefficient, the leading nine remainder
bits increment the floor quotient exactly when they exceed
\(510-2t\). Unsigned subtraction modulo \(2^{64}\) followed
by signed interpretation recovers the small remainder.

### Native rounding boundary

Independent review found an edge case for the tighter
\(Q/2-P_{31}\) allowance. The [native centering](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/math.cl#L1146>)
adds \(2^{60}\), folds once, then subtracts \(2^{60}\).
For a valid nonoverflowing input the folded value can
reach \(P_{61}+7\). With \(0\le a\le P_{31}\), the
absolute reconstructed value is at most
\((2^{60}+7)P_{31}\). The new allowance makes the sum
of this bound and the true magnitude strictly less than
\(Q\). Agreement modulo both fields therefore forces equality.

The negative control takes \(a=P_{31}-1,\ b=2^{60}+2^{30}-1+a\).
The true value \((1-2^{60})P_{31}+a\) passes the tighter
old allowance. One lazy fold returns that value plus \(Q\).
The enlarged margin rejects it. Applying the same change
to the [checkpoint verifier](mersenne_checkpoint_audit.md#verifier-width)
preserves its cutoff and counts.

## Evidence and price

| Table bits available | Repetitions | Stored bytes | Bound through p | Archived rows |
|---:|---:|---:|---:|---:|
| 6 | 1 | 7,864,320 | 384,174,588 | 297,501 |
| 8 | 1 | 10,485,760 | 391,377,238 | 440,256 |
| 10 | 1 | 13,107,200 | 394,932,495 | 510,738 |
| 12 | 1 | 15,728,640 | 396,329,987 | 538,267 |
| 14 | 1 | 18,350,080 | 396,819,358 | 547,975 |
| 16 | 1 | 20,971,520 | 396,954,733 | 550,621 |
| 8 | 8 | 1,310,720 | 386,685,232 | 347,065 |
| 16 | 8 | 2,621,440 | 388,894,664 | 391,169 |
| 8 | 128 | 81,920 | 377,662,743 | 168,027 |

A separate JavaScript calculation summed the two weight
classes directly. For every table above the last endpoint
satisfied the exponent 128 condition and the next integer
failed. At 389,151,821 the full eight-bit table gives
exponent 362.003. The Python controls covered 496 digit
laws, 940 weight triples and 1,300 squares and 1,300
unequal products, including tripled squares. The small
cases test exact arithmetic identities. They do not
measure a tail as small as the analytic bound.

The C++ replay uses an eight-bit deterministic control
table from MT19937 seed 20261220. Starting at
\(3^{2^{27}}\), the 31- and 61-bit transforms alone
produced three squares and the product of steps 30 and
27. All four full 389,151,821-bit residues matched GMP.
Both saved digests matched the [crossover report](mersenne_crossover_t4.md#measurements).
The upper digits outside the balanced interval numbered
1,309,964, 1,309,968, 1,311,814 and 1,311,207.
These really flowed into the next transforms. The
deterministic generator supports reproducibility. The
theorem assumes independent uniform entries.

The [price replay](mersenne_checkpoint_price.py) keeps
the earlier triple checks, the new random checkpoint audit,
the native proof and serial independent replay. At the
benchmark the checks use 4,282,368 extra squares and
1,165,312 extra products. Counting one table read per
square and two per product gives 1.01699 times the main
count before other overhead. Charge 1.05 times the main
count at 32.768 µs per 10 MiB read assuming 320 GB/s,
plus the following extra cost per pass.

| Other µs | Short calibration days | Saving vs 40.48616 d | Longer calibration days | Saving vs 43.24039 d |
|---:|---:|---:|---:|---:|
| 0 | 39.05357 | 3.538% | 40.64183 | 6.010% |
| 100 | 39.52650 | 2.370% | 41.11476 | 4.916% |
| 300 | 40.47235 | 0.034% | 42.06062 | 2.728% |
| 500 | 41.41821 | −2.302% | 43.00647 | 0.541% |

Break-even leaves 302.92 and 549.46 µs per pass for
everything beyond the read. At zero other cost the speed
ratios are 1.03668× and 1.06394×. Materialization, changes
to fused carry occupancy, extra transfers and reruns all
consume this margin. The two T4 calibrations share a
trajectory and disagree in absolute price. The new code
has no matched T4 measurement. Credit zero discovery savings.

### Native trial and costs for fresh inputs

The [opt-in package](mersenne_native_package.py) uses the
existing 11M and 10M crossover driver at \(p=389151821\).
The 10M plan uploads a 10 MiB table of MT19937 words
(seed 20261220) to its unused weight buffer, checks the
readback and gives the same pointer to both kernels.
Two planes each pack four bytes per word across the eight
columns of one thread. The high plane is used before the
carry handoff and the low plane afterwards. The trial
patches only `Gpu.cpp`, `fftp.cl` and `carryfused.cl`.
Two runs produced identical archives with SHA-256
`5b2530a19b560d10276d20567a1321953576ab08ad1453c9e488d9144bf4915f`.
The host syntax check with CUDA declarations produced
the same warnings as the control build. The full device
program still needs NVRTC compilation and hardware checks.

The [layout control](mersenne_table_layout.cpp) checked
5,242,880 physical pairs including all rotated predecessors.
The two counters differed on 4,587,513 pairs and agreed
on every width against exact ceiling differences.
Three byte passes uniquely identified all 10,485,760
logical thresholds. Tests covered 4,717,056 signed
entrance cases, both wrap signs and 15,360 exact ties
and neighbors for the two split widths.

The [native arithmetic replay](mersenne_lane_energy.cpp)
used the packed words in the same logical positions.
It checked each split against 128-bit arithmetic. Three
chained squares, a fresh reload of both inputs for the
unequal product, and a further square multiplied by three
matched GMP. Both archived digests agreed. The first
three squares, product and tripled square respectively
used 2,326,760, 2,324,839, 2,327,732, 2,326,318 and
2,326,899 extra unsigned low bits set on little digits.
Each operation left over 1.31 million redundant high
digits. This tests the carry with CPU transforms. The
replay took 11.66 wall and 11.51 CPU seconds, peak
1,115,193,344 bytes on a low-priority M4 thread. The
balanced and deterministic controls passed again.

The [isolated T4 extract](mersenne_table_ptx.cu) keeps eight
pairs per lane and a synthetic barrier. Homebrew Clang
22.1.8 emitted PTX 7.8 targeting SM75. The initial version
used the same 96-bit split twice, with a mask and shifted
increment for the upper digit. It compiled to 547 static
instructions. Specializing the low split and subtracting
the shifted high quotient gave 416. The stock comparison
gave 358. The [offline comparison](mersenne_table_ptx.py)
counts 229 vs 209 before the barrier, 186 vs 148 after,
one barrier each, and four extra 32-bit loads. Virtual
names crossing it rose from 21 to 22 at 64 bits and 1 to
3 at 32 bits. The extract excludes the rest of the transform,
the real handoff and the input kernel. Wide shifts have
target-dependent costs. Physical registers, spill traffic,
occupancy and runtime require hardware or native assembly.

The [updated cost replay](mersenne_checkpoint_price.py)
prices 388,770,893 main fused steps with a two-line high
plane redo, or 10,487,808 requested bytes per step. It
charges all checking squares as fresh inputs and every
product as two fresh inputs, giving 6,993,920 entrances.
Per digit the entrance reads 1.5 table bytes and 4 bytes
for the predecessor on average. A cold strided fetch
can raise the latter to 8. The 16-byte sensitivity also
allows repeated packet reads. Use 320 GB/s and retain
the previous 1.05 times main count for residual overhead.

| Bytes per entrance digit | Short saving | Long saving | Other µs to break even, short / long | Saving at 300 µs, short / long |
|---:|---:|---:|---:|---:|
| 5.5 | 3.521% | 5.993% | 301.42 / 547.96 | 0.017% / 2.712% |
| 9.5 | 3.495% | 5.969% | 299.18 / 545.72 | −0.010% / 2.687% |
| 16 | 3.452% | 5.929% | 295.53 / 542.07 | −0.052% / 2.648% |

These are clean negative sensitivities against the 11M plan.
A matched trial still needs the stock 8M hybrid comparator,
actual device resource counts, confirmation that the recoding
ran, and a charge for recovery. The best overall discovery
estimate continues to come from the reciprocal family.

### Reproduction

One low-priority M4 thread took 9.07 s wall, 9.01 s CPU
and 1,194,885,120 bytes peak RSS on the new replay.
The old energy control also passed after sharing the replay,
in 9.55 s wall and 9.41 s CPU. The small controls and
archive scan took 1.36 s wall and 1.34 s CPU. All tests
were local. No additional Colab assignment was made.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_table_carry.py
rtk proxy nice -n 19 clang++ -std=c++20 -O3 -Wall -Wextra -Werror -isystem /opt/homebrew/include mersenne_lane_energy.cpp -o /tmp/mersenne_lane_energy -L/opt/homebrew/lib -lgmp
rtk proxy /usr/bin/time -l nice -n 19 /tmp/mersenne_lane_energy --table
rtk proxy /usr/bin/time -l nice -n 19 /tmp/mersenne_lane_energy --native-table
rtk proxy nice -n 19 clang++ -std=c++20 -O3 -Wall -Wextra -Werror mersenne_table_layout.cpp -o /tmp/mersenne_table_layout
rtk proxy /usr/bin/time -l nice -n 19 /tmp/mersenne_table_layout
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_table_ptx.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B -c 'from mersenne_native_package import package; package("/tmp/mersenne-table.tar.gz", table=True)'
rtk proxy /usr/bin/time -l nice -n 19 /tmp/mersenne_lane_energy
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_checkpoint_price.py
~~~
