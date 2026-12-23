# A division-free two-way carry for the five-factor grid

## Question and control

On the [5,300-key population](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
can the five factors shared with the radix remove **all** terminal
divisions in a [two-way carry](gfn_skip_scale_split.md#scaled-invariant)?
Test the two archived 32-bit survivor endpoints, both multipliers,
signed wraps, guard edges, low-word omissions and eight updates per
trajectory. Require correct modular values in all eleven fields,
error strictly below half a draw bin and fewer charged products
than the [forwarded-source carry](gfn_aligned_octet_carry.md#the-two-shortened-rows)
with identical inputs to the transform arithmetic. Compare the
same prime population, sieve and proof conditions. No prime labels
or fitting enter this arithmetic experiment.

## Rotation and change of scale

Use \(n=2^{21}\), \(J^n=-1\) for the signed one-place shift,
\(C=512S\), \(N=C^n+1\), with S the product of the five variable
primes and T that of the six fixed primes. Write \(Q=ST\). Store
digits whose value at C is \(z/512\bmod N\). For the unmultiplied
signed square c use the five inverse outputs to choose **any**
coefficientwise \(r\equiv c\bmod S\) of the bounded form below. Set

\[
 b=(c-r)/S,\qquad d=512r+Jb,\qquad e=ad-(C-J)h,\quad a\in\{1,3\}.
\]

Then \(d-512c=(J-C)b\). Consequently \(e(C)=az^2/512\bmod N\).
Equivalently the first-group polynomial division has become
\(J/(C-J)=-1\) in all five fields, since each divides C. No
special transform of the input or terminal products is needed.
The sixth ordinary conversion field in the earlier scaled split
is absent. The price is a much larger h and a second projection
requiring more precision.

Three has the single-digit encoding \(-3S J^{n-1}\), and minus one
has \(S J^{n-1}\). For a general canonical integer z take
\((z-(z\bmod512)N)/512\), integral because \(N\equiv1\bmod512\).
Multiply by 512 modulo N at export. A protected checkpoint,
terminal side product and independent verification must account for
which scale each operand carries. An internal consistency check using
ordinary multiplication of two stored values needs one factor 512
for each product to restore this scale. The existing ordinary proof
can consume an exported candidate. The [verified host adapter](gfn_discovery_scale_bridge.md#seven-word-exchange-and-checkpoint-scale)
now handles both directions on short rings. Device costs for
all scale changes, including retries and direct checks, remain open.

### Bounded boundary conversion

An independent reviewer proposed adapting the [ordinary export](gfn_aligned_octet_boundary.md#direct-ordinary-export).
Use its signed coefficients \(d_i=U_i+k_i S\) for a stored digit,
\(U_i=\sum_{j=1}^5 t_j S_j\), with centered t and \(|k_i|\le514\).
Round \(b_i=[\sum t_j [R/q_j]/R]\). The reciprocal error is at
most \(5\cdot1205862401/(4R)<.3513\), so \(|b_i|\le3\) and
\(|U_i-b_iS|<.852S\). Emit the ordinary digits

\[
 x=512(U-bS)+J(k+b).
\]

This differs from multiplying the stored digits by 512 by an
integral carry and has magnitude below \(.852C+517<C\).
The 512 folds into each ordinary output weight. Charge five
extra slope products, the scalar transfer and the additions.
For import write \(x=512u+v\) with centered v. The stored digits
\(u+SJ^{-1}v\) have magnitude at most \(257S+1\) and give x
after multiplying by 512 at evaluation. The oracle checks 1,920
digit conversions in both directions using the exact k. The
device still needs the protected six-field extraction, output
checks and fresh midpoint recoding.

## Two small matrix products

Use \(S_i=S/q_i\) on the variable side, \(T_j=T/q_j\) on the fixed
side and \(R=2^{32}\). Write brackets with a prime subscript for
centered constants. A signed Montgomery reduction M means division
by R in that field. Recover the five words
\(u_i=c/S_i\bmod q_i\) and the six \(t_j=Rc/(ST_j)\bmod q_j\)
by one ordinary weighted reduction each. Use the actual inverse
scale \((n/8)R^{-5}\) and either signed input representative
with magnitude at most the field prime. For
\(r=\sum_i S_i u_i\) compute in the six fixed fields

\[
 p_j=M\left(\sum_i u_i[R^2 S_i/(S T_j)]_{q_j}\right),\qquad
 v_j=\operatorname{center}_{q_j}
     \left(M\left([C]_{q_j}p_j+J(t_j-p_j)\right)\right).
\]

Since \(p_j=Rr/(S T_j)\) this gives \(v_j=d/T_j\bmod q_j\).
Exchange six words \(t_j-p_j\) with the predecessor. Center each
v before the next projection. Write \(y=\sum_j v_j/q_j\). Then
\(\lambda=d/T-y\) is an integer. Its exact value follows by
rounding \(-y\), since the [original guard](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
gives

\[
 |d/T|\le .495+ (1+C)5\cdot788224288/(663224321T)
 < .495002 .
\]

The recovered lambda is in \([-3,3]\). Exchange the resulting h
with the predecessor and evaluate the following centered-weight
dots followed by one M each. Each weight shown is first divided by
R in its own field. The output is \(e/R^2\).

* In S use eight terms \((v_1,\ldots,v_6,\lambda,Jh)\) with
  weights \((aT_1,\ldots,aT_6,aT,1)\). The local \(Ch\) vanishes.
* In T use three terms \((v_j,h,Jh)\) with weights
  \((aT_j,-C,1)\). All other cofactor terms vanish.

The first and second exchanges have opposite roles to the
[old ring's](gfn_aligned_octet_ring.md#compiler-results) initial
scalar and 17 subsequent words. Six followed by one saves eleven
logical words each way per coordinate. Shared-memory instruction
count and shuffle layout depend on the implementation.

## A two-word projection

Let \(L=2^{24}\) and \(\mu=aT/C\). Round to nearest with ties up,
denoted by square brackets without a prime. Precompute

\[
 W_j=[L^2\mu/q_j]=L H_j+D_j,\quad H_j=[W_j/L],\quad
 g=[L^2/\mu],\quad m=[\mu],\quad f=[L(\mu-m)] .
\]

Take \(A=\sum v_j H_j,\ B=\sum v_j D_j\) and
\(\lambda=-[\lfloor A/L\rfloor g/L^2]\).
With \(U=8i+4,\ 0\le i<8192\), use

\[
 h=\lambda m+
 \left\lfloor\frac{A+\lfloor(B+2^{32}U)/L\rfloor+\lambda f}{L}\right\rfloor .
\]

The intermediate floor preserves the final integer. For
\(D=\sum_j\lfloor q_j/2\rfloor\), putting
\(P=1+D/(2L)+D/(2L^2)\) bounds
\(\left|\lfloor A/L\rfloor-\mu y\right|\) by P.
Hence the error in locating y is at most
\(P/\mu+(3\mu+P)/(2L^2)<.000019703\), strictly inside the
available margin. The final floor argument differs from
\(a(C-J)^{-1}d+U/65536\) by at most

\[
 D/(2L^2)+3/(2L)+\mu/(C-1)<.000006580<4/65536 .
\]

The last term bounds the whole predecessor series using \(|d/T|<1\).
The interior-draw argument gives \(|e_i|\le C\). For any two
representations of a fixed state, their difference belongs to the
integer lattice \((C-J)\mathbb Z^n\), since evaluation at C is
surjective and this lattice has index \(C^n+1\). Thus the exact
inverse coordinates differ by integers. A fixed clean incoming
scaled residue before refreshing the table admits the original
first-loss analysis with \(Q/C^2\ge10953\). Deliberately seeded
test draws do not establish physical randomness.

The [replay](gfn_discovery_direct_gain.py) bounds each recovered
word by 788,224,288 and p by 1,175,794,163. The first transfer
fits at 1,964,018,451. The raw v magnitude is at most 781,012,638,
so a single centered correction suffices. The h bound is 10,034,809.
The final numerator has magnitude below \(Rq/2\) since
\(D+3+2|h|<R\). All paired operand sums fit signed 32 bits and
the implemented dots use unsigned wrap for partial products with
signed 64-bit final values. These checks assume guarded inputs.

## Work and validation

Use the [same product prices](gfn_skip_scale_split.md#product-accounting)
on both methods. Count a paired dot of length two as one wide
product after the shared input pair. Charge the older
[forwarded source code](gfn_aligned_octet_kernel.py) for six common
pairs, an extra pair for the short delta, seven slope products,
six fractional products, 30 full and 18 short matrix products,
one scaled predecessor and 17 emission products. The new conversion
has the following counts per coordinate.

| Work | Wide products |
| --- | ---: |
| First shared pairs and six five-input rows | 2 + 18 |
| Second reduction inputs | 6 |
| Three shared v pairs, two projection dots, lift and fractional adjustment | 3 + 6 + 2 |
| Shared final pairs and five S plus six T rows | 2 + 20 + 12 |
| Total | 71 |

The forwarded arm has 86 wide products. It uses 22 reductions
and one low lift product. The proposed arm has 23 reductions
and one low integer correction. Both pay 33 ordinary products
for explicit recovery. For a normalized comparison use 504 forward
and 504 inverse products per 16 words in each field, leaving out
the separately weighted final roots since recovery is explicit.
Add 83 ordinary and 72 wide octet products. This is a fixed
transform tariff, independent of the exact surviving instruction
sequence. In particular, recentering, addition, movement, launch,
checkpoint and occupancy effects require separate pricing.

| Wide price | Control | Proposed | Reduction | Speedup |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 963.5625 | 950.5625 | 1.34916% | 1.01368× |
| 2 | 1,099.0625 | 1,071.0625 | 2.54763% | 1.02614× |

At both archived endpoint radices the two multipliers passed
2,688 coordinates including guard edges, 29,568 output word
congruences and 96 connected updates on rings of lengths 8 and 32.
Nonzero lifts occurred 943 times. Dropping the low projection changed
2,075 rounded corrections. Reversing the first and final wrap
gave 103 and 107 distinguishable transfers. Omitting the factor
512 changed the decoded result on all 96 updates. This is a
full-word host emulator with short rings and an arbitrary-precision
integer oracle. A native end-to-end implementation is open.

An independent direct-weight calculation checked 640 further
coordinates on eight-word rings at both physical endpoints with
Random(202612211959), the two multipliers, guard extrema, zero,
both units, random coefficients and extreme midpoint draws. It
also confirmed the signed projection bounds. Reported M4 use
was .05 CPU / .06 elapsed seconds, peak 18,268,160 bytes.

Use the [same conditional campaign](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
with 4,301,440 recorded survivors of 5,312,089 through 32 bits,
a modeled mean floor of 1,632,829.50 at 81.773 bits and 1,600,003
or 1,616,166 primary jobs, scoring 50.00883668% or 50.00885087%.
The [cooperative price](gfn_aligned_octet_ring.md#required-native-improvement)
at a .62 late screen factor is 114,975.848 or 116,119.267 T4-years.
It carries the prior verification, retries, recovery and independent
proof charges. These conditional rates, deep survival and hazard
are unverified. Credited elapsed saving is 0%, 1×. Next compile
both regular carries together and verify spill, exchange, scale,
boundary and full-length costs before pursuing a timing trial.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_direct_gain.py
~~~

The final M4 replay used .77 CPU / .80 elapsed seconds with
72,171,520 bytes peak RSS. Including earlier runs and a field
inventory pilot gives 2.55 CPU / 2.88 elapsed, peak 72,171,520
bytes. No device work, cloud use or target primality evaluation.

Subsequent [weighted output bounds](gfn_discovery_direct_raw.md#uniform-bounds-without-six-reductions)
allow the six raw words to continue without centering.
The [matched score calculation](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
adds one stressed primary and two retry starts to reach
the more recent shift-four comparison.
