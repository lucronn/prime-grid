# Removing the last split with a shared 16-coefficient square

## Protocol · December 23, 2026

The [previous handoff test](gfn_family_four_handoff.md) left the
arithmetic of the middle as the next target. The
[linked fourth-power port](gfn_fourth_link.md) has a five-field
corrected path S and six ordinary fields T. Test its exact public
layout, 1,584-step accounting and unchanged outer launches.
The [joint source](gfn_family_four_sign.md) is a different build.

A direct square has 136 wide terms. The two child squares have
72, with a split, weighted wrap and join. Try 108 terms with one
common accumulator shared between two outputs and three centered
inputs per position. Use the same 16-word terminal in both field
classes. On S use a single parent correction. Keep the orientation
mask, every earlier split, all later joins and both exterior
weight arrays. Include a 136-term control using exactly the
same input words, correction and scale. Compare ordinary C++
and an explicit signed wide multiply-add for each.

### Identities to check

Write $x_i,y_i$ for the inputs in physical order. The original
children take $x_i\pm z y_i$ modulo $X^8\mp v$, where $v=wG$,
$G=C^{-8}$ on S and 1 on T, and $z=w$ or $w^{-1}$ by orientation.
Use $t=v^2$ and a square root $s$ of two. Center
$A_i=s x_i$, $B_i=s(z/v)y_i$, $D_i=s z v y_i$. Then
$D_i=tB_i$ in the field. Compute the square of $A+X^8B$
modulo $X^{16}-t$. After reduction multiply the high half by G.
On S apply $X/(X-1)$ to the square before this final scaling.

For $i<j$ and $i+j<8$, start both rows at
$2A_i(A_j+B_j)$. Add $(D_i-A_i)2B_j$ to the low row and
$(B_i-A_i)2A_j$ to the high row. For $i+j\ge8$ use
$2A_i(A_j+D_j)$ with corrections $(D_i-A_i)2A_j$ and
$(B_i-A_i)2D_j$ respectively. All strict pairs at the same
row share a single running subtotal. Use three direct terms
for each diagonal. This second wrapped form was chosen during
algebra review because an earlier variant left a multiple of
q in the dot, weakening its signed bound.

### Gates

* Check the strict-pair product lower bound and cost of the
  operand additions. State the support restriction and test a
  counterexample to extending it. Verify signed input centering,
  unsigned intermediate sums, signed final reductions, scan
  and subsequent inverse ranges. Use actual field values and
  both endpoint radices. Reject a failed bound or wrong residue.
* Check the actual generated source against the two independent
  child squares on both orientations with edge and random data.
  Damage scaling, root orientation and prefix indexing. Verify
  the dense production transform under undefined-behavior checks
  at both endpoints for a viable shared form. Check the T
  and S instruction paths with Clang targeting SM75, including
  the other six kernels. Report effects of charging extra for
  wide operations. Select the lowest weighted passing count,
  keeping the C++ and forced variants separate.
* A later native comparison needs matched sources, both
  disassemblers, zero spills, unchanged occupancy and lower
  full-interval visits and encoded spacing. No elapsed savings
  without independent validation and device timing. Use a
  low-priority local thread, public arithmetic fixtures and
  no GPU, cloud search or new candidate labels.

### Extension after the first virtual comparison

The explicit 108-term variant saved 1.9326% of weighted
middle PTX sites. Separate the algebra from forced compiler
lowering by also forcing the 72 original terms and 16 finishes.
Try moving the factor two into the two existing final inverse
weights so the new A words need only a nearest fold. Keep both
scaled B and D centers. Recheck arithmetic against the input
children and full transform at both endpoints. The scale-free
terminal must equal half the reference modulo q before the
adjusted final inverse. For the fastest viable variants compare
actual linked NVIDIA binaries if the offline toolchain is
available. Keep the measured B price as the campaign control.

### Extension after the first linked pass

All four forced variants and the ordinary deferred version
used local spill slots. Check the ordinary direct and shared
builds as well. Apply the [chained finish](gfn_family_dot_offset.py)
to just the reduction of the public control, deferred square
and shared square. This fuses the high multiply with the raw
sum in C++ and retains the signed bits. Require the same
resource and whole-interval gates. Use the same one-core guest
before shutting it down.

## Algebra and range results

### Two products force both signs in a pair-local square

For a fixed strict pair $i,j$ the two child outputs span the
pencil of bilinear forms with matrices

$$
\begin{pmatrix}\lambda&\mu\\ \mu&\lambda z^2\end{pmatrix}.
$$

Here $z$ is nonzero and the characteristic is odd. The two
projections are independent. Subsequent joins and the optional
correction are invertible. Two products,
each using one linear factor at each endpoint, must give two
independent rank-one forms in this pencil. Its determinant
vanishes exactly at $\mu=\pm z\lambda$. Both signs of the
original split at both endpoints are therefore forced. Omitting
one sign at each of k sites costs at least one extra product
on each of $k(15-k)/2$ incident strict pairs. With at least
two products per separate diagonal the lower bounds run
72, 79, 85, 90, 94, 97, 99, 100, 100.

This argument requires the endpoint restriction. For example,
when $i_0^2=-1$ the product
$(a+i_0 z b)(a-i_0 z b)$ gives $a^2+z^2b^2$. Evaluate this
product and $ab$ at each site and at each sum of two sites,
then subtract the corresponding diagonal values. This still
uses 72 products and bypasses both original signed forms.
It needs additional input and output additions. A general
bound allowing arbitrary linear combinations is a different
problem, studied in [the octet analysis](gfn_family_octet.md).

### A common subtotal without a wide subtraction

For all three parent constructions the two projections
$X^8=\pm v$ of the polynomial $A+X^8B$ are $s(x\pm z y)$.
Write L,H for the halves of its square after the ordinary
Montgomery division by $R=2^{32}$. The projections of the
square are $L\pm vH$. When $s^2=2$, the original two child
squares therefore add to L and their difference multiplied
by $w^{-1}$ is $GH$. The sign choice for z changes B and D
together. The new table stores the weights
$sG^{-1}$ and $sGw^2$ for the ordinary orientation, and
$sG^{-1}w^{-2}$ and $sG$ for its reverse. No extra bank
space or exterior permutation is required.

Each ordinary strict pair contributes twice the following
two quantities as exact integers,

$$
 A_iA_j+D_iB_j,\qquad A_iB_j+B_iA_j.
$$

Each wrapped pair contributes twice

$$
 A_iD_j+D_iA_j,\qquad A_iA_j+B_iD_j.
$$

Expanding the three terms in the protocol proves these
identities. For an unwrapped diagonal use
$(A_i^2+D_iB_i,2A_iB_i)$, for a wrapped diagonal
$(2A_iD_i,A_i^2+D_iB_i)$. The [generator](gfn_family_four_parent.py)
produces $28\cdot3+8\cdot3=108$ wide products. The 28 common
products collapse into eight subtotals, each used twice.

The formula for ordinary pairs also works with the endpoint
order reversed, since $D_i B_j = B_i D_j$ modulo q. The
generator takes the larger endpoint as i for ordinary pairs
and the smaller for wrapped pairs. Then the eight doubled A words, two
differences at i in 1 through 7, one sum and one doubled B
at j in 0 through 3, one sum and one doubled D at j in 5
through 7 cost 36 distinct scalar operations. In this form
every edge uses both endpoint A doubles. The i set must cover
all edges of the complete graph on eight sites. The ordinary
j set must cover the complete graph on 0 through 4, and the
wrapped j set the complete graph on 4 through 7. These need
at least seven, four and three sites respectively, proving
the count optimal for these operands and orientations.

On corrected fields multiplication by $X/(X-1)$ in the
parent algebra commutes with the two projections. For the
joined length-16 row $r=(L,H)$ the result at i is

$$
\frac{t}{t-1}\sum_{j=0}^{15}r_j-\sum_{j<i}r_j.
$$

Taking consecutive differences and using $X^{16}=t$ at
the boundary proves the formula. The original nonzero test
for $1-v^2$ applies. Both relative scans run independently.
The second anchor subtracts the first total. Multiplying
the last eight outputs by G completes the conversion.

In the deferred version set $s=1$ and double both final
inverse weights. Intervening joins are linear modulo q.
This restores the missing factor of two in every output
without extra instructions on the final join. It also
allows a short nearest fold of x in place of the unit
encoding. The terminal alone then carries half the original
residue.

### Signed safety and an overflow found during review

For a centered root, wrapping encoding approximates its scaled
value to within half a low limb. The encoded product has error
at most $1/2+|x|/(2R)\le3/4$ of an encoded word. Multiplying
by $q/R$ makes this strictly less than half a unit. Decoding
therefore returns the centered residue. Even summing two such
errors in the original split gives $3q/(2R)<1/2$. Write $h=(q-1)/2$
and $p=\max(h,2^{29}+2|q-2^{30}|)$ for the deferred version,
or $p=h$ for the fully centered one. The second bound follows
by checking both endpoints in each of five nearest-fold bins.

All doubled operands and differences fit in 32 signed bits.
Each outstanding common contribution is bounded by $4p^2$,
as is each term after applying its correction. Thus at every
partial sum, allowing $2p^2$ per diagonal, the same $16p^2$
bound applies. This proves signed safety even before allowing
unsigned wrapping. Adding the signed Montgomery correction
costs at most $q2^{31}$ more and remains below $2^{63}$.

| Maximum over the eleven physical fields | Centered | Deferred |
| --- | ---: | ---: |
| Signed dot bound | 4,871,963,510,466,150,400 | 5,695,663,784,111,112,256 |
| Signed finish bound | 1,686,155,520 | 1,877,938,185 |

On S the largest three-fold sum cap is 1,730,150,394. The
largest bound for the correction plus two folded words is
1,821,847,036. The final low fold and high root product fit
the existing [inverse envelope](gfn_discovery_parity_check.py).

An earlier wrapped subtotal $2D_i(A_j+B_j)$ with correction
$2(A_i-B_i)D_j$ leaves the term $2(D_iB_j-B_iD_j)$.
It vanishes modulo q but can corrupt a signed finish.
The [reproducible witness](gfn_family_four_parent_check.py)
at $q=1103626241$, $w=356961072$ gives row zero
8,522,883,081,330,878,330 and finish 2,210,281,727.
The corrected version gives 4,870,145,098,333,223,294 and
1,106,655,486. The difference of finishes is exactly q.
This witness concerns a local row. The test does not require
that row to occur in the full transform.

## Arithmetic and independent checks

The [host checker](gfn_family_four_parent_check.py) used the generated
C++ with undefined-behavior sanitization, one random row at every
physical selector and 32 boundary rows per field. Each endpoint
contributed 1,442,144 rows and 23,074,304 output words. The direct
and shared squares agreed word for word. The original, explicit
multiply-add original and original with just the new finish also
agreed word for word.

| Comparison with original | Low radix | High radix |
| --- | ---: | ---: |
| Shared words differing by a multiple of q | 282,233 | 291,898 |
| Shared residue errors | 0 | 0 |
| Deferred errors after doubling | 0 | 0 |
| Disagreements omitting the doubling | 23,074,304 | 23,074,304 |
| Changed rows after reversing orientation | 704 / 704 | 704 / 704 |
| Changed rows after corrupting prefix | 320 / 320 | 320 / 320 |

A separate dense replay included both exterior transforms, the
deferred scale and forced wide operations. All 46,137,344 signed
coefficients passed across the two endpoint radices. Deliberate
corruption was detected in every field. These are host executions
of the arithmetic. The device instruction paths were compiled
and inspected separately.

### Reducing the original dots

Keep the two children and the original order of their 72
products. Only replace each final signed reduction with
[dot_finish](gfn_family_dot_offset.py). For a joined total u
let c be the signed low word of $(2-q)u$. With $R=2^{32}$
each q satisfies $q(2-q)=1\pmod R$, so u and cq have identical
low words. Subtraction needs no borrow from the high half.

$$
\lfloor u/R\rfloor-\lfloor cq/R\rfloor=(u-cq)/R.
$$

The right side permits a wide multiply-add using $-q$, including
when $c=-2^{31}$. The [signed dot bound](gfn_family_dot_offset.md#identities-and-ranges)
$2H+q2^{31}<2^{63}$ covers the intermediate. Every downstream
operation receives the same signed word.

The [connected replay](gfn_family_four_connected.md#connected-result)
used $C=4\cdot596303557241^4$ and the known 100,042,392-digit
composite $C^{2^{21}}+1$, divisible by 167,772,161. The finish
passed consecutive squares with multipliers 3 and 1, independent
long division, 49,158 threshold digits, three cold restorations
and 295 fault controls. The redraws changed 1,047,575 and
697,385 parity values. This fixture supplies an arithmetic check
without sampling any new search outcomes.

## Compiler results

### Virtual instructions

The [Clang comparison](gfn_family_four_parent.py) counts both
branches for every build, weighted by the five S and six T
fields. The last column charges one additional site per
`mul.wide.s32`, `mad.wide.s32`, `mul.lo.s64` and `mad.lo.s64`.
All six other kernels preserved their opcode histograms.

| Middle | S | T | 5S + 6T | Double signed wide price |
| --- | ---: | ---: | ---: | ---: |
| public | 2,183 | 1,984 | 22,819 | 25,081 |
| public_mad | 2,104 | 1,905 | 21,950 | 24,308 |
| direct | 2,286 | 2,096 | 24,006 | 27,121 |
| direct_mad | 2,151 | 1,961 | 22,521 | 25,732 |
| shared | 2,253 | 2,063 | 23,643 | 26,450 |
| shared_mad | 2,138 | 1,948 | 22,378 | 25,281 |
| deferred | 2,226 | 2,036 | 23,346 | 26,065 |
| deferred_mad | 2,111 | 1,921 | 22,081 | 24,896 |

The deferred 108-product version with forced wide operations
saves 3.234147% against ordinary public. Giving the 72-product
control the same compiler treatment leaves the deferred version
131 sites behind, or 588 with the additional price. Neither
virtual result determines the cost of the actual binary.

### Linked sm_75 code

The [native comparison](gfn_family_four_parent_link.py) used
the [two-module layout and toolchain](gfn_fourth_link.md).
Both disassemblers agreed on all seven kernels in every build.
Nine alternatives failed the zero-spill requirement. Both
local stores and local loads appear in each rejected middle.

| Rejected middle | Frame bytes | Spill store bytes | Spill load bytes |
| --- | ---: | ---: | ---: |
| public_mad | 16 | 12 | 12 |
| direct | 48 | 44 | 44 |
| direct_mad | 8 | 4 | 4 |
| shared | 32 | 28 | 28 |
| shared_mad | 8 | 8 | 8 |
| deferred | 32 | 28 | 28 |
| deferred_mad | 8 | 8 | 8 |
| shared_finish | 32 | 28 | 28 |
| deferred_finish | 32 | 28 | 28 |

Only the 72-product `public_finish` alternative passed. It and
the linked public control use 80 registers, 17,408 shared bytes,
two barriers and zero spills. The six other kernel texts and the
dispatch table matched. Each S warp retained 49 loads requesting
16,512 bytes and each T warp 48 loads requesting 16,256 bytes.
The compiler removed 16 IADD3 and one S2R per path plus three
MOV on S and one on T. High and wide multiply counts matched.

| Per warp | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Public S | 1,385 | 3,001 | 48 |
| New finish S | 1,365 | 2,994 | 45 |
| Public T | 1,294 | 2,764 | 47 |
| New finish T | 1,276 | 2,766 | 43 |

An independent recount followed the field comparison at
instruction 791 or 779. For $q>1085276161$ the T paths jump
806 to 898 or 789 to 879, with exits 1,384 or 1,364 respectively.
S executes straight through. Multiply the weighted per-warp
values by $512\cdot8\cdot1584=6,488,064$ and add the exterior
totals (135,382,944,144 / 294,038,217,634 / 9,564,998,986).
All eight scripts agree under the one-successful-poll convention.

| 1,584-step interval | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B timing reference | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| Public fourth power | 230,686,116,240 | 498,989,671,330 | 12,951,768,394 |
| New finish | 229,336,598,928 | 498,840,445,858 | 12,698,733,898 |
| Change from public fourth power | −0.585002% | −0.029906% | −1.953668% |
| Change from B | −0.467977% | +1.937360% | −3.928771% |

Middle instruction SHA-256 digests in table order for the two
fourth-power builds are
`64c73dd1c23d36954f4c05277a0f47797048b36aa7149a1ca0f69d637d433801`
and
`18b97d99abc97039cfba90b442abfbc39fd9ce5199027ae2657a99fb82ea95aa`.

## Decision and reproduction

Retire this parent square under the tested layout. Retain the
finish as a comparator for a future matched device experiment.
The [width stress at nominal yield](gfn_family_four_step_margin.md#timing-requirements)
requires a common arithmetic premium of at most 0.966778% to
save 1% overall. Using mixed visits or encoded spacing as a
proxy for all arithmetic prices puts the proposal on opposite
sides of that threshold. Both transfers are speculative.
Keep 93,490.705158 conditional T4-years at .500089126765061
modeled discovery and proof. This study used zero GPU time.

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
with assertions enabled. Run on one low-priority thread. Build
the two staged directories on a Linux ARM64 host with g++ 13.3.0,
NVCC 13.0.88, cuobjdump and nvdisasm 13.0.85. Supply the CUDA
toolkit directory in `CUDA_TOOLKIT`. Copy the entire directories,
including generated sources, back for the audit.

~~~sh
python -B gfn_family_four_parent_check.py
python -B gfn_family_four_parent.py dense_mad --deferred
python -B gfn_family_four_parent.py ptx
python -B gfn_family_four_parent_link.py stage first
python -B gfn_family_four_parent_link.py stage second --extension

python -B gfn_fourth_link.py build first --toolkit "$CUDA_TOOLKIT"
python -B gfn_fourth_link.py build second --toolkit "$CUDA_TOOLKIT"

python -B gfn_family_four_parent_link.py audit first
python -B gfn_family_four_parent_link.py audit second --extension
~~~

| Final run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| M4 arithmetic and recovery | 17.33 | 18.45 | 323,928,064 |
| M4 deferred dense replay | 8.28 | 9.13 | 182,042,624 |
| M4 PTX with both prices | 8.43 | 9.01 | 190,201,856 |
| M4 first audit | 1.36 | 1.69 | 96,419,840 |
| M4 second audit | 1.41 | 1.52 | 99,123,200 |

The two compiler panels took 24.3414 and 24.1305 guest CPU
seconds, 24.8202 and 24.5643 elapsed seconds on a one-core,
1 GiB Debian 13 guest. Development runs and VM setup are extra.
