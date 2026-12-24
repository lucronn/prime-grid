# Signed width-eight cubic terminals for the 17-field step

## Protocol · December 23, 2026

Implement the T, rotation and general prefix terminals under one
host/device interface. This plan precedes the C++ replay.

* Start both children at arbitrary signed 32-bit words. Bound all
  products, square combinations, accumulators and finishes, then
  require every output in the closed interval from −q to q.
  Include every eligible variable field and both archived banks.
* Compile the same header for ordinary host use and with undefined
  behavior checks. Compare each child with ordered cubing under
  both signs of the root. Multiply back by the original linear
  divisor for S. Check every sign corner of a folded octet, dense
  signed samples, full word endpoints and neighbors of fold ties.
* Reject a damaged twist and divisor weight on designated inputs,
  and a dropped half scale on each large-field case. Require the
  two compiled paths to agree exactly. Reject an uncertified
  signed operation even if all sampled congruences pass.
* Use one low-priority host thread and public fixtures. Leave
  device code generation, registers, launch feasibility and
  timing to the integrated comparison.

## Host result

Both builds of the [terminal header](gfn_discovery_trit_octet.cuh)
agreed bit for bit on 47,064 children and 376,512 signed words per
build. The [independent ordered-cube replay](gfn_discovery_trit_octet.py)
accepted every residue and rejected 136 reversed twists, 96 swapped
divisor weights and 88 missing factors of two. The interval proof
covers all 58 rotation fields and all twelve other fields, including
the 17 fields in each archived bank. The largest returned magnitude
bound is 791,031,423. Both the sum and the difference of any two
outputs from a field fit a signed 32-bit word.

## Call contract

Use `trit_octet::terminal<Kind, Shift>(x, q, twist, pos, neg)`.
The first eight words represent a child modulo \(X^8-\beta\)
and the next eight one modulo \(X^8+\beta\). Write \(t=\beta\)
on the first child and \(t=-\beta\) on the second. Let
\(R=2^{32}\). All three constants are centered modulo q. Supply
the twist in the table for the first child, with pos and neg
evaluated separately at the two signed roots. The header negates
the twist itself for the second child.

| Kind | Input coefficient i | twist | pos or neg at t |
| ---: | --- | --- | --- |
| 0, T | \(x_i\) | \(R\beta\) | unused |
| 1, rotation S | \(x_i\) | \(R\beta\) | \(-R/t\) |
| 2, prefix S | \(B^i x_i\) | \(R\beta/B^8\) | \(RB^8/(B^8-t)\) |

For T use Shift 28 on 270,532,609 and 274,726,913,
and 29 on the other three fields. Use Shift 30 on the five
rotations and six large prefix fields. The final prefix field
576,716,801 uses Shift 29. Let \(\lambda=2\) at Shift 30 and
1 otherwise. With \(c=x^3\bmod(X^8-t)\), the returned words y
satisfy the following identities modulo q.

* T gives \(\lambda R^2y_i=c_i\).
* Rotation gives \(\lambda R^2y=c/(B-X)\) with \(B=0\bmod q\).
  The first seven outputs negate the next coefficient and
  the last uses the signed weight for \(-c_0/t\).
* Prefix gives \(\lambda R^2 B^{-i-1}y_i=(c/(B-X))_i\).
  The [forward tree or carry](gfn_discovery_trit_orientation.md)
  supplies the input powers. The inverse constants restore
  \(\lambda R^2\) on each arm and remove the position weight.
  The remaining scale for the layout, field cofactor and
  transform normalization belongs to the caller.

The interface ends before the first inverse butterfly. Each
prefix return therefore folds the seven differences separately
rather than sharing the correction fold across the sibling
join in the [reverse scan](gfn_discovery_trit_reverse.md).

## Signed certificate

Use \(L=2^{31}\) and \(K=2^{\rm Shift}\).
For the full input range subtract
\(q\,(((x\gg(\mathrm{Shift}-1))+1)\gg1)\) with low-word
arithmetic. The shift avoids adding \(K/2\) to an arbitrary
input. At shift 28 the equivalent quotient
\(\lfloor(16x+2^{31})/2^{32}\rfloor\) uses a signed 64-bit
numerator. The compiler kept the resulting middle path in
registers. The interval checker verifies the maximum H against both
signed endpoints and each fold breakpoint with its neighbors.
For output folds it first verifies \(|x|+K/2<L\), permitting a
single add and shift. The zero-cost omission of the final fold
on the two smallest fields follows from their raw output bounds.

For \(F(A)=\lfloor(A+qL)/R\rfloor\) require \(A+qL<2^{63}\).
The wrapped input has bound \(W=F(H\lfloor q/2\rfloor)\).
The six wrapped values are used in both stages. Doubling a
narrow cross-term operand is safe because \(2\max(H,W)<L\).
Write \(x=U(X^2)+XV(X^2)\) after any preweight. The twenty
raw square products for P and T, representing \(U^2\) and
\(X^2V^2\), have coefficient bounds

\[
 P_i^*=H((i+1)H+(3-i)W),\qquad
 T_i^*=H(iH+(4-i)W),\quad 0\le i<4.
\]

The code evaluates the doubled cross terms once and reuses
each pair of square coefficients. Their absolute-sum bounds
cover all partial sums, including \(P+T\). The small fields
finish P and T before mixing. For radii u and v this gives
\(F(u)+3F(v)\) and its transpose. For the large fields set
\(G=P+T,\ b=(G\bmod2)\lfloor q/2\rfloor\), and
\(z=\lfloor G/2\rfloor+T\) or its counterpart with P.
Take the signed low word \(k\) of \(z(2-q)-b\). Since
\(2R\mid(q-1)^2\), the low word of \(z-qk\) equals b.
The signed high word gives \((z-b-qk)/R\), representing
half the required mixture. Its absolute bound is
\(F(\lceil(u+3v)/2\rceil+\lfloor q/2\rfloor)\).
The biased case uses a signed wide subtraction to preserve a
possible borrow. The other reductions have matching low words
and use a high-word subtraction.

For mixed radii \(a_j\) the second stage has 32 products.
The absolute sum for row i is bounded by
\(H\sum_{j\le i}a_j+W\sum_{j>i}a_j\).
In a prefix field add \(RH\) for the incoming folded suffix.
The reverse loop starts each dot with that high limb and
folds every suffix except the final total. If the total bound
is M then the correction C has magnitude at most
\(F(M\lfloor q/2\rfloor)\). The first seven outputs fold
\(C-\mathrm{suffix}\) and the last returns C directly. Rotation
uses the same constant-product bound only on its last word.
Every resulting radius is checked against q for its own field.

| Kind / Shift | H | Mixed word | Second-stage numerator | Finish | Returned |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 / 28 | 184,549,384 | 674,557,627 | 1,080,071,379,519,331,056 | 251,473,714 | 251,473,714 |
| 0 / 29 | 535,822,333 | 1,929,602,082 | 4,641,549,576,294,605,176 | 1,080,694,975 | 357,564,415 |
| 1 / 30 | 800,587,775 | 1,569,026,012 | 6,190,897,810,426,491,828 | 1,441,430,721 | 692,920,182 |
| 2 / 29 | 427,819,012 | 1,824,239,672 | 6,084,478,998,645,904,344 | 1,416,653,161 | 383,470,612 |
| 2 / 30 | 596,639,746 | 1,248,037,393 | 7,996,908,113,036,083,362 | 1,861,925,263 | 791,031,423 |

## Reproduction

Each bank uses powers 3 and 31 of a root of order \(2^{19}\)
and both signs. The fixtures include all 256 sign corners of
the folded input range, 64 dense signed pairs per test, the
fold boundaries and two monomials isolating the fault controls.
The oracle removes the input weights, directly sums ordered
triples and checks multiplication by \(B-X\) on both S arms.
The host driver compiles temporary C++17 libraries at O1 with
undefined-behavior traps and O3 for exact output comparison.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_trit_octet.py
~~~

The original host replay used 3.93 CPU and 3.93 wall seconds.
Making the eight destination indices compile-time constants
removed a rotation loop and a 160-byte local stack frame. The
final replay used 4.15 CPU and 4.23 wall seconds on one host
thread with 78,807,040 bytes peak RSS including compilation.
The preliminary interval probe was additional. The
[full transform](gfn_discovery_trit_wings.md) prices the revised
instructions. Device execution time remains unmeasured.
