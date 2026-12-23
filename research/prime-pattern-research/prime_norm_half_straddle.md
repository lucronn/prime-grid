# Does a clipped secant bracket the exact norm?

## Protocol · 2026-12-19

Try an adaptive skip rule on the [signed graph](prime_norm_half_jump.md).
At a node fixing the low \(t\) bits of the first parameter,
use the exact secant congruence through \(2t+2\) bits. Within
a clipped box compute **both** endpoints of the attained
quadratic values after imposing that congruence. Reject if
the target lies outside this interval. Otherwise split or
verify the exact level. Test whether almost all classes can
survive much deeper than the first complete period in the
box. Check how much narrowing of the real interval is
compatible with this obstruction.

* Derive the distribution of the lifted slopes, including
  the last bit gained by the secant. Bound the number of
  exceptional lattices using a short vector and prove a
  simultaneous statement for all the remaining translates.
  Price a tree that splits the surviving classes, with
  the idealized bracket available for free.
* On the full four-slot progressions \(127+480(a+i\Delta)\)
  with \(0\le a<8,\ 9\le\Delta<13\), check all descendants,
  both ends of the signed box, exact signed points and
  direct positive counts. Compare with the full graph
  scan, a congruence-only rule, omission of the quadratic
  correction and deletion of the initial integer carry.
  Retain empty branches whose actual extrema straddle the
  target. Check prime and composite labels separately.
* Check every slope and every translated square at small
  moduli, with a direct maximum gap test. Enforce the
  physical label and time bounds without building any
  large label. The test concerns the specified bracket,
  not a lower bound for arbitrary computation on the
  underlying conic.

### Stronger control before the replay

Also allow an arbitrary pair of coordinate residues modulo
an odd modulus below a chosen bit cap, including the whole
odd wheel. The slope argument should be simultaneous for
every such prescription. Check odd moduli three and five
separately on reduced squares, compare the true scale
factor in the lattice with a missing-factor control, and
use both unrestricted and narrow physical bands.

## Result

At depth **110,730,904**, a proportion exceeding
\(1-2^{-61}\) of the dyadic classes pass the exact
two-sided bracket, for every physical label. They
have points strictly below and strictly above the
target, even with the full affine congruence imposed.
With **any prescribed pair of residues on the entire
odd wheel** and relative real errors below
\(2^{-1048576}\) on both sides, the result holds at
depth **77,649,078**. The same large set of classes
works simultaneously for all such prescriptions.

At most \(2^{13287714}\) classes can be truly occupied
on a slot. Indeed every prime divisor exceeds \(2^{25}\)
so the number of prime factors including repetitions
is below \(2k/25\) and the ordinary divisor bound
gives the claim by the [exact norm count](prime_norm_budget.md).
Thus the surviving classes are overwhelmingly empty.
This extends the [two-sided box test](prime_norm_joint_box.md)
by requiring the same low parameter class on both
sides and quantifying how many such classes pass.

## Lifting the last secant bit

Write \(A=(N-31)/32,\ G(r)=2r^2+r,\ H(s)=24s^2+9s\).
The [signed coordinates](prime_norm_half_jump.md)
are \(x=1+4r,\ y=3+16s\). Each true point lies
in the rectangle \(0\le G,H\le A\). Let \(L=2^t\)
and \(0\le i<L\). Determine \(0\le j<L\) by
\(G(i)+H(j)=A\bmod L\). Write
\[
 r=i+Lu,\qquad s=j+Lv,\qquad M=4L,\qquad
 c_i=(A-G(i)-H(j))/L.
\]
Then the exact congruence through \(2t+2\) bits is
\[
       (4i+1+2L)u+(48j+9)v=c_i\bmod M.                    \tag{1}
\]
The term \(2Lu^2\) becomes \(2Lu\) because \(u^2-u\)
is even. The term \(24Lv^2\) vanishes. This gives
an affine progression for \(v\) in \(u\) of slope
\[
         \lambda_i=-(4i+1+2L)/(48j+9)\pmod M .
\]
At \(t\ge1\) these are **all** the residues three
modulo four, once each. For distinct \(i,i'\)
the numerator difference has valuation \(2+\nu_2(i-i')\).
The corresponding denominator difference has valuation
\(4+\nu_2(i-i')\), since both \(G,H\) are isometries
on dyadic residues. Cross multiplication proves the
slopes differ at exactly the former valuation.
At \(t=0\) the single slope is one modulo four.

For each class keep the extrema of \(G+H\) over
the lifted points inside the rectangle. A nonempty
set bracketing \(A\) survives. This tests an exact
quadratic range on a discrete set, including its
integer carry. Repeating the test after each split
gives a correct counting algorithm. Once \(4L^2>A\),
the only member of \([0,2A]\) congruent to \(A\)
is \(A\) itself. At this stage count all remaining
lifts, with the original signs and multiplicities.

## How many slopes can miss a real box?

Fix a slope and let
\(\Lambda=\{(a,b):b=\lambda a\bmod M\}\).
Its determinant is \(M\). Write \(\delta\) for its
shortest Euclidean length. A cube of area just
above \(M\) contains two points congruent modulo
the lattice after a suitable translation. Hence
\(\delta^2\le2M\). A shortest vector is primitive
in the lattice. The perpendicular spacing of its
parallel rows is \(M/\delta\). Rounding first to a
row and then to a point on it gives covering radius
at most
\[
       \tfrac12\sqrt{\delta^2+(M/\delta)^2}<2M/\delta .
\]
This estimate holds for every translate.

Prescribe any residues of \(r,s\) modulo an odd
\(C\le2^e\). Since \(L,M\) are powers of two the
resulting set of lifts is one translate of
\(C\Lambda\), by CRT. In original coordinates
the covering radius is below \(2CLM/\delta\).
Consequently **every open square** of side \(h\)
has a solution to (1) with the prescribed residues
if \(\delta>R=8\cdot2^e LM/h\). This holds for
each allowed modulus and residue pair, even when
selected after seeing the label, class and square.

For \(R<M\) there are at most \(6R^2\) bad slopes.
A nonzero vector \((a,b)\) of length at most \(R\)
has \(0<|a|\le R\). With \(g=\gcd(a,M)\le R\),
at most \(2R/g+1\) choices of \(b\) are divisible
by \(g\). Each allows exactly \(g\) slopes modulo
\(M\). Sum over at most \(2R\) choices of \(a\).
The bijection in (1) therefore bounds the exceptional
fraction among all \(L\) classes by
\[
       6R^2/L < 2^{13+3t+2e}/h^2 .                       \tag{2}
\]

## Applying the bracket on the physical label

Put \(k=166096420\) and let \(z>0\) satisfy
\(26z^2+10z=A\). Since \(A>2^{2k-33}\) we have
\(z>2^{k-20}\). Take \(h=2^{k-27-w}\) and the
two open squares on \((z-h,z)\) and on \((z,z+h)\)
in both signed parameters. Each lies in the true
individual clips, since \(h/z<2^{-7-w}\) and even
\(H(z+h)<A\). Monotonicity gives a strict bracket
with relative error below \(2^{-w}\) on each side,
by \(2h/z+(h/z)^2<2^{-w}\). The same relative
bound holds for the unscaled norm. Choosing
\(r=0\bmod3\) also enforces \(3\nmid x\). A local
norm prescription at every odd wheel prime is
possible by the [conic counts](prime_norm_budget.md)
since all labels are units there. Such a CRT pair
works on both sides.

Take \(t=\lfloor(2k-2w-2e-128)/3\rfloor\).
Then \(R<M\) and (2) is below \(2^{-61}\).

| Relative error exponent \(w\) | Odd modulus bit allowance \(e\) | Depth \(t\) |
|---:|---:|---:|
| 0 | 0 | 110,730,904 |
| 0 | 2 | 110,730,902 |
| 1,048,576 | 2 | 110,031,852 |
| 0 | 48,574,163 | 78,348,128 |
| 1,048,576 | 48,574,163 | 77,649,078 |

Each such class also passes at every ancestor since
its two points still obey the weaker congruence.
The statement is simultaneous over all odd prescriptions
at each depth. Thus a tree visiting every passing
node through the last displayed depth must visit
over \(2^{77649077}\) nodes on **one label**, even
with a free oracle for its extrema. Just one bit
per node at 320 decimal GB/s would exceed
\(2^{77649010}\) years. A method that computes a
combined result for many nodes, or excludes points
inside the attained range via other arithmetic,
may bypass this cost.

## Replay

Use the [single-thread runner](prime_norm_half_jump.md)
with [prime_norm_half_straddle.py](prime_norm_half_straddle.py).
On 41 prime and 87 composite positions, all 13,445
lifts matched the inverse table and every final
count agreed with the independent positive count.
The tangent gave 6,730 wrong lifts and omitting
the carry gave 12,038. The adaptive tree tested
1,206 of 2,856 nodes. Among the 335 false positives
of the plain congruence test, 118 still straddled
the target, 18 on prime slots and 100 on composites.
On 21,844 class slopes the permutation held exactly.
All 1,016 translated-square thresholds and 336 odd
prescription tests passed. Dropping the odd spacing
failed 112 times. These overlapping examples check
identities only. The run used .24 M4 CPU seconds,
.27 wall seconds and 33,226,752 bytes peak RSS.
