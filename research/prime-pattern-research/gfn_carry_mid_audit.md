# How much ancestry must a signed middle bound retain?

## Protocol · December 21, 2026

Audit the [five forward folds](gfn_carry_mid.md) by odd
exponent classes, independently of the generated root bank.
Compare free reciprocal choices, fixed reciprocal choices,
and the physical four-depth resets. Keep all eleven fields
and count a failed signed bound whenever the cap reaches
\(2^{31}\). A failed bound alone does not establish an
overflow. Use a worst-error bound at the final split and
check the octet interface. This is a finite arithmetic
certificate, with no training or candidate selection.

An exploratory run found ten failing depth-14 nodes on
the largest field after an unrestricted depth-12 reset.
Try one Boolean class on the **row alone**. Collect rows
whose depth-14 bounds fail under a complete reset. Give
every depth-13 input in those rows the same prior maximum
across those rows, leaving the others under the original
maximum. Require every layer to fit, test merging the
classes and damage individual labels. Also check the old
biased column with its actual twiddle errors. A different
implementation must verify that the exchange keeps the
same row and delivers the intended roots.

## Independent result

One Boolean label in the **proof** suffices. Every row
can execute the same arithmetic. An unrestricted reset
fails for the largest field. The other ten fields pass
with a complete reset. The [standalone checker](gfn_carry_mid_audit.py)
uses Python integers and independently enumerates natural
odd exponents in the two largest fields. It uses the
worst root at every step in the other nine.

### Exponent convention

At depth d use \(n=2^d\). Let \(v=g^{(q-1)/(4n)}\) with
g the first positive quadratic nonresidue, as in the
packed tree. Twiddle class j has representative
\(v^{2j+1}\), for \(0\le j<n\). This exhausts the
primitive roots of order \(4n\) up to sign. Negating an
exponent sends j to \(n-1-j\) up to sign. Squaring sends
j to \(j\bmod(n/2)\) at the previous depth, again up to
sign. Physical group b has j equal to the reversal of
its d bits, from the binary tree's half-angle construction.
The [wing orientation](gfn_skip_wings_range.md) inverts
the root when the second-lowest bit of b is one,
toggled by the top bit at depths four and five. This
tests bit \(d-2\) of j, toggled by its low bit in those
two exceptional cases. At depth one there is no inversion.

Use \(R=2^{32}, K=R/4, P=K/2+2|q-K|\) and
\[
 E(w)=\min(Rw\bmod q,(-Rw)\bmod q),\qquad
 D(M,e)=\left\lfloor(qR/2+Me)/R\right\rfloor.
\]
For input magnitude M the two output magnitudes are
bounded by \(P+D(M,E(w))\) at centered depths and
\(M+D(M,E(w))\) at skipped depths. The [column
proof](gfn_carry_center_audit.md) gives both inequalities.
The two operands share the same parent group. A reset
can always replace previous bounds by their largest
value. To allow arbitrary reciprocal choices independently
at every node, take the larger error at j and \(n-1-j\)
before each update, retaining the natural ancestry index.

### Negative controls and row dependence

With free reciprocals and two-level resets on
\(q=1+2105\cdot2^{19}\), depth ten reaches 2,151,230,913.
Four-level resets reach 2,149,713,464 there. Keeping
the entire ancestry with free reciprocals still reaches
2,152,909,181 at depth 16. These failures apply to the
certificate. The exact orientation is relevant.

For fixed orientations the centered four-depth column
bounds through depth eight are 2,096,911,860 and
2,089,348,529 on the two largest fields. Actual biased
columns give 2,077,892,657 and 2,071,410,169. Using a
worst root at every biased column on the largest field
would instead start the middle at 2,141,281,608 and
reach 2,148,443,906 at depth ten. The actual centered
entry bound covers both physical column schedules. The
other nine fields also pass with the larger of the two
uniform column bounds.

Starting at the centered entry and resetting at depth
12 gives ten failing depth-14 groups on the largest
field, peaking at 2,154,728,376. All later groups in
one block retain the original nine-bit row b. At depth
12 this row comprises eight groups, each with a common
bound for its two outputs. At depth 14 it comprises
32 groups. The low nine bits of j identify that row
in reversed order. Group the following ten row numbers
(the start index minus 512) into one class.

~~~
24 62 139 146 193 318 365 372 449 487
~~~

The largest depth-12 bound in this class is 2,059,472,495.
Apply that single number to every depth-13 input in
the class. Elsewhere use the full depth-12 maximum of
2,121,272,106. Depth 14 now peaks at 2,145,777,112 and
depth 16 at 2,141,312,702. Flipping the physical low
row bit at the label lookup restores all ten failures.
Zero labels fail and one Boolean label passes within
this maximum-per-class recurrence. No special handling
of those rows is required in the kernel.

### Terminal interface

Across all eleven fields the largest certified bound
is **2,146,696,680** at depth 14 on the second field,
786,968 below \(2^{31}\). Applying the worst root at
depth 17 yields 1,423,566,589, below \(3K/2\). The
[signed octet inequalities](gfn_carry_center_audit.md)
give maxima 566,755,329 after folding, 1,203,574,873
before the joins and 1,789,919,238 at the joins.
The unchanged terminal convention delivers the existing
inverse input range. The proof requires the physical
root choices and preservation of row identity through
the transpose, tested in the [middle study](gfn_carry_mid.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_audit.py
~~~

On the M4 this took 0.34 CPU and 0.35 elapsed seconds,
peak 34,734,080 bytes. Including the exploratory arithmetic
and earlier replay gives 3.94 CPU and 4.09 elapsed seconds
at the same peak. This proof changes neither the candidate
population nor the cost estimate. The [matched campaign](gfn_skip_weave.md#campaign-sensitivity)
retains its full cost through proof and replay pending
native timing, with 0% elapsed saving credited.
