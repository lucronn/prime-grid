# Deferring corrections in the packed GFN carry

## Protocol · December 21, 2026

The [exact packed splitter](gfn_doubled_carry.md)
has five dependent quotient estimates. Each uses
a 64-bit comparison followed by a subtract and
increment. Look for a bound which permits the
next step to consume the raw remainder. Keep the
radix, CRT, 28-bit tile, field weights, coefficient
limits, encoder, verification bridge and proof
budget. Require exactly the same output digits
as the canonical implementation for both kinds
of arithmetic, including signed wrap and ties.

* Prove that all provisional remainders fit
  unsigned 64 bits even with arbitrary incoming
  remainders in that range. Sum the redundant
  quotient limbs arithmetically. Try correcting
  only the two complete divisions in ordinary
  arithmetic. In the lazy path remove every
  division correction and retain just one flag
  for the first complete division. Use it to
  adjust the second digit and outgoing carry
  outside the quotient chain. Prove exact
  output equivalence and bounds, including
  the stored signed 32-bit high parts.
* Exercise the four previous radices and both
  multipliers with the same 4,096-coordinate
  sanitized ordinary, folded and lazy GMP
  controls. Compare the lazy integer split
  after removing only its two explicit radix
  offsets, and compare every resulting digit
  directly. Require both flags to occur. Test
  each of 64 consecutive-coefficient flag
  patterns on a small negacyclic ring if
  realizable, otherwise check the stronger
  formal cancellation for arbitrary flags.
* Try breaking the arithmetic with bitwise OR
  instead of addition, unconditional omission
  on the ordinary path, and omission of the
  last lazy flag. Require actual digit-square
  examples for the last two. Check repeated
  lazy squaring on 16-digit rings with arbitrary
  precision arithmetic and Random(20261221473)
  at the same four D. Compare 16 alternating
  multipliers starting with three in each
  ring. Withhold any time discount until
  measured on the intended hardware.

## The redundant quotient

For the [same reciprocal and bias](gfn_doubled_carry.md)
allow **any** incoming word \(0\le r<2^{64}\).
For \(M=2^{28}r+x,\ 0\le x<2^{28}\), set
\(m=\lfloor2^{95}/S\rfloor\),
\(q=\lfloor\lfloor r/2^{32}\rfloor m/2^{35}\rfloor\).
Before the last floor, the underestimate of
\(M/S\) is below
\[
 \delta=\frac{2^{60}}{S}+\frac18<.233749 .
\]
The first term covers the discarded low 60
bits of M and the second bounds truncation
of m with the enlarged r. Consequently
\[
 0\le M-qS<9S/8+2^{60}<.825254\cdot2^{64}.
\]
The [new splitter](gfn_deferred_carry.py)
can feed this remainder directly into the
next estimate using the original unsigned
word subtraction. Each q is below \(2^{29}\)
and can overlap the next limb.

Number the four quotients from high to low
\(q_3,\ldots,q_0\). The exact recurrence
telescopes to \(Y\gg16=SX+r_0\) with
\(X=\sum q_j2^{28j}\). Form
\[
 T=(q_1\ll28)+q_0,\qquad
 X\gg44=(q_3\ll40)+(q_2\ll12)+(T\gg44).
\]
The low chunk for the fifth step comes from
bits 16 through 43 of T. All terms are
nonnegative and the complete X is at most
the old quotient, so the leading sum fits in
61 bits. With D = 3,256,033,660 even c = 0
gives limbs 602639, 276266313, 78669385,
168296448. Bitwise OR gives 662608619926492336
instead of 662609719438120112 in the high
prefix. The overlapping bits require addition.

On the ordinary and folded paths correct
the final estimates giving \(q_0\) and the
fifth quotient, keeping the resulting exact
digits. Dropping all corrections there can
exceed the bridge range. A regular square of
\((3R/4,1,0,\ldots)\) at the same D yields
digit one equal to \(17R/16>R+2^{24}\).

## Lazy path with a local flag

Skip all five quotient updates. Let u, v, w
be the two centered canonical digits and the
top carry, and U, V, W the three uncorrected
outputs. Put \(e=[U\ge R/2]\), computed by
comparing the first final remainder with S.
Then for a second bit f,
\[
 U=u+Re,\qquad V+e=v+Rf,\qquad W=w-f .
\]
Indeed the first quotient falls short by e,
reducing its low digit by e before the second
split. Both U and V lie in
\([-R/2,(1/2+\delta)R)\), so removing eR
from U and \(fR\) from \(V+e\) with
\(f=[V+e\ge R/2]\) gives centered digits.
The top identity follows by substitution.
Do not compute f in the kernel. It can differ
from a comparison of the last raw remainder to
S. At \(ac=-(R^2+R)/2\) all four harness D
give \((U,V,W)=(R/2,R/2-1,-1)\), hence
\(e=f=1\).

Store \(V+e\) for the next lane. Define
\(\sigma_i=-1\) at i = 0 and +1 elsewhere,
with cyclic indices. The signed two-digit sum
increases by \(R(e_i+\sigma_i f_{i-1})\).
The new recentering correction is exactly
\(c'_i=c_i+e_i+\sigma_i f_{i-1}\), since
nearest reduction with a fixed half-open
interval commutes with whole-radix shifts.
Apply this correction to the local sum but
**publish \(c'_i-e_i\)** to the next lane.
The local centered value matches the original.
The change at the next stage is
\[
 \sigma_i\sigma_{i-1} f_{i-2}
 -\sigma_i\sigma_{i-1} f_{i-2}=0,
\]
from the preceding published correction and
the raw third digit two places back. Both
signs reverse exactly where required. This
preserves the emitted digit itself including
its parity. The flag stays inside the lane.

Both the raw two-digit sum and the sum
after removing \(R e_i\) have magnitude below
\((1+2\delta)R+1<1.5R\), so local and
published corrections are each in \(\{-1,0,1\}\).
The positive high part is controlled by
\(5S/8+2^{60}<.486252\cdot2^{64}\) before
its 32-bit shift, with room for rounding.
The negative high bound is the old one.
The low limb can reach \(2^{48}\) after adding
e. The old signed sum, output, bridge and
third-word bounds still hold, allowing one
extra unit in the raw third word.

## Adversarial controls

Leaving out e altogether can change two
adjacent emitted digits even with correct
ring value. In a length-16 ring set digits
one and two to one and the last to \(R/4\),
all others zero. For a plain square the
first two coefficients are both \(-R/2\).
The unadjusted output differs by +R at
digit one and −1 at digit two for every
control radix. The separate f-boundary
example comes from an eight-digit square
with digits one, four and seven equal to
\(R/4,R/2,R/2+1\) respectively.

All 64 formal triples of flag pairs matched
at all three positions including both wraps.
In 64 repeated 16-digit squares the exact
outputs matched both canonical splits and
integer powers. Counts at (e,f) = (0,0),
(0,1), (1,0), (1,1) were 914, 49, 57 and
4. Independent checks covered 11,904 more
digits across 768 rounds, and 6,144 across
384 rounds. Both found exact agreement.

The sanitized host comparison accepted all
24 combinations, 98,352 split checks and
589,824 field residues, with 12,445 lazy
crossings and 12,617 canonical recenterings.
For lazy splits the GMP test checks the two
explicit whole-radix offsets before comparing
canonical parts. Output digits and all field
residues are compared directly. Both flags
occurred in every lazy run. Generated host
SHA-256

~~~text
89f5510cda074145dfe5723e1a689985edf38c58057525b4d5d1822afac1d063
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_deferred_carry.py
~~~

A host run and extra wrap and boundary tests
took 3.89 CPU / 4.34 wall seconds on a
low-priority M4 thread, peak RSS 298,336,256
bytes. Independent recurrent checks used .116
and .07 CPU seconds. Ordinary arithmetic drops
three compare/subtract/increment sequences.
Lazy arithmetic replaces five by one comparison,
a low addition and a signed correction adjustment.
The five reciprocal products remain. No device
speed credit, new search work or change to
the conditional 110,665.14 T4-year estimate.
Actual timing and the price of the new shared
sieve still determine whether this can improve
on the 112,760.61-year reference.
