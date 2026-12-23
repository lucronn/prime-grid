# How many possible records can one oblique projection collect?

## Protocol · 2026-12-19

Use the full three [fixed TF25 rows](prime_norm_half_quotient.md).
Reveal the full slope and hide the top \(h\) bits
of each independent anchor. Keep **every** possible
signed point of each slot on each completion of its
own anchor. A probe chooses
\[
                    ar+bs=c\bmod 2^P,\qquad P=k-3
\]
with at least one odd coefficient. It gets all
actual records on this line across the entire
schedule. Allow arbitrary coefficients after seeing
the disclosed data, and adaptive queries. Return
only the empty response on a miss.

* Compare with [axis queries](prime_norm_half_preselect.md).
  Target two records in the entire possible list
  per line simultaneously for all choices of slope,
  including both odd coefficients. Test three-point
  collisions by eliminating a coordinate. Separate
  low precision needed across slots from the higher
  precision available within a slot. Bound same-slot
  displacements by the exact norm difference, a line
  on the low graph, and the difference set of the
  local norm conic at every odd wheel prime. Include
  exceptional lines with large common content and
  repeated labels. Try \(h=70,179,1000000\).
* For \(2^{67}\) free probes bound the probability
  of the first hit. At \(h=179\) also allow a final
  prime proposal following all misses. Try to meet
  the complementary two-per-query capacity by
  assigning possible records in pairs, even from
  different rows. Check whether at \(h=68\) this
  idealized access can support half odds on the
  4,194,304-slot A row and just one 2,097,152-slot
  B row, including execution loss, proof and replay.
  Price the work of finding the records before
  assigning any discovery credit.
* Exhaust small conic differences, dyadic graphs,
  three-point lines with several levels of shared
  target precision, a same-slot displacement
  reconstruction, adaptive pair packing and
  a finite table of possible input completions.
  Test same-row displacement of anchor words near
  the endpoints. Include a control allowing even
  coefficients, deliberate failure of separation,
  collinear ties, repeated labels and a packing
  with three hits from one query. Compare the two-row
  inequality with every allocation on small tables,
  including an adversarial law that requires the full
  loss coefficient. Use exact arithmetic for all
  physical probability bounds. No rate fitting.

### Refinement after the first checks

The first displacement replay exposed a missed
starting point. Check the content at three in
the integral line step and count errors from
retaining the unreduced step. After verifying
the full \(2^{68}\)-record allocation, try the
prime-researcher's proposed capacity fraction
\(f=237/256\). Bound the conditional packing
deficit over independent low words, including
concentrated laws assigning probability one to
success on some transcripts. Tighten the
common-slope bound by charging third and higher
counts in the A row. Check every allocation on
small integer tables at truncated capacities,
and rational shortfall inequalities at this
fraction and twice this fraction. Reject any
failed inequality. The new prediction is a net
floor over .5009 at \(237\cdot 2^{59}\) queries
with 68 hidden bits, if successful completions
and their coordinates are supplied for free.

## Result

At \(h=70\), even \(2^{67}\) such queries together
have probability at most **\(.25+2^{-64}\)** of any
hit. At 179 bits even granting a final slot proposal
gives less than .497513 chance of choosing a prime.
These upper bounds include free preprocessing of
everything disclosed, any choice of line on each
query, all slots at once, and free proofs.

At \(h=68\) one can exceed .50093426 in this access
model under Dirichlet GRH. This requires knowing
where a prime and one of its representations would
be for each successful completion of each of two
rows. The construction explains how tight the
information limit is. Acquiring that menu, even
before asking the queries, presents a larger search
than the original one. A real search also knows the
actual high words and can use them in other ways.

### Separation of all possible records

Let \(k=166096420,\ P=k-3,\ L=2^{k-2}\).
Use the [signed rectangle](prime_norm_half_occupied.md)
of consecutive lengths \(L,L/2\) in \(r,s\), with
\[
 x=4r+1,\quad y=16s+3,\quad
 E(r,s)=2r^2+r+24s^2+9s=(4x^2+3y^2-31)/32 .
\]
The three rows have widths \(2^{22},2^{21},2^{21}\).
Their [labels](prime_norm_prefix.md) have the form
\(N_{ij}=A_*+m(a_i+j(\Delta_0+b'))\), where
\(m=2^{d+1}W,\ d\ge117521799\) and \(W\) is the
odd primorial through \(2^{25}\). Independently
draw each anchor below \(K=2^{k+400}\) and \(b'\)
below \(J=2^{k+368}\), uniformly. Reveal \(b'\)
and each anchor modulo \(R=K/2^h\). Each possible
record specifies one slot, one completion of its
own anchor and one signed point of that label.
Count unrelated anchor completions just once.

Set \(t=117521795,\ M=2^{d-4},
B=\lfloor P/2\rfloor=83048208,\ D=\lfloor t/2\rfloor=58760897\).
For \(0\le h\le1031993\) the possible targets
for \(E\) agree through at least \(k-2\) bits
within one slot, since \(2^{k-2}\mid MR\).
Across slots they agree through \(t\) bits.
Except with probability below
\[
   2^{2h-2064051}+2^{2h-34473930}+2^{2h+50-D},              \tag{1}
\]
every pair of distinct possible records has
different \(r\bmod2^B\) in the same slot and
different \(r\bmod2^D\) in different slots.
At one million hidden bits the sum is below
\(2^{-64050}\), and at 1,031,993 below \(2^{-64}\).
These are probabilities over the disclosed input.
No prime hypothesis enters (1).

**Proof within a slot.** Write a displacement
with the same \(B\)-bit key as \(2^B(u,v)\).
Both univariate difference quotients in \(E\)
are odd. The two coordinate differences have
the same valuation, since the common target
precision covers both widths. A zero displacement
forces the same label and record. Therefore
\[
 |u|<U_0=2^{83048210},\quad |v|<V_0=2^{83048209},
 \qquad (u,v)=g(u_0,v_0)
\]
with \(g>0\) and coprime odd \(u_0,v_0\).
Fix also the anchor difference \(cR\) with
\(|c|<2^h\), including zero. Putting \(F=2^B g\),
the exact difference gives the line
\[
 F((4r+1)u_0+(48s+9)v_0+F(2u_0^2+24v_0^2))=MWcR .
\]
If soluble, the primitive step is
\((12v_0,-u_0)/\gcd(u_0,12v_0)\), with divisor
one or three. Along this line \(E\) permutes
residues modulo \(M\) by its odd difference
quotient in the line index. There are at most
\[
        1+\frac{3L}{M\max(|u_0|,|v_0|)}
\]
possible starts. Each start fixes the full
anchor at given slope, hence the low word.

For the first term use the wheel. At each wheel
prime \(p\ge5\) the norm has a common nonzero
value. Its conic has \(m_p=p-\chi_{-3}(p)\)
points and exactly \(1+m_p^2/2\) distinct ordered
differences. Indeed a nonzero displacement forces
a line intersecting the conic in at most two points.
Negation and reversal pair the solutions except for
the \(m_p\) antipodal pairs. Add zero separately.
The scale factors for \(u,v\) are invertible.
The allowed fraction at this prime is at most
\((1-1/p)^{-2}/2\). Multiplication over 2,063,687
primes gives a fraction below \(2^{10-2063687}\)
since \(\prod_{p\ge5,p\mid W}(1-1/p)=3\varphi(m)/m>.0972\).
The rectangle of differences is covered by whole
periods of total area below \(8U_0V_0\), using
\(W<2^{48574163}\ll V_0\). For the second term
ignore the wheel. At maximum norm \(n\) there are
at most \(8n\) primitive directions and \(U_0/n\)
multiples per direction. The resulting sum is at
most \(24U_0L(1+\log U_0)/M<2^{33}U_0L/M\).
Multiply both terms by fewer than \(2^{h+1}\)
offsets and \(2^{23}\) slots, then divide by \(R\).
This gives the first two powers in (1).

**Different slots.** Apply the [full interval
shell bound](prime_norm_half_occupied.md) to
\(r\bmod2^D\). Both signed residues modulo
\(4\cdot2^D\) fit in the dyadic part of the
step, with identical local counts. The mean
per full position is at most two, or \(2/2^D\)
at a specified key. For two rows use independent
full anchors at fixed slope and multiply by
\(2^{2h}\) to count possible completions.

Within a row take slots \(i<j\) and fix the
second anchor as the first plus \(cR\). Enlarge
the first coordinate \(z=a+i b'\) to
\(0\le z<K+2^{22}J<2K\), independently of \(b'\).
In units of \(m\) the second coordinate is
\(z+j\Delta_0+(j-i)b'+cR\), with first coordinate
\(z+i\Delta_0\). The extra shift is less than
\(mK<2^{-56}2^{2k}\) in magnitude. Both enlarged
intervals remain in the positive physical shell
below \(2^{2k}\) with the original tile margins.
The second step \((j-i)m\) has the same prime
support and the same interval length as in the
shell bound. For each first point count second
points at its specified key. This costs at most
\(8/2^D\) after enlargement relative to \(KJ\).
Divide instead by \(RJ\), multiply by fewer than
\(2^{h+1}\) shifts and fewer than \(2^{45}\)
unordered slot pairs. This proves (1). It uses
the full intervals before charging multiplicities,
so it needs no uniform distribution within a short
list of completions.

### Why a line can collect two

On the separation event the valuations of the two
coordinate differences agree for every pair. Thus
opposite-parity coefficients cannot collect even
two. With both odd, substitute
\(s=(c-ar)/b\bmod2^P\) into \(E\). The quadratic
in \(r\) has leading coefficient \(2+24(a/b)^2\)
of valuation exactly one.

Suppose three records lie on a line. Compare
the two secant slopes of this quadratic from
one base record. A same-slot slope vanishes
through \(B+1\) bits because its numerator
vanishes through \(P\) and its divisor has
valuation below \(B\). A cross-slot slope
vanishes through \(D+1\) bits. Their difference
is the leading coefficient times the difference
of the two other \(r\)'s. This has valuation at
most \(B\) for three in a slot and at most \(D\)
for three different slots. For two in one slot
use one of those two as base. The remaining gap
is across slots and again has valuation at most
\(D\). All three cases contradict the secant
precision. This proof holds simultaneously over
the entire set of possible projections. Any two
distinct points can be joined using the primitive
integer normal to their difference.

Follow the all-empty path for fixed disclosed
input and independent coins. The first hit must
belong to one of the at most two records per
query on that path. Its probability at \(q\)
queries is at most \(2q/2^h\) plus (1).
The [final proposal bound](prime_norm_half_preselect.md)
adds at most \(2/(\rho h\log 2)\), where
\(\rho=\varphi(m)/m>.03240017066179\), by applying
Brun–Titchmarsh to all completions of the proposed
slot before conditioning on any misses. This gives
the two upper bounds stated above.

## Complementary capacity with free witness menus

Use A and the first B row only. For each high
completion containing a prime, grant the address
and signed point of one such prime. They exist
by the [ordinary norm criterion](prime_norm_prefix.md).
A pair of these records gives one query, even for
two completions of the same slot. On a reply check
the full tag and point against the menu, discarding
extra hits. Pad a last odd record with a line
through it. Give each row \(F_*=2^h\) possible
high words. Conditional on the low words and slope
let \(X,Y\) denote the fractions with a success.
Sort them so \(X\ge Y\) for the allocation only.
Use \(fF_*\) records, filling the larger row first.
For allocated fractions \(a,b\) the covered
probability is \(a+b-ab\) by independence of the
two high words. The largest allocation to one row
minimizes \(ab\) at fixed total. Denote this
coverage by \(g_f(X,Y)\), symmetric in the rows.

At \(f=1\), \(g_1\ge X+Y-5XY/4\), sharp at
\(X=Y=2/3\). For general \(0<f\le2\) and
\(X,Y\le f\) the loss \(X+Y-g_f\) is at most
\(\kappa XY,\ \kappa=1/f+f/4\). When both fit,
the loss is \(XY\). Otherwise
\(g_f=f-fX+X^2\) with \(X\ge Y\), and the loss
ratio is greatest at \(Y=X\), then at
\(X=2f/(2+f)\). For a fraction above \(f\)
the loss is \(X+Y-f\). It is bounded by
\[
 XY+(1-f)(X1_{X>f}+Y1_{Y>f}-XY1_{X>f,Y>f}).
\]

Restore the row order A,B. Condition only on
the slope, put \(x=E X,\ y=E Y,\ u=E[X1_{X>f}],
v=E[Y1_{Y>f}]\). The low words are independent.
For \(f=237/256\) the expected loss is at most
\[
 xy+(\kappa-1)(x-u)(y-v)+(1-f)(u+v-uv).
\]
The maximum on \(0\le u\le x,\ 0\le v\le y\)
is attained at a corner, hence is at most
\(\max(\kappa xy,xy+(1-f)(x+y-xy))\). Since
\(x\le2V,\ y\le V\) from the [single and pair
bounds](prime_norm_half_mix.md), the second wins
by \(\kappa-f\le(1-f)3/(2V)\). Thus conditional
expected coverage is at least \(f(x+y-xy)\).

For clarity put \(L_0=2^{21},\ U=.2811038975,
V=.2811039304,\ C=.0790194197\) and
\[
 A=2U-2C+C/L_0,\qquad B_*=U-C/2+C/(2L_0).
\]
For the A prime count \(Z\) define
\(r=E[\binom{Z-1}2 1_{Z\ge3}\mid\text{slope}]\)
with the term zero for \(Z<3\). The exact identity
\(1_{Z>0}=Z-\binom Z2+\binom{Z-1}2 1_{Z\ge3}\)
gives \(E x\ge A+E r,\ E y\ge B_*\) on averaging
the slope. Also \(2x+r\ge2U\) at each slope by
the pointwise upper bound on \(Z\). Hence
\[
 xy=Vx-x(V-y)\le Vx-U(V-y)+Vr/2 .
\]
For \(\lambda=1,5/4\) or \(1/(2f)+f/2\),
\(1-3\lambda V/2>0,\ 1-\lambda U>0\), so
\[
 E[x+y-\lambda xy]\ge A+B_*-\lambda[VA-U(V-B_*)].
\]
Using \(\lambda=1\), multiplying by \(f\) and
subtracting .002002 execution loss and \(2^{-60}\)
proof-distance risk gives **.500934260033** at
\(237\cdot2^{59}\) queries for \(h=68\).
At \(h=67\) the same queries give twice the
capacity fraction, no heavy case and **.540949084454**
after the same debits. Half the queries there
give the original .50093426 floor. These are
conditional on Dirichlet GRH, zero exclusions
and the granted menus. The original cruder full
capacity calculation bounded \(xy\) just by \(Vx\)
and rounded away positive finite-width corrections.
Its net .501744290793 also passed.

### Costs and verification

A direct menu build for the two rows at \(h=68\)
classifies \(3\cdot2^{89}\) possible slot labels
and must find the required signed points. Even
streaming just one bit per allocated query at
320 decimal GB/s takes 617.68 days at the larger
budget or 308.84 days at half. Each exceeds the
[16,196,707–17,719,841 second allowance](prime_norm_half_quotient.md)
after inputs, setup, slot work, reserve, deterministic
proof and independent signed replay. An implicit
access method would need its own timing and cost
argument. No calendar improvement is credited.

Use [prime_norm_half_project.py](prime_norm_half_project.py)
with the [low-priority runner](prime_norm_half_mix.md).
The 69 local conics gave 197,424 ordered pairs.
All 672 dyadic projections passed 4,493,312 triple
checks, including 2,762,752 mixed triples. There
were 25,584 groups with at least three points before
requiring separation. Multiplying both coefficients
by 64 also joined three separated keys at seven bits.
The 897-record check saw 30 same-label and 91
different-completion pairs on 120 displacement
lines. The first run failed by skipping one start
at content three. The reduced step recovered it.
Of 104,448 anchor translations, 8,128 left the
original interval as intended.

At full capacity all 12,528 optimum comparisons
passed, with ten nonzero sharp examples and 400
explicit high-word draws. The refinement covered
103,410 allocations, 122,693 light pairs and
9,405 with a heavy row. Ignoring that row's extra
loss broke 1,380 inequalities. A separate
prime-researcher audited the secants and developed
the fractional packing argument. Including the
first failure and the targeted refinement the
three runs took **4.84 M4 CPU seconds**, 4.97
summed wall seconds and 34,308,096 bytes peak RSS.
No physical prime tests, GPU or cloud work.
