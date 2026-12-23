# Surviving coordinates of the filtered, fully tagged expression

## Protocol · 2026-12-18

Test the **actual** two-product formula of the
[wheel trace](quadratic_line_radius_wheel_trace.md)
at drop seven. The shortened period invalidates
the old no-collision argument for most exponents.
Try to force a coefficient at a displacement
\(v\) divisible by \(8P\) where \(P\) is the
12,645-bit wheel character conductor. This
should make the same sign mask exclude all
nonzero aliases at that displacement. Keep
the actual selector on the trimmed split boxes.
Combine all products, both signs and all 8,192
tags before counting support.

* Choose each central slope \(t=3\bmod6\)
  in turn. Force \(N_t+v=p_1p_2 f^2\) for two
  primes \(3\bmod8\), satisfying the
  [high-residue condition](quadratic_line_radius_wheel_isolate.md)
  at \(B=2^{136000000}\). At each other
  slope force three distinct primes to exponent
  one. Test the supply by a product of values
  \(z^2-2(s^2-t^2)\) on an arithmetic progression
  avoiding ramified primes. Then use the
  pigeonhole principle for equal Legendre signs
  at these primes and all 889 character primes.
  Use small-modulus prime counts and bound
  all costs in exponents. Leave the 100-million-
  digit inputs unevaluated.
* Seek over \(2^{1553000}\) distinct nonzero
  coordinates per such tag at every relative
  depth \(1\le r\le16000000\) by prescribing
  \(v_3(v)=r\). Test also the degree of the
  whole summed field element, the implication
  for every single binary projection of its
  coefficients, and deletion of the known
  trivial factor pair. Specify the role of
  the initial level, where the congruence at
  three is different. Compare the result with
  reading only the final trace coordinate.
* Check the actual 2,731 tags using two field
  computations. Determine the first full-rank
  prefix and test both cube-root choices.
  At odd \(a=55,\ldots,65\) use a one-step
  period reduction on full boxes and the first
  eligible split conductor through 127, with
  \(u=1,\ t=3\) and inactive slope 1. Require
  at least one nonzero offset in the allowed
  window. Choose three distinct auxiliary
  primes above three, below 127 and outside
  the conductor, with \(2(1-9)\) a nonzero
  square. Use the first equal signature pair
  of primes \(11\bmod24\) between 128 and
  4096. Take \(B=256\), precision at three
  from one to four digits of exact valuation,
  and test up to four successively admissible
  \(f\)'s per height and depth, searching at
  most 64 consecutive CRT lifts. Allow the wider
  interval \(-X^2/256<v<0\) on these two-slope
  examples. Compare every positive product
  lift using actual divisors with the projected
  coefficient, including omitted unit tests,
  the terminal pair and dropping the wheel
  character. Plant a singular coordinate if the
  period has no natural failure on this sample.
  Test the auxiliary value construction on
  signed small differences, including a square
  discriminant and forbidden-prime losses.
  One low-priority CPU thread, no accelerator,
  cloud or new predictive labels.

### Additional tests before replay

Count all required inactive-prime constraints
and allow the center primes to have 25,501 bits.
Try forcing the central product coprime to \(ALu\)
and all primes through \(2^{20}\) by a truncated
inclusion-exclusion for one forbidden residue per
prime. In this variant keep the terminal pair.
A removed product from another slope should
remain zero. Separately, under just the original
unit and split conditions and no trivial pair,
test the signs shifted by the sum of **all**
the tags. Both variants may impose any product
precision \(de=1\bmod2^c\) through \(c=136000001\).
Check the logarithmic bounds including finite
interval losses, the affine tag rank, all
inactive slopes and the cost of listing the
surviving coefficients.

### Initial degree after the first pass

For \(3\nmid u\), move the center to any
\(3\nmid t\) at depth zero. Then \(N_t=2\bmod3\),
and \(v=-1\bmod3\) gives the required center
class, while the slopes divisible by three
automatically drop out. Test the rank of the
remaining 5,461 tags and their shifts by their
own sum. For \(3\mid u\) only infer the original
degree from the first relative image. Check the
zero-depth construction on the same miniature
heights with \(t=1\), inactive slope 3 and
\(D=2(9-1)\). Explicitly test failure of
forgetting the unit condition on this branch.
Use the same upper bound of four successful
lifts from at most 64 trials per height.

## Statement for the actual weighted element

Use the [complete radius](quadratic_line_radius.md)
\(X=2^a,\ a=166096417,\ A=X-1,\ U=Lu\),
\(N_s=A^2-XU^2s^2\), with 8,192 positive odd
slopes \(s<16384\). Write
\[
 h=3^{209590335},\quad m=3^r,\quad H=h/m,\quad
 \zeta\ \text{of order }3h,\qquad \omega=\zeta^h .
\]
The coefficient field is \(F=\mathbb F_{2^{32}}\).
Take the 889-prime conductor \(P\) with the
[independently checked signs](quadratic_line_radius_wheel_check.md)
at drop seven. Its bit length is 12,645.
Let \(a_P(d)\) be the XOR of the individual
nonresidue indicators with zero bit at a local
multiple, and \(D(d)\) the [binary selector](quadratic_line_radius_orientation.md).
Over the [trimmed boxes](quadratic_line_radius_ternary.md)
with positive \(d=e=\pm1\bmod8,\ 3\nmid de\), put
\[
 V=\sum_s\beta_s \sum_{d,e}
    D(d)(1+a_P(d)+a_P(e))\,\zeta^{de-N_s},
 \qquad \beta_s=\alpha^{s^2}.
\]
The following count also holds for the equal
nonzero Jacobi sign version of the multiplier.
Only the indicated coordinates have to agree
between the two versions.

Let \(V_r\) be the relative trace of \(V\)
to \(F(\zeta^m)\), expressed in the power basis
of length \(H\). For **every seed**, every
\(1\le r\le16000000\), and every odd center
\(t\) divisible by three in the slope list,
there are more than \(2^{1553000}\) different
indices prime to three with coefficient exactly
\(\omega^{-1}\beta_t\). This is after summing
**all** progressions and all tags. Three variants
are covered.

* Impose also \(de=1\bmod 2^c\) for any
  \(3\le c\le136000001\).
* One may additionally require both factors
  coprime to \(ALu\) and to all primes through
  \(2^{20}\), keeping the trivial pair.
  In discovery this filter applies on primitive
  draws. A discarded draw costs its original slot.
* With only the original unit restrictions and
  optional low bits, delete every trivial pair
  instead. The conclusion then has
  \(\beta_t+\sum_s\beta_s\) in place of
  \(\beta_t\). Restoring the known constant at
  output coordinate zero has no effect here.

All these elements have full remaining degree
\(H\) over \(F\). The stated coefficients span
the 32-bit space, so even applying any nonzero
binary linear functional to **each coefficient**
leaves more than \(2^{1553000}\) occupied bits.
The result is about the explicit power basis.
The final trace to \(F\) reads just coordinate
zero and discards the exhibited coordinates.

## A displacement where the shortened period still works

Take \(v\) satisfying
\[
 -X^2/2^{20}<v<0,\qquad 8P\mid v,\qquad v_3(v)=r.
\]
Put \(m_s=N_s+v\), reserving \(m\) for the
trace divisor. We have \(1<m_s<X^2\) by
\(N_s>A^2/(4\cdot8192)>X^2/2^{16}\).
The [ternary trace identity](quadratic_line_radius_ternary.md)
kills an exponent unless divisible by \(m\),
then divides it by \(m\). As \(X^2/2^{20}<h\),
the basis index of \(v\) is \(H+v/m\), prime
to three, with multiplier \(\omega^{-1}\).
Distinct \(v\)'s in this interval yield distinct
indices. Any other term at that index has
\(de-N_s=v\bmod h\) and both sides are multiples
of eight. Thus
\[
 de=m_s+8hk,\qquad -729\le k\le1049 .
\]
These are exactly the same safe bounds as in
the [original sign calculation](quadratic_line_radius_wheel_trace.md),
since \(0<de<23X^2/16\) and \(0<m_s<X^2\).
All these products reduce to \(A^2+8hk\bmod P\).
The prescribed Legendre columns exclude a zero
at any offset. The two character bits therefore
agree precisely at \(k=0\). In particular the
test rejects every nonzero offset before any
possible cancellation between slope weights.
This repairs the loss of integer injectivity
when the trace period is shortened.

## Prescribing the coefficient at one center

Fix \(t=3,9,\ldots,16383\), hence \(N_t=1\bmod3\).
Seek \(v=pf^2-N_t\) with
\(p=p_1p_2,\ p_i=11\bmod24\) distinct primes
and \((p,f)=1\). Then
\[
            m_s=pf^2-XU^2(s^2-t^2).
\]
The [high-residue lemma](quadratic_line_radius_wheel_isolate.md)
gives a sufficient construction. Require
\(pf^2=1+2B\bmod8B,\ B=2^{136000000}\),
in one fixed root class of \(f\). All \(m_s\)
have this same low residue. Apart from at most
one \(f\) per slope, every nontrivial pair has
exactly one selected orientation. The trivial
pair contributes one. Since each \(p_i\) is
inert for the symbol of two, exactly half of
the divisors of \(pf^2\) are in the permitted
split classes. The number of unordered split
pairs is \(\tau(f^2)\), odd. At each other
slope require three distinct odd primes of
exact exponent one. Among each eight choices
of their allocation, the number of split divisors
is zero, four or eight. The number of split
pairs is therefore even. A failed extra unit
test on an inactive product removes it entirely.

### Supplying the auxiliary primes without a large progression theorem

For each \(s\ne t\), set
\(\Delta=2(s^2-t^2)\), a nonzero even integer
with \(|\Delta|<2^{29}\). We need three fresh
primes \(q>2^{20}\) outside the divisors of
\(ALu\) with \(\Delta\) a nonzero square
modulo \(q\). Choose them one at a time,
excluding previously chosen primes globally.
The forbidden set \(\mathcal F\) always has
fewer than \(2^{28}\) members. Counting every
prime through \(2^{20}\), the bit length of
\(A\), the bound \(Lu<\sqrt X\) and 24,573
auxiliaries suffices.

First, with base-two logarithms,
\[
 \sum_{q\in\mathcal F}\frac{\log_2 q}{q-1}<41.
\]
Take \(M=2^{40}\). For \(q\le M\), subtract
\(\sum_{j\ge1}\lfloor M/q^j\rfloor\) from
\(M/(q-1)\). Rounding the powers through \(M\)
costs at most 40 bits after multiplying by
\(\log_2 q\), and the remaining geometric tail
at most 80. Sum the integer part over the
forbidden primes using \(\log_2(M!)\le40M\).
For \(q>M\), use monotonicity to bound each
term by \(40/(M-1)\). The total is bounded by
\(40+2^{28}(120/M+40/(M-1))<41\).

Choose integers \(2^{63}\le z<2^{64}\) with
\(z=1\bmod|\Delta|\), giving at least \(2^{34}\)
choices. Each \(z^2-\Delta\) is prime to
\(2\Delta\) and is between \(2^{125}\) and
\(2^{128}\), including negative and square
\(\Delta\). For any prime divisor \(q\),
the two square roots are simple and lift
uniquely to higher powers. The progression
step is a unit there. At each power the average
number of hits per sample is at most
\(2/q^j+2/2^{34}\). Thus the average base-two
logarithm contributed by all forbidden primes,
with multiplicities, is less than
\[
       2\cdot41+2\cdot128\cdot2^{28}/2^{34}=86 .
\]
This is below 125, so some allowed prime
divides some value and satisfies the desired
square condition. It is below \(2^{128}\).
The argument can be repeated until all
\(3(8192-1)=24573\) primes have been chosen.
It is an existence proof, requiring no search
through the indicated large interval.

### Making the simultaneous square conditions compatible

Give each prime \(11\bmod24\) in
\((2^{25500},2^{25501}]\) the vector of its
Legendre signs at the 24,573 fresh primes and
the 889 primes of \(P\). There are at most
\(2^{25462}\) vectors. For \(Y=2^{25500}\)
the count of these primes exceeds
\[
 \frac{Y}{\log(2Y)}
  \left(\frac18-\frac{2/\log(2Y)+1/\log Y}{160}\right)
 >2^{25482}.
\]
This uses the two explicit theta bounds for
modulus 24 and natural logarithms.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Even excluding \(\mathcal F\), two distinct
primes have the same vector. Their product
\(p\) is a nonzero square at every needed
prime and is one modulo eight and three.
This use of two inert primes ensures the
desired parity even though their product is
a square at all the prescribed local places.

### One class for the free multiplier

Fix one solution of each congruence below.
The moduli are pairwise coprime.
\[
 \begin{array}{ll}
 pf^2=1+2B &\pmod{8B},\\
 pf^2=N_t &\pmod P,\\
 pf^2=N_t+3^r &\pmod{3^{r+1}},\\
 pf^2=XU^2(s^2-t^2) &\pmod q
        \quad(q\ \text{chosen for }s).
 \end{array}
\]
The first follows from the image of squaring
the odd dyadic units. At \(P\), \(N_t=A^2\)
is a unit square. At three, the right side is
one modulo three for \(r\ge1\). The last
right side is \(\Delta(2^{(a-1)/2}U)^2\),
a nonzero square by construction. The resulting
progression has step
\(J=8BP\,3^{r+1}\prod q\).
Only one power of each \(q\) is needed now.

The open interval
\[
   \sqrt{(N_t-X^2/2^{20})/p}<f<\sqrt{N_t/p}
\]
has length greater than
\(X/(2^{21}\sqrt p)>2^{a-25522}\) by
rationalizing. The ternary contribution is
\((16000001)\log_2 3<25359402\) bits at
the largest depth. The interval length in
CRT steps thus exceeds \(2^E\) with
\[
 E=a-25522-136000003-12645
             -128\cdot24573-25359402=1553501 .
\]
There are at least \(2^E\) integer lifts in
one consecutive stretch.

### Charging nonunits and repeated auxiliary factors

In a consecutive list of \(T\ge2^E\) lifts
sieve out at most one residue per forbidden
prime, now also including \(p_1,p_2\).
The primes 2, 3 and the divisors of \(P\)
already give units. Every other prime of
\(ALu\), either \(p_i\) and all small primes
through \(2^{20}\) coprime to \(J\) each
remove the unique class making \(f=0\)
there. For an auxiliary \(q\) remove the
unique class giving \(q^2\mid m_s\).
The coefficient \(2pf(J/q)\) for the lift
parameter after division by \(q\) is a unit.
All these sieve primes are distinct after
combining the gcd tests. Their number is
below \(2^{28}\).

For reuse below, the surviving density exceeds
\(2^{-29}\) in any interval of at least
\(2^{8000}\) lifts under the same size bound.
Order the \(k\) sieve primes increasingly,
so the \(i\)-th is at least \(i+1\). Their
survival product is at least \(1/(k+1)\ge2^{-28}\)
and the reciprocal sum is below 21. Apply the
Bonferroni lower sum through order 255. Relative
to the full interval, the next symmetric sum
is bounded by \(21^{256}/256!<2^{-500}\).
Every included squarefree divisor costs at most
one integer of interval error by CRT. Fewer than
\(2^{7500}\) terms suffice. This proves the
claimed density uniformly.

After charging at most 8,192 exceptional
multipliers the remaining different \(f\)'s
supply more than \(2^{1553000}\) coordinates.
This gives the stated count for every center
divisible by three, with independent choices
at different depths. The construction is for
a lower bound. Its very large prime lists and
CRT representatives are never materialized.

### Degree and the first level

The unique maximal proper subfield over \(F\)
has the basis powers with index divisible by
three. Hence any one of the stated coordinates
makes \(V_r\) have degree \(H\). A trace of
an element stays in the field it generates,
so the first image already implies degree at
least \(h/3\) for \(V\).

At level zero if \(3\nmid u\), choose instead
a center \(3\nmid t\) and \(v=-1\bmod3\),
so \(N_t+v=1\bmod3\). Slopes divisible by
three have \(m_s=0\bmod3\) and drop out.
This proves degree \(h\) there, with the
terminal-deletion shift using only \(3\nmid s\).
For \(3\mid u\), the two-prime construction
gives degree at least \(h/3\). The
[deliberately exceptional pair](quadratic_line_radius_wheel_plant.md)
below extends the degree conclusion to all
seeds and gives a larger support bound.

### Replay and limits

The [script](quadratic_line_radius_wheel_support.py)
runs with the [one-thread command](quadratic_line_supply.md).
Independent binary shift reduction checked the
tags. At positive depths the first 33 center
tags \(t=3\bmod6\) span the decoder space.
With the shift by the full XOR \(5408cd7b\)
in hexadecimal the first 32 suffice. At the
initial nonmultiple-of-three centers the first
34 suffice both with and without the shift
\(984fd854\). This holds for either cube root
by direct row and column elimination. The
27 signed differences included one square
and 12 negative values and produced 81 fresh
auxiliary primes after three entirely excluded
values.

On five eligible heights, the 20 positive-depth
classes gave 80 isolated coordinates, 2,396
selected pairs and 128 nonzero product lifts.
The omitted character broke 23 coordinates.
At level zero there were 20 coordinates and
805 selected pairs. Omitting the character broke
seven. On this branch omitting the unit test
at three changed every terminal-deleted word.
Removing the terminal pair shifted all 100
words as predicted. Both roots and the target
exponents were checked separately from these
toy controls. A prime-researcher independently
audited the prime supply, sieve, orientation,
degree and interval constants.

The M4 first pass used 1.87 CPU seconds, 1.91
wall seconds and 71,794,688 bytes peak RSS.
The expanded pass used 3.47 CPU seconds,
3.64 wall seconds and 72,695,808 bytes.
One bit per occupied index under just the
first bound takes more than \(2^{1552933}\)
years at 320 decimal GB/s. No discovery time
is charged for actually making that list.
The [budget](quadratic_line_radius.md) still
requires acquiring the answer implicitly in
17,950–20,120 seconds per batch after setup
allowances and both proof paths.
