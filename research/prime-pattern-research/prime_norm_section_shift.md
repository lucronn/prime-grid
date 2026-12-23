# Comparing two sections of the actual row parity

## Protocol · 2026-12-19

Test a table that reads the outer bits of the anchor and slope,
merges equivalent states and then processes the remaining bits.
Use the **final** parity of the positive \(4x^2+3y^2\) count
over the entire unguarded row. Cancellations within and between
slots count in full. Compare with the [periodic divisor test](prime_norm_ideal_period.md)
which concerns slotwise errors in a different law. Require a
positive lower bound on the fraction of common completions
giving opposite answers, even after giving each section a free
output complement. Test whether a fraction above .07 follows
from Dirichlet GRH without independence of the slots.

Use \(H=332192840=2k,\ X=2^H,\ K=2^{k+400},\ J=2^{k+368}\),
\(L=2^{21}\). Let \(a,b\) be independent uniform words below
\(K,J\) and \(\Delta=\Delta_0+b\). Put
\[
     N_i=A_0+m(a+i\Delta),\qquad 0\le i<L.
\]
Only the following properties of the unguarded construction are
needed. The prime divisors of \(m\) are exactly the primes
through \(2^{25}\), \(m<2^k\), each label is coprime to \(m\),
is 31 modulo 96 and lies between \(X/2^{27}\) and \(X\).
We use the actual interval of slopes and do not wrap either word.

For a reduced check take \(m=480,\ A_0=127,\ \Delta_0=9,\ L=4\),
anchor and slope widths 6 and 4. Compare every pair of contexts
for each allocation of three bits among the four ends. Test
prime labels by direct sieving and positive coordinates by exact
integer enumeration. Check the pointwise quadratic minorant
including zero shifts, all counts through 32, translated slots
and false marks. Independently regroup the weighted pair counts
by the first label and a clipped arithmetic progression of slopes,
with auxiliary primes 7 through 31. Require a counterexample to
dropping the clipping condition and to identifying every mark
with a prime. Recheck the full-size constants using rational
inequalities. The reduced instance checks the algebra and
indexing only.

## Opposite answers with the same middle bits

Fix any allocation of at most 128 bits among the high and low
ends of the two words. A context specifies these bits. Fix two
different contexts, then use the very same uniform middle bits
in both. Their labels differ by \(m h_i\) at slot \(i\), with
\(h_i=h+i t\) for the fixed differences of the words. At most
one \(h_i\) can be zero. Every \(|h_i|<K+LJ<2^{k+401}\).

For a slot with \(h_i\ne0\), use the first context as the source,
the second as the destination. Let \(I\) indicate primality at
the source slot, \(Y\) count primes in *both* contexts at all
indices \(j\ne i\), and
\[
 {\cal P}_i=\{r\text{ prime}: 2^{29}<r\le2^{96},\ r\nmid h_i\},
 \qquad D=\sum_{r\in{\cal P}_i}[r\mid N_i+mh_i],
 \qquad S=\sum_{r\in{\cal P}_i}\frac{1}{r-1}.
\]
A positive \(D\) forces the destination slot composite. The
pointwise minorant
\[
  12[I=1,\ D>0,\ Y=0]\ \ge
                 6ID(1-Y)-ID(D-1)                                  \tag{1}
\]
uses \(12-6D+D(D-1)=(D-3)(D-4)\ge0\) on integers. All events
on the left, over both directions and all eligible \(i\), are
disjoint. Each has exactly one prime among the two entire rows,
so their prime parities are opposite.

Write \(\rho_-=m/(\varphi(m)(H+1)\log2)\) and
\(\rho_+=m/(\varphi(m)(H-28)\log2)\). The
[Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
    L\rho_->.2806,\qquad L\rho_+<.2818,\qquad 1.18<S<1.20.
\]
Indeed, for \(R(y)=\prod_{p\le y}(1-1/p)^{-1}\), the sum
before removing primes dividing \(h_i\) lies between
\(\log(R(2^{96})/R(2^{29}))\) and this value plus
\(1/(2^{29}-1)\), by summing the differences from
\(\log(1+1/(r-1))\). The removal costs at most
\((k+401)/(29\cdot 2^{29})\).

### First-prime and cross-slot counts

Let \(K',J'\) count the completions of the anchor and slope
separately. Then \(K'J'\ge KJ/2^{128}\) and \(K'\ge K/2^{128}\).
At fixed slope, the anchor runs over \(K'\) consecutive terms
of a progression with step \(2^u\), where \(u\) is the number
of its fixed low bits. For one or two distinct primes from
\({\cal P}_i\) with product \(V\), requiring them to divide the
destination label changes the modulus for source primes from
\(m2^u\) to \(m2^u V\). The class is reduced because
\(N_i=-mh_i\bmod V\). Thus the main term gains the factor
\(1/\varphi(V)\) on common physical endpoints.

Use the [two-endpoint GRH estimate](quadratic_line_radius_strip_grh.md)
with error at most \(2^{k+29}\) per progression, valid here as
every modulus has fewer than \(k+400\) bits and the physical
endpoints are near the stated range. For instance take endpoints
one half below the first possible term and one half below the
next excluded term before imposing \(V\). The extra bit in the
rates covers the extension by one step, below \(2^{k+400}\).
Summing over at most \(2^{96}\) single and \(2^{192}\)
double choices gives
\[
 E[ID]\ge S\rho_- -2^{-147},\qquad
 E[ID]\le S\rho_+ +2^{-147},\qquad
 E[ID(D-1)]\le S^2\rho_+ +2^{-51}.                          \tag{2}
\]

For a second prime at any \(j\ne i\) in either context,
freeze \(z=a+i\Delta\). This also fixes \(I,D\). The remaining
slopes are an interval intersected with one residue class modulo
a power of two, or empty. Indeed \(a=z-i\Delta\) gives the
second interval and one linear congruence modulo \(2^u\).
At \(j\) the step in absolute value is \(m|j-i|\) times
that power of two. It has precisely the prime support of \(m\)
and the residue is reduced. For \(T_z\) possible slopes, the
prime count is at most \(T_z\rho_+ + 2^{k+29}\). The number
of \(z\) is below \(2K\), and \(D\le2^{96}\). Thus
\[
 E[IDY]\le 2(L-1)\big(\rho_+ E[ID] +2^{-114}\big),
 \qquad
 \frac{2K\,2^{96}2^{k+29}}{K'J'}\le 2^{-114}.                 \tag{3}
\]
This does not apply to the same slot in the other context,
which is why the witness \(D\) is necessary.

### From primes to the actual parity

Substitute (2) into (3) before bounding \(S\). In particular
the linear part retains the same \(S\) in both main terms.
Summing (1) in both directions gives a probability greater than
\[
 \left(1-\frac1L\right)
 \frac{6(1.18)(.2806-2(.2818)^2)-(1.20)^2(.2818)}{6}
     -2^{-28}>.0760654
\]
of different prime parities. The \(2^{-28}\) covers the summed
errors in (2) and (3).

By the [ordinary parity identity](prime_row_lambert.md), each
prime has an odd count and an odd composite count requires
\(pf^2,\ p\) prime, \(f>2^{25}\). At fixed slope, for
\(f\le2^{96}\) coprime to the wheel, count \(p\) over the
physical interval divided by \(f^2\). It has a single reduced
class modulo \(m2^u\). The upper density in the original anchor
is at most \(\rho_+(H-28)/((H-220)f^2)\) plus the same endpoint
error divided by \(K'\). For larger \(f\) use at most
\(K'/f^2+1\) possible anchors and \(f<2^k\).
The probability of any extra mark in one context is below
\[
 .2818\,\frac{H-28}{(H-220)2^{25}}
       + L(2^{-147}+2^{-96}+2^{-272}) < 10^{-8}.
\]
Hence the actual parity functions differ on **more than .076**
of common completions. The distance is also below .564 by
the sum of the two expected prime counts and both extra-mark
allowances. Complementing either output therefore preserves
the lower bound.

### Consequence for a table

Reading any 128 such outer bits first requires \(2^{128}\)
different exact residual functions, even allowing a separate
output complement per context. A table enumerating one bit
per function takes \(2^{125}\) bytes. With at most \(M\)
different residual functions up to complementation, the mean
error on uniform inputs is at least
\[
                  .038(1-M/2^{128}).
\]
In a bucket of size \(s\ge2\), orient all the target functions
to the common prediction. Sum the pairwise triangle inequality
to obtain total error at least \(.038s\). At most \(M\) contexts
lie in singleton buckets. Independent randomization preserves
the bound by conditioning on its coins. In particular, an
explicit table of at most \(2^{64}\) entries cannot fit the
first response within a .01 probability allowance by this
strategy. Ignoring a single outer bit already gives the .038
bound.

### Which errors lose an actual success?

Suppose only the first root question uses this table, before
seeing either later row. On yes, commit to the first row and
descend using exact parity queries. On no, abandon the first
row and use the same independent two-row fallback as the exact
protocol. Count successful **prime proposals** lost relative
to the exact policy, prior to the execution and proof charges.
The fallback succeeds with probability \(p>.345\) since either
its first row has a single prime and no false mark, or that
row is empty without false marks and the last row has a
single prime and no false mark. A singleton is located even
without the last root test. A clean empty row has probability
above .718, and a clean single-prime row has probability at
least \(.2806-.2818^2-10^{-8}-2^{-28}>.201\). The single-prime
bound uses \(Z-Z(Z-1)\) for \(Z\) prime slots, applying the
same fixed-slope and clipped cross-slot estimates with weight
one. Also \(p<.564\) by the two prime means.

Take two contexts assigned to the same function. With the
same output orientation, on the event from (1) in either
direction with no false marks, one row has a unique prime,
the other is empty. If the common decision is yes, the empty
context loses a success with probability \(p\). If it is no,
the unique-prime context loses one with probability \(1-p\).
With opposite orientations use instead the event that both
rows are empty with no false marks, of probability above .436.
One of them must answer yes. Thus each pair's sum of lost
success probabilities is greater than \(.076\cdot.345\).
The same bucket calculation gives a loss of at least
\[
                 .01311(1-M/2^{128})
\]
of the original probability space. Gains on other inputs could
offset these losses. This prices the debit in a comparison
that only transfers previously guaranteed successes.

This is a width bound for explicitly tabulating sections of
the root parity. A symbolic program can carry the 128 bits
directly or interleave the middle bits. The argument does
not price such a program, nor does every incorrect root answer
imply a failed prime proposal.

## Replay

Run `python3 -B prime_norm_section_shift.py`. The
[integer replay](prime_norm_section_shift.py) passed 560 context
pairs, 71,680 common completions, 224 zero shifts, 2,016
weighted cross-slot comparisons and 17,303 explicit slope
clips. Omitting clipping admits 83,026 extra slope visits.
There were 36,162 opposite toy parities and 12,701 source
parities differing from prime parity, counting repeated uses
of the same toy rows. The disjoint-event bound held on every
comparison. Rational bounds give .07606543360 before charging
extra marks, below \(8.399\cdot10^{-9}\) per context. The
single M4 run took .13 CPU seconds, .14 wall seconds and
17,170,432 bytes peak RSS. No full-size query was evaluated.

