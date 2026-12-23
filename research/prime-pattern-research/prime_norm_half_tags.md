# Short recurrences for fixed address words

## Protocol · 2026-12-19

Use the [two-word scheme](prime_norm_half_words.md) on the
same labels and costs. Change the bijection between slots
and 22-bit addresses. Test two choices using the earlier
[power tags](quadratic_line_radius_short_word.md).

1. Keep row identifiers. In the reverse order of the
   \(n=2^w\) actual slots put zero then the \(n-1\)
   consecutive nonzero powers of a generator in a binary
   field of dimension \(w\). Check the same probabilities.
   Seek the least homogeneous recurrence order over the
   binary field shared by all output bits and valid on
   just the required finite interval. The independent
   prime-researcher audit predicts \(w+1\) for the low
   bits and \(w+2\) with a nonzero constant row prefix
   for \(w\ge3\). Test all permutations through width
   eight and include a small-width exception.
2. Drop the row prefix and take consecutive disjoint
   pieces of one complete 22-bit power list with an
   initial zero. Each row then needs just one geometric
   coefficient in the same field. Charge loss of the
   guarantee that different row codes XOR to a third
   row. For \(k\) singleton rows, fix \(k-1\) slots
   and vary the remaining slot to bound the number
   of XORs pointing back into an occupied row.
   Check the new credit at TF26–32 and without a check.
   Include the parity control. Charge preparation,
   decoding, all row reads and a single proof and replay.
   Compare the scalar order in slot units with the
   order in Euler degrees and with a direct scan. Grant
   no one-year credit unless the entire acquisition fits.

Exhaust all XORs on groups of four rows of four positions
for contiguous and interleaved powers, including a
back-reference to an occupied row. Compare finite
geometric and direct norm answers on the 16 rows from
the previous replay. Check the required field periods
at \(w=17,\ldots,22\) by polynomial identities and
prime divisors of \(2^w-1\) with tiny integers.
No physical labels or full-size address table.

## A single geometric coefficient per row

Take eight independent rows per group, \(n=2^{19}\)
slots per row, both groups on the [same fixed wheel](prime_norm_half_words.md).
Let \(G\) be the binary field of dimension 22 and
\(\gamma\) a generator of its nonzero elements. In
each group number the rows from zero. Address slot
\(i\) in row \(r\) by the element at index
\(j=rn+n-1-i\) in the list
\[
                0,1,\gamma,\ldots,\gamma^{2^{22}-2}.
\]
Each address occurs exactly once per group. A table
of 32-bit positions indexed by the field element
takes 16 MiB, shared across both groups. It can be
built by \(2^{22}-2\) shift and conditional reduction
steps, followed by at most two lookups for decoding.
This cost is included in the remaining acquisition
allowance.

Write \(E(z)=\prod_{j\ge1}(1+z^j)\),
\(T=z^{s/24}\) for this row's step \(s\), and
\(I=(N_{n-1}-7)/24\). Its contribution to the word
is the following **one field coefficient** per row
\[
 \begin{cases}
 [z^I]\,T E(z)^7/(1+\gamma T),&r=0,\\
 \gamma^{rn-1}[z^I]\,E(z)^7/(1+\gamma T),&r>0 .
 \end{cases}
\]
Indeed the row anchor lies below its step, so only
the first \(n\) terms of the geometric expansion
can contribute. The factor \(T\) removes just the
zero-address endpoint and shifts the other weights.
XOR the eight contributions in each group. Use A
unless zero or publicly struck at TF28, then use B.
There are no changes to the raw prime supply, slope
sampling or proof eligibility. The resulting net lower
bound under Dirichlet GRH is **.5020640268** conditional
on obtaining the words within the budget.

### Arbitrary bijections

For a single specified slot, summing the pair bounds
over its companions shows that the chance of its being
the only prime in its row is at least \(p/n\), using
the [previous notation](prime_norm_half_words.md).
This bound needs no uniformity of singleton positions.
The no-check credit is valid for every bijection.
To add public-hit credit, choose \(k\ge2\) ordered
slots in distinct A rows. For a designated member fix
all slots except another member. Its possible positions
range over \(n(h-k+1)\) distinct addresses. The XOR is
injective in this choice, so at most \(n\) choices
point into the designated member's row. By a union
bound the fraction pointing outside the occupied rows
is at least
\[
                   f_k=\max(0,1-k/(h-k+1)).
\]
Dividing by \(k!\) preserves the fraction for unordered
tuples. For each good tuple the predicted row is
independent of the occupied rows. Give credit for a
public hit in this empty row and a singleton in B.
The extra gross credit over the original no-check
floor is at least
\[
 hp(1-v)^{h-1}d\sum_{k=2}^{h-1}\binom hk f_k p^k(1-v)^{h-k-1}.
\]
Here \(d\) is the [empty-row strike lower bound](prime_norm_half_words.md)
and \(1-v\) individually bounds each empty probability
from below. The first word chosen at zero already falls
back to B. Requiring a strike in this case is conservative.

At \(h=8\) the coefficients \(\binom hk f_k\) are
20, 28 and 14 at weights 2, 3 and 4, zero thereafter.
The independent prime-researcher audit recovered the
TF28 quantities \(\sigma=.894091893828\),
\(d=.097814936449\), base .500057815738 and gain
.002006211063. At TF27 the total is .501435207147.
Using \(h=16\) with TF27 gives .5027563375 and
\(h=32\) with TF26 gives .5021349845. For the extra
parity-bit control \(h=4\) already suffices at .5054513668
without public checks, requiring the four A parity
contributions as well as the eight field coefficients.

## Preserving the row prefix

To retain the stronger .5026568175 bound at eight rows,
use \(w=\log_2 n=19\), and keep the three-bit row prefix.
In reverse slot order append first zero, then the
\(2^w-1\) powers in the field of dimension \(w\).
Every change to the slot numbering is bijective.
The same-row displacement used in the previous proof
still has no fixed point for a nonzero XOR shift.
The low-bit generating function in the slot variable is
\(T/(1+\gamma T)\) with the new generator. The fixed
row word \(R\) has generating function \(R/(1+T)\).
Thus each nonzero row identifier needs one additional
ordinary row parity, shared by all bits of the prefix.

### Minimum finite recurrence order

Measure a recurrence by its order \(b\) in **slot units**.
The vector sequence \(v_i\) must satisfy
\(v_i=\sum_{j=1}^b c_jv_{i-j}\) for \(b\le i<n\),
with binary scalars common to every output bit.
Equivalently use a scalar denominator with constant
one and degree at most \(b\), and vector numerator
of degree less than \(b\), matching through \(T^{n-1}\).
A zero final lag is allowed. For the natural address
order the bit \(j\) has denominator
\((1+T)^{1+2^j}\). This gives order \(n/2+1\).
The leading slot bit is \(n/2\) ones then \(n/2\)
zeros. At order \(n/2\) the successive zero constraints
force every lag coefficient to vanish, starting from
the last lag. A lower bit still has a one in the second
half for \(w\ge2\). This proves the natural order.

For the power ordering, multiply the low-bit series by
\(\prod_{j=0}^{w-1}(1+\gamma^{2^j} T)\). This is a
binary polynomial of degree \(w\) by Frobenius symmetry,
with vector numerator of degree at most \(w\).
The nonzero prefix adds one to both degrees. The orders
are at most \(w+1\) and \(w+2\) respectively.

These two orders are minimal among **all** permutations
of the slot addresses for \(w\ge2\) without a prefix
and \(w\ge3\) with a nonzero fixed prefix. The following
short proof uses the independent audit. The span has
dimension \(l=w\) or \(l=w+1\), respectively. Any
order at most \(l\) forces the first \(l\) vectors to
be a basis. The linear map \(F\) shifting these basis
terms to their successors then shifts the entire list
by the recurrence. The XOR of all vectors is zero
for \(w\ge2\). Applying \(F\) to that sum forces the
last vector to map back to the first. A cycle containing
zero is impossible for a linear map on more than one
point. For nonzero prefix \(F\) has exact order \(2^w\)
on the span. In characteristic two
\((F-I)^{2^w}=0\), so \((F-I)^l=0\) by dimension.
Consequently \(F^{2^{\lceil\log_2 l\rceil}}=I\),
a contradiction for \(w\ge3\). At \(w=2\) the nonzero
prefix minimum is three.

### Size and limits

For eight rows the common binary slot recurrence
falls from **262,145 to 21** with a nonzero prefix.
In the Euler variable successive weights are separated
by \(g=s/24\). Inserting \(g-1\) zeros between weights
gives order at least \(g(b-1)+1\) for slot minimum
\(b\). Otherwise take coefficient constraints at
multiples of \(g\) from \(g(b-1)\) onward. Only the
lags divisible by \(g\) remain, giving a slot recurrence
of order at most \(b-1\). Substituting \(T=z^g\) in
the low-degree power masks attains this bound since
both numerator and denominator have degree at most
\(b-1\) before substitution. In physical rows
\(s>X/2^{26}\) for \(X=2^{332192840}\).
A dense recurrence in Euler degrees therefore still
has more than \(2^{332192809}\) coordinates. This
argument prices explicit dense expansion. It does
not bound arbitrary sparse coefficient algorithms.

The TF28 allowance in the [two-word schedule](prime_norm_half_words.md)
includes a primary, signed replay, 75 days reserve and
all public work. The remaining 16,181,565–17,718,301
seconds give **11.71–12.82 days per row** for the
16 field coefficients if shared costs are negligible.
Computing each of 22 coordinates separately would
leave 12.77–13.98 hours per coordinate. A full pass
over the 8,388,608 raw positions leaves 1.93–2.11
seconds per position for all remaining work. Even one
[direct half-divisor sweep](prime_norm_half.md) exceeds
\(2^{166096331}\) years on the one-bit traffic model.
A short mask alone supplies no measured improvement
in prime discovery time.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_tags.py
~~~

The [replay](prime_norm_half_tags.py) verified the
permutation minima through eight positions. It also
checked finite orders at widths 8 through 256 and
after inserting gaps of two and five. The binary
polynomial encodings in dimensions 17 through 22
were 131081, 262183, 524327, 1048585, 2097157 and
4194307. In each quotient the residue of the variable
has order \(2^w-1\) by checking that power and the
exponents divided by each distinct prime divisor.
This visits all nonzero elements, proving the field
and period claims together.

Both layouts on four rows of four labels gave 42
of 96 cross-row pairs projecting outside and 72 of
256 cross-row triples. All 131,072 binary masks were
decoded, with 105 two-mark errors on each layout.
Both geometric filters agreed with the independent
positive norm sums on all 16 toy rows, including
seven cases with a marked zero-address endpoint.
The check used .40 M4 CPU seconds, .42 wall seconds
and 35,504,128 bytes peak RSS. There was no fitting,
GPU, cloud or physical-size primality work.
