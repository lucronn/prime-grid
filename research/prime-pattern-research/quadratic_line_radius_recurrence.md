# Can a recurrence evaluate the trace without building the table?

## Protocol · 2026-12-18

Keep the [complete radius](quadratic_line_radius.md)
and the [exact trace](quadratic_line_radius_jet.md).
Consider the actual 32-bit answer \(W(i)\) as a
function of the index \(0\le i<2^I,\ I=82292722\).
Test a constant-coefficient linear recurrence over
a binary extension field, allowing arbitrary initial
values, repeated roots and a zero eigenvalue. Count
the recurrence dimension, any transient and the
amount of stream for which it is correct. Use the
same tests for sums of traces of exponential terms.

* Force zeros on an arithmetic progression by assigning
  a different prime \(p=7\bmod8\) to each positive
  slope \(t<2^{14}\), with valuation exactly one in
  the norm. Form many overlapping prime groups and
  test whether each forces a distinct frequency
  variation. Target a dimension above \(2^{81000000}\)
  when the stream has a nonzero answer outside the
  initial transient. Include the effect of cancellation
  in the whole word, even at repeated root periods,
  and arbitrary arithmetic subsequences.
* Try using both simple roots at each prime to
  improve a two-choice count to three. Check whether
  only a small Hankel matrix rank is needed for the
  query even if the entire forward recurrence is
  long. Use the previously stated batch mean only
  to certify a nontrivial output. Separate a valid
  finite implication from any density assumption.
  Test if a factored arithmetic rule can still be
  simple under this lower bound.
* On \(k=3,\ldots,8,\ L=1,7\), use available
  primes \(7\bmod8\) through 127 outside \(AL\)
  and odd slopes through 15. Test simple roots,
  their lifts, the forced zeros and the CRT for
  several slopes. In small fields check tensor
  cancellation and support bounds on coprime
  periods 3 and 5, including a binary phase.
  Exhaust small recurrence and Hankel examples
  over the binary field. Require failures allowing
  a zero-eigenvalue transient or a repeated group.
  Compare with an ordinary modular filter.
  Use one low-priority CPU thread and small integers
  only. No large candidate powers or fresh labels.

## Statement for a finite stream

Write \(J=2^I,\ I=82292722,\ n=8192\).
For a seed \(i\), the [shared trace](quadratic_line_radius_jet.md)
is the word
\[
 W(i)=\sum_{t=1,3,\dots,16383}\alpha^{t^2}
       [q^{N_t(i)}]\Delta(q)^9,\qquad
 N_t(i)=A^2-XL^2t^2(u_0+2i)^2 .
\]
Take any arithmetic progression of distinct seeds
\(i=i_0+\delta l,\ 0\le l<B\), all in \([0,J)\),
including a negative step. Consider the stream on
this progression over a characteristic-two field.
One may also use any fixed encoding of the answers
sending zero to zero. A homogeneous linear recurrence
of order \(d\ge1\) predicts every term from the
preceding \(d\) terms with fixed coefficients.

**Finite implication.** If
\[
                d\le B/2^{540673},
\]
such a stream satisfying the recurrence must vanish
from term \(d\) to the end. If the recurrence has
invertible transition it must vanish everywhere.
The conclusion also holds for a time-independent
linear state space of dimension \(d\) with linear
output, by Cayley–Hamilton. This implication uses
only the forced zeros of the answer. It allows
arbitrary initial values and does not assume a
distribution of primes.

For the full stream either the order exceeds
\(2^{81752049}\) or nonzero answers are confined to
the first \(2^{81752049}\) inputs. Even the chance
of drawing one such input among 1,024 batches is
at most \(2^{-540663}\). Under the [batch mean
assumption](quadratic_line_radius.md), a nonzero
word is necessary for the .50539735 success result,
so the latter case is excluded. The same reasoning
applies to the actual output after all point and
field cancellations.

### Constructing the zero progressions

Take primes \(p=7\bmod8\) in \((2^{30},2^{33}]\)
outside the divisors of \(A\delta\). There are
more than 73 million available. Indeed the
[small-range theta estimate](https://arxiv.org/pdf/1802.00085#page=8)
used in the [split mass calculation](quadratic_line_triple_sum.md)
gives the lower bound
\[
 \frac{(2^{33}-2^{30})/4-2.072(2^{33/2}+2^{15})}
            {33\log2}
             -\frac{166096417+I}{30}>73857286.
\]
The last term covers the absolute step and
\(A<2^{166096417}\). Fix \(P=54000000\) of these
primes. No prime divides \(2KLt\) since \(K\)
is dyadic, \(L\) uses primes through \(2^{20}\)
and \(t<2^{14}\).

For any one prime and slope there are two distinct
simple roots in \(l\bmod p\) of \(N_t(i_0+\delta l)\),
since \(X=2K^2\) and two is a square. At each
choose any of the \(p-1\) lifts modulo \(p^2\)
at which the valuation is one. The two chosen
classes differ by a unit modulo \(p^2\). At either
class there is no integral point
\(x^2+8y^2=N_t\), since minus eight is a nonsquare
and divisibility by \(p\) would force both
coordinates divisible by \(p\).

Take **any** \(n\)-element subset \(S\) of the
pool, assigning its primes bijectively to slopes.
For each of the two choices at each prime, CRT
gives a class \(a\bmod g_S\), where
\[
               g_S=\prod_{p\in S}p^2<2^{540672}.
\]
Every slope vanishes there. The argument works
with all \(2^n\) combinations, although no such
list is constructed at target size.

### Forcing distinct frequencies

Extend a proposed recurrence by its coefficients
to an infinite sequence. For each chosen progression
the finite interval \([d,B)\) contains at least
\(d\) consecutive samples of that progression.
Indeed \(B\ge 2^{540673}d\) and \(g_S<2^{540672}\).
They are zero. By Cayley–Hamilton for the \(g_S\)-th
power of the transition, that subsequence continues
to be zero indefinitely.

Over the algebraic closure split the transition
into generalized eigenspaces. Zero eigenvalues
disappear by time \(d\). On every remaining
block the nilpotent part of \(1+\text{nilpotent}\)
vanishes on raising to a power of two \(D\ge d\).
Thus at \(l\ge d\) the extension has the form
\[
             \sum_{\lambda\ne0} c_\lambda(l\bmod D)\lambda^l
\]
with at most \(d\) distinct frequencies. This is
why odd steps and an explicit treatment of the
initial transient are needed. If the tail is
nonzero, fix a phase \(h\bmod D\) with nonempty
support \(\Lambda=\{\lambda:c_\lambda(h)\ne0\}\).

For each of the chosen residue combinations
take \(b\ge d\) with \(b=h\bmod D,\ b=a\bmod g_S\).
On \(b+Dg_S j\) the values vanish for all \(j\ge0\).
The Vandermonde matrix in the distinct
\(\lambda^{Dg_S}\) is invertible. Raising to \(D\)
is injective, so within each fiber of \(\lambda^{g_S}\)
one has
\[
              \sum_\lambda c_\lambda(h)\lambda^b=0 .
\]

Fix one coset of the roots of unity of order dividing
\(\prod_{p\text{ in pool}}p^2\) meeting \(\Lambda\).
Write its elements as a common base times
\(\prod_p \xi_p,\ \xi_p^{p^2}=1\), uniquely since
the orders are coprime. A fiber for \(S\) fixes
all coordinates outside \(S\). Divide out the common
base and those fixed coordinates in each equation.
The remaining equations have entries
\(\prod_{p\in S}\xi_p^{a_p^\pm}\), a tensor product
of two-row evaluation matrices.

If each of the \(n\) coordinates in a nonempty
fiber had at most two values, each such matrix
would have full column rank. For two different
values the determinant is nonzero because their
ratio cannot have order dividing \(a_p^+-a_p^-\),
a unit modulo \(p^2\). Their tensor product is
also injective. Filling missing combinations
with zero coefficients then contradicts the
nonempty fiber.

Start in the chosen coset and successively fix
coordinates. While at least \(n\) remain, some
remaining coordinate has at least three values.
Otherwise take any \(n\) remaining coordinates
and fix the others at one occupied point, giving
a forbidden fiber. Split on that coordinate and
repeat in every child. Hence
\[
     |\Lambda|\ge3^{P-n+1}>2^{82292722}\ge d .
\]
This contradiction proves the implication. The
overlapping-subset refinement and two-choice tensor
proof came from an independent prime-researcher.
Using disjoint subsets instead would require many
more primes.

### Hankel rank, traces and imperfect agreement

Let \(B=J/2\) and form the Hankel matrix
\((W(a+b))_{0\le a,b<B}\). If its rank is at
most \(d=B/2^{540673}=2^{81752048}\), the first
dependent column among the first \(d+1\) gives a
recurrence valid on the first \(B\) terms, or an
all-zero first column. Apply the same reasoning
with the order of both axes reversed. The finite
implication leaves at most \(2d+1\) possibly
nonzero entries of the **stream**, including
the last index \(J-1\) omitted by this matrix.
Under the batch mean assumption this is impossible.
Thus the actual Hankel rank exceeds \(2^{81752048}\).
This bound also applies to the dimension in any
sum of separated functions of the two addends.

For instance a sum of trace terms
\(\operatorname{Tr}_{E/F}(c\lambda^i)\) with
\(\lambda\ne0\) gives an invertible realization
of dimension at most the sum of the extension
degrees. The bound concerns powers of the **seed**
in a fixed recurrence. The exact trace of a fixed
polynomial over a cycle whose order varies with
\(u\) need not have such a representation.

For an approximate recurrence with a nonzero tail,
at least one of the specified progression classes
must have no run of \(d\) consecutive predicted
zeros in the tail. Otherwise an infinite zero
tail along every chosen class would give the
same contradiction. The number of wrong positions
is therefore at least
\(\lfloor(B-d)/(2^{540672}d)\rfloor\) on a
length-\(B\) stream. This may be a very small
fraction and does not by itself price a heuristic.

As an explicit scope check, consider
\([\,\gcd(N_1,\prod_{p\text{ in pool}}p)=1\,]\).
It is zero on every specified progression, yet at
most \(2P/2^{30}+2P/J<.101\) of the full inputs
are excluded by a union bound. The same recurrence
lower bound holds even though one supplied product
and a gcd evaluate the predicate. Forming and storing
that product still costs work. This example shows
the distinction between an explicit linear stream
and an arithmetic circuit.

## Replay and price

The [checks](quadratic_line_radius_recurrence.py)
covered 652 prime and slope combinations, 86,952
root lifts, 302 positive forced-zero labels and
33,024 CRT divisibilities over 1,536 joint classes.
All 109 two-column tests passed. For the period-15
controls there were 210 nonempty binary streams
with two zero classes at both periods three and five.
The minimum frequency support was 12 against a
lower bound of nine. Requiring only the four joint
classes left 2,047 nonempty streams. Every support
varied over at least three values on one coordinate.
Repeating the same period-three constraint twice
only requires three frequencies in the planted
example.

The first run used .39 CPU seconds and failed a
toy phase check. Inserting zeros at odd positions
maps an old class \(a\) to \(2a\) on the doubled
period. Omitting the factor of two failed 272 tests.
All 1,364 binary recurrences of orders one through
five passed 4,091 zero continuations. There were
129 nonzero transient examples. All 1,024 singular
binary Hankel cases of side six had the claimed
initial dependence.

The final M4 run in the [one-thread environment](quadratic_line_supply.md)
used .43 CPU seconds, .46 wall seconds and 59,916,288
bytes peak RSS. The prime pool, subsets and target
matrices were counted symbolically. Even a single
streamed bit per Hankel dimension at 320 GB/s takes
over \(2^{81751981}\) years on the conditional
nonzero population. The [per-batch allowance](quadratic_line_radius.md)
is 17,950–20,120 seconds after the generation,
reserve, proof and independent replay charges.
This leaves an implicit nonlinear trace or a
priced approximation as distinct possibilities.
