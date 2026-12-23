# Lower bounds for the even carry on actual sparse squares

## Protocol · December 21, 2026

The [even basis](gfn_carry_even.md) leaves a five-word
predecessor message p and a subsequent one-word shuffle
of h in the [cooperative rows](gfn_skip_scale_rows.cuh).
Test two further shortcuts against the same guarded carry.
Can four 32-bit words suffice if the true h is free?
Can the recipient compute the output with one round of
arbitrarily long messages from its immediate predecessor?
Allow unrestricted arithmetic at both ends. Use the local
six u and five t words *after* root multiplication, the two
diagonal inputs and fixed draws as the observations. Require
the current digit output, including its parity, for every
guarded integer square. Additional data from other lanes,
raw aliases before root multiplication, rereads of the
input digits, re-encoding the output and candidate-specific
promises require separate analysis.

* At length \(2^{21}\) use ordinary digit polynomials
  \((r,s,z,y,x,0,b)\). Force the evaluation at C to vanish
  modulo S by choosing the low pair. Use the next pair
  \(y,x\) to prescribe the first-group inverse at coordinate
  eight. Bound the number of coincident outputs and observed
  words for the zero inverse using a gcd sum over b and b′.
  Retire four words only if more than \(2^{128}\) distinct
  outputs are needed even fixing the second correction. Allow
  every signed three-quarter alias. Check both multipliers
  and the full base strip. Check the collision inequality
  directly on miniature intervals, including a nonunit control.
* For the one-round test force the inverse at eight to lie
  near a quarter-bin threshold. Require unique signed u and t
  at coordinates eight and nine, identical observations there
  across two actual squares, yet different outputs at nine.
  Search at most 20,000 successive b from below the radix on
  each of the strip endpoints, then on both timing radices,
  for multipliers one and three. Reject a witness if it needs
  a near tie within the full projection error or if a coefficient
  breaches the guard. Compare the integer oracle with the
  fixed-point lift. Include separate wrap and sign controls.
* Charge no speedup from a lower bound. Assess the relevance
  to the [packed pipeline](gfn_skip_bank_critical.md), including
  its column bottleneck, before proposing more experiments.
  Use one low-priority M4 thread. No GPU, cloud or candidate
  powering.

## Five words are necessary on this interface

Let \(H=C-X\) with \(X^n=-1\). Use the
[existing scale](gfn_skip_scale_split.md#scaled-invariant)
and the even basis. For the input polynomial Z defined above,
write \(c=Z^2\), \(k=\sum_{j<6}2(S/q_j)u_j\) and
\(d=(c-Hk)/S\). The output is \(e=ad-Hh\) where h
uses the specified dither. These are genuine signed squares,
with every digit bounded by C. We have
\(|c_j|\le7C^2<.995ST\). A legal input residue is always
obtained by removing the invertible scale S from \(Z(C)\).
This is a statement about the arithmetic interface. These
are not presumed to occur in the campaign's fixed trajectories.

For any desired residue mod S one can choose a pair
\(r+Cs\) within the digit bounds by centering mod S and
rounding its quotient by C, since \(S<C^2/4\). Choose
\(b\in[C/2,C]\) coprime to T and \(z\in[-C,C]\). Fix
\(y+Cx\equiv-C^3b/2\bmod S\) by the same rule and choose
the low pair to force \(Z(C)=0\bmod S\). Then
\((H^{-1}c)_{n-1}=c(C)/(C^n+1)=0\bmod S\). Running the
recurrence backwards yields

\[
 (H^{-1}c)_8\equiv -(2by+2Cbx+C^3 b^2)=0\bmod S,
 \qquad c_8=2bz+x^2 .
\]

All six u words at eight vanish even with the full signed
three-quarter cap. Fix the table to \(U=32770/65536\)
on the two relevant coordinates. From \(|k_j|\le9S\)
and the [projection error](gfn_carry_even.py), each h is
the floor of \(1/2-ak_j/S+\delta_j\), with

\[
 |\delta_j|\le 2/65536+21 C/S+27/C+4.907\cdot10^{-8}
 < .0005 .
\]

Thus \(h_8=0\), \(|h_7|\le9a\) and
\(|e_8-a c_8/S|\le .5005\). The last inequality follows
from \(e_8=a(c_8+k_7)/S+h_7\). For a collision on both
the output and the five t residues, \(c_8-c'_8=jT\)
with \(|j|\le1.001S/(aT)\). Fix b and b′. With
\(g=\gcd(b,b')\) the equation

\[
 2bz-2b'z'=jT+x'^2-x^2
\]

determines j modulo \(2g\) as T is odd and both b's
are coprime to T. For each such j, the solutions step
by \(b'/g\) in z, allowing at most \(1+4g\) choices.
This gives at most
\((1+1.001S/(aTg))(1+4g)\) ordered pairs per b,b′.
The sum of g over the interval is at most
\(\sum_{d\le C} d\lfloor C/d\rfloor^2\le C^2(1+\log C)
<112 C^2\) by including each gcd among its divisors.
Using at most \((C/2+1)^2\) choices of b,b′ and \(g\ge1\),
the collision count is below \(1.26 C^2S/(aT)\).

There are at least \(.999999 C^2\) inputs after excluding
the five possible divisibilities of b. By Cauchy–Schwarz,
the number of distinct pairs (t residues, output) is at
least the input count squared divided by the collision bound.
Replacing the residues by actual signed words can only
increase this joint count. There are fewer than
\(7.60T\) possible signed t vectors since the bound is
\(\prod_{j\ge6}(2\lfloor3q_j/4\rfloor+1)\). The two parity
inputs have only two configurations, as one digit is zero.
Give the receiver the true \(h_7\) for free, with at most
\(18a+1\) possibilities. Some fixed local observation and
free correction therefore require at least

\[
 \frac{.999999^2\,a C^2}{1.26 S\cdot7.60\cdot 2(18a+1)}
\]

distinct incoming messages. All distinct e digits differ
in at least one field since \(ST>2C\). The base-two
logarithm of the bound exceeds **128.1076 / 128.1591**
for multipliers one and three respectively. Five full
32-bit slots are minimal with this worst-case, fixed-width,
per-coordinate exchange. Packing across lanes, a general
extra side channel in place of the true h and alternative
output conventions fall outside the bound.

## One round cannot convey the correction

At eight prescribe \(k=2(S/q_0)u_0\), with \(u_0\) the
nearest integer to \(q_0(16386/65536)/(2a)\) and all
other first-group words zero. Vary \(b=C-j\) with
\(\gcd(b,ST)=1\). Set
\(y+Cx\equiv-(k+C^3 b^2)/(2b)\bmod S\). Choose the
extreme z in both directions solving \(2bz+x^2=0\bmod T\).
For each choose the low pair as before. At eight, the
two inputs have the same u and zero t. At nine, the
inverse is \(-(2bx+C^2b^2)\bmod S\) and the coefficient
is \(2by\), independent of z. Keep the first b for
which every u and t at both coordinates is strictly
inside a quarter of its field. No legal signed alias
can then distinguish the inputs.

Use the threshold \(16386/65536\) at eight and the near-half
draw at nine. The changing term \(2abz/(SC)\) puts the two
floors at eight on opposite sides of an integer, while
the data needed for \(h_9,d_9\) are identical. The outputs
at nine differ by one. To test the wrap, shift the input by
\(n/2-4\) powers of X. This shifts the square by \(n-8\).
Degree seven moves to \(n-1\), and degrees eight and nine
move to zero and one with a sign change. Complement the
two draws. Both outputs negate and the distinction survives.

The [integer and fixed-point replay](gfn_carry_exchange.py)
found the first acceptable distances from C at 750 / 10,824
on the small endpoint, 551 / 258 at the large endpoint,
396 / 3,760 on shift one and 4,935 / 248 on shift four.
All **16 pairs** across the signs, multipliers and bases
gave identical observations at two successive sites and
different resulting parities and outputs at the latter.
The minimum distance to a floor boundary was
\(5.513084\cdot10^{-7}\). Reversing the incoming sign
at the first site broke the integer division and the
fixed-point result in all 32 instances. A single round
of immediate-predecessor messages of any size would give
the same output in each pair. A message reaching two
positions back, or a different input interface, could
escape this obstruction.

## Cost and reproduction

Run the following from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_exchange.py
~~~

The replay also checked 3,549 miniature gcd bounds and
found 158 violations of the count when the gcd and T
shared a divisor. One M4 thread used 2.50 CPU seconds,
2.52 elapsed and 20,561,920 bytes peak. The initial
arithmetic probe used .02 CPU seconds, .03 elapsed and
18,759,680 bytes peak. No GPU or cloud use.

The [packed comparison](gfn_skip_bank_critical.md#sensitivity)
has zero peak-load improvement across 352 supports even
with a further 5% carry reduction at the fixed visit prices.
Credit **0% time saving, 1×**. Keep the [full cost and
proof assumptions](gfn_skip_bank.md#discovery-cost) including
the screened supply, independent powers and recovery.
These tests use no labels or ranking. A more promising
test changes both column paths. Assess grouping complementary
half-rows in one carry block and shifting the full first
forward and last inverse sums into those rows. Require
the extra cross-warp exchanges, storage and barriers to
fit the occupancy and improve aggregate work and matched
placement before considering a timing run.
