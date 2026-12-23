# An upper square for whole public records through TF44

## Protocol · 2026-12-19

Extend the [full-record limit](prime_norm_half_transcript.md)
to \(B=44\) by using only upper bounds on the joint law.
Charge all three rows against independent ideal CRT records,
including non-target rows with a whole-row strike. On empty
reports, square a truncated expansion in centered hit
indicators. Cut the prime products at 52,000,000 bits
for the retained nonempty reports in each row and for
each of the two expansion supports. Bound rare records
and missing squared mass by fourth moments. Test \(B=43\)
and 45 as controls. Reject if any tail, absolute error,
arithmetic or conditioning loss defeats the half-odds
obstruction at 44. Preliminary scalar estimates suggest
an upper below .496 at TF44.

Check the exact upper square, sign, orthogonality, absolute
error sum, moment and optimum within its linear span on
all subsets of primes 5, 7, 11, 13 at width four. Use the
raw and the prime-conditioned column, all integer bit
limits zero through 13 and nonuniform hit weights. Check
what happens without squaring or without renormalizing.
Verify actual clipped-slope and rectangular expansions
on miniature width-four labels \(31+12(a+i\Delta)\),
\(0\le a<83,\ 9\le\Delta<46\) and the first three primes.
Use the original 21 answers and one final guess with no
other private information. Grant public reports for free,
requiring no new physical search or data training.

## Upper probability

Giving the selector all strike reports through \(2^{44}\)
on all three rows still leaves a **.495368 upper bound**
for one final proposal with 21 other bits. Through \(2^{43}\)
the bound is .484019. This extends the
[22-answer necessity and sufficiency result](prime_norm_half_transcript.md)
to TF44 under Dirichlet GRH. The information restriction
matters. All three actual slope and anchor words are
private, and all additional input-dependent information
used to determine the proposal must fit in the 21 replies.
The model grants the public records, queries and final
verification for free on one draw. It includes arbitrary
adaptive questions, independent coins and the choice of
which row supplies the final index.

The crucial change is to compare the probability of each
**joint** record and prime at the proposed slot against
one ideal product law over all three rows. This only needs
an upper bound on the record masses. The falling-factorial
truncation can be replaced by a square with a smaller
product of moduli.

## A nonnegative upper bound for the empty reports

In one row fix a record. Write \(H\) for primes with
nonempty reports, \(E\) for the rest, and \(S\) for
the ideal product probability of the exact reports at
\(H\). Include whole-row reports in \(H\). Use either
column of the [local law](prime_norm_half_transcript.md).
In the column for the proposed position \(i\), a report
hitting \(i\) has zero prime probability. Drop these
impossible proposals. For \(p\in E\) let \(I_p\) denote
the indicator of a nonempty report, with ideal probability
\(d_p\). Put \(F=\prod_{p\in E}(1-d_p)\),
\(C=52000000\), and take the support
\[
 {\cal D}=\{T\subset E:\textstyle\sum_{p\in T}\log_2p\le C\}.
\]
Define
\[
 Z_T=\prod_{p\in T}\frac{d_p-I_p}{1-d_p},\quad
 M=\sum_{T\in{\cal D}}\prod_{p\in T}\frac{d_p}{1-d_p},
 \qquad Q=M^{-1}\sum_{T\in{\cal D}}Z_T .
\]
When all reports on \(E\) are empty, \(Q=1\). Thus
\(Q^2\) majorizes the empty event. Under the independent
local law the \(Z_T\) are orthogonal with squared norms
\(Z_T(0)\), their values on the empty event. Hence
\[
 \mathbb E Q^2=1/M=F/\rho,\qquad
 \rho=\Pr_{\rm ideal}\left(\sum_{p\in E} I_p\log_2 p\le C\right).
\]
The equality \(M=\rho/F\) follows by summing the probability
of each exact hit set in the support. For any other linear
combination \(P\) of the same basis, \(P(0)=M\mathbb E(PQ)\).
Cauchy–Schwarz shows that \(P(0)=1\) requires
\(\mathbb E P^2\ge1/M\). This optimality concerns the
specified linear space and the ideal squared cost.

## Product tails

Write \(n\le2676000\), \(B=43,44\),
\(\eta_t=1/(2(t\cdot.69314)^2)\), and
\(U(x)=\prod_{p\le x}(1-1/p)^{-1}\).
In either column, including the full collection of
reports for the ordinary row law, \(d_p\le n/p<.08\).
As in the [finite-record check](prime_norm_half_transcript.md),
\[
 R_B=U(2^B)/U(2^{25})<
 .03240017180909\cdot1.782 B(.69315)(1+\eta_B),\qquad
 \sum d_p\le n\log R_B<1516000 .
\]
For the weighted sum \(W=\sum I_p\log_2p\), let
\(\mu_w\) denote the ideal mean. Since each
\(1/p\le-\log(1-1/p)\), partial summation gives
\[
 \frac{\mu_w}{n}
 \le 25\log R_B+\int_{25}^B
                \log\frac{U(2^B)}{U(2^t)}\,dt
 \le B-25+B\,\frac{\eta_B+\eta_{25}}{1-\eta_{25}} .
\]
The last bound uses the [same two-sided product estimate](quadratic_line_radius_strip_square_budget.md)
on the entire interval. The terms in \(\log(B/t)\)
integrate with the first endpoint to \(B-25\).
The weighted mean is at most 51,103,786 bits at TF44.

Take \(V_w=B\mu_w\). The fourth central moment is at
most \(3 V_w^2+B^2 V_w\) under the independent law.
Indeed each centered variable is bounded by \(B\),
the sum of variances is at most \(V_w\), and only
single fourth powers and pairs of squares survive.
Consequently
\[
 1-\rho\le t_B=\frac{3V_w^2+B^2 V_w}{(C-\mu_w)^4}.
\]
Use the stated upper means before rounding. The bounds
are \(t_{43}<.00000007962,\ t_{44}<.000023512\).

For an actual row, apply the same moment about the
**ideal** mean to the full list of primes. Each term
of the fourth-power expansion uses at most four
distinct prime axes. On those axes the relative
error of any residue cell in the actual rectangle
is at most \(3\cdot 2^{4B}/J\) with \(J=2^{166096788}\).
Repeated indices are allowed. Bounding the absolute
sum by \((B2^B)^4\) still makes the error below
\(2^{-150}\). Thus the chance a particular row's
nonempty product exceeds \(2^C\) is at most
\(t_B+2^{-100}\). Charge all exceptional histories
by a union over the three rows.

## Transferring the square to actual rows

On an ordinary history with nonempty product at most
\(2^C\), expand the square with the exact specified hits
on \(H\). For each \(T,T'\in{\cal D}\), the entire
modulus on \(H\cup T\cup T'\) is at most \(2^{3C}<J\).
The rectangle error for this signed term is therefore
at most
\[
             (3\cdot 2^{3C}/J)\,S\,\mathbb E|Z_T Z_{T'}|.
\]
For the row containing the proposed prime use the
unit column. Fix \(z=a+i\Delta\), retain only the
actual prime labels, and sum over the clipped slope
intervals as in the [previous proof](prime_norm_half_transcript.md).
For each such interval the error in the signed count
is at most the modulus times the absolute ideal mean.
Fewer than \(2K\) possible \(z\)'s give the same bound
with 2 in place of 3 after dividing by \(KJ\).
Its ideal main term includes the actual prime marginal.

For an axis occurring once the absolute first moment
is \(2d_p\). For one occurring twice the second moment
is \(d_p/(1-d_p)\). Sum over even the omitted supports
for an upper bound. After dividing by \(M^2 F\) the
absolute sum is at most
\[
 \frac F{\rho^2}\prod_{p\in E}(1+4d_p+d_p/(1-d_p))
 =\rho^{-2}\prod_{p\in E}(1+4d_p-4d_p^2)
 \le\rho^{-2}e^{4\sum d_p}.
\]
The replay allows 4.09 in the exponent. Even then the
total error relative to \(SF\) is below \(2^{-1000000}\).
For both columns this estimate retains \(S\), including
its dependence on which slot every single hit struck.

Let \(\delta=2^{-100}\) and \(D_B=1/(1-t_B)+\delta\).
For an ordinary row the upper is \(D_B\) times
the ideal raw history probability. For the row with a
specified prime at \(i\), the main term is bounded by
\(\Pr(N_i\text{ prime})/(1-t_B)\) times the unit-column
history probability, with relative-to-history error
below \(2^{-1000000}\). Convert the unit column to the
raw column by the exact multiplier \(R_B\) on compatible
histories. By [Dirichlet GRH and the wheel census](prime_norm_split.md),
the prime marginal is at most \(.2811039304/2^{21}\).
Independence of the three draws permits multiplying the
three upper bounds. Sum over the menu of at most \(2^{21}\)
proposals at each record, then sum the ideal raw record
probabilities to one. The resulting upper is
\[
          (R_B\cdot .2811039304+\delta)D_B^3+3(t_B+\delta).
\]
The tiny slack covers the target error even after the
menu union. At TF45 the mean bound becomes 53,782,840
bits, beyond the chosen cutoff. Even the main upper
expression \(R_{45}\cdot .2811039304\) with the same
Euler estimate evaluates to .506507 rounded upward.
This calculation cannot decide that depth.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_square.py
~~~

The [rational replay](prime_norm_half_square.py) checked
512 basis pairs, 236 reproducing identities and 448
squared upper comparisons, with 132 negative unsquared
values and 26 normalization failures. Four-axis moment
controls used integer bit lengths as weights while the
support checks used exact integer products. On the
finite controls 259 rectangle and 383 clipped prime
comparisons passed, 61 strict. An independent
prime-researcher audit checked the joint law, the
zero-slope and whole-row cases, the fourth moment and
the transfer error. With the rounded tail .000025 it
gave a ceiling below .495375. The replay with the
unrounded mean gave .495367724 rounded upward.

The low-priority run used .11 M4 CPU seconds, .14 wall
seconds and 26,591,232 bytes peak RSS. All large
products in the proof are analytical. The argument
does not require building the support, measuring a
prime at full size or using a GPU or cloud resource.
