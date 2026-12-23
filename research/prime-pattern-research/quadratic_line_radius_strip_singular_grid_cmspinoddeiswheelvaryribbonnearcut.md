# Can two halves of the actual start select a prime cheaply?

## Protocol · 2026-12-19

Split the original uniform 2040-bit start into two
independent halves. Give each party its half, arbitrarily
much local computation and shared randomness. On one
draw allow a single final choice of a raw label from
the [near-square progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
This test concerns communication across this cut,
including all data-dependent screening and feedback.
It gives no lower bound on work in unrestricted memory.

Use the two-residue sieve and a quadratic upper bound
in the number of hits. Compare a centered square to an
integer-valued majorant chosen to suppress the Fourier
coefficients with a single prime denominator. Require
a strict upper bound below one half even with perfect
proof. Check all constants with high precision for the
band from \(2^{135.5}\) to \(2^{373.25}\), charging
484 transcript bits and at most 26 bits of final slot.
Keep the full gap and revisit the comparison at one
more bit. The band was optimized analytically before
these checks. There are no prime labels to fit.

Check the expansion independently by conditioning on
residue classes on complete small periods for 7, 17,
23 and 31, including two distinct roots, actual slopes,
all first and second projections and a change of output
slot. Use a smaller constant shift of the squared count
as a negative control and measure the effect of forgetting
the single-prime correction. Check pointwise positivity
on a toy real-mass grid in the intended range even
though the four small primes alone give mass below one.
Use one low-priority CPU process and no large powers.

## A discrete quadratic majorant

Put \(M=2^{1020}\) and \(u=X+MY\) with \(0\le X,Y<M\).
For any one fixed raw slot, every prime \(p=\pm1\bmod8\)
in the band \(2^a<p\le2^b,\ a=135.5,\ b=373.25\)
excludes two classes of \(u\). This uses the actual
invertible slope of \(L\) and \(N>2^b\). Write
\(H_p\) for the hit indicator, \(r_p=2/p,\ X_p=H_p-r_p\),
\(Z=\sum H_p,\ \mu=\sum r_p\). The [explicit theta
bound](https://arxiv.org/pdf/1802.00085#page=5)
for modulus eight has error \(x/(160\log x)\)
per class here. As in the [partial summation](quadratic_line_triple_sum.md), with \(s=a\log2,\ t=b\log2\),
\[
 \left|\mu-\log(t/s)\right|
 \le(1/s-1/t+3/(2s^2)+1/(2t^2))/40 .
\]
Thus \(1.0131028<\mu<1.013451\). Set
\[
       W=(Z-2)(Z+1-2\mu),\qquad V=4\mu-2 .
\]
For integral \(Z\ge0\), \(W\ge0\) since one root
is two and the other lies between one and three.
Every prime has \(W=V\). Expanding over the complete
CRT product gives
\[
 W=V-\mu^2-\sum_p r_p^2
       -2\sum_p r_p X_p +2\sum_{p<q}X_p X_q .             \tag{1}
\]
The gap from the constant term to \(V/2\) is at least
\((\mu-1)^2\). The coefficients at nonzero reduced
frequencies of denominator \(p\) have magnitude at
most \(8/p^2\), since a two-point indicator has
nonconstant coefficients bounded by \(2/p\).
The ones of denominator \(pq\) are at most \(8/(pq)\)
by CRT. The optional addition \(2\sum r_p H_p\)
eliminates the singleton terms but loses
\(2\sum r_p^2\) in the constant. We kept (1).

For comparison a square \((1-2\sum X_p)^2\) also
has singleton coefficients of order \(p^{-2}\).
Its half-value gap is \(2\mu^2-2\mu-1/2+4\sum r_p^2\),
negative in this band. Using that \(Z\) is integral
changes which prime ranges work.

## Summing the denominators

Use the [two-sided large sieve](selector_sieve.md)
with uniform probability on each half. For the
distinct reduced frequencies of odd denominator
at most \(t\), both the identity and multiplication
by \(M\) preserve circular separation at least \(t^{-2}\)
within their respective sets. The [additive large
sieve](https://doi.org/10.1112/S0025579300004708)
on each side and Cauchy–Schwarz bound the normalized
operator norm by \(1+t^2/M\) times the largest
absolute coefficient. Translation phases are harmless.

Put \(D=2^{2a},\ U=2^{2b}\). For nonzero frequency
of denominator \(d\), the envelope is \(8/\max(D,d)\).
Factor the coefficient into a multiplier of modulus
at most eight times
\[
        1/U+\int_D^U {\bf1}_{d\le t}\,dt/t^2 .
\]
The triangle inequality and the preceding bound at
each cutoff give total oscillating norm at most
\[
 \epsilon=8\left((1+U^2/M)/U+
          \int_D^U(1+t^2/M)\,dt/t^2\right)
   \le8(1/D+2U/M).
\]
This retains the small coefficients of the large
denominators. All references to a constant term are
to the complete Fourier expansion, regardless of the
actual mean on the finite rectangle.

## A bound for selecting one physical slot

Let \(A_i(X,Y)\ge0\) be selection probabilities with
\(\sum A_i\le1\) pointwise, and \(R\) the sum of
their real matrix ranks. A normalized singular-value
decomposition bounds the oscillating pairing per
slot by \(\epsilon\sqrt{\operatorname{rank}(A_i)}
\|A_i\|_2\) using root mean square. Since the sum
of squared norms is at most one, the success
probability is at most
\[
           \frac12-\frac{(\mu-1)^2-\epsilon\sqrt R}{4\mu-2}.
                                                                  \tag{2}
\]
The right side decreases with \(\mu>1\).
For \(R\le2^{510}\) it is below **.499997**.
The numerator gap before the error is at least
.00017168360, and the error at most .00016522869.

A deterministic two-party protocol using at most
484 bits has at most \(2^{484}\) leaf rectangles.
Allow either party another 26 bits for the final
private slot choice. Partitioning by that choice
still gives rectangles of total count at most
\(2^{510}\), bounding the sum of ranks. If the
choice already follows from the transcript, all
510 bits can be used in the dialogue. Random coins
can be fixed and the resulting probabilities averaged.
No model for the distribution of prime labels is
needed. With 485 bits and the same private output,
(2) gives .50003021, which fails to exclude half.

The two field sums use 52 **output** bits. Computing
them jointly from the two halves can require an
arbitrarily larger transcript. This theorem concerns
one draw, one selection and one cut. It charges every
jointly computed feature, feedback signal and screened
rank lookup. It leaves unrestricted evaluators, repeated
draws and several proof attempts open.

## Controls

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.py
~~~

The [exact replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.py) visited each
of 84,847 residues at slots 0 and 67,108,862. For
each slot all 78 singleton and 2,128 pair projections
and the constant agreed. Omitting the singletons
would change all 78 first projections. These four
small factors check the expansion, with positivity
tested separately in the intended mass range.
The 1,616 grid checks passed. Lowering the majorant
by .01 caused 103 negative values. The physical
constants use 60-digit arithmetic with the displayed
bounds rounded out.
