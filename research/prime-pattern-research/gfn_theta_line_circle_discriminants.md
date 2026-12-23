# Streaming discriminants through a shared sieve

## Protocol before the first replay · December 21, 2026

Use the [auxiliary square filter](gfn_theta_line_circle_auxiliary.md)
with \(B=2^{54580611}\), \(D=2B^2\), \(M=PQ\).
Replace the primitive directions by integers
\(\Delta\le D\) having no odd inert prime divisor
through \(T=2^{53400000}\). Also require
\(\Delta=2^e m,\ e=0,1,\ m=\pm1\bmod8\).
Check necessity for all directions including the axes.
This may leave degrees with no representative in the
angular clip. Charge the full enlarged projection window
at every retained degree, all repeats of successor chunks,
the projected square hits and all negative tests.

Test two analytic bounds on the number of eligible
discriminants. First use a split-only harmonic upper bound
and the large sieve to aim below \(.00020B^2\). Then
try a stronger lower bound on the inert-only harmonic
mass by squaring that series and convolving it with
the real character of conductor eight. Average the
truncation over a log interval to control the character
tail. Aim below \(.00013B^2\). Count survivors before
pricing the recovery of the original cone directions.

Generate discriminants within one class modulo M at a
time, sieving once across all \(2^{23}\) ranks. Price
the primes, all progressions including empty ones, marked
multiples, scans for survivors, ordinary queries, sparse
list generation, repeated chunk visits and memory.
Target less than \(.00017nB^2\) indexed items in the
same model as the auxiliary filter through the stage
of reporting exact square hits. Compare to the proven
primitive-direction floor on these identical inputs.

On small wheels compare every admissible discriminant
against a flat scan, including the prime three, an inert
prime dividing M, partial final progressions and a larger
transfer order. Require preservation of every primitive
direction and both signs. Drop the low even class and
sieve out split prime multiples as failure controls.
Check the harmonic convolution directly, including the
inert square correction and the ordinary squarefree
large-sieve weights. On tiny levels check every projected
integer with both a direct and grouped scan, including
nonunit targets and lists cut across several chunks.
Reject each identity on one counterexample. Use a single
low-priority M4 thread and aim below one CPU second,
with no production samples, GPU, cloud or fitted rates.

### Extension before replay

After a 1,000-term harmonic constant pilot, use the
same \(T\) and the same M for every
\(B=2^b,\ 54580587\le b\le54580611\).
Use the previously certified product on P to bound
all projected returns, including unrepresented
discriminants, by \(2^{-23}B^2\) per rank in mean
at the smallest B. Test a tighter full price below
\(.00014nB^2\). Compare each exact integer endpoint
to an independent squared inequality on toy levels.

## Which discriminants to generate

Use the [same progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
of \(W>2^{171700000}\) odd starts w of step six and
\(N=1+2^{112000000}P w k,\ k=1+3i,\ 0\le i<n=2^{23}\).
Here P is the product of primes from five through
\(Y=2^{25}\). The \(nW\) inputs are distinct, have
at least 100 million digits and all their prime
factors exceed Y. Put \(X=2^{166096418}\).
Take Q to be the product of the next 291,000 primes
and \(M=PQ\), so by the
[auxiliary calculation](gfn_theta_line_circle_auxiliary.md#a-larger-filter-without-changing-the-candidates)
\[
      2^{55677916}<M<2^{55750669},\qquad
      K=\omega(M)=2354687 .
\]
Q is used to screen projections. No prime-density
or random-terminal assumption enters this estimate.

A primitive fraction \(0\le c\le a\le B,\ a>0\)
has \(\Delta=2a^2-c^2\) in \(1,\ldots,D=2B^2\).
At any odd prime p dividing \(\Delta\), primitivity
forces \(p\nmid a\) and \(2=(c/a)^2\bmod p\).
With \(\chi=\chi_8=(2/\cdot)\) extended by zero
at even integers, every odd prime factor is split,
meaning \(\chi(p)=1\). Also \(v_2(\Delta)\le1\)
since even c requires odd a. Thus the four classes
\[
  \Delta=1,7\bmod8\quad\text{or}\quad
  \Delta=2,14\bmod16
\]
cover all possibilities. Keep those classes and
exclude \(\Delta\) divisible by any inert prime
\(p\le T\), where \(\chi(p)=-1\). In particular
three is excluded as a factor, though \(3\nmid M\).
The resulting list can include values with no
representative in the clipped triangle, and
the analysis pays for them all.

## Harmonic mass of the inert primes

Let \(I(z)\) and \(S(z)\) sum \(1/d\) through z on
odd integers supported entirely on inert and split
primes respectively. Include one in both.
The odd harmonic sum \(H_o(z)\) obeys
\((\log z)/2\le H_o(z)\le1+(\log z)/2\) for
\(z\ge1\), by integral comparison. All logarithms
in this section are natural. Use
\[
 L=L(1,\chi)<.624,\qquad
 \left|L-\sum_{j\le z}\chi(j)/j\right|\le2/z .
\]
The [short series](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
certifies L, and partial sums of the character on
any interval are bounded by two.

For an initial bound \(I(T) S(T)\ge H_o(T)\)
by the unique split-inert decomposition. On odd
integers \(1*\chi\) is nonnegative and agrees with
the divisor count on the split-only support. Hence
\[
 S(T)^2\le\sum_{\substack{d\le T^2\\d\ \mathrm{odd}}}
                 (1*\chi)(d)/d\le L(1+\log T)+2.
\]
The last step sums the truncated character for each
odd complementary factor. This gives \(I(T)>3850\).

### Smoothing the convolution

A stronger estimate follows from the other support.
Let \(A(d)\) equal the divisor count of d if d is
odd and inert-only, and zero otherwise. Then on odd m
\[
       (A*\chi)(m)=
       \sum_{\substack{r^2\mid m\\r\ \mathrm{inert\ only}}}1 .
\]
Indeed at a split prime the local series is
\(1/(1-z)\). At an inert prime it is
\((1-z)^{-2}(1+z)^{-1}=1/((1-z)(1-z^2))\).
The square correction increases the mass.

Put \(Z=\log T,\ V=\sum_{d\le T} A(d)/d\).
Each factorization counted by V occurs in the
independent product \(I(T)^2\). For
\(Z-10000\le y\le Z\), sum the displayed convolution
over odd m through \(e^y\) with weight \(1/m\).
The right side is at least
\[
 \sum_{\substack{r\le1000\\r\ \mathrm{inert\ only}}}
       \frac{H_o(e^y/r^2)}{r^2}
 >1.1974\,(Z-10020)/2 ,
\]
using an exact finite reciprocal-square sum. The
left side is bounded above by
\[
             L V +2e^{-y}\sum_{d\le e^y}A(d).
\]
Average over that interval of length 10,000.
For any d, the integral of \(e^{-y}\) over the
part with \(d\le e^y\) is at most \(1/d\).
We obtain the certified lower bound
\[
 I(T)^2\ \ge V >
     \frac{1.1974\,(Z-10020)}{2(.624+.0002)}
         >5957^2.
\]

### From the harmonic sum to a count

Apply the [single-set large sieve argument](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots)
on each of the four progressions, of lengths
\(U=D/8,D/8,D/16,D/16\). Every forbidden prime
removes one class of progression indices because
the step is a power of two. For clarity, on the
surviving set of size A, the function which is one
away from that class and \(1-p\) on it has zero
mean and mean square \(p-1\). For each squarefree
product d of inert primes through T, multiplication
of these functions gives a function equal to one
on the surviving set with Fourier support on
primitive frequencies of denominator d. Thus
Cauchy and Parseval give squared Fourier mass at
least \(A^2/\prod_{p\mid d}(p-1)\) at those
frequencies. Include d equal to one. Restrict
to \(d\le T\), giving circular separation at
least \(1/T^2\). The additive large sieve bounds
the total by \((U-1+T^2)A\). Group inert-only
integers through T by radical d and extend each
geometric sum of powers to infinity. This gives
\[
 \sum_{\substack{d\le T\\d\ \mathrm{squarefree,\ inert\ only}}}
           \prod_{p\mid d}\frac1{p-1}\ \ge I(T).
\]
Since \(T^2/U<2^{-100}\), summing all progressions
bounds the retained count by
\[
        \frac{3D(1+2^{-100})}{8\cdot5957}
                          < .000126 B^2 .
\]
The initial harmonic bound alone gives \(.00020B^2\).
Both estimates are deterministic.

## Sharing the sieve across every rank

Prepare the inert prime list through T by a prime
sieve, in fewer than \(2^{53400030}\) elementary
visits by the harmonic bound for all integers.
For each \(1\le d\le M\), take the whole progression
\(\Delta=d+jM,\ 0\le j\le (D-d)/M\).
Its length is at most \(D/M+1<2^{53483308}\).
Initialize a bitmap on its j values. For an inert
prime dividing M, reject the entire progression if
the prime divides d. For each other inert prime mark
the single class \(j=-d/M\bmod p\) using the inverse
modulo p. Scan the bitmap once to write the surviving
values with the four low conditions applied. Process
**all n ranks** at this d before clearing the list.

There are at most \(MT<2^{109150669}\) prime and
progression pairs, including failures. Across all d
the multiples marked for any one \(p\nmid M\)
number at most \(D/p\). Euler's product at
\(1+1/\log T\) and the integral upper bound on zeta
give \(\sum_{p\le T}1/p\le e\log(1+\log T)<48\).
Including the initial and final bitmap visits costs
at most \(50D\) items, counting a conditional append
as part of the final visit. With prime generation,
the inverse and progression setup and empty groups,
the entire shared stage takes fewer than \(102B^2\)
indexed items. This charge is incurred once, even
when the candidate is a multiple of an auxiliary
prime.

### The projected lists and their repeats

Take \(t=dN\bmod M\). Generate the \(L_d\) residues
u modulo M with \(2u^2-t\) a square by a CRT product
of local lists including zero as a square. Precompute
each prime's residue table as in the
[auxiliary procedure](gfn_theta_line_circle_auxiliary.md#sparse-preparation-and-bounded-chunks).
Stream in chunks of at most \(C=2^{54566300}\)
records, sorted within a chunk. For every retained
discriminant of this d, look up the interval in the
chunk, including both partial periods and all
intermediate full periods. Charge a full period to
its outputs. The sieve bitmap, surviving list and
prime table fit alongside the chunks within
\(O(C)\) indexed words plus polynomial workspace.

At a unit N the local sum over d at p equals
\(p(p+1)/2\), by choosing u and a square residue.
If \(p\mid N\), it is at most \(p^2\). At
\(p\mid P\) the unit case applies. At each
\(p\mid Q\), N runs through all residues on a full
cycle of w modulo Q. The CRT product of the means
is exact on a complete Q cycle. The actual progression
of starts gives each residue at most \(1+Q/W\)
times the complete-cycle weight. Thus at each rank
\[
 \mathbb E\sum_{d=1}^M L_d
 \le M^2 2^{-K}(1+Q/W)
       \prod_{p\mid P}(1+1/p)\prod_{p\mid Q}(1+1/p)^2
 <10 M^2 2^{-K}<2^{109146665}.
\]
Here \(\prod_{p\mid P}(1+1/p)<9.382\) by the
[certified axial product](gfn_theta_line_circle_edges.md#a-common-projected-wheel-before-evaluating-any-floor)
and the Q factor is below \(\exp(582000/Y)<1.02\).
This price includes regenerating the CRT list at
every rank. The repeated interval requests at a rank
are bounded in expectation by
\[
        (D/M+1)\mathbb E\sum L_d/C < 2^{-1097500}D .
\]
The inequality uses only the full possible size of
each progression, even for a discriminant eventually
rejected by the inert sieve.

### All short projected intervals, including false hits

Use one interval
\[
 \sqrt{\Delta N/2}\ \le u \le\
 \sqrt{\Delta N/2}+\frac{\sqrt2 X}{B^2\sqrt{\Delta}} .
\]
It contains the [entire required interval](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections)
for each representative since \(\Delta\le2a^2\).
Write the width as \(w_\Delta\). The lower integer
endpoint follows from a rounded-up square root.
For the upper one, square the right side and multiply
by \(2\Delta B^4\). This yields
\(\Delta^2NB^4+4X^2+4X\Delta B^2\sqrt N\).
Taking exact integer floors of the last term, then
the division, then the square root gives the endpoint.

The [conditional second derivative argument](gfn_theta_line_circle_auxiliary.md#the-short-intervals-depend-on-the-new-residues)
uses just \(1\le\Delta\le2B^2\), regardless of
representability by a direction. All the upper
bounds on derivatives hold throughout the stated b
range, and the lower bound uses only \(\Delta\ge1\).
Also \(w_\Delta\ge X/B^3>M2^{-53900000}\).
Given w modulo Q the conditional expected return
count is at most \(3w_\Delta L_d/M\). The common
start across all ranks and directions is allowed.

To charge every such return, enlarge the set back
to all integers through D. For each d,
\[
 \sum_{\substack{\Delta\le D\\\Delta=d+jM,\ j\ge0}}
   \Delta^{-1/2}
 \le d^{-1/2}+2\sqrt D/M .
\]
Use \(L_d/M\le1\) in the first term and the
total list mean for the second. The expected
returns per rank are at most
\[
 \frac{3\sqrt2 X}{B^2}\left(2\sqrt M+20\sqrt D\,2^{-K}\right)
 < 121X2^{-K}/B
 < 2^{-23} B^2 ,
\]
since \(166096418-3b-K\le-30\). Each return needs
one integer square test of \(2u^2-\Delta N\) and
at most two sign records. This includes hits at
unrepresented discriminants, multiple occurrences
of the same norm and shared prime factors. Each
\((\Delta,u)\) is delivered at most once.

## Price and scope

Charge one indexed visit for a survivor and its
interval query, another for every repeated visit,
one for each generated CRT item and group setup,
one per returned u and up to two per sign pair.
With polynomial bit cost per indexed item, the
mean total through the signed-square output is
less than
\[
 n B^2\left(.000126+\frac{102}{2^{23}}
                    +3\cdot2^{-23}+2^{-100}\right)
       <.00014\, nB^2.
\]
The small allowance includes all M rank groups,
chunk headers, list setup, CRT entries and repeated
visits. Sorting and binary search bring logarithmic
factors absorbed into the polynomial bit costs.

The number of primitive fractions with positive
numerator and denominator through B in the lower
triangle exceeds \(.30B^2\). In the full square
Möbius inversion gives
\(\sum_{d\le B}\mu(d)\lfloor B/d\rfloor^2\),
differing from \(B^2/\zeta(2)\) by at most
\(B+2B(1+\log B)\). Use
\(\zeta(2)\le\sum_{j=1}^{10}1/j^2+1/10<1.65\),
then halve. Thus the [previous auxiliary traversal](gfn_theta_line_circle_auxiliary.md#work-comparison)
at \(b=54580611\) has over \(.30nB^2\) requests
on exactly the same inputs. Every such fraction
has a nonempty modular list before clipping. For
that matched B the mean item count through square
hits falls by a factor above 2,142, saving over
99.9533% on this accounting. The count of projected
intervals alone falls by a factor above 2,380.

This is a projection stage. Recovering the correct
integer norm point and its sign, or using the
hit in a different exact decision, requires its
own argument. No measured end-to-end time saving,
0% and 1.0000×. The shared outer loop alone has
more than \(2^{55677916}\) residue groups. The
[proof budget](gfn_theta_line_circle_half.md#cost-and-validation)
allows 10,295,930.931 seconds after 75 days of
generation and reserves and 7,390,834.534344016
modeled seconds each for deterministic proof and
independent replay. Keep the [matched estimate](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 / 113,828.111210 T4-years for just
over 50% at nominal / .99 density.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_discriminants.py
~~~

The [replay](gfn_theta_line_circle_discriminants.py)
checked 500 odd harmonic coefficients and the
radical-weight domination at all 500 cutoffs.
Dropping the inert square term broke 83 identities.
Across six orders from 3 to 128 all 6,710 primitive
directions survived. Suppressing even discriminants
lost 2,228, and forbidding seven as if inert lost
1,671. Among 6,173 retained discriminants there
were 1,014 with no representative in the triangle.

The three actual lookup grids used orders 5, 11
and 17 with moduli 35, 77 and 385 and chunk
capacities 3, 5 and 21. At 1,141 clip positions
the grouped and direct scans matched 95 returned
integers and 120 signed square hits. The checks
included 4,996 repeated visits and eight nonunit
levels. These are small arithmetic controls, with
no fit, prime-rate claim or extrapolated timing.

The replay used .14 CPU / .16 wall seconds on a
low-priority M4 thread, peak 19,955,712 bytes.
Including the preliminary finite harmonic sum
the total was .17 CPU / .20 elapsed seconds.
No GPU, cloud or production norms. Next test
whether the surviving discriminants and exact
hits suffice for direct recovery without visiting
any representative fractions.
