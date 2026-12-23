# The two hyperbola endpoints before cancellation

## Protocol · 2026-12-18

For the [complete radius](quadratic_line_radius.md), use the
ordinary half-divisor parity on each label. For \(e=0,1\)
consider the 32-bit endpoint function of an odd divisor index
\[
 H_e(d)=\bigoplus_{t:\ d^2<N_t}\alpha^{t^2}
               \left(\left\lfloor\frac{N_t-e}{d}\right\rfloor\bmod2\right).
\]
Test whether each endpoint can be approximated cheaply before
XOR. Use \(d<X\), with optional removal of all nonunits at
\(R=X(Lu)^2\), \(A\), and primes through \(2^{20}\).
Retain the exact cut \(d^2<N_t\) and the actual field labels.

* Split \(d\) after 75 million low bits. On 2,049 disjoint
  dyadic intervals with 4,096 through 6,144 active slopes,
  check for a bit with odd active weight. Predict a conditional
  error essentially one half for that bit at real sign-matrix
  rank through \(2^{14000000}\). Target .0019 error on the
  entire endpoint word, on all odd unit inputs. Allow the
  approximation to depend on all seed bits. Charge exceptional
  multipliers with a near-resonant frequency.
* Smooth a product of square waves by two Fejér kernels.
  Use order \(2^{15000000}\), boundary width
  \(2^{-14000000}\), and frequency cutoff \(2^{-30100000}\)
  for nonresonance. Check Taylor carries, the sieve mask
  through Bonferroni degree 64 and the operator norm of
  each harmonic. Compare with the actual paired difference.
* Check both endpoints and all small divisor indices for
  \(k=3,\ldots,6\) and \(Lu=1,3,7,11\) with nonempty
  radius and \((A,Lu)=1\). Compare full words with the
  mod-four divisor sum from prime powers. Include a
  failure of omitting the hyperbola cutoff. Test
  period-two masks on a 64-point grid in each coordinate,
  a direct convolution, the linearized phases on 32 odd
  rows, and short inclusion-exclusion masks. Require
  failures for even active weight and ignoring a circular
  frequency collision. Use one low-priority thread, tiny
  controls, no target powers or new predictive labels.

### Refinement after the first replay

All 2,049 tested prefix words were nonzero. Check every
one of the 8,192 nonempty prefixes of the actual twist.
Use all complete bands of width \(X/2^{128}\) above
\(X/2^{100}\) with constant nonempty slope set, now
allowing this choice to depend on \(u\). The harmonic
bound needs to hold simultaneously on every such band.
Charge a whole band per moving cutoff and the full
zero-slope tail. Target a word error above .499999999
for each endpoint with the same rank and exceptional
seed budget. On a zero prefix, retain the smaller
first-pass bound and report the failure.

## Separate endpoint obstruction

Write \(K=2^k,\ k=83048208,\ X=2K^2,\ A=X-1\), and take
the [complete radius](quadratic_line_radius.md) with
\(n=8192,\ R=X(Lu)^2,\ N_t=A^2-Rt^2,\ t=1,3,\ldots,2n-1\).
The wheel \(L\) has \(h=755450\) bits. Here
\(u=u_0+2i\) with \(i\) a uniform \(I=82292722\)-bit index,
\(2^{k-h-14}<u<2^{82292746}\), and
\(\rho=A/\sqrt R\in(2n-1/2,2n)\).
Allow any subset \(\mathcal P\) of the odd primes through
\(2^{20}\) or dividing \(AuL\). A unit row is an odd
\(d\in[1,X)\) with none of these selected prime factors.

Split \(d=Qc+2a+1,\ Q=2^{75000000},\ 0\le a<Q/2\).
For each predicted output bit require that its **sign**
\((-1)^{\text{bit}}\) have real matrix rank at most
\(2^{14000000}\) on the rectangle of \(a,c\). For
predictions on units alone, allow any such sign extension.
The predictors and sieve may depend on the entire seed.

**Claim.** Except on a fraction below \(2^{-99000}\) of
seeds, every such predictor misses more than .499999999
of the 32-bit words for \(H_0\), and the same holds
for \(H_1\). The denominator is all unit rows for each
endpoint separately. Conditional on at least one active
label, the error exceeds \(1/2-2^{-98}\). This is
simultaneous over both endpoints, all allowed masks and
all predictors. It uses no assumption about prime density.

### What cancels

All target labels are nonsquares congruent to one modulo
eight. Each complementary divisor pair has equal residues
modulo four, so contributes two modulo four to the sum
of divisors. The [ordinary divisor mark](theta_block.md)
therefore has the exact expansion
\[
 \frac{\sigma_1(N_t)}2\equiv\frac{\tau(N_t)}2
 =\sum_{d^2<N_t}[d\mid N_t]\pmod2,\qquad
 [d\mid N_t]=\left\lfloor\frac{N_t}d\right\rfloor-
             \left\lfloor\frac{N_t-1}d\right\rfloor .
\]
Consequently the XOR over **all** odd \(d<X\) of
\(H_0(d)\oplus H_1(d)\) is the [twisted word](quadratic_line_radius_code.md)
for the ordinary divisor marks. When \((A,u)=1\) it
suffices to sum over units. The wheel clears every prime
through \(2^{20}\). A prime dividing \(uL\) misses \(A\),
and every prime of \(A\) exceeds \(2^{25}\), hence
misses every \(t\) as well as \(uL\).
[Wheel and factors of \(A\)](quadratic_line_proth_fold.md)
If \((A,u)>1\), its square divides all \(N_t\) and
the batch can be discarded for prime discovery.

For every \(1\le v\le X^2\), the
[divisor estimate](quadratic_line_radius_occupancy.md) gives
\[
 \log_2\tau(v)\le 2\log_2 X/26+356000<13133000.
\]
Thus at most \(2^{13+13133000}\) rows have a nonzero
paired word. With the unit density below, the fraction
is less than \(2^{-152963390}\). Returning zero almost
always gets that row right, yet supplies no reliable
global XOR. Correlated errors in the two endpoints can
cancel. The rank claim concerns separate predictions,
and leaves the joint computation open.

## Bands with many simultaneous slopes

On a band where the first \(m\) labels are active,
choose a bit set in the XOR of their field tags
\(\alpha^{t^2}\). Let \(T\) contain the active slopes
with that bit set. Since \(|T|\) is odd, the true sign
of the chosen bit is
\[
 F(d)=\Phi((A^2-e)/d,R/d),\qquad
 \Phi(z,w)=\prod_{t\in T}(-1)^{\lfloor z-t^2w\rfloor}.
\]
This function has period two in each coordinate and
changes sign under \(z\mapsto z+1\). Its Fourier
series in \(e^{\pi i(jz+\ell w)}\) has only odd \(j\).
The same two coordinates serve all slopes.

In the first protocol take \(B=32n\) and
\(b=\lfloor32\sqrt{n^2-m^2}\rfloor\) for
\(4096\le m\le6144\). The [integer checks](quadratic_line_radius_endpoint.py)
show all \(b\) distinct, \(b\ge B/2\), and
\[
 \frac{(b+1)^2}{B^2}<(1-2^{-100})
  \left(1-\left(\frac{2(2m-1)}{4n-1}\right)^2\right),\qquad
 \frac{b^2}{B^2}>1-\left(\frac{2m+1}{2n}\right)^2 .
\]
By the bounds on \(\rho\), precisely those \(m\)
labels are active throughout \([bX/B,(b+1)X/B)\).
Consecutive prefix XORs differ because every tag is
nonzero. Thus at least 1,024 bands work, giving a
word error above .0019 by the per-band estimate below.
In fact all 2,049 work, giving more than .0039.

The second replay verifies **all 8,192** nonempty
prefix XORs by two field implementations. Use
\(B=2^{128}\) henceforth. Keep every complete band
above \(X/2^{100}\) and below \(\sqrt{N_1}\) with a
constant active set. Lose at most one band per cutoff,
including the last. The active length satisfies
\[
 \frac{\sqrt{N_1}}X
  >\sqrt{(1-2^{-100})(1-(2/(4n-1))^2)}
  > s=1-19/10^{10}.
\]
The omitted active length is at most
\(Xv,\ v=2^{-100}+n/B\). The following estimates
are uniform in band and prefix, so this adaptive
choice introduces no further exceptional seeds.

## Units and a short inclusion-exclusion

There are fewer than \(2^{24}-1\) primes in
\(\mathcal P\), by \(2^{20}+(166096417+82292746)/20\).
For \(Z=2^{40}\), the odd inverse Euler product
through \(Z\) is at most
\(\exp(1)(1+2\log Z+4)/2<84\). Indeed
\(\sum_{p\le Z}\log p/p\le2\log Z\) by expanding
\(\log(Z!)\) and using \(\lfloor Z/p\rfloor\ge Z/(2p)\).
Replacing \(p\) by \(p-1\) in the denominator
costs at most \(\sum_{m\ge2}2m^{-3/2}\le4\).
Integrate the absolute log derivative of the full
finite inverse product from 1 to \(1+1/(2\log Z+4)\),
use \(\zeta(x)\le1+1/(x-1)\) at the upper end,
then remove the factor two at the lower end.
Primes above \(Z\) contribute at most
\((166096417+82292746)/(40Z)<2^{-17}\) in reciprocal
sum. Therefore
\[
 P=\prod_{p\in\mathcal P}(1-1/p)>1/85,\qquad
 \sum_{p\in\mathcal P}1/p\le-\log P<5.
\]

For any interval the count of odd multiples of an odd
integer \(a'\) differs from the interval length divided
by \(2a'\) by at most one. Full inclusion-exclusion
thus incurs count error at most \(2^{2^{24}}\).
For each band, the full domain and the whole active
interval, the unit density among odd inputs exceeds
.01. In ratios of counts one can lower bound the
length ratio times the factor \(1-2^{-100}\),
since even one band has \(X/2^{129}\) odd inputs.

For correlations replace the unit indicator by
\(M=\sum_{j=0}^{64}(-1)^j\binom{\omega}{j}\), where
\(\omega\) counts the selected primes dividing \(d\).
Its absolute error is at most \(\binom{\omega}{65}\)
by the partial alternating sum identity. On every
band the mean error is at most
\[
 5^{65}/65!+2^{24\cdot65+129}/X<2^{-140}.
\]
The truncated mask contains at most \(2^{24\cdot64}\)
divisibility indicators, by padding ordered subsets
with a spare symbol. Each \([a'\mid d]\) is the
average over characters \(e^{2\pi i h'd/a'}\).
The characters split into unit phases on the two
sides of the rectangle, preserving operator norm.
This is a bound on the mask's effect in the proof,
without requiring an algorithm to factor \(u\).

## No near resonance for almost every draw

Set \(H=2^{15000000}\), \(\delta=2^{-14000000}\),
\(\eta=2^{-30100000}\). For both endpoints, every
\(|j|,|\ell|<H,\ j\ne0\) must satisfy
\[
 \eta\le\lambda=\frac{|j(A^2-e)+\ell R|}{X^2}\le2H .
\]
Only the lower bound with \(\ell\ne0\) needs a cost.
Successive \(R/X^2\) values differ by
\(4L^2(u+1)/X>2^{-I-51}\), using the wheel and
multiplier bounds. The signed linear form moves
monotonically by at least that much. A window of
width \(2\eta\) costs at most \(2^{-I}+2^{52}\eta\)
of the seeds. The union over fewer than \(8H^2\)
choices costs less than \(2^{-99000}\). This one
event suffices for all the following estimates.

## Linearization and smoothing

On a retained band put \(D=Qc,\ r=2a+1\), so
\(D\ge X/2^{100}\). Replace each \(V/d\) for
\(V=A^2-e,R\) by \(V/D-Vr/D^2\). The exact
remainder \(Vr^2/(D^2d)\) is at most
\(2^{300}Q^2/X\). Even after multiplication by
\(1+t^2<2^{29}\), the displacement is below
\(\delta/4\).

If any true argument \((N_t-e)/d\) is within
\(\delta\) of an integer, then \(d\mid N_t-e-b'\)
for an integer \(|b'|\le\delta X\). All these
shifted values lie in \([1,X^2]\), since
\(A^2/(4n)<N_t\le N_1<A^2(1-2^{-28})\).
There are at most \(4\delta X\) shifts and
\(2^{13}\) slopes. By the divisor bound the
exceptional fraction of the \(X/2^{129}\) odd
inputs on a band is at most \(2^{-866856}\).

Convolve \(\Phi\) in each variable with the
positive Fejér kernel on the period-two circle,
\[
 K_H(x)=\frac1H\left|\sum_{j=0}^{H-1}e^{\pi ijx}\right|^2,
 \qquad -1\le x\le1,\quad d\mu=dx/2 .
\]
It has mass one, and mass at most \(1/(Ha_0)\)
outside \((-a_0,a_0)\), by
\(|\sin(\pi x/2)|\ge|x|\) on that interval of
period representatives. With \(a_0=\delta/2^{31}\)
the two coordinate shifts change each argument by
less than \(\delta/4\) within the inner rectangle.
Evaluate the smoothed polynomial at the linearized
coordinates. Its pointwise error on good inputs
is at most \(4/(Ha_0)<2^{-999900}\). It has modulus
at most one everywhere and coefficient \(\ell^1\)
norm at most \(2H\) by Parseval and Cauchy–Schwarz.
Its frequencies have \(|j|,|\ell|<H\), with \(j\)
odd. Linearizing the coordinates before evaluating
the smooth function avoids a termwise Taylor error
multiplied by large frequencies.

## The additive large sieve on one band

The rectangle has \(Q/2\) low entries and
\(X/(BQ)\) high entries. After removal of column
phases a linearized harmonic has entries
\[
  \exp\!\left(2\pi i a\,\frac{\pm\lambda X^2}{(Qc)^2}\right).
\]
The absolute frequencies decrease with successive
columns by at least \(\lambda Q/X\), by differentiation.
They lie below or at \(2^{200}\lambda\). Partition
them into at most \(2^{201}\lambda+1\) half-unit
bins, retaining circular separation within each.
The [additive large sieve](selector_sieve.md) bounds
the squared Euclidean operator norm on one bin by
\(Q/2+X/(\lambda Q)\). Add squared norms across
the disjoint column groups and divide by the
rectangle size to normalize. The result is at most
\[
 \frac{(2^{201}\lambda+1)(Q/2+X/(\lambda Q))}{X/(2B)}
 \le 2^{332}\left(\frac{HQ}{X}+\frac1{\eta Q}\right)
 \le 2^{-44899667}.
\]

For a predicted sign \(G\), its Frobenius norm
divided by the square root of the rectangle size is
one. Its nuclear norm with that scaling is at most
\(\sqrt{\operatorname{rank}G}\le2^{7000000}\).
Operator and nuclear norm duality bounds the
absolute mean correlation of \(G\) with the
smoothed, masked sign by
\[
 2^{7000000}\,2^{24\cdot64}\,(2H)\,
                    2^{-44899667/2}\le2^{-448296}.
\]
First replace the truncated mask by the exact
indicator at cost below \(2^{-140}\), using bounded
smoothed signs. Restore the true sign at cost
\(2\cdot2^{-866856}+2^{-999900}\). Divide by the
band unit density to obtain
\(|\mathbb E[FG\mid\text{unit}]|<2^{-120}\).
The bit error on that band is therefore at least
\((1-2^{-120})/2\).

An incorrect chosen bit forces an incorrect word.
Sum over the disjoint bands, allowing a different
bit on each. The total unit word error exceeds
\[
   (s-v)(1-2^{-100})(1-2^{-120})/2>.499999999 .
\]
Among active units replace \(s-v\) by \(1-v/s\)
to obtain the stated \(1/2-2^{-98}\) bound.
The rank applies to the final sign matrix. The
argument gives no such result for the rank of an
unthresholded score, rank over characteristic two,
or a nonlinear decoder applied after summation.

## Replay, price and next test

Run [the checks](quadratic_line_radius_endpoint.py)
with the [single-thread command](quadratic_line_supply.md),
substituting this script. The 2,049 first-pass bands
ended at prefix XOR 0x97e8288d. The full recurrence
and independent FLINT binary polynomial powers
agreed at every address, ending at 0x5408cd7b.
This checks the finite inputs to the proof. A second
prime-researcher independently checked the normalized
operator estimate, exceptional seed bound, mask
errors and coverage of the retained intervals.

The 15 miniature batches contained 132 labels and
18,458 odd rows coprime to the step. The two endpoint
words were nonzero on 16,866 and 16,844 rows, their
XOR on 175. Every row agreed with direct divisibility,
and every batch with the independent prime-power
divisor sum. Omitting the cut broke six batches.
The grid checked 64 convolutions, three odd masks,
and a nonzero \(j=0\) mode for even weight. The
frame checks covered 42 half-unit bins, 10,240
Taylor entries and 80 truncated masks. Frequencies
zero and one gave the predicted failure of using
linear spacing without circular separation.

On the M4 the first pass used .37 CPU seconds,
.43 wall seconds and 57,278,464 bytes peak RSS.
The full pass used .43 CPU seconds, .45 wall seconds
and 59,015,168 bytes peak RSS. No training, target
powers, predictive labels, GPU or cloud were needed.
The measurements check identities and finite constants.
There is no measured enrichment or acquisition speedup.

A dense one-bit pass over \(2^{14000000}\) terms
already takes more than \(2^{13999933}\) years at
320 decimal GB/s. This rules out literal enumeration
at this rank within the [batch budget](quadratic_line_radius.md).
The projected 1,024-batch floor .50539735 requires
the unverified mean \(\mathbb E C\ge.87n/2^{23}\),
the corresponding false-mark charge and an exact
evaluator within 17,950–20,120 seconds per batch.
That price includes a 75-day reserve, 1 ms per
position, one deterministic proof and independent
replay. Direct testing here projects to
455,418–683,154 T4-years. No prime was proposed.

The next test is to cancel the floor terms **before**
any approximation and evaluate the remaining sparse
divisibility parity on a whole progression. Require
the exact twisted XOR on miniature batches and a
bound on the work of locating the contributing rows.
Rowwise Hamming accuracy alone gives no such bound.
