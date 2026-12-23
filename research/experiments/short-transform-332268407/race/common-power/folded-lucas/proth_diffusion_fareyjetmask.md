# Can masked diffusion find the occupied polynomial classes?

## Protocol set before sampling

Use the [polynomial search](proth_diffusion_fareyjet.md) with the
same signed equation \(a^2+2z^2+z=k\). Start with the uniform
integer box \(0\le a<2^B,\ -2^B\le z<2^B\). Give the sampler
the exact conditional distribution after requiring the low \(t\)
bits of the equation. Erase all the low \(L\) bits of \(a\),
one at a time, and sample them in reverse order from their exact
conditionals. Select the resulting residue class for a polynomial
solve. Test whether this can concentrate samples on the class
of a true prime representation. Give the sampler even the choice
of a known prime on reduced controls.

Use \(r=8,\ldots,13,\ B=r+8,\ M=2r+3,\ L=\lceil M/4\rceil\),
and \(s=1,7,\ldots,43\). For all prime inputs in this fixed grid
obtain the unique occupied class independently by Cornacchia and
check the equation. Compare \(t=B+1,\ \min(\lfloor4B/3\rfloor,M-1)\)
and \(M\). Conditionals are shared across the eight multipliers.
Measure the total probability on the prime classes with multiplicity
divided by the prime count, and the mean probability of at least one
hit in twelve independent draws per prime. Compare to uniform
sampling of classes and to 4,096 simulated twelve-draw sessions
per prime and depth using seed 2026121789. The experiment measures
retrieval of points for known primes. Direct primality selection
requires a different test. Check the reverse transitions against
exhaustive enumeration on small inputs including odd strides.

At prize size evaluate the analytic upper bound on the chance of
finding any prime's class in a draw. Retire the sampler at the tested
depths if even \(2^{100}\) draws cannot reach a 50% chance at those
parameters. Charge every draw in a proposed implementation, including
the calculation of the conditional probabilities.
[Replay](proth_diffusion_fareyjetmask.py)

## Results

**The twelve-draw chance was 17.5434% with all \(M\) common bits
and 17.5296% with uniform sampling** on these thirteen known
small primes. The intermediate setting gave 17.3435%. The full
distributions were counted, so these averages require no sampling
approximation. The simulated sessions test implementation.
One draw selects one class. A hit still needs its polynomial solve.

| Condition | One-draw mean | Twelve-draw mean | Observed hits / 53,248 sessions |
|---|---:|---:|---:|
| \(B+1\), exactly uniform | 1.65264% | 17.52955% | 9,370 |
| Intermediate | 1.63402% | 17.34354% | 9,297 |
| All \(M\) common bits | 1.65025% | 17.54342% | 9,371 |

Here \(k=29s^2 4^r\) and the sign convention for \(z\) is
\(x=1+4z\). All the labels at fixed \(r\) give the same
\(k=5\cdot4^r\bmod2^M\). Only the true occupied classes differ.
In the [norm count](proth_diffusion_fareyternary.md), a prime
has exactly one such point with \(a>0\). For the three rows,
the numbers of eligible points in the box were as follows.

| \(r\) | Prime classes, sorted | Uniform | Intermediate | \(M\) |
|---:|---|---:|---:|---:|
| 8 | 0, 13, 14, 29 | 65,536 | 32,768 | 16,277 |
| 9 | 8 | 131,072 | 32,736 | 16,382 |
| 10 | 13, 22 | 262,144 | 33,048 | 16,331 |
| 11 | 39, 99, 100 | 524,288 | 32,907 | 16,329 |
| 12 | 18, 25 | 1,048,576 | 33,104 | 16,275 |
| 13 | 131 | 2,097,152 | 33,289 | 16,361 |

For each depth let \(C_c\) count the allowed points with
\(a\equiv c\bmod 2^L\), \(C=\sum C_c\).
The conditional chance of each next bit is its child count
divided by the parent count. Multiplication along any revealing
path telescopes to \(C_c/C\). The twelve-draw probability for
target \(c\) is \(1-(1-C_c/C)^{12}\). Repeating the procedure
from scratch 4,096 times per prime at each depth gave the last
column of the first table.

## Prize-size bound

For \(B=166\,096\,434\) and every
\(L\ge L_0=83\,048\,202\) the maximum probability of **any**
class in this sampler is below
\[
 2^{-55\,365\,533}\quad\text{for every }t\le221\,461\,712 .
\]
The bound holds for any right side \(k\). It also holds if the
coordinate intervals are replaced by arbitrary odd-step progressions
of the same lengths. It applies to mixtures of such samplers.
A union bound across all \(2^{26}\) possible prime locations
and \(2^{100}\) draws is below \(2^{-55\,365\,407}\).
This includes adaptive choices of the displayed parameters when
the conditional distribution of each new draw has the stated form.

The proof covers part of the \(M=332\,192\,807\) bits. Full \(M\)
was tested on reduced inputs only. The bound concerns exact posterior
sampling. A ranking procedure, a different prior, further conditioning
or an algorithm that computes the parity directly needs its own analysis.

### Total number of conditioned points

Let \(Z(a)\) be the dyadic root of
\(a^2+2Z^2+Z=k\), unique modulo every power of two by the odd derivative.
Through \(t=B+1\) each \(a\) has the same number of possible \(z\)'s,
so the probabilities are uniform at \(L_0\). Take \(t>B+1\) below.
Write \(e_b(x)=\exp(2\pi i x/2^b)\).
For an interval of length at most \(2^b\), or an odd-step progression
of that length, the normalized sum of absolute Fourier coefficients
is at most \(b+2\). Indeed the coefficient before normalization is
bounded at nonzero frequency \(j\) by \(2^b/(2|j|)\) in least
absolute residues, by the geometric series. Sum the harmonic bound.
An odd step permutes the frequencies.

For odd \(h\), a complete sum satisfies
\[
 \left|\sum_{a\bmod 2^b}e_b(\ell a+hZ(a))\right|
 \le 2^{\lceil b/2\rceil+1}.
\]
Put \(c=\lceil b/2\rceil\) and shift \(a\) by \(2^c v\).
The change in \(Z\) is \(2^c v Z'(a)\bmod2^b\), where
\(Z'=-2a/(1+4Z)\). The inner sum vanishes unless
\(\ell+h Z'(a)=0\bmod2^{b-c}\). The map
\(a\mapsto a/(1+4Z(a))\) preserves dyadic distances.
Indeed the difference of the two \(Z\)'s is divisible by
the difference of their arguments at every dyadic precision,
by the odd secant \(1+2(Z(a)+Z(a'))\). Subtracting the two ratios
therefore leaves a numerator with exactly the valuation of
the difference of the arguments. The map permutes all residues,
so at most \(2^{c-(b-c)+1}\) initial classes survive for \(b\ge2\).
The case \(b=1\) follows by size.

Expand the \(z\) progression by Fourier inversion modulo \(2^t\).
The zero term gives \(2^{2B+1-t}\). Group the rest by reduced
denominator \(2^b\), so the frequency numerator is odd.
All \(b\le B+1\) vanish because the \(z\) progression covers
whole periods. At higher layers complete the \(a\) progression
using its own Fourier coefficients. The two normalized sums
and the complete sum bound give an error per layer at most
\(2^{b-t}(b+2)^2\,2^{\lceil b/2\rceil+1}\).
The factor \(2^{b-t}\) converts normalization at \(2^b\) to
normalization at \(2^t\). Summing gives
\[
 |C-2^{2B+1-t}|\le 16(t+2)^2 2^{t/2}.
\]
At the largest allowed depth, \(2B+1-3t/2=301\) and
\(16(t+2)^2<2^{60}\), so the relative error is below
\(2^{-241}\) over the whole range.

### A single low class

It suffices to bound the larger classes at \(L=L_0\) by containment.
Write \(D=2^L,\ A=2^{B-L},\ Q=2^{t-L}\). In the requested
class take \(a=a_0+D x,\ z=Z(a_0)+D y\), with \(x,y\) in
progressions of lengths \(A,2A\). We have \(t\le3L\). Substitution
and cancellation of the linear and quadratic coefficients give
\[
 y=v x+D w x^2\bmod Q,\quad
 v=\frac{-2a_0}{1+4Z(a_0)},\qquad
 w=-\frac{1+2v^2}{1+4Z(a_0)} .
\]
Here \(w\) is odd. Translation and odd strides in the coordinates
preserve an odd quadratic coefficient after removing \(D\).
Fourier inversion on \(y\) gives main term \(2A^2/Q\).
The other layers have \(B-L+1<b\le t-L\). In particular \(b>L\).
For an odd numerator the quadratic phase has period
\(H=2^{b-L}\) dividing \(A\) since \(t-2L\le B-L\).

In each consecutive block of \(H\) indices the sum has form
\[
 \sum_{x=0}^{H-1}\exp(2\pi i (j x^2/H+\beta x+\gamma)),
 \qquad j\text{ odd}.
\]
Its squared magnitude is at most \(H(5+2\log H)\), using the
natural logarithm. Expand by positive differences \(d<H\).
The diagonal costs \(H\), and \(d=H/2\) costs at most \(H\)
including both signs. For any other difference write the least
absolute residue of \(2jd\) modulo \(H\) in magnitude as \(2h\).
The inner geometric sum costs at most \(H/(4h)\) and there are
at most four positive differences per \(h\). Summing the harmonic
bound including both signs gives the claimed estimate.

Consequently the error at one layer is at most
\[
 \frac{2^b}{Q}(b+2)A\sqrt{(5+2b)/2^{b-L}} .
\]
The powers of two decrease by \(1/\sqrt2\) per step back from
the last layer. Their sum costs a factor below four. Thus
\[
 |C_c-2^{2B+1-t-L}|
 \le 4(t+2)\sqrt{5+2t}\,2^{B-t/2}.
\]
The prefactor is below \(2^{45}\). Dividing by the earlier total
gives
\[
 C_c/C\le (2^{-L}+2^{-55\,365\,534})/(1-2^{-241})
          <2^{-55\,365\,533}.
\]

## Independent checks and cost

All 160 small histograms and all prefix counts matched nested
enumeration. A second implementation lifting one bit of \(z\) at
a time and scanning for the exact squares recovered the same
thirteen prime classes, all eighteen population sizes and the
three twelve-draw means to twelve decimal places. An independent
audit checked 195 translated settings including odd strides,
792 lifted classes, 576 complete Fourier magnitudes and 3,060
quadratic sums with linear twists.

The low-priority single-thread M4 replay used 0.3422 internal CPU
seconds, 0.64 elapsed and 56,721,408 peak resident bytes. The
independent population replay used 0.2427 CPU seconds, 0.48 elapsed
and 44,711,936 peak resident bytes. The separate phase checks took
0.2006 CPU seconds, 0.23 elapsed and 22,036,480 peak resident bytes.
At large sizes the explicit replay enumerates every \(a\) before
sampling. Even granting free access to the distributions, the
proved depth range fails the retrieval criterion. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyjetmask.py
~~~
