# Exact reflected profiles shared by all transformed labels

## Observation model and price · 2026-12-19

On the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) use the
[transformed labels](prime_shared_distance.md)
\[
 \begin{gathered}
 n=166096853=2l+1,\quad l=83048426,\quad K=2^n,\quad
 S=2^{k-2046},\quad m=SW,\quad \Lambda=PW<2^{4062},\\
 N_e=A_e+ma,\quad 0\le a<K,\qquad
 Z=(C+\Lambda a)\bmod K,\quad C=P\lfloor A_0/S\rfloor\bmod K,\\
 Z_e=(Z-D_e)\bmod K,\qquad 0\le D_e<2^{4068}.
 \end{gathered}
\]
All shifts are frozen and \(a\) is uniform. Since \(\Lambda\)
is odd, \(Z\) is uniform. Compare bit \(i\) to bit
\(j=2l-1-i\), \(0\le i<l\). The predictor may receive
one of the following **entire profiles for all slots**
and process them jointly without any computational restriction.

* **Mismatch.** Give every single XOR bit. This gives exact
  reflected distances on any collection of blocks, with
  overlapping or adaptive blocks, arbitrary masks and weights.
* **Pair sum.** Give every single sum of the two bits in
  \(\{0,1,2\}\). This also gives counts of matched ones,
  matched zeros, and the total Hamming weight on any
  union of pairs. It leaves the orientation of 01 versus
  10 unspecified.

Allow adaptive remainders of \(a\), with path lcm at most
\(2^J\), and up to six announced candidates. The
probability of at least one prime among them is bounded by

| Whole profile | \(J\) | Sieve exponent \(z\) | Six-choice chance below |
|---|---:|---:|---:|
| Mismatch | 0 | 1,800,000 | .000061 |
| Mismatch | 1,000,000 | 1,300,000 | .000181 |
| Pair sum | 0 | 200,000 | .00055 |
| Pair sum | 80,000 | 160,000 | .00125 |

These bounds are unconditional over one uniform anchor.
They include the carry exception and allow the quotient
below to be revealed. All fixed training and private coins
are independent of the draw. For adaptive proof pass/fail
feedback, use the list on the all-failure path until the
first actual prime. Other measurements during proof need
their own accounting. No independence of primality events
or prime-density extrapolation is used.

**Work.** Put \(T=4196\). A borrow beyond the low
\(T\) bits on any slot requires \(Z\bmod2^T<2^{4068}\),
of probability at most \(2^{-128}\). As in the
[template construction](prime_shared_distance.md), there
are at most two shared interiors, including full wraparound.
A mismatch plane or the two planes XOR and AND specify the
respective profiles. Each shared interior plane contains
83,044,230 bits, or 10,380,529 bytes when packed. The
first mismatch plane alone has 83,044,230 independent fair
bits before conditioning. The total number of compared
pairs is 70,480,242,566 with one template and 70,563,286,796
with two. The pair sum also needs the second Boolean
operation or its equivalent. These counts omit the public
powers and grid setup, one dense multiplication by
\(\Lambda\), \(2^{24}-1\) Gray updates, low subtraction,
packing, arbitrary block summaries, ranking and proofs.
No measured timing or training gain is claimed.

## Characteristic functions after revealing the profiles

For the proof grant the lowest \(T+J\) and highest
\(T+J+1\) bits of \(Z\). This includes all power-of-two
remainders of the anchor needed, by odd inversion. In
the remaining \(L=l-T-J\) reflected pairs give the
profile of \(Z\). Call these observations \(F\). Except
on the borrow event they include the profiles of all
slots, since the changed low pairs lie at the visible
ends. Use this single-template information throughout
and add \(2^{-128}\) to the final probability.

Write \(\mathrm e(u)=\exp(2\pi i u)\) and
\(\widehat\nu_F(\theta)=\mathbb E[\mathrm e(\theta Z)\mid F]\).
The oriented pairs are independent conditional on the
base profile. For XOR alone at one pair the two possible
values of the answer give the mean absolute factor
\[
 \begin{split}
 \tfrac12\bigl(|\cos(A+B)|+|\cos(A-B)|\bigr)
       &=\max(|\cos A\cos B|,|\sin A\sin B|)\\
       &\le v(2^{i+1}\theta)v(2^{j+1}\theta),\\
 A&=\pi2^i\theta,\quad B=\pi2^j\theta,\qquad
 v(x)=\cos(\pi\|x\|/2),
 \end{split}
\]
where \(\|x\|\) is distance to the nearest integer.
Indeed \(\max(|\cos\pi x|,|\sin\pi x|)=v(2x)\).
Thus \(\mathbb E_F|\widehat\nu_F(\theta)|\) is bounded by
a product of \(v\) over **\(2L\) consecutive doublings**.
The same proof works for any fixed perfect matching on
the interior for the mismatch measurement.

For the ternary profile, 00 and 11 have no remaining
orientation, whereas 01 and 10 are equiprobable given
a mixed pair. Put \(D_i'=2^i-2^{2l-1-i}\), distinct
from the grid offsets. The mean absolute factor is
\[
     (1+|\cos\pi D_i'\theta|)/2
        \le \exp(-\pi^2\|D_i'\theta\|^2/4).
\]
Use \(2D_{i+1}'-D_i'=3\cdot2^i\) and the triangle
inequality in Euclidean norm across the \(L-1\) adjacent
pairs to obtain
\[
 \sum_{i=T+J}^{l-2}\|3\cdot2^i\theta\|^2
       \le9\sum_{i=T+J}^{l-1}\|D_i'\theta\|^2 .
\]
Hence the mean absolute coefficient is bounded by
a product over **\(L-1\) consecutive doublings** of
\(3\theta\), with \(v(x)=\exp(-\pi^2\|x\|^2/36)\).
The averaging here is over all base transcripts, before
restricting to any individual remainder.

## Returning to primes on the actual progression

Give away the quotient \(u=\lfloor(C+\Lambda a)/K\rfloor\),
\(0\le u<\Lambda\). It is determined by
\(Z=C-uK\bmod\Lambda\). Fix \(F\) and a path of the
adaptive odd remainders, combined into \(a=c\bmod Q\).
This leaf event is exactly
\[
                 Z=C-uK+\Lambda c\bmod\Lambda Q .           \tag{1}
\]
The power-of-two answers have already been supplied.
Charge this leaf reference mass \(1/(\Lambda Q)\).
For fixed \(F\) the reference masses sum to at most one:
first choose \(u\) uniformly, then simulate compatible
odd answers on one uniform integer modulo a common
multiple of all moduli in that decision tree. This is
a counting device, independent of the actual leaf masses.

Use the [Ramanujan square](prime_popcounts.md) over
squarefree integers through \(2^z\) coprime to \(mPQ\).
It majorizes the prime indicator of the original \(N_e\),
has constant \(1/G\), and coefficient of the Ramanujan
sum of denominator \(r>1\) bounded by
\[
       G|\gamma_r|\le 3^{\omega(r)}/\varphi(r)\le r^{-.84},
       \qquad r\le2^{2z},\qquad
       G^{-1}\le \frac{mPQ/\varphi(mPQ)}{z\log 2}.           \tag{2}
\]
These follow by the square expansion and the harmonic
sum grouped by radical. All prime factors of \(r\)
exceed 1129. In the four rows respectively use the
bounds \(12.597,27,12.597,23\) for the numerator of
the last expression. Without added remainders the
24 factors of \(P\) exceed \(2^{102}\), and the wheel
ratio is below 12.59690. Otherwise use the [inverse
Mertens bound](quadratic_line_radius_strip_square_budget.md)
through \(2^c\) for \(c=20,17\) at \(J=1000000,80000\),
respectively. Charge the remaining factors by the bit
length of \(PQ\), giving
\[
    1.782(c\log2)(1+1/(2(c\log2)^2))
                   \exp((J+2472)/(c(2^c-1))).
\]

Expand (1) by additive characters. At a primitive
numerator \(h\bmod r\) the phase of \(N_e\) is a
constant times a phase of \(Z\), since
\(a=(Z+uK-C)/\Lambda\) on this leaf. After the
indicator expansion the frequencies are
\[
        \theta=\frac{hmQ+t r}{\Lambda Q r}\bmod1,
           \quad 0\le t<\Lambda Q .
\]
They are all distinct within the leaf: multiplication
by \(\Lambda Q\) recovers the reduced fraction
\(hmQ/r\), and the remaining shifts are distinct.
The reduced denominator is odd and a multiple of \(r\).
Within \(2^{j-1}<r\le2^j\) it is at most
\(2^{B_j}\), \(B_j=4062+J+j\). Multiplication by
three cannot give zero since \(r\) is coprime to three.
It can merge at most three frequencies. This last cost
is needed for the ternary calculation.

For each \(j\) let \(\mathcal H_j\) consist of all nonzero
reduced odd-denominator fractions modulo one with
denominators through \(2^{B_j}\). Use the common set
\(\mathcal A_j=\mathcal H_j\setminus\{1/3,2/3\}\).
Neither deleted frequency occurs on any leaf since its
denominator must contain \(r>1129\). This exclusion
keeps tripling away from zero even after enlargement. Define
\[
  D(F)=\sum_{j=11}^{2z}2^{-.84(j-1)}
                     \sum_{\theta\in\mathcal A_j}
                                 |\widehat\nu_F(\theta)|.
\]
If the actual leaf mass given \(F\) is \(p\), the chance
of that leaf and a prime at its chosen slot is at most
\((p+D(F)/(\Lambda Q))/G\). This uses (2), the triangle
inequality and enlargement to the common set **inside
each leaf**. It charges neither a separate union over
slot choices nor a separate one over lcm values.
Sum the actual and reference masses, then average over
\(F\). The upper bound for six choices is
\[
             2^{-128}+\frac{6R_*}{z\log2}
                            (1+\mathbb E_F D(F)),            \tag{3}
\]
where \(R_*\) is the appropriate numerator cap in (2).

## A transition bound for very long denominators

In band \(j\) take words of length \(b=2B_j\). Distinct
fractions in \(\mathcal H_j\) have distinct initial
\(b\)-bit words by separation. Neither constant word
can occur. Multiplication by two permutes this set.
If \(T_0\) disjoint full windows of \(b\) consecutive
doublings fit, Hölder's inequality and this permutation
bound the product sum by
\[
    \sum_{\theta\in\mathcal H_j}
            \prod_{i=0}^{b-1}v(2^i\theta)^{T_0}.            \tag{4}
\]
Discard unused factors bounded by one. For mismatch
enlarge to \(\mathcal H_j\) before applying Hölder.
For the ternary case first triple \(\mathcal A_j\),
then enlarge its image to \(\mathcal H_j\) and multiply
(4) by at most three.

Call a change between adjacent digits a transition.
At each transition the corresponding doubled fraction
has distance at least \(1/4\) from the integers. For
the mismatch and ternary profiles respectively this
costs a factor at most \(\rho^{T_0}\) with
\[
                  \rho=2^{-1/9},\quad 2^{-1/41}
\]
since \(\cos(\pi/8)<2^{-1/9}\) and
\(\exp(-\pi^2/576)<2^{-1/41}\). Set \(p_0=\rho^{T_0}\).
The first bit and the set of changes determine the
whole word. Consequently (4) is at most
\[
                     2((1+p_0)^{b-1}-1).                   \tag{5}
\]

For low bands with a large remainder allowance, use an
improvement. Join successive transitions of gap at most
five into a cluster. Any last transition at position
\(i\le b-6\), numbering digits from one, is followed by
at least five equal digits of the opposite type to bit
\(i\). Its distance is at least \(31/64\). The factor
can then be replaced by \(p_1=\eta^{T_0}\), where
\(\eta=2^{-.45},2^{-.09}\) for mismatches and ternary
sums respectively, by direct substitution into \(v\).
An earlier transition in this cluster has at most five
possible backward gaps and costs \(p_0\). Thus one
specified internal endpoint costs at most
\(p_1/(1-5p_0)\). At most one terminal cluster can
end among the last five transition positions. It costs
at most \(5p_0/(1-5p_0)\) including its endpoint choices.
Allow all endpoint choices independently, dropping
overlap constraints. Remove the empty configuration
and use the exponential bound for the product. When
\(5p_0<1\), (4) is at most
\[
       2\left(\frac{\exp(bp_1/(1-5p_0))}{1-5p_0}-1\right).
                                                               \tag{6}
\]
This counts possible binary prefixes. It makes no
assumption that different digits of the frequencies
are random.

## Numerical margins

The smallest window count occurs at the larger
remainder allowance in the low bands. At the largest
band, \(J+2z\) is the same for both choices within
each profile. Use these conservative integer counts.

| Profile | Band limit \(j\), inclusive | Minimum \(T_0\) | Bound used |
|---|---:|---:|---|
| Mismatch | 100,000 | 74 | (6) |
| Mismatch | 500,000 | 54 | (5) |
| Mismatch | 1,500,000 | 32 | (5) |
| Mismatch | \(2z\) | 22 | (5) |
| Pair sum | 40,000 | 334 | (6) |
| Pair sum | 125,000 | 197 | (5) |
| Pair sum | \(2z\) | 102 | (5) |

On each first row \(p_0<1/256\). Also \(bp_1\)
is below .00027, by \(b\le2208124,\ p_1<2^{-33}\)
for mismatch and \(b\le248124,\ p_1<2^{-30}\)
for ternary. Equation (6) gives less than .041.
The geometric sum of the weights \(2^{-.84(j-1)}\)
from 11 onward is below .0068. Even with the factor
three the contribution is less than .00084.

For the remaining mismatch rows the values of
\(\log_2(1+p_0)\) are below .023, .12 and .25.
For the remaining ternary rows they are below .06
and .24. In each range substitute the corresponding
constant \(c\) into
\(1+2c(4062+J+j)-.84(j-1)\). It decreases with
\(j\) and is below \(-4000\) already at the first
band in that range. Even summing three times the
largest bound over every band gives less than
\(2^{-3900}\). Thus \(\mathbb E_F D(F)<.001\).
Substitution in (3) gives the four table entries.

The costs and guarantees concern only the transformed
words. Changing their pairing separately at each slot,
revealing the two oriented bits individually or supplying
an additional feature of the hidden anchor can go beyond
these information models. This calculation used no
production arithmetic, acquired labels, fitted models
or timing runs.
