# Address collisions in the sampled 23-reply parity

## Frozen checks · 2026-12-18

Use the [six screened block arrays](quadratic_line_radius_strip_blocks.md)
and their first 453 high blocks. Count all 5,566,464
planned taps, allowing adaptive subsets, overlapping
rows and both signs. Test whether equality of whole
addresses or of bit windows can eliminate significant
work in the final scalar after parity summation.

* Condition on the entire accepted sieve. For a fixed
  vertex use the exact signed arithmetic progression
  from the uniform cofactor. Predict simultaneous
  injectivity of all 65 high/low splits totaling 64
  bits with failure below .00038. Give a separate
  bound for 32 bits and for every central binary
  cut of the final coefficient functional.
* For arbitrary **sliding** windows also average over
  the paired cube digits. Use the sixteenth moment
  of the likelihood ratio, the exact quadratic
  difference and bilinear orthogonality. Test widths
  96, 104, 112 and 128 simultaneously over all shifts
  at each width. Predict a 96-bit collision bound
  below .00005, including the sampler exhaustion risk.
* At cube dimension two and primes 11, 13, 17 enumerate
  every local draw with forbidden digits \(1,-1\).
  Check the single and adjacent/opposite pair likelihoods.
  For \((\log_2 X,P,H)=(11,7,11),(13,17,7),(15,7,29)\)
  and \(L=1,3\), check every signed cofactor cell
  through width six, and try dropping rounding.
  Check the difference and bilinear estimate at
  \((Q,P)=(21,7),(35,7),(55,11)\), \(L=1,5\),
  widths two through four and window ends through
  nine, with both independent and shared digits.
* Use all 453 blocks, four low vertices, six arrays,
  \(P=7,L=1\), fixed seed 23453 and the true unit
  parity weights. At \(X=2^{13}, H=23\) compare the
  signed, repeated positions with direct positive
  points after summation. Seek an incorrect answer
  from cancelling on a truncated address alone. At
  \(X=2^{127},H=2^{61}-1\) check the address calculation
  and rank at wide cuts. No target powers, new prime
  labels or accelerators. One low-priority thread.

## The coefficient after XOR

Use \(X=2^{166096417},\ d=166096414,\ J=2^d-1\),
\(A=X-1\), and the 755,450-bit split wheel \(L\).
The [screened cube](quadratic_line_radius_strip_cube.md)
has 2,048 low vertices and the retained blocks are
\(0\le h<453\). For each of six independent cubes and
\(i=v+2048h\), the digit \(j_i\bmod P\) depends only
on \(v\), while \(j_i=a_H+i b_H\bmod H\) with independent
uniform cofactor parameters. The [period](quadratic_line_radius_strip_repair.md)
is \(Q=PH>Y=A/(L\sqrt X)\), with
\[
 2^{82292758}<Q<2^{82292760},\quad
 H>2^{34650771},\quad (Q-Y)/Q<2^{-150}.
\]
Write \(y_i=1+2j_i\bmod 2Q\) in \([-Q,Q)\),
\(T_i=((Ly_i)^2-1)/8\). The [common section](quadratic_line_radius_strip_pieces.md)
is \(B_a=[q^{1+X(8a+5)}]\Delta^9\). For any selected
set \(S\) of positive-label slots the actual response is
\[
    [z^J]\left(\sum_{a=0}^J B_a z^a\right)
             \left(\bigoplus_{i\in S} z^{T_i}\right)
       = \bigoplus_{i\in S}B_{J-T_i}.
\]
Here \(J-T_i\) is the bitwise complement in \(d\) bits.
Thus every address equality test below gives exactly
the same result on both sides of the subtraction.
The first row uses \(6\cdot2048(165+123)=3538944\)
taps, and the union of all seven initial rows uses
\(M=5566464\). Treat repeated visits to the same slot
by their XOR multiplicities. One event on these \(M\)
slots covers every initial row, every linear combination
of rows and every adaptive descent.

## Condition on the entire split sieve

Even conditional on all screened cube digits, any
two different cofactor digits are independent uniform
residues. Within one array their index difference is
a unit modulo \(H\), including for a shared low vertex.
In signed coordinates each slot is therefore uniform on
\[
      y=2(r+Pt)-Q,\qquad 0\le t<H
\]
for its fixed \(0\le r<P\). The probability that any
slot falls outside \(|y|<Y\) is at most
\(M((Q-Y)/Q+2/H)<2^{-126}\). The larger positive range
is used for the parity even when the prize core is
smaller. Exact equality of two addresses requires equal
or opposite \(y\), costing at most \(2/H\) per pair.

### Simultaneous low and high bits

Take \(h\) leading and \(l\) trailing bits of \(T\),
\(w=h+l\). In the progression above every value of
\(T\bmod 2^l\) occupies precisely two residue classes
of \(t\bmod 2^{l+1}\). Indeed \(Ly\) runs through the
odd classes modulo \(2^{l+2}\), and an odd square
\(1+8c\bmod 2^{l+3}\) has four roots, paired under
addition of \(2^{l+2}\). This also works for \(l=0\).

For high index \(0\le j<2^h\) the absolute argument
lies in a real interval of length at most
\[
      \frac{\sqrt X}{L\,2^{h/2}}(\sqrt{j+1}-\sqrt j).
\]
This follows by solving \(j2^{d-h}\le T<(j+1)2^{d-h}\)
and dropping the positive one inside both square roots
to increase their difference. On each sign, count
the two trailing-bit progressions with at most one
endpoint error each. With \(\kappa=X/(X-1)\), the
probability of any particular cell \((j,c)\) is at most
\[
      g_j+4/H,\quad
      g_j=\kappa\,2^{-l-h/2}(\sqrt{j+1}-\sqrt j).
\]
The cell probabilities may sum to less than one because
of clipping. For two slots, apply the bound to one
distribution and then to the other in the weighted
term. Since \(\sum_{j,c}g_j=\kappa\), the probability
of a collision is at most
\[
 \kappa^2\,2^{-w}\sum_{j=0}^{2^h-1}
       (\sqrt{j+1}-\sqrt j)^2+4(1+\kappa)/H.
\]
The sum is one for \(h=0\). For \(h>0\) it is at most
\(1+(1+h\log 2)/4\) by bounding the \(j\ge1\) terms
by \(1/(4j)\). The extra logarithm accounts for the
large first bins of a squared variable.

Multiply by \(\binom M2\) for expected colliding pairs
or an upper bound on any collision. The last column
adds the estimates for every split \(h+l=w\).

| Bits | Low only | High only | All splits |
| ---: | ---: | ---: | ---: |
| 32 | 3,607.19 | 24,511.49 | 478,837.83 |
| 64 | \(8.399\cdot10^{-7}\) | .000010365 | .000370957 |
| 80 | \(1.282\cdot10^{-11}\) | \(1.937\cdot10^{-10}\) | \(8.493\cdot10^{-9}\) |

At 32 bits a bucket with \(k\) taps loses at most
\(\binom k2\) occupied cells relative to distinct
addresses, and at most \(2\binom k2\) terms on parity
folding. Even grouping by the leading 32 bits could
remove fewer than 49,023 terms in expectation under
this optimistic parity count. Coarse equality alone
does not justify deleting the original terms.

### Rank of the summed functional

At a binary cut \(b\), put a one at row
\(\lfloor(J-T_i)/2^b\rfloor\) and column
\((J-T_i)\bmod 2^b\) for each selected slot, combining
duplicates by XOR. This is the matrix of coefficients
of the final parity as a linear functional of the
section bits. Simultaneous uniqueness of the low and
high 64 bits makes it a partial permutation matrix at
**every** cut \(64\le b\le d-64\). The joint collision
cost of these two tests is below .000011205.

The rank over \(\mathbb F_2\) is exactly \(|S|\),
including 3,538,944 for row one. Stacking the seven
initial functionals along the row axis has rank
5,566,464, since every column used by a slot is
nonempty and the columns have disjoint support. Thus
an identity using a sum of products of one high-word
weight and one low-word weight against arbitrary
section entries needs at least that many terms in the
respective cases. This concerns the actual sampled
functional after combining the weights. An identity
specific to the values of \(B_a\) could avoid this cost.

## Every sliding window, including the middle

Conditioning on all the sieve digits suffices for the
two ends. To handle the interior we average over their
actual joint law. For slots sharing a vertex in the
same word use a reference pair of uniform signed draws
with the same residue modulo \(P\). Otherwise use
independent uniform signed draws. Both references
include all residues before the extra sieve. In both
cases the joint cofactor law is already exact.

### Transfer to the accepted cube

At one split prime \(p\) write \(m=2048,\ n=2^{20}\),
\(t=2/p,\ \ell=1-2m/n\). A local likelihood ratio
\(r_p\) is relative to the uniform allowed digit law
at one vertex or the product of uniform allowed laws
at two distinct vertices of one cube. For \(j=1,2\)
specified allowed digits and cube acceptance \(A_p\),
\[
 r_p=(1-t)^j\Pr(A_p\mid\text{specified})/\Pr(A_p).
\]
By [three-vertex independence](quadratic_line_radius_strip_cube.md)
the conditional numerator is at least
\((1-t)^j(1-(m-j)t)\ge1-mt\). Inclusion-exclusion
through pairs puts the denominator in
\([1-mt,1-mt+\binom m2t^2]\). Therefore
\[
    1-\binom m2t^2/\ell\le r_p\le1/(1-mt)
          \le1+mt/\ell,\qquad
    \operatorname{Var}(r_p)\le m\binom m2t^3/\ell^2 .
\]
The variance uses mean one and the product of the
upper and lower deviations. With \(\sum t<.265\),
the sum of variances is below .004172. Taylor's
inequality on \([0,1/\ell]\) gives
\(\mathbb E r_p^{16}\le1+120\ell^{-14}\operatorname{Var}(r_p)\).
Multiply over primes, allowing two independent products
when the slots lie in different arrays. The log of the
sixteenth moment is below 1.058. The reference chance
of the necessary allowed digits is at least \(.76936^2\).
Hölder's inequality now gives, for every event \(E\)
depending on this pair,
\[
      \Pr_{\rm cube}(E)
        \le e^{1.058/16}
          \left(\frac{\Pr_{\rm ref}(E)}{.76936^2}\right)^{15/16}
        <2\,\Pr_{\rm ref}(E)^{15/16}
\]
for positive reference mass. This accounts for the
tilt and pair dependence of the accepted cube.

### Exact carries and a rectangular sum

Let \(F=P\) for the shared-digit reference and \(F=1\)
otherwise. Write \(K=Q/F\). The reference pairs of
unsigned indices are \(u,u+Fh\in[0,Q)\), each with
probability \(1/(QK)\). For \(y=2u-Q\), the exact
address difference, with all carries, is
\[
     D(u,h)=L^2Fhu + L^2Fh(Fh-Q)/2 .
\]
For a window of width \(w\) ending just below bit \(k\)
from the low end, put \(B=2^k,\ R=B/2^w\). Equality
of these bits requires \(\|D(u,h)\|_B<R\), where
the norm is distance to the nearest multiple of \(B\).
This necessary condition allows carries in either
direction. For an upper bound extend to the whole
rectangle \(0\le u<Q,\ |h|<K\), keeping the original
denominator \(QK\). The doubled horizontal range is
charged below.

For \(96\le w\le128\) we prove the uniform estimate
\[
 \Pr_{\rm ref}(\text{equal window at }k)
        \le 2^{-w}\left(12+2^{27+k-d}\right).
\]

* **Low end**, \(k\le34650500\). Conditional on the
  residues modulo \(P\), a length-\(k\) suffix has
  probability at most \(2^{-k}+2/H\) per value by
  the two root classes. Summing over \(2^{k-w}\)
  possibilities proves the estimate directly.
* **Middle**, \(34650500<k<84000000\). Set
  \(s_0=2^{w-1}\). For \(\|x\|_{\mathbb R/\mathbb Z}
  <2^{-w}\) the normalized Fejér sum
  \[
      \left|s_0^{-1}\sum_{j=0}^{s_0-1}e^{2\pi i jx}\right|^2
             \ge 4/\pi^2
  \]
  by the sine bounds on \([0,\pi/2]\). Its Fourier
  weights are nonnegative and sum to one. At
  \(x=D(u,h)/B\), the constant coefficient contributes
  less than \(2/s_0\) on the rectangle. For each
  \(0<|j|<s_0\) put \(b=B/\gcd(j,B)>2^{k-w}\).
  In the sum over \(u\), the phase is linear with
  frequency a unit times \(h\bmod b\), since \(L,F\)
  are odd. Cauchy–Schwarz over \(h\) removes its
  remaining phase. Each class occurs at most
  \(1+2K/b\) times. Orthogonality over one period
  gives squared sums totaling at most \(bQ(1+Q/b)\),
  by counting pairs \(u=u'\bmod b\). Thus the square
  of the normalized nonconstant sum is at most
  \[
       \frac{2K(1+2K/b)bQ(1+Q/b)}{(KQ)^2}
       =\frac4b+\frac4Q+\frac2K+\frac{2b}{KQ}.
  \]
  Both \(b\) and \(K\) exceed \(2^{34650000}\);
  \(KQ/b>2^{32000000}\). The resulting square root
  is below \(2^{-w-4}\). Multiplying the constant
  and remaining terms by \(\pi^2/4<2.5\) gives
  less than \(11\cdot2^{-w}\).
* **High end**, \(k\ge84000000\). Charge \(h=0\) by
  \(1/K\). For \(h\ne0\) let \(a=L^2F|h|\). At most
  \(aQ/B+2\) intervals within distance \(R\) of a
  multiple of \(B\) can meet the linear progression.
  Each contains at most \(2R/a+1\) points. Summing
  on both signs and dividing by \(QK\) gives at most
  \[
    1/K+4\cdot2^{-w}+2L^2Q/B+
           \frac{8R}{L^2Q^2}(1+\log Q)+4/Q .
  \]
  Here \(L^2Q<2^{83803660}\),
  \(L^2Q^2>2^{d+2}\) and \(1+\log Q<2^{26}\).
  The final harmonic correction in the proposed
  estimate covers the concentration near zero.

With \(\beta=15/16\), apply the transfer and
\((a+b)^\beta\le a^\beta+b^\beta\) to sum over every
pair and every window end. The total is bounded by
\[
 2\binom M2\,2^{-w\beta}
     \left(d\,12^\beta+\frac{2^{27\beta}}{1-2^{-\beta}}\right).
\]
Charge clipping and the [sampler's six-attempt limit](quadratic_line_radius_strip_cube.md)
separately. The latter costs at most
\(6\cdot1937662(2^{-128}+4096/2^{20})^6+2^{-100}
<4.131\cdot10^{-8}\). Each row below is a simultaneous
bound on all shifts and all planned taps at the given
width. Success at a shorter width implies success at
all longer widths.

| Window bits | Collision or clipping, unrestricted draws | Including sampler exhaustion |
| ---: | ---: | ---: |
| 96 | .000044895 | .000044937 |
| 104 | \(2.481\cdot10^{-7}\) | \(2.894\cdot10^{-7}\) |
| 112 | \(1.371\cdot10^{-9}\) | \(4.268\cdot10^{-8}\) |
| 128 | \(4.182\cdot10^{-14}\) | \(4.131\cdot10^{-8}\) |

Thus any split into groups each containing a contiguous
96-bit window also has the full matching rank on the
corresponding event. These probabilities quantify
duplicate-work opportunities. The original search
handles collisions, so this analysis does not require
abandoning a draw or reducing its discovery floor.

## Work through recovery

Cache a computed section bit by its original slot,
including uses during descent. The cumulative number
of distinct slots through the successive initial
questions is 3,538,944, 4,583,424, 5,099,520, 5,357,568,
5,480,448, 5,541,888 and 5,566,464. Descent stays
within the first nonzero row. One packed bit per
planned position takes 695,808 bytes, with the known
row order determining which bits have been filled.
This changes the separate scan cap of 7,716,863 visits
by a factor of **1.3863** for individual cached lookups.
A fused parity oracle need not expose the individual
bits for caching.

Keep all 6,291,456 padded slots at 1 ms, 75 days for
the split sieve, local rejection sampling, CRT, setup,
retries and decoding, plus two 25.722–38.582 day paths
for the deterministic proof and independent replay.
The [block model](quadratic_line_radius_strip_blocks.md)
allows 3,888,547,116 random bytes. At free, 1 ms and
square-cost doubling the remaining seconds per cached
bit are 3.702, 3.642 and 3.302 respectively, compared
with 2.670, 2.627 and 2.382 per separate visit. The
actual section acquisition time remains open. These
results need no prime labels, ranking or training.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_windows.py
~~~

The [replay](quadratic_line_radius_strip_windows.py)
used 1.12 user and .01 system seconds, 1.18 wall
seconds and 20,430,848 bytes peak RSS on the M4.
Of 8,441 small cube draws, 4,715 passed the sieve.
All 889 likelihoods and 1,674 cell histograms passed.
Dropping the endpoint error failed 5,821 of 8,035
nonempty cells. Among 366,696 quadratic differences,
replacing exact bucket comparison by a one-sided
residue check changed 48,953. All 720 Fourier tests
and 216 window bounds passed. The small complex sums
use floating point as controls for the analytic bound.

The repeated-cofactor miniature included 6,107 positive
positions. Its seven rows cancelled 8,220 visits with
multiplicity by exact address. Cancelling instead on
low bits alone changed 20 of the 49 tested answers.
The larger address-only miniature had 8,798 positive
positions and zero exact cancellations in seven rows.
All 21 tested row–cut combinations had distinct high
and low coordinates, hence the predicted rank.
