# Dispersed anchor bits together with adaptive odd remainders

## Question · 2026-12-19

On the [dyadic draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), give a selector
the complete grid and allow six proofs of its choice.
How much can it gain by querying individual bits of the
common anchor and interleaving arbitrary odd remainder
queries? The [earlier two-window sieve](selector_sieve.md)
treats bit queries on an independent parameter after the
trial residues have been fixed. Here the queried bits are
of the **same integer** whose residues are returned.
Its quotient by an observed modulus can have very biased
digits. The proof below keeps the residue indicator in
the Fourier calculation.

Write \(n=166096853\), so \(0\le a<2^n\) is uniform.
Every slot is \(N_e=A_e+ma\), with the frozen grid
specifying \(A_e\) and the prime factors of \(m\) exactly
the primes through 1129. Put \(R=m/\varphi(m)<12.59690\).
All labels exceed \(2^{332192807}\). At each leaf allow
at most one million distinct queried anchor bits, in any
positions, and an odd query lcm \(q\le2^J\). A power-of-two
part of a modulus can be charged to the union of queried
low bits. Repeated or overlapping queries pay only once.

| Odd lcm bit budget \(J\) | Small-prime cutoff | Sieve level \(2^z\) | Chance of at least one prime among six |
|---:|---:|---:|---:|
| 0 | 1129 | \(2^{36000000}\) | \(<3.04\cdot10^{-6}\) |
| 256 | 1129 | \(2^{36000000}\) | \(<3.11\cdot10^{-6}\) |
| 1,000,000 | \(2^{6400}\) | \(2^{39000000}\) | \(<.00176\) |
| 20,000,000 | \(2^{150000}\) | \(2^{30000000}\) | \(<.0535\) |

The first two bounds hold conditionally on each attainable
terminal transcript of the information queries along the
all-failure path. The other two average over the actual
uniform anchor. All are unconditional mathematical bounds,
allowing arbitrary computation and training independent
of the hidden draw. To include adaptive pass/fail feedback,
make the information tree follow the path on which every
proof fails. The first prime attempted must be in its list.
Give credit for any true prime in this list, even if the
proof or replay would fail. No independence of labels is
used. The [projected proof times](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) give
about 38.58–48.19 days per path. Six attempts plus one
replay and 75 reserve days fit only the favorable end.
The bounds give the selector all six at no cost.

## The reference mass of an adaptive transcript

Freeze all independent randomness. At a leaf let \(u\)
be the number of specified bits and \(a=c\bmod q\)
the combined consistent odd congruence. Write \(E_0\)
for expectation over independent fair unspecified bits.
Define
\[
       p_L=2^{-u}E_0[\,a=c\bmod q\,],\qquad
       r_L=2^{-u}/q .
\]
The first is the actual leaf probability. The reference
masses \(r_L\) also sum to one on a complete query tree.
Indeed one may simulate answers using a fair binary
string and an **independent** uniform integer modulo the
lcm of all odd moduli used anywhere in the finite tree.
Along a path the odd answers then have probability \(1/q\)
by CRT, including repeated queries. Incompatible answers
within either source have zero mass. Assign failure
to missing or impossible continuations if needed. It
suffices that the reference masses of the actual leaves
sum to at most one. The argument does not count all
possible moduli as separately attempted experiments.

## Prime majorant and shifted frequency bands

Let \(Z=2^z\) with the level in the table, and let
\(\mathcal D\) consist of the squarefree integers through
\(Z\) whose primes exceed the indicated small-prime cutoff
and do not divide \(q\). Write \(c_d\) for the Ramanujan
sum and use the [square majorant](selector_sieve.md)
\[
 U(N)=\left(\frac1G\sum_{d\in\mathcal D}
         \frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2,\qquad
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)} .
\]
It is one at every prime label. It is nonnegative
elsewhere. Expanding \(c_p^2=(p-1)+(p-2)c_p\) gives
\(U=\sum_r\gamma_r c_r\), with constant \(1/G\) and
\[
     G|\gamma_r|\le 3^{\omega(r)}/\varphi(r).
\]
Each \(r\) is squarefree, coprime to \(mq\), and at
most \(Z^2\). At cutoff at least \(2^\alpha\), use
\(\alpha=10,6400,150000\) respectively. Each retained
prime satisfies \(3p/(p-1)<4\), giving
\(G|\gamma_r|\le r^{-1+2/\alpha}\).
For the two 1129 rows we also use
\[
       G|\gamma_r|\le 2^{131072}r^{-7/8}.                   \tag{1}
\]
Indeed at most 65,536 prime factors are below \(2^{16}\),
and all other factors cost at most \(p^{1/8}\) after
pulling out \(1/r\).

For one slot and one denominator band
\(2^{j-1}<r\le2^j\), expand the residue indicator by
\[
  [a=c\bmod q]=q^{-1}\sum_{l=0}^{q-1}
                      \exp(2\pi i l(a-c)/q).
\]
The frequencies to be tested on the anchor are
\[
             \theta=\frac{m h}{r}+\frac lq\bmod1,
                     \qquad (h,r)=1,\quad h\bmod r.         \tag{2}
\]
All are distinct and separated circularly by at least
\(1/(q\,2^{2j})\). Multiplication by \(q\) recovers
the reduced fraction of denominator \(r\), and differences
have denominator dividing \(qrr'\). Multiplication by
a power of two permutes the set since all denominators
are odd. This costs **one** factor \(q\) in the spacing,
even for unrelated large moduli on different leaves.

Take two disjoint contiguous anchor windows of equal
length \(B\) with \(u_1,u_2\) specified bits in them.
For the normalized characteristic function of one
window, Parseval gives squared norm \(2^{-B+u_i}\).
The sum of its squared magnitudes on (2) is at most
\[
                 (q2^{2j}+4\pi\,2^B)2^{-B+u_i}.
\]
For an elementary proof, average \(|F|^2\) on disjoint
arcs of length equal to the separation bound and add
the integral of \(|(|F|^2)'|\) on those arcs. This
integral over the whole circle is at most
\(2\|F\|_2\|F'\|_2\le4\pi\,2^B\|F\|_2^2\).
The positions of the windows merely permute the
frequencies. All other independent bit factors have
modulus at most one. Cauchy–Schwarz on the two windows
bounds the absolute contribution to
\(2^{-u} E_0([a=c\bmod q]U(N_e))\) for this band by
\[
 \frac{r_L}{G}\,
  16\cdot 2^{\max(0,J+2j-B)+(u_1+u_2)/2}
        \max_{r\text{ in band}}G|\gamma_r| .                \tag{3}
\]
Empty bands cost zero. In particular the reference mass
survives the Fourier expansion; a tiny actual cell does
not create a large unconditional error.

## Small frequencies for the first two rows

For any nonintegral rational of odd denominator through
\(2^{500}\), even after one million dispersed bit fixes,
\[
        |E_0\exp(2\pi i\theta a)|<2^{-1500}.                \tag{4}
\]
To prove it take 320,000 disjoint windows of 512 bits.
In the last 500 places of each, some \(2^i\theta\)
has distance at least \(1/4\) to the integers. Until
that point the distance doubles from at least \(2^{-500}\).
If \(u_i\le12\) positions in this window are fixed, look
back at most \(u_i\) places from the peak to a free bit,
including the peak itself. Its distance is at least
\(2^{-u_i}/4\). A free bit contributes
\(|\cos(\pi 2^i\theta)|\), at most
\(\exp(-\pi^2\|2^i\theta\|^2/2)\). Hence the logarithm
of the product is bounded above by
\[
     -\frac{\pi^2}{32}\sum_i(4^{-u_i}-4^{-12}).
\]
For \(u_i>12\) the subtracted term only weakens the
bound. Convexity and the mean \(u_i\le25/8\) give
an average of \(4^{-u_i}\) greater than \(1/80\).
This proves (4), including adversarial placements.

In the first two rows \(p_L/r_L=1\pm2^{-1244}\)
by (4) on the nonconstant residue frequencies.
For \(j\le244\), all nonconstant frequencies (2)
have denominator at most \(2^{500}\). Across these
bands there are at most \(q2^{488}\) terms, each
costing at most \(2^{-1500}r_L/G\), so together they
cost at most \(2^{-756}r_L/G\). At the larger cutoffs
no bands through \(j=\alpha\) occur.

## Remaining band arithmetic

If \(J+2j\le\lfloor n/2\rfloor\) use \(B=J+2j\).
With \(w=\lfloor n/B\rfloor\) full windows choose
the two with fewest fixed bits. Then
\[
       (u_1+u_2)/2\le10^6/w
              \le\frac{10^6(J+2j)}{n-J-2j}.                \tag{5}
\]
For \(j\le10^6\), the last fraction is at most
\((J+2j)/163\) for \(J\le10^6\) and at most
\((J+2j)/144\) for \(J=20\cdot10^6\).
The exponents in (3), excluding \(r_L/G\), are
therefore at most
\[
       4+(J+2j)/c -(j-1)(1-2/\alpha),
\]
with \(c=163\) or 144. They are below \(-170\)
at the first band of each row, namely \(245,245,6401\)
and \(150001\), and decrease thereafter. For
\(j>10^6\) with two full windows, \(10^6/w\le500000\)
suffices.

For the last bands take \(B=\lfloor n/2\rfloor=83048426\).
The exponent is bounded by
\[
   4+J+2j-B+500000+
   \begin{cases}
     131072-7(j-1)/8& (J\le256),\\
     -(j-1)(1-2/\alpha)& (J\ge10^6).
   \end{cases}
\]
It increases with \(j\), so check \(j=2z\).
The first two rows give less than \(-10^6\), the
other two less than \(-2\cdot10^6\).
Even charging all \(2z<2^{27}\) bands at \(2^{-170}\),
the total nonconstant error is below \(2^{-140}r_L/G\).

## Summing adaptive leaves and prices

For each slot picked at this leaf the majorant thus gives
\[
 \Pr(L\text{ reached and }N_e\text{ prime})
         \le(p_L+2^{-140}r_L)/G .
\]
This inequality accounts for exceptional transcripts
directly. If desired, actual leaves with \(p_L<2^{-70}r_L\)
have total probability at most \(2^{-70}\). Elsewhere
the relative error is at most \(2^{-70}\). In the first
two rows (4) already gives a uniform result on every
attainable leaf.

For replication group the harmonic sum through \(Z\)
by its radical and remove primes excluded from
\(\mathcal D\). This gives
\[
 \frac1G\le
   \frac1{z\log 2}
     \prod_{p\le X_0}(1-1/p)^{-1}
     \prod_{\substack{p\mid q\\p>X_0}}(1-1/p)^{-1}
   \le\frac{R_0}{z\log 2}
       \exp\left(\frac{J}{\alpha(X_0-1)}\right),
\]
where \(X_0\) is the cutoff and \(R_0\) its inverse
product. Use \(R_0<12.59690\) at 1129 and the
[Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md)
\(R_0<1.782\alpha\log2(1+1/(2(\alpha\log2)^2))\)
at the two larger cutoffs. Summing the bounds for six
slots over the leaves gives the displayed table.
Neither proof timing nor a fitted selection model
enters the density proof.

**Why individual large-modulus cells can fail.**
Take \(q=2^{1000000}-1\). Split the anchor into
million-bit chunks and set the eight highest bits of
each full chunk to zero. The sum of the 166 full
chunks plus the shorter final chunk is then below
\(q\), and equals \(a\bmod q\). The answer zero
isolates the single anchor zero. Its true mass is
\(2^{-n}\), far smaller than its reference mass.
A uniform pointwise argument based on the number
of nominally free bits would fail on this transcript.

These bounds cover selections using the specified
information from a uniform dyadic draw. Extra arithmetic
measurements of unrevealed digits, intentionally chosen
anchors, and information returned by a proof attempt
beyond its pass/fail bit require separate treatment.
No arithmetic jobs, label collection or model training
were used in this calculation.
