# Choosing positions after seeing the prime screen

At the \(2^{40}\) cutoff, a rule that sees the complete survivor map
of one [unwrapped grid](grid_order_new_theta36_rowjump.md#choosing-the-grid)
has **less than a 15.608% chance** to name a prime in 731 guesses.
This includes arbitrary overlap scores, trained predictors and adaptive
choices with binary feedback. The rule can even see the first prime that
struck every eliminated position. At \(2^{50}\) the calculation covers
11,450 visible rows. Arbitrary rankings of the entire \(2^{50}\) map
remain open. A [local scoring bound](grid_order_new_theta36_rowrank.md)
covers all 16,384 sampled rows and the extra physical rows used by the
9 × 9 model when each score uses its own row, column and patch.
[Reproduction script](grid_order_new_theta36_rowmask.py)

| Screen through | Visible rows | Chance of naming a prime, upper |
|---:|---:|---:|
| \(2^{36}\) | 16,384 | 0.371% |
| \(2^{38}\) | 16,384 | 0.877% |
| \(2^{39}\) | 16,384 | 1.899% |
| \(2^{40}\) | 16,384 | 15.608% |
| \(2^{46}\) | 12,800 | 12.673% |
| \(2^{46}\) | 12,900 | 30.318% |
| \(2^{50}\) | 11,300 | 9.589% |
| \(2^{50}\) | 11,450 | 34.187% |

Use \(N=332192810,\ D=\lceil 2^N/q\rceil,\ L=221243946\).
Fix any [eligible q](grid_order_new_theta36_screenyield.md#choosing-the-progression).
Thus \(D>2^L\), every prime in q exceeds \(2^{988999}\), and
\(q/\varphi(q)<1+2^{-492}\). Draw Z uniformly in \([0,D)\),
V uniformly in \([1,\lfloor D/2^{48}\rfloor]\), and 16,384 independent
row indices t uniformly in \([0,T)\), \(T=2^{24}\). All draws are
independent. There are \(w=9770\) columns per row with labels
\[
 n_{t,i}=1+q(D+Z+tV+i),\qquad 0\le i<w .
\]

Fix the m visible row slots before drawing the grid. The rule receives
q, V, all row indices, Z modulo the product of the primes through B
in the table below, and the first-strike history through \(Y=2^y\)
of the \(A=mw\) visible positions. It may name any grid addresses,
including hidden ones. Each answer says only whether the label is
prime. Fix any training data and random choices independently of
the hidden start before using the disclosed information. Follow the
all-fail path to obtain the list of up to 731 nominations. Success
requires a prime on that list. The bounds average over V, all row
indices and Z. Raw Z, full labels and additional tests that reveal
more information lie outside this observation model.

The count of 731 comes from [one full write per binary square](grid_order_new_theta36_rowjump.md#how-many-tests-are-necessary)
in 365 days at 320 GB/s. The theorem bounds nominations, so a new
way of testing more positions needs its own calculation.

## The information in a screen

Fix V and the row indices. For each prime \(B<p\le Y\), the visible
positions still active before p forbid some residues of Z modulo p.
Write \(g_p\) for their distinct count divided by p, and \(H_p=1\)
if p strikes at least one active position, zero otherwise. A strike
fixes \(Z\bmod p\), since q is invertible. A miss imposes exactly
the avoidance of those residues. For a realized transcript put
\[
 Q=\prod_{p\le B}p\prod_{H_p=1}p,\quad
 E=\sum_{H_p=0} g_p\log_2p,\quad F=\log_2 Q+2E .
\]
If the residues at each prime were independent and uniform, the same
transcript would have probability
\[
 \pi=\frac1Q \prod_{H_p=0}(1-g_p).
\]
This follows by revealing one prime at a time. These weights sum to
one over all possible transcripts in that ideal experiment. We use
the actual finite start interval for both probability bounds below.

## Cost of a typical transcript

For \(B\le x\le Y\), let \(S_x\) count visible survivors with
multiplicity, \(C_x=\prod_{p\le x}(1-1/p)^{-1}\), \(M_x=A/C_x\).
Use the [explicit bounds](grid_reciprocal_wide.md#draw-and-size-bounds)
\(C_\pm(x)=e^\gamma\log x(1\pm0.2/\log^2x)\), and
\(M_\pm(x)=A/C_\mp(x)\). Unmarked logs are natural.
The [survivor moment calculation](grid_order_new_theta36_rowjump.md#effect-of-limiting-the-long-tests)
gives, averaging over Z, V and row indices,
\[
 \|S_x-M_x\|_2 \le \sigma(x)=
 \sqrt{M_+(x)(1+(m-1)/T)+18(M_+(x)/w)^2+2^{-650}} .
\]
For \(x<T\), restrict the cross-row product to primes through x
dividing the difference of row indices. The same positive expansion
has mean excess at most 18, since the upper product only loses factors
greater than one. The order-255/256 inclusion and exclusion estimates
at \(2^{50}\) apply throughout, with error \(<2^{-820}\) per position
or pair. Summing the errors in the centered second moment costs at
most \(3A^2 2^{-820}<2^{-650}\).

Write \(b_p=M_{p-}/p=M_{p-}-M_p\), where the minus subscript
denotes the left limit. Each B ensures \(b_p\le M_+(B)/B<1/2\).
As \(H_p\le S_{p-}-S_p\) and \(g_p\le S_{p-}/p\),
\[
 H_p+2g_p(1-H_p)
 \le 2b_p+(1-2b_p)(S_{p-}-S_p)
       +2(S_{p-}-M_{p-})_+/p .
\]
Multiplying by \(\log_2p\) and summing gives the deterministic term
\[
 F_0=\log_2\prod_{p\le B}p+
       \sum_{B<p\le Y}(3b_p-2b_p^2)\log_2p .
\]
The centered drops have increasing weights
\((1-2b_p)\log_2p\le y\). Summation by parts leaves the initial
weight and its positive increments on the earlier centered counts,
and the negative final weight on the last. Their combined \(L^2\)
norm is at most \(y(\sigma(B)+\sigma(Y))\) by the triangle inequality
and decreasing \(\sigma\). The positive parts cost at most
\(2y\sigma(B)\log(C_+(Y)/C_-(B))\) in the same norm, using
\(\sum_{B<p\le Y}1/p\le\log(C_Y/C_B)\). Write \(\sigma_F\) for
the sum of these two bounds. Then for any \(\tau>0\),
\[
 \Pr(F>F_0+\tau)\le(\sigma_F/\tau)^2.
\]

To evaluate \(F_0\), put \(b=\log B,\ t=\log Y\) and
\(a_\pm=Ae^{-\gamma}/(1\mp0.2/b^2)\). Thus
\(a_-/\log x\le M_x\le a_+/\log x\). Partial summation gives
\[
 \sum b_p\log p=M_B b-M_Y t+\int_B^Y M_x\,dx/x
 \le f=M_+(B)b-M_-(Y)t+a_+\log(t/b).
\]
Also \(b_p\log p\ge a_-/p\). Applying partial summation to
\(\sum b_p/p\) gives
\[
 \sum b_p^2\log p\ge
 h=a_-\left(\frac{M_-(B)}B-\frac{M_+(Y)}Y-
        \frac{a_+}B(1/b-1/b^2+2/b^3)\right).
\]
Indeed the subtracted integral \(\int_B^Y M_x dx/x^2\) is bounded
after \(x=B e^u\) by integrating \(1/(b+u)\le1/b-u/b^2+u^2/b^3\)
against \(a_+e^{-u}/B\) for \(u\ge0\). The replay counts primes in
bins of width 160 and uses the right endpoints to verify
\(\sum_{p\le B}\log p<1.0005B\) for every B. Thus
\(F_0\le F_*=(1.0005B+3f-2h)/\log 2\).

| y | m | B | \(\tau\) | \(F_*\), rounded up | \(\sigma_F\), rounded up | s |
|---:|---:|---:|---:|---:|---:|---:|
| 36 | 16,384 | 11,200,000 | 12,750,000 | 177,280,748 | 314,311 | 15,426,535 |
| 38 | 16,384 | 11,200,000 | 7,800,000 | 198,304,698 | 342,130 | 7,389,560 |
| 39 | 16,384 | 11,200,000 | 5,100,000 | 208,409,029 | 356,300 | 3,687,394 |
| 40 | 16,384 | 11,200,000 | 1,490,000 | 218,258,607 | 370,636 | 567,605 |
| 46 | 12,800 | 9,100,000 | 1,830,000 | 217,512,380 | 390,934 | 770,719 |
| 46 | 12,900 | 9,000,000 | 1,090,000 | 219,070,863 | 393,439 | 361,477 |
| 50 | 11,300 | 8,100,000 | 2,260,000 | 216,437,321 | 410,324 | 1,093,248 |
| 50 | 11,450 | 8,000,000 | 1,070,000 | 219,096,455 | 414,504 | 358,681 |

## Bounding the chance for a chosen position

Fix V, all row indices, and a transcript with \(F\le F_*+\tau\).
Take \(c=180000,\ z_1=2^{E+c}\) and
\[
 s=\left\lfloor (L-128-F_*-\tau-2c)/2 \right\rfloor,\qquad z_2=2^s.
\]
All cases have \(y<s<N\). We bound the joint probability over Z of
this transcript and a prime at one nominated position. The hits and
the initial disclosures fix one residue modulo Q. There are two
disjoint sets of further restrictions.

* Misses with \(g_p>0\) forbid density \(\alpha_p=g_p<1\).
* A prime at the nominated position avoids one residue modulo every
  \(Y<p\le z_2\) with \(p\nmid q\). Here \(\alpha_p=1/p\).

Apply [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
separately with levels \(z_1,z_2\). For each set, sum the weights
\(\lambda_d\) over squarefree \(d\le z_i\) composed of primes whose
forbidden residues were hit. The squared sum is nonnegative and
equals one on avoidance. The coefficients satisfy \(|\lambda_d|\le1\).
Under ideal independent residues its mean is \(1/G_i\), where
\[
 G_i=\sum_{d\le z_i}\prod_{p\mid d}\frac{\alpha_p}{1-\alpha_p}
\]
sums over squarefree d supported on that set.

For the first set, \(G_1\prod_{H_p=0}(1-g_p)\) is the probability
that independent Bernoulli draws of the miss primes with probabilities
\(g_p\) have product at most \(z_1\). The log base two of the product
has mean E, variance at most \(yE\), and summands bounded by y.
Since \(E\le L/2<110622000\), Bernstein's inequality gives a lower
bound \(1-\eta\), with
\[
 \eta=\exp\big(-c^2/[2y(110622000+c/3)]\big).
\]
For the second set, group integers through \(z_2\) coprime to q and
the primes through Y by their radical. The sum of reciprocals with
radical d is at most \(\prod_{p\mid d}1/(p-1)\) by geometric sums.
Restoring powers of excluded primes costs at most
\(C_+(Y)(1+2^{-492})\). Hence
\[
 G_2\ge s\log2/[C_+(Y)(1+2^{-492})].
\]

### Interval endpoints

The product of the two squares times the prescribed residue indicator
has ideal mean \(1/(QG_1G_2)\). Each term in its expansion uses
residue classes modulo at most \(Q z_1^2z_2^2\le M=2^{L-128}\).
To bound rounding on the actual interval, enlarge \([0,D)\) by kH
integers on both sides and convolve its indicator k times with the
uniform probability mass on \([0,H)\cap\mathbb Z\), taking
\(k=2^{27},\ H=2^{16}M\). This nonnegative weight equals one on the
original interval. Its total mass is at most \(D(1+2^{-84})\).

Modulo any \(r\le M\), each nonconstant Fourier coefficient of the
uniform mass has magnitude at most \(1/(H\sin(\pi/r))\le r/(2H)\)
for \(r\ge2\), by the finite geometric sum. After convolution, each
residue, and hence each union of residues, has relative error at most
\(M2^{-17k}\) by Fourier inversion. The expansion contains at most
\((z_1z_2)^2\le M\) terms of coefficient magnitude at most one, each
having ideal probability at most \(1/Q\). Since
\(\alpha_p/(1-\alpha_p)\le p\), one has \(G_i\le z_i^2\), giving
ideal mean at least \(1/(QM)\). Thus relative error after summing
is at most \(M^3 2^{-17k}\). Including the enlarged mass costs a
factor below \(1+2^{-80}\).

Consequently the joint probability for this nomination and transcript
is at most
\[
 \pi\ \frac{(1+2^{-80})(1+2^{-492})C_+(Y)}
                 {(1-\eta)s\log 2}.
\]
Sum over transcripts at fixed V and row indices, using \(\sum\pi=1\).
Multiply by 731, average, then add the tail \((\sigma_F/\tau)^2\)
once. The table uses unrounded Arb bounds.

## Exact check

At \(q=17,\ D=100,\ V=7\), rows \(0,1,1,3\) and width three, the
replay enumerates all 30,030 shifts in a complete period through 13.
It reveals the residue modulo 30 and first strikes at 7, 11 and 13.
Every one of the 579 distinct transcript frequencies equals its
calculated probability exactly. The per-prime cost inequality holds
on every path, and all final masks agree with direct gcds. This checks
the transcript bookkeeping. The prize-size probabilities come from
the bounds above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowmask.py
~~~
