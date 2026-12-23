# Full-row local information and a limit on character screens

## Question · 2026-12-19

Can grouped residue tests across primes or across the
entire [affine row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
identify a high-yield 256-slot shortlist? Price all
features, training, inference, testing, proof and replay
at zero for this upper bound. Reject a screening model
if its chance of including any prime falls below half.
Use the same label range and initially uniform intercept
as in the [sparse screen](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnarrow.md).
The comparisons below are finite counting bounds without
a fitted pattern or prime independence assumption.

* At **every** slot one may use all residues through
  \(2^{27}\), including arbitrary composite moduli, and
  combine the answers adaptively. The hit probability
  is below **.000903** unconditionally.
* The same unconditional test excludes a half-success
  shortlist through **153,478,000**. By **153,538,000**
  the complete residue data determine the intercept.
  For the longer row, even qualifying divisibility flags
  alone determine it with probability above **.99999**
  through **155,200,000**.
* A different bound covers grouped multiplicative
  characters of a candidate with combined modulus as
  large as \(2^{300000000}\). Under Dirichlet GRH the
  hit probability is below **.000039** for separate
  admission rules with expected total size at most 256.
  The rules can share a smaller common residue transcript.

Knowing the intercept already comes free in the original
problem. The reconstruction results locate where a
restriction on local features loses force as a model of
computation. They supply no fast prime classifier.

## All moduli and all positions

Let \(X=2^{332981292},D=2^{111490646},K=2^{221490596}\).
Fix the stride data, draw \(0\le k<K\) uniformly and write
\(N_i(k)=C_i+6Dk\). The [endpoint bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
give \(X/2^{31}<N_i<X/4\). All logs below are natural
unless the base is indicated. We use
\[
 153525580<\log K<153525585,
 \qquad .69314718<\log2<.69314719 .
\]
Write \(\vartheta(t)=\sum_{p\le t}\log p\),
\(\psi(t)=\log\operatorname{lcm}(1,\ldots,\lfloor t\rfloor)\),
and \(V(t)=\prod_{p\le t}p/(p-1)\).
[Büthe, Theorem 2](https://arxiv.org/pdf/1511.02032#page=2)
gives, throughout the large finite range used here,
\[
 |\psi(t)-t|\le .94\sqrt t,\quad
 t-1.95\sqrt t\le\vartheta(t)<t.
\]
The upper \(\vartheta(t)<t\) holds down to one. The
[Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md)
give \(V(154000000)<34,\ V(250000000)<35\).

On a path let \(R\) be the lcm of all moduli used to
query \(k\). Answers may be any functions of residues,
including products across different prime powers,
cross-slot features, characters, or statistics of a
complete sieve table. The choice of future moduli may
use earlier answers. Fix the coins. Refining a terminal
path by the exact residue \(k\bmod R\) gives a whole
progression, since every member follows that path by
induction. No bound on the number of paths is needed.

For \(\log R\le153490000\), the progression has
\(J\ge\lfloor K/R\rfloor\) entries, with
\(\log J>\log K-\log R-1\). For any chosen slot the
step is \(Q=6DR\), which is below its least label
since \(R<K\) and \(6DK=6X/2^{50}\).
A nonunit class is composite throughout. Otherwise
the [interval Brun–Titchmarsh bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md)
on the interval of length \(JQ\) ending at the last
label gives
\[
  \Pr(N_i\text{ prime}\mid\text{refined path})
       \le\frac{2Q}{\varphi(Q)\log J}<\frac{68}{\log J}.   \tag{1}
\]
Indeed \(\operatorname{rad}(Q)\le6R\), and
\(\vartheta(154000000)>\log(6R)\).
Replacing distinct prime factors by the smallest
possible primes gives \(Q/\varphi(Q)<34\).
The same uniform upper applies to mixtures and to
any chosen list by summing over its slots. Exact
yes/no prime feedback up to a first yes is covered
by simulating the all-no branch with the stated caps.

For arbitrary moduli through \(T\), \(\log R\le\psi(T)\).
At \(T=2^{27}\), \(\log J>19296944\), so 256 slots
give less than .000903. Even with perfect feedback
one draw needs a cap of at least **141,890** slots
to reach half. At \(T=153478000\) we have
\(\log J>35829\), giving less than **.486** for 256.
For squarefree moduli built from any primes through
153490000 use \(\log R\le\vartheta(153490000)\),
giving less than **.49**.

Conversely \(\psi(153538000)>\log K\).
The generalized CRT recovers \(k\) uniquely from
all its residues through that cutoff. If only label
residues are available, it suffices to use the
prime powers coprime to six. Removing powers of two
and three costs at most \(2\log(153538000)<38\)
from \(\psi\), less than the surplus, and the
label slope is invertible at the remaining moduli.

## How close do the individual divisibility flags come?

Use the longer row \(n=2^{27}\), \(C_i=C_0-6DWi\),
and the actual sampler \(W=W_0+C(1+2(t_0+u))\), with
the [independent perturbation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
\(0\le u<2^{136}\). Condition on the earlier draws,
including \(t_0\). Observe the flags \(p\mid N_i\)
for every slot and every \(5\le p\le T=155200000\).
A single hit gives \(k\bmod p\). Ignore all primes
dividing \(W\). The others give a hit for every
\(p\le n\) and at \(n\) distinct intercept residues
for \(p>n\). Let \(Z\) be the log of the product of
the hit primes retained this way. We will show
\(\Pr(Z\le\log K)<.000004\).

First replace the residues of \(k\) by independent
uniform residues, counting all primes before charging
stride losses. The reference log sum is
\[
 \begin{split}
 L&=\vartheta(n)-\log 6+n\sum_{n<p\le T}\frac{\log p}{p}\\
  &=n\vartheta(T)/T+n\int_n^T\vartheta(t)t^{-2}\,dt-\log6\\
  &>n(1+\log(T/n))-4\sqrt n-\log6>153659700 .
 \end{split}                                                   \tag{2}
\]
For the last estimate put \(x=(T-n)/(T+n)>.07249\)
and use \(\log(T/n)>2x+2x^3/3>.1452\).

Let \(A=\sum_{5\le p\le T,\ p\mid W}\log p\).
Primes dividing \(C\) never divide \(W\). At each
other prime, or product of two distinct such primes,
the divisibility probability differs from the reciprocal
by at most \(2^{-136}\), by invertibility of \(2C\)
and the uniform perturbation. Partial summation using
\(\vartheta(t)<t\) gives
\(\sum_{p\le T}(\log p)/p<1+\log(T/2)<20\).
Hence
\[
  \mathbb E A^2\le20^2+19\cdot20+2^{-136}T^2<781,
       \qquad \Pr(A>25000)<.00000125 .                       \tag{3}
\]
For fixed \(W\) remove those primes from (2), losing
at most \(A\). Only the terms above \(n\) remain
random. In the independent comparison their centered
sum \(Y\) has summands bounded by 19 in absolute value
and total variance
\[
 V_0\le19(1-n/T)(\vartheta(T)-\vartheta(n))
       <19\cdot .14\cdot21006000<56000000 .
\]
In the sixth power only multiplicities \(2+2+2\),
\(4+2,\ 3+3,\ 6\) can contribute. Their absolute
sum is bounded by
\[
  15 V_0^3+25\cdot19^2 V_0^2+19^4 V_0<2.64\cdot10^{24}.
\]
The same sixth moment for actual uniform \(k\) differs
by less than one. For each ordered tuple of six primes
the joint residues at its distinct primes have total
absolute probability error at most \(T^6/K\) by CRT
and rounding. The absolute coefficients sum to at most
\(\vartheta(T)^6\). Thus the correction is bounded by
\(T^{12}/K<1\). The sixth-moment inequality gives
probability below .00000265 for a loss above 100000.
Together with (2) and (3) this proves the claim, since
\(153659700-25000-100000>\log K\).

This recovery uses only positive divisibility answers
and the known stride. An algorithm using all answers
could recover the intercept at a smaller cutoff. The
interval between 153490000 and 155200000 remains open
for these flags. Producing the original full table
explicitly would require one flag per prime per slot.

## Character products beyond the complete-residue cutoff

The following separate screen admits very large conductors.
Give all slots the common data \(k\bmod R\) for any
fixed \(\log_2 R\le54000000\). For each slot \(i\)
decide admission by an adaptive tree reading Dirichlet
characters of **that label** \(N_i\). A query can be
a product of characters at many prime powers. Its value
is zero at any nonunit. For each path let \(Q\) be
the lcm of its character moduli. Require
\[
   (Q,6DR)=1,\qquad Q\le2^{300000000}.
\]
Per slot allow at most \(2^{54000000}\) accepting
paths with all answers nonzero, summed over the
possible initial classes modulo \(R\). This counts
full character values when an answer has been grouped
into bins. A binary Jacobi sign tree restricted to
unit answers costs at most two branches per query.
An all-zero or partly zero path gives no prime since
each modulus is below every label.

For an accepting nonzero path the indicator of the
character answers is
\[
      f(v)=\sum_{\chi\bmod Q}\alpha_\chi\chi(v),
      \qquad \sum_\chi|\alpha_\chi|\le1,\qquad
      \alpha_{\chi_0}=u ,
\]
where \(u\) is the fraction of units modulo \(Q\)
having those answers. Each answer condition
\(\chi(v)=w\ne0\) is the average of
\(\overline w^j\chi^j(v)\) over the character order,
using the principal character on the zeroth power.
Multiplying and collecting the characters proves the
claim including the common unit restriction. With
no query use \(Q=1\).

Write \(M=6DR\) and let \(r\) be the initial residue.
The number of intercepts in this leaf is
\[
   A_i=u\,\frac K R\,\frac{\varphi(Q)}Q
                  +O_1(2^{32}\sqrt Q),                       \tag{4}
\]
where \(O_1(b)\) has absolute value at most \(b\).
Indeed the label on this progression is a unit multiple
of \(j+\beta\bmod Q\) for consecutive integers \(j\).
The principal term costs at most \(1+\tau(Q)\) by
inclusion–exclusion and rounding. For a nonprincipal
character of conductor \(f_0\), completion of the
primitive sum bounds an interval by
\(2\sqrt{f_0}(1+\log f_0)\). This follows from the
primitive Gauss sum of modulus \(\sqrt{f_0}\) and
the geometric sum bound \(f_0/(2\min(a,f_0-a))\)
at nonzero frequency \(a\). Removing extra prime
divisors costs at most \(\tau(Q/f_0)\le2\sqrt{Q/f_0}\)
such intervals, which fits (4).

Now assume Dirichlet GRH. A nonunit label class
modulo \(M\) cannot contain a prime. Otherwise expand
its indicator by character orthogonality modulo \(M\),
again with coefficient absolute sum one. In the product
with the expansion modulo \(Q\), only the two principal
characters can combine to the principal character.
The common interval \((C_i-6D,C_i+6D(K-1)]\) gives
\[
    \sum_{\text{leaf},\ N_i\ {\rm prime}}\log N_i
         =u\,\frac{6DK}{\varphi(M)}+O_1(2^{105}\sqrt X).    \tag{5}
\]
Here the individual [sharp character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
extends directly from modulus \(m\le X\) to \(m=MQ<X^2\).
In that proof replace \(U(t)\) by \(\log(2X^2(3+|t|))\).
On the same dyadic bands it remains below
\(2^{30}(1+j/166490646)\). The induced-character
removal costs at most \(2\log X\). All other bounds
are unchanged.

The radical of \(MQ\) divides \(6RQ\), whose log is
below \(\vartheta(250000000)\). As in (1),
\(MQ/\varphi(MQ)<35\). Combining (4) and (5), each
leaf has a prime count at most
\[
   \frac{35}{\log(X/2^{33})}\,A_i+
   2^{105}\sqrt X+2^{32}\sqrt Q .
\]
Zero-answer leaves can be added to the selection count
without using any of the error budget. Summing over
all accepting leaves of all \(n\le2^{27}\) slots and
dividing by \(K\) gives
\[
  \Pr(\text{any selected prime})
  \le \frac{35\,\mathbb E[\#\text{ selected}]}{\log(X/2^{33})}
                 +2^{-999000} .                              \tag{6}
\]
For 256 expected positions this is below .000039.
Reaching half needs more than **3,296,000** expected
admissions in this model. The calculation is uniform
over trees trained or chosen independently of the draw.

The per-slot restriction in (6) matters. A threshold
on each slot's own score is covered. Sorting scores
that depend on other slots' additional character values
requires a bound for those extra comparisons. The
earlier composite-modulus result permits such sorting
through its smaller cutoff. Neither argument gives a
speedup for the [actual geometric word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
or an independently reproduced prime proof.
