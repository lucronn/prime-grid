# The first two probes from eight products of square series

The first two [paired queries](grid_parallel_pelldiskmidprobe.md#the-first-unresolved-calculation)
can use eight fixed products of unary theta series. The sieve at 3 and
5 alone leaves **1,966,594 signed positions** across both queries,
grouped into 257 sections of these products. Each section has length
at most 139,811 in the calculation. Their common stride is
\(2^{332192813}\). The full-size computation establishes the support
and the grouping. Evaluating the required coefficient values remains
open.

At the same width \(H=2^{27}\) with exponent reduced to \(q=17\),
the [replay](grid_parallel_pelldiskmidtheta.py) recovered the two values
**1, 0**. All 4,194,304 individual signed marks agreed with direct
\(x^2+8y^2\) counts. The four alternative forms required more
enumeration than the direct count.
The [repeated sections](grid_parallel_pelldiskmidrepeat.md) impose
a degree bound on one way of skipping iterations.

## Choosing the form with residues at 3 and 5

For an odd nonsquare \(N\equiv1\bmod8\), let \(p(N)\) be the parity
of positive representations \(N=x^2+8y^2\). It is one precisely at
\(N=P u^2\) for a prime \(P\equiv1\bmod8\) with \(v_P(u)\) even.
An odd valuation at 3 or 5 therefore certifies zero. Otherwise write
\(N=g^2 m\), where g uses just 3 and 5 and \((m,15)=1\).
Then \(p(N)=p(m)\).
[Representation count](grid_parallel_pelldisklog.md#compressing-the-marks)

Choose a form by the two Legendre symbols on m. Counting positive
solutions to that form at m gives \(p(N)\). The same form also works
at N itself.

| \((m/3)\) | \((m/5)\) | \(m\bmod120\) | Form | Field discriminant |
|---|---|---|---|---:|
| + | + | 1, 49 | \(x^2+240y^2\) | −15 |
| + | − | 97, 73 | \(x^2+24y^2\) | −24 |
| − | + | 41, 89 | \(x^2+40y^2\) | −40 |
| − | − | 17, 113 | \(5x^2+12y^2\) | −15 |

For a proof, the three quadratic fields all have class number two.
The reduced primitive forms of discriminants \(-15,-24,-40\) are
respectively
\[
 [1,1,4],[2,1,2]\qquad
 [1,0,6],[2,0,3]\qquad
 [1,0,10],[2,0,5].
\]
These lists follow by \( |b|\le a\le c,\ b^2-4ac=D\), taking
\(b\ge0\) on equality. At discriminants \(-15,-24\) the class of
an ideal of norm coprime to 3 is principal exactly when the norm
is a square modulo 3. For \(-40\) use 5 instead. Indeed a principal
ideal has square norm modulo that ramified prime, while a prime
ideal of norm two has nonsquare norm. Multiplication by the latter
interchanges the classes. The same rule applies after stripping
even valuations at a ramified prime, since its ideal square is principal.

For \(-24,-40\) a generator of odd norm congruent to 1 modulo 8
has the form \(x+2y\sqrt{-6}\) or \(x+2y\sqrt{-10}\), respectively.
For \(-15\) elements of odd norm have integer coordinates
\(x+v\sqrt{-15}\), since odd half-integer numerators would give
even norm. In the principal class \(4\mid v\) by reduction modulo 8,
giving the first row. In the nonprincipal class multiply the ideal
by the prime over 5. Its norm 5 is nonsquare modulo 3. The product
is principal with generator \(5x+v\sqrt{-15}\), so the original
norm is \(5x^2+3v^2\), forcing \(v=2y\) with y odd. Conversely
such a generator lies in the prime over 5 and its ideal can be
divided back by it. These descriptions apply to either m or N.

For each selected row, the positive count is half the number of
ideals of that norm. The units are \(\pm1\), and conjugation identifies
the remaining two signs. An axis would force a square or a forbidden
residue modulo 8. An inert prime at odd valuation kills the count.
Otherwise the ideal count is the product of \(e+1\) for split prime
powers of exponent e. Ramified exponents here are even. Half the
product is odd precisely for one odd exponent, equal to 1 modulo 4.
When the original criterion holds the unique odd-exponent prime P
does split, since \((D/P)=(D/m)=1\) in its selected row. This proves
the table.

## The eight products

Write
\[
 S_{d,a}(z)=\sum_{\substack{n>0\\n^2\equiv a\bmod d}}
                      z^{(n^2-a)/d}.
\]
For \(m=120j+r\) the bit is \([z^j]F_r\) with the following
products. Each row uses a single pair of square residues.
For example, \(x^2+24y^2\equiv97\bmod120\) forces
\(y^2\equiv4\bmod5\), then \(x^2\equiv1\bmod120\).
For the last two rows \(x^2\equiv1\bmod24\) and y is odd.
In particular \(S_{24,1}\) is Euler's pentagonal series modulo two.

| r | \(F_r\) |
|---:|---|
| 1 | \(S_{120,1} S_{1,0}(z^2)\) |
| 49 | \(S_{120,49} S_{1,0}(z^2)\) |
| 97 | \(S_{120,1} S_{5,4}\) |
| 73 | \(S_{120,49} S_{5,1}\) |
| 41 | \(S_{120,1} S_{3,1}\) |
| 89 | \(S_{120,49} S_{3,1}\) |
| 17 | \(S_{24,1} S_{10,1}\) |
| 113 | \(S_{24,1} S_{10,9}\) |

For controls that include odd squares \(N=g^2u^2,\ (u,15)=1\),
add the correction
\[
      v_3(g)+[(120/u)=-1]\pmod2
\]
using the Kronecker symbol. Indeed on a square the principal counts
in each field have the single axis removed before halving. The
positive parity in each is the sum of the root's valuations at split
primes modulo two. Here 3 splits in the original field of
discriminant \(-8\), 5 is inert, and both ramify at discriminant
\(-15\). For primes dividing u the product of the two splitting
characters is \((120/\cdot)\). The prize labels are all nonsquares.
[Square exclusion](grid_parallel_pelldiskmid.md#pairing-and-screening)

## Exact support of the two queries

Let \(q=332192808,\ J=2^{21}\), \(0\le t<J\). The two queries
\(V_{134201400},V_{134135864}\) use only labels
\(\ell=64t+56\) and signs \(\epsilon=\pm1\). Set
\[
 k=256t+224+\epsilon,\qquad N=1+2^q k,\qquad
 n=J-256-t .
\]
For \(i=0,1\) the weight on either sign is
\[
 w_i(t)=[z^{n-1024i}]\psi(z)^{2041+8192i},\qquad
 \psi(z)=\sum_{j\ge0}z^{j(j+1)/2},
\]
with zero at negative indices. This follows from
\(\ell=H-8(2041+8n)\).
[Probe weights](grid_parallel_pelldiskmidprobe.md#how-an-isolated-mark-locates-itself)

At fixed sign, g and r, solve the one congruence
\[
  256t_0+224+\epsilon\equiv(g^2r-1)2^{-q}\pmod{15g^2},
   \quad 0\le t_0<15g^2 .
\]
These and only these terms have the stated g and r, since m is
automatically 1 modulo 8. With \(k_0=256t_0+224+\epsilon\) set
\[
 b_g=(g^2r-1)/8,\qquad
 m_0=(2^{q-3} k_0-b_g)/(15g^2).
\]
Then \(0\le m_0<2^{q+5}\). This group contributes to query i the XOR
\[
 \bigoplus_{0\le t_0+15g^2v<J,\ v\ge0}
        w_i(t_0+15g^2v)\ [z^{m_0+2^{q+5}v}]F_r .
\]
The replay computes valuations and unit characters with modular
powers modulo \(3^{19}\) and \(5^{13}\), checking neither residue is
zero on any label. It then verifies exact disjoint coverage by the
sections. All counts below are for the 3 and 5 screen alone.

| Signed positions | First | Second | Union |
|---|---:|---:|---:|
| \(x^2+240y^2\) | 328,625 | 327,351 | 491,654 |
| \(x^2+24y^2\) | 327,718 | 327,043 | 491,429 |
| \(x^2+40y^2\) | 327,617 | 327,546 | 491,368 |
| \(5x^2+12y^2\) | 327,831 | 328,072 | 492,143 |
| Certified zero | 785,635 | 785,030 | 1,179,112 |
| Supplied terms at \(g=1\) | 1,118,989 | 1,118,320 | 1,678,306 |
| Nonempty sections | 243 | 243 | 257 |

There are 22 values of g up to 2,187. For \(g=1\), the low
332,192,804 bits of \(m_0\) repeat the base-16 digit \(b_1\),
since \(1/(-15)=1+16+16^2+\cdots\) in binary arithmetic.
Thus both signs for each r share **83,048,201** applications of
the section retaining indices \(16j+b_1\) and renumbering to j,
followed by nine further binary sections. More generally
\(16^{g^2}=1\bmod15g^2\) by lifting at 3 and 5, so the low \(q-3\)
bits of \(m_0\) repeat a block of at most \(g^2\) base-16 digits.
Finding a fast way to apply these repeated sections remains open.

## Cost of splitting the two unary factors separately

The largest labels of the two queries have \(k=536805601,536543457\).
Both are coprime to 15 after forming N and use \(r=17,73\),
respectively. Their indices \(a=(N-r)/120\) exceed \(2^{q+22}\).
In the ordinary product split at \(D=2^{166096412}\), take residues
of the two exponents modulo D adding to \(a\bmod D\).

* For \(F_{17}\), every multiple of four modulo D occurs in the
  second factor. Indeed \(y^2=1+10e\bmod10D\) has an odd root exactly
  when \(4\mid e\).
* For \(F_{73}\), every multiple of eight occurs via an odd y in the
  second factor, using \(y^2=1+5e\bmod5D\).
* In each case all complementary residues occur in the first factor.
  The right side of the square congruence there is 1 modulo eight
  and a unit square at the odd part of the modulus.

For a factor \(S_{d,b}\) any such root can be chosen positive at most
\(dD/2\) by sign. The sum of the two starting exponents is at most
\((d_1+d_2)D^2/4\le125D^2/4<2^{q+22}\). Thus at least
\(2^{166096410}\) and \(2^{166096409}\) residue pairs, respectively,
survive even a cutoff to the required prefix. These count explicit
factor pairs before summing coefficients. They allow cancellations,
a further arithmetic sieve, or a method that works on whole blocks.

## Checks at reduced exponents

The eight products matched direct representation parity on 61,440
consecutive labels \(1\bmod8\), with 13,595 marks. This included 351
squares and 5,636 retained labels with \(g>1\). At \(H=4096\)
the weighted section sums matched ten coefficients generated from
the ordinary paired series for \(q=3,\ldots,7\).

At the full width and \(q=17\) every label is below \(2^{46}\).
For each sign and y the chosen form \(c x^2+d y^2\) determines
\(x^2\bmod2^{25}\). Each admissible odd square residue has exactly
one positive odd root below \(2^{23}\), since its roots are the
two signs modulo \(2^{24}\). The replay checks the full root table,
then visits each positive y with \(dy^2<2^{46}\), keeping only odd y
in the last form. It checks the norm cutoff and toggles the label.
There is also one square label per sign, corrected as above.

The alternative calculation used 4,790,945 y visits per sign
compared with 2,965,820 for the direct form. In one low-priority
single-thread run the two joins together took 0.40 CPU seconds for
the alternative forms and 0.24 for the direct form, excluding the
shared root table and classification. Both found 345,075 marks
over the full group. The actual prize exponent is 332,192,808.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidtheta.py
~~~
