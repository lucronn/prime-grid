# Forcing earlier weighted answers at the actual addresses

## Protocol · 2026-12-19

Can an algorithm infer the [one-word answer](quadratic_line_radius_strip_singular_one_word.md)
by consulting other rows of the repeated section,
including nearby coefficients? Test the weighted
rows at indices \(g v+c+tM/R\), with \(v\) the
actual final address, \(1\le g<2^{332192831}\),
\(|c|<2^{332192831}\) and integral \(t\).
Exclude homogeneous rescalings of the target label
and stride. Give the observer the lowest 200,000
bits of both draws. Predict that for every adaptive
list of 65,536 queries on its zero-reply path,
there are compatible draws with target zero and
others with a recoverable nonzero target. Use
\(2^{170524288}\) strides to provide room for CRT
constraints. Keep the original shorter draw as a
separate control with six probes and neither low
word revealed.

Use one distinct prime between \(2^{31}\) and
\(2^{32}\) per query, prescribe the stride to vanish
modulo its square, and force all its marker terms
to have valuation exactly one at that prime.
Recompute the GRH floor on the surviving subrectangle
with the changed wheel and the larger independent
composite debit. Test whether it still exceeds one
half on that subrectangle. Separately force the
target itself to vanish. Check the alias that would
invalidate a blanket exclusion of every earlier
section. No assumption about the distribution of
replies on the unrestricted rectangle.

At reduced depths 8 and 9 then fresh 10 and 11,
use five positions, wheel through five, two different
families of two queries, and both low bits of each
draw. Check every prescribed low-word pair. Construct
a zero witness and search a bounded subrectangle for
a singleton or pair with no extra marks. Compare every
coefficient label from both parameterizations with
the direct divisor parity and proven small primality.
Check both trace implementations on the winning
positions. Reject the proposed separation on a
single failure. Use one thread and small integers.

Before the small runs include an independent suggestion
for a stronger original-stride control. Prescribe
\(S=q\bmod q^2\) at a reserved prime, with \(q>n\).
On the same observed input, vary only the start so
that a single chosen label is \(q^2\) times a prime,
while every other label has valuation one at \(q\).
Require the empty support and every singleton at the
same stride on each miniature input. These witnesses
deliberately include composite marks. Keep the
actual-prime test on the broader rectangle.

The extra \(q^2\) condition leaves only one candidate
in each initial toy rectangle. For the same-stride
control use the corresponding heights three levels
higher with 512 times as many starts and strides,
so the cubic certificate size still holds. Keep all
low-bit choices and both probe families.

## Two finite results on actual sampled indices

Under Dirichlet GRH the following statements hold.

* On the **original** [one-word progression](quadratic_line_radius_strip_singular_one_word.md),
  even with 200,000 low bits of each draw revealed,
  any 65,536 allowed probes have an all-zero reply
  path compatible with **zero and all 7,460,379
  singleton words at one and the same stride**.
  The singleton witnesses deliberately use composite
  marks. They obstruct exact computation by this
  observation model.
* Enlarge the number of possible strides from
  \(2^{166097000}\) to \(2^{170524288}\). For the
  same queries and visible bits the all-zero replies
  are compatible with a full subrectangle having
  probability at least **.5000000468089** of one or
  two genuine primes and no false marks. A separate
  subrectangle forces zero. The original stride
  range gives the genuine-prime result for six
  probes with no low bits revealed.

These are worst-case information bounds and a
positive conditional probability inside a specially
chosen subrectangle. No positive fraction of all
unconditioned draws is claimed to follow the
zero transcript. The method does not calculate the
target word given the entire input.

### Which responses were queried?

Keep the one-word notation \(D=2^a,\ a=110730945\),
\(H=(a-3)/2,\ R=4^H,\ X=2^{332192807}\),
\(n=7460379,\ m=3DP_{25},\ J=2^{171000000}\).
Use the same start \(N_0=C+mu\) and stride \(S=T+mb\).
Write \(N_*=N_0+(n-1)S,\ M=S/24,\ v=(N_*+1-D)/(3D)\).
Let \(S_j=\Lambda_1^j E^7\) be the [raw sections](quadratic_line_radius_strip_singular_quarter_orbit.md).
An allowed query is a coefficient
\[
 [z^{gv+c+tM/R}]\frac{S_j(z)}{1+\alpha z^{M/4^j}},
 \qquad 0\le j\le H,\quad 1\le g<2^U,\quad
    |c|<2^U,\quad t\in\mathbb Z,\quad U=332192831 .
\]
The only excluded family has
\[
         K=g-4^d+D(3c+1-g)=0,\qquad d=H-j .
\]
A negative address returns zero. Each query can
also return its entire list of *nonzero weighted
terms* with their geometric indices. The observer
sees the permitted low bits and previous replies.
It can use any fixed preprocessing and choose
\(j,g,c,t\) adaptively from that information.
It receives no additional hidden index or length
information from a zero reply. The proof works for
a fixed choice of its random coins.

The \(r\)-th geometric term has the raw marker of
the label
\[
  L=8\cdot4^j\big(3(gv+c+tM/R-rM/4^j)+1\big)-1,
       \qquad 4^d L=g N_*+K+(t-4^d r)S .
\]
For every contributing term \(L\) is positive and
seven modulo 24. The exclusion is necessary. Taking
\(g=4^d,\ c=(4^d-1)/3,\ t=0\) at any earlier level
reads exactly the same labels with the same weights,
and gives the target word identically. This is the
defining section operation run in reverse.

## Forcing every reply on the empty path

Fix the allowed low bits and follow the replies zero.
For each requested query choose a fresh prime
\[
  2^{31}<p<2^{32},\qquad p\ne7\bmod24,\qquad p\nmid gK .
\]
There is ample supply. For \(y=2^{31}\) the
[Rosser–Schoenfeld prime-count estimates](https://doi.org/10.1215/ijm/1255631807)
and [interval Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
leave more than
\[
 \frac{2y}{\log(2y)}-\frac{1.25506y}{\log y}
                   -\frac{2y}{8\log(y/24)}>38881609
\]
after removing the unwanted residue. Since
\(0<|gK|<2^{a+2U+4}\), fewer than 25,003,762
primes of this size divide it. Even after all earlier
choices another eligible prime exists.

Require
\[
            S=0\bmod p^2,\qquad
            N_0=(p-K)g^{-1}\bmod p^2 .
\]
The stride and start conditions are independent single
classes for \(b\) and \(u\), since \(p\nmid m\).
Then every term in the probe has \(4^d L=p\bmod p^2\).
The [marker criterion](quadratic_line_radius_strip_singular_riesel_window.md)
makes this term zero. Indeed an odd prime valuation
in a marked label must occur at a prime congruent to
seven modulo 24, since all units modulo 24 square
to one. The original target labels remain units at
all the selected primes. This proves the induction
along the adaptive zero path. No restrictions on the
number of geometric terms in a probe are needed.

Let \(F=2^e\prod p^2\), with \(e\) the number of
revealed low bits per draw. All conditions together
impose one class modulo \(F\) for each variable.
For \(s\) probes, \(F\le 2^{e+64s}\).
The observer may even choose the probes separately
for every pair of visible low words.

## One fixed stride and every singleton

An independent reviewer proposed fixing one more
prime \(q\) from the same pool, distinct from all the
probe primes, and imposing \(S=q\bmod q^2\). Fix
one such stride. It is available even on the original
shorter range, since \(Fq^2<2^{4394368}\).
Setting \(N_0=q\bmod q^2\) makes every target label
divisible by \(q\) exactly once, since \(q>n\).
Thus there is a zero witness.

To isolate position \(i\) impose \(N_0=-iS\bmod q^2\).
Every label except the chosen one still has valuation
one at \(q\). The values of \(N_i/q^2\) form a single
reduced progression with step \(mF\). There are at
least \(2^{166605632}\) consecutive terms after imposing
the start constraints. Its endpoints lie above
\(2^{332192807-64}\) up to one negligible step,
far above the modulus. Under [the explicit GRH estimate](quadratic_line_radius_strip_grh.md)
the endpoint error is at most \(2^{166096416+30}\),
while the main term exceeds \(2^{166605632-28}\)
on the first such subrange. Thus one can choose
\(N_i/q^2\) prime and larger than \(q\). Exactly one
mark remains, giving the word \(\alpha^{n-1-i}\).
The construction works separately for all \(i\) at
that same \(S\). A rule that outputs one word after
these replies must fail for some allowed input.

## A subrectangle with actual primes

For the wider draw restrict to the first
\(2^{J'}\) starts and \(2^{B'}\) strides in the two
chosen CRT classes. For the shorter control use its
own entries below. The common increment is now \(mF\).

| Probes | \(e\) | \(J'\) | \(B'\) | Upper mean | All debits upper | Net success lower |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 65,536 | 200,000 | 166605696 | 166129984 | 1.000046994 | \(1.911\cdot10^{-8}\) | .5000000468089 |
| 6 | 0 | 170999616 | 166096616 | 1.000016478 | \(1.862\cdot10^{-8}\) | .5000000482671 |

In the wider case \(B'+23+300<J'\), and the
unconditioned range also has a gap of over 475,000
bits between the start and stride exponents. Thus
all enlarged endpoints in the [pair proof](quadratic_line_radius_strip_singular_one_word.md)
are still within \(2^{-300}X\) of \((1+2i)X\).
The modulus \(mF(j-i)\) is below \(X\), and the
totient ratio is unchanged on multiplication by
the index difference. Even in the shorter control
\(B'>\lceil U/2\rceil+30+120\). This absorbs the
normalized endpoint errors into \(2^{-120}\) per
marginal or pair. The relative increase in every
logarithmic rate is
\[
 \prod_{p}(1-1/p)^{-1}\le(1-s/2^{31})^{-1}.
\]
The original lower mean .999983458842 and the
original upper bound 1.000016474534 times this
factor give the table. The new inverse totient
ratio remains below 31. As in the independent
wheel check, use the interval Brun–Titchmarsh
debit with \(J'-120\) in the logarithmic denominator
for small square cofactors and the direct square
tail for the rest. Apply the same diagonal gain
and mean penalty. For the contrasting zero witness
take \(N_0=q,\ S=0\bmod q^2\) at a spare prime.
The genuine-prime subrectangles omit this extra
restriction.

The wider unconditioned sampling takes 42,690,536
random bytes. It obeys the original one-word proof
and recovery budget. This argument uses CRT to
exhibit possible inputs. Generating special inputs
or evaluating the word within the allowed
15,536,837–17,640,725 seconds has no measured
advantage from these information bounds.

## Replay

The [control](quadratic_line_radius_strip_singular_quarter_probes.py)
uses the two lists of \((d,g,c,t)\)
\[
       ((1,1,0,0),(0,1,1,0)),\qquad
       ((1,2,-1,2),(2,3,1,4)).
\]
Choose the first two eligible distinct primes among
11, 13, 17, 19 and 23, and the first remaining prime
through 19 for \(q\). Set \(m=15D\), use the first
eligible start above \(X\) and first multiple of
\(m\) above \(2X\). The start and stride ranges have
length \(J=4p_1^2p_2^2q^2\) and \(X=2Jm\).
For the planted controls three levels higher multiply
\(J\) by 512 first. Enumerate each pair of prescribed
two-bit words. Confirm the reverse-section alias on
every empty and nonempty target. The divisor counts
and proven small primality use FLINT. Test the two
trace ladders and centered gap on each real hit.

| Heights, before adding three | Transcripts | Forced terms | Recovered primes | Planted singletons | Largest genuine search | Largest cofactor search |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 9 | 512 | 3,072 | 74 | 320 | 12 | 36 |
| 10, 11 | 512 | 3,072 | 73 | 320 | 10 | 44 |

Every check passed, including the repeated use of
one stride for each set of five planted supports.
One M4 run used 1.03 CPU seconds, 1.07 wall seconds
and 30,752,768 bytes peak RSS. No production powers,
GPU, cloud or training.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_quarter_probes.py
~~~



