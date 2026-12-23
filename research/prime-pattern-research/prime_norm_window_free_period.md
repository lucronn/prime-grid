# Single-level probability with a free dyadic period

## Protocol · 2026-12-20

Use the full accepted CRT law of the
[two-projection experiment](prime_norm_window_alias_projection.md).
Try 23 sequential parity replies and one deterministic
proposal with independent replay. Take one level per
rank, both unary clips at \(X/32\), no fixed guard
congruences, periods \(X/2^b\) with
\(100\le b\le12092340\), and wheels through
\(2^{25}\) and 105,250,000. Reserve \(2^{-80}\)
for aliases over the complete draw. This calendar
applies to a period only if the corresponding union
bound holds on that law.

Use the same actual wheel rate in the first and
second prime terms. Bound its change by an integer
reciprocal census above \(2^{25}\), checking the
prime count against the earlier log bins. Work
before conditioning the endpoints, proof guard and
digit tails, including the enlarged case with fewer
free high bits than the proof modulus. Test dyadic
rank sizes \(2^{13}\) through \(2^{18}\) and the
smallest passing start count for each. Check the
preceding count and a full tree at 131,072 ranks
as a higher-margin control. Require .50 after
all debits. Test the centered masks on small cycles
with varying bins, both signs and nontrivial wrapping.

Also try allocating disjoint independent starts to
the full sequence of all-right block capacities
\(2^{22},2^{21},\ldots,1,1\). For a fixed number
in a block distribute its positions as evenly as
possible, with a cap of \(2^{18}\) ranks per start.
Minimize the failure product by a dynamic program
through 64 starts, allowing empty blocks. Retain
the dyadic cases for their simpler arithmetic.
Check the optimizer against exhaustive small cases.
Use one low-priority thread, no production candidates,
training, holdouts, GPU or cloud. Report preparation,
input, proof, replay and remaining acquisition time.
Require a measured end-to-end reader for any claim
of an affordable search.

### Terminal correction after the first run

The depth-23 allocation used seven nonempty blocks,
then left 65,536 positions idle in each wheel case.
A terminal block needs no parity question when
credited only on an odd set. Repeat over every
prefix length 0 through 23, giving the last
remaining block the whole remaining leaf capacity.
Compare with the first schedules, which needed 47
and 43 starts. Recheck the early fallback feature
by exhaustive enumeration at small depths.

## Result

On the enlarged wheel **42 independent starts** give
a conditional net floor of **.500934997585**. Keeping
48 starts gives **.519353601356** and the same plan
on the smaller wheel gives **.507776656975**.
All three schedules use at most 23 parity answers,
one deterministic primary and one replay. The
enlarged-wheel 48-start schedule has 20,070,113.09
seconds left for setup, acquisition and all remaining
work. This is a break-even budget. There is no
measured affordable reader.

### Start distribution and support

Write \(r=166096404,\ H=2r+1,\ X=2^{2r}\),
\(a=110730965,\ D=2^a,\ A=D/4,\ G=221461824\).
Take \(W=W_1\) or \(W_2\), the product of primes
from 5 to \(2^{25}\) or to 105,250,000 respectively.
The [earlier log bins](prime_norm_window_masktrace.md)
count 6,046,250 primes starting at 11 with product
below \(2^{151846100}\). Adjoining 5 and 7 gives
6,046,252 and \(W_2<2^{151846106}\).
The [smaller wheel](prime_norm_window_middle_lanes.md)
has 2,063,687 primes and \(W_1<2^{49000000}\).
Set
\[
 \ell=\operatorname{bits}(W),\quad L=G-\ell,\quad
 w=G-1,\quad Y=W2^L,\quad K=AW.
\]
Thus \(2^w\le Y<2^G\) and \(L\ge69615718\).
For one start use
\[
 \begin{aligned}
 u&=y_0+Wv_0,\quad 0\le y_0<W,\quad 0\le v_0<2^L,\\
 N_i&=X+1+D(3+18(u+iW)),\\
 t_i&=(N_i-17)/72=t_0+iK,\quad 0\le i<n\le2^{18}.
 \end{aligned}
\]
Draw \(y_0\) uniformly among residues making \(N_0\)
a unit at \(W\), and \(v_0\) independently uniform.
Each prime in \(W\) forbids one class of \(y_0\)
common to all ranks. Generate \(\ell+86\) fair bits,
reject the last incomplete multiple of \(\varphi(W)\),
then decode modulo that totient by mixed radices
\(p-1\) and CRT. Append the \(L\) high bits. Each
start takes at most \(G+86\) bits or 27,682,739
bytes with separate padding. Rejection costs at
most \(2^{-86}\) per start. The accepted law is
uniform on the passing portion of \([0,Y)\).
Independent starts can repeat. Use zero prior
search exclusions.

Every label is 17 modulo 72. Since \(2r-a-G=19\)
and \(nW<2^{151846124}\), even at \(u=Y\)
the labels are between \(X\) and
\((1+2^{-14})X\). They have at least 100 million
digits, and \(0<t_i<X/32\). Every true site
of \(F=2x^2+x+9v^2-2v=t_i\) remains inside
the two separate clips \([0,X/32)\). Ranks in
one start are distinct. For all periods in the
protocol \(nK<R_b=X/2^b\). No common bin for
the \(t_i\) is required.

### Two rates, one pair coefficient

Let \(B=W/\varphi(W)\), \(p_*=3B/(H\log 2)\).
Use \(.03240017066179<1/(3B_1)<.03240017180909\)
from the [earlier wheel product](prime_norm_split.md).
The [replay](prime_norm_window_free_period.py)
sieves the added interval in half-megabyte blocks
and confirms \(m=3982565\) extra primes with
\[
       S=\sum_{p\mid W_2/W_1}\lfloor 2^{56}/p\rfloor
         =4602886202985299 .
\]
For \(x=S/2^{56}\), \(y=(S+m)(1+2^{-25})/2^{56}\),
the logarithm of \(B_2/B_1\) lies in \([x,y]\)
using \(1/p\le-\log(1-1/p)\le1/(p-1)\).
Sum the exponential series through degree eight
and charge \(2y^9/9!\) in the upper bound, valid
since \(y<.1\). With outward rounding,

| Wheel | \(10^{17}p_-\) | \(10^{17}p_+\) |
|---|---:|---:|
| \(W_1\) | 13,404,079,617 | 13,404,080,092 |
| \(W_2\) | 14,288,242,377 | 14,288,242,912 |

In both cases \(2^{-23}<p_-\le p_*\le p_+\)
and \(B<12\).

Count over the full \(Y\) before conditioning.
Write \(m_0=18D,\ c_i=N_i(0)\). Every prime
automatically passes the wheel, so the exact
number of prime starts at rank \(i\) is
\[
 \pi(c_i+m_0Y-1;m_0,c_i)-\pi(c_i-1;m_0,c_i).
\]
Under Dirichlet GRH the [two-endpoint estimate](quadratic_line_radius_strip_grh.md)
differs from the corresponding logarithmic integral
difference divided by \(\varphi(m_0)\) by at most
\(2^{r+32}\). Dividing by \(Y/B\) gives the
multiplier \(3B\). The prime probability lies
between \((1-10^{-6})p_*\) and
\((1+10^{-6})p_*\). The accepted population
offers over \(2^{w-27}=2^{221461796}\) prime
starts per rank, without any assumption on the
spacing of primes within an individual start.

For two distinct ranks, \(N_i-N_j=18DW(i-j)\)
has no prime factor outside \(6W\). Apply the
[first-prime Selberg bound](prime_norm_window_translates.md)
with no remaining forbidden classes after the first
prime. Put
\[
 z=\lfloor(w-r)/2\rfloor-200=27682509,\qquad Z=2^z.
\]
Forcing the second rank divisible by a permitted
squarefree \(d\) costs \(1/\varphi(d)\) on
the first prime. Stripping the factors of \(6W\)
in the harmonic sum gives Selberg normalizer
at least \(\log Z/(3B)\). Each term in the
expanded square uses modulus at most \(m_0Z^2<2^r\).
Before conditioning, at most \(Z^2\) endpoint
errors cost \(2^{r+32+2z-w}\le2^{-368}\).
Charging \(B/p_*^2<2^{50}\) leaves the pair
probability at most \(k_2p_*^2\) with
\[
             k_2=12.00009761>H^2/(2rz)+2^{-200}.
\]
The level \(Z\) occurs only in the proof.
In particular the larger wheel never enters
the modulus of the first-prime endpoint bound.

By the [norm parity identity](prime_norm_window_strips.md)
all primes mark and an odd composite mark requires
\(N_i=p's^2\), \(p'\) prime, \(s>2^{25}\)
coprime to \(6W\). For \(s\le2^{60}\) count
the prime in the band divided by \(s^2\) in
the class \(c_i s^{-2}\bmod m_0\). The endpoint
error is at most \(2^{r+32}/s\) and the main
term, summed and normalized, is at most
\(p_*H/((2r-120)2^{25})\). For larger \(s\)
count one class of \(u\bmod s^2\) up to
\(\sqrt{2X}\) for an absolute charge below
\(12(2^{-60}+2^{r+1-w})\). In total debit
\(2^{-23}p_+\) per position.

### Adaptive masks

For each start use both unary projections of
the live norm at its wheel primes, keeping zero
squares. They are common to the ranks of that
start and can differ between starts. Write \(L_s,V_s\)
for its clipped polynomials. In \(q^{R_b}=1\)
over the binary field, a single reply for a
chosen set of positions is the constant coefficient
of
\[
          \sum_s L_s(q)V_s(q)
                 \sum_{i\ {\rm chosen\ in}\ s}q^{-t_i}.
\]
Sum matched products so there are no cross-start
terms. The [alias bound](prime_norm_window_alias_projection.md)
must cover the full draw before any adaptive
choice. Conditional on no alias, all replies equal
the ordinary integer-level parities.

For \(m\) consecutive ranks from \(j\), \(m\)
a power of two, write \(U=W^{-1}\bmod R_b\).
With \(q=1+z,\ z^{R_b}=0\), use
\[
 [z^{R_b-1-A(m-1)}]\,q^{-1+Ut_0+Aj}
               L_s(q^{-U})V_s(q^{-U}).
\]
By Lucas the residual \(U(F-t_0)-Aj\bmod R_b\)
must be a submask of \(A(m-1)\), precisely the
desired ranks. An arbitrary interval is a union of
at most 18 such blocks by its binary length. The
reply count charges the one returned bit, and the
calendar must pay for every contributing term.

### Tree and optimization

For a start of length \(n\) with prime count \(C\),
\(1_{C\ {\rm odd}}\ge C-C(C-1)\). The lower
bound on odd probability is
\[
 q(n)=(1-10^{-6})np_- - k_2n(n-1)p_-^2.
\]
Indeed the same \(p_*\) occurs in both terms,
and \(2k_2\,2^{18}p_+<1-10^{-6}\) on both
wheels. Substitution of the lower endpoint is
therefore conservative. The actual odd probability
is below one half by the first moment.

Order the positions in blocks, each composed of
disjoint independent starts. Query each block
until an odd answer. Bisect this block in position
order, asking one child parity at each step and
keeping an odd child. The last fallback block
needs no outer question. Credit it only when odd.
For \(d\) outer questions the block capacities are
\[
              2^{22},2^{21},\ldots,2^{23-d},2^{23-d}.
\]
At \(d=0\) use just the last block. These capacities
give at most 23 replies even when the descent
crosses start boundaries. For \(S_0\) positions
the credited floor is
\[
 1-\prod_{\rm blocks}\frac{1+\prod_{i\ {\rm in\ block}}
 (1-2q(n_i))}{2}
 -.002002-S_0\,2^{-23}p_+-2^{-60}-2^{-260}-2^{-80}.
\]
The inner product is over starts. Independence
is used across starts, including accidental
repeats. The false, proof, digit and alias debits
are joint unions over the entire draw.

For equal dyadic lengths \(2^l\) use \(d=23-l\).
Balance the numbers of starts subject to the
caps, since \(\log(1+(1-2q)^m)\) is convex in
the count \(m\). Adding a start improves the
gross bound by at least \(q(1-2q)^{2^d}\),
larger than its false debit. The replay finds
these first passing counts. A dash indicates
failure even with all 32 possible starts.

| Ranks | \(W_1\) starts | \(W_1\) floor | \(W_2\) starts | \(W_2\) floor |
|---:|---:|---:|---:|---:|
| 8,192 | 710 | .500086735465 | 664 | .500214734305 |
| 16,384 | 360 | .500294680661 | 337 | .500457334533 |
| 32,768 | 185 | .500334861187 | 174 | .501352106726 |
| 65,536 | 98 | .500380167735 | 93 | .502819126116 |
| 131,072 | 56 | .500384471004 | 54 | .504947911710 |
| 262,144 | — | .444407779838 | — | .448710857316 |

At 131,072 ranks one fewer start gives
.495596039064 and .499884729415 respectively.
The paths are \(24,16,8,4,2,1,1\) and
\(22,16,8,4,2,1,1\). With 64 starts the
floors are .534208526421 and .548158485524.

For variable lengths put \(q(n)=un-cn^2\) with
\(c=k_2p_-^2,\ u=(1-10^{-6})p_-+c\).
It is increasing through \(2^{18}\), and
\[
 (\log(1-2q))''=
 \frac{4[c(1-2q)-(q')^2]}{(1-2q)^2}>0
\]
since \(c(1-2q(2^{18}))>u^2\). Thus for a
fixed start count in a block the smallest gross
failure bound fills the capacity up to the rank
cap and distributes positions as evenly as possible.
For each next block and total starts \(s\), minimize
the previous failure product at \(s-j\) times
the block factor for \(j\) starts. Allow empty
blocks. At every depth also try the fallback with
the remaining capacity. Round factors and products
outwards at \(10^{-24}\). The lower endpoint
of the minimized failure gives a ceiling on the
credit of any schedule in this moment calculation.
Use the upper endpoint for each exhibited schedule.

* For \(W_1\) assign **45 starts** as
  \(21,12,6,3,3\). The floor is .500030398685.
  With fewer starts the best credited result is
  below .497180262050 even charging only execution.
* For \(W_2\) assign **42 starts** as
  \(19,11,6,3,3\). The floor is .500934997585.
  Fewer starts give less than .497009987215
  with only execution charged.
* For both wheels the **48-start** plan uses
  \(22,12,7,3,2,1,1\). The two floors are
  .507776656975 and .519353601356. All three
  allocations fill \(2^{23}\) positions.

These minima are for this lower-bound calculation
and these all-right paths. A stronger estimate
of actual prime correlations could change them.

### Proof, seed and digit caps

For the selected label skip \(s=((N_i-1)/D)\bmod D\)
when \(s\le2^{H-2a}\). Require
\(3^{(N_i-1)/2}=-1\bmod N_i\) and an independent
replay with 6. Both pass on primes at 17 modulo
24. Either pass forces every prime divisor to be
one modulo \(D\), the exact two-part of \(N_i-1\).
A composite would have a split
\((1+Dx)(1+Dy)\) with
\(x+y\le xy+1\le2^{H-2a}<D\), forcing the
skipped residue. This is a deterministic proof
on passing inputs.

Before wheel conditioning, \(s\) visits all odd
residues once per \(2^{a-1}\) values of \(u\).
The bad fraction on a full period is \(2^{-86}\).
Include just the passing conditions at \(5,7,11\)
by CRT, multiplying by \(240/385\). Completing
the last partial period costs a relative factor
at most \(1+385\cdot2^{a-1}/Y<1+2^{-80}\).
Division by the full passing fraction then gives
less than \(7.5\cdot2^{-86}\) per position.
Even \(2^{23}\) positions plus 1,024 possible
seed failures cost less than \(2^{-60}\).
This argument applies when the high word is
shorter than the proof modulus.

Above the isolated final \(D/2\) bit the Euler
exponent quotient is
\[
            2^{2r-a-1}+1+9u+9Wi.
\]
The low \(G\) bits have point mass at most
\(1/Y\le2/2^G\) by the odd slope before the
wheel. Above them the nonleading part uses at most
three set bits since \(1+9u+9Wi<10\cdot2^G\).
The leading bit and final isolated bit balance
in the multiply count. The probability that any
low word exceeds \(G/2+150000\) ones is at most
\(2^{23}\cdot24\exp(-2\cdot150000^2/G)<2^{-260}\).
Allow **110,880,916** small products and
**332,192,807** squares.

### Calendar and reproduction

At .0066899224 projected T4 seconds per square,
.002 per primary small product, .003 per replay
product and a handoff second each, the primary
costs 2,444,106.93 T4 seconds plus one CPU second
and the replay costs 2,554,987.85 T4 seconds.
Deduct both from 365.25 days with 75 reserve days
and .0010003 seconds per position. The last column
applies the earlier 4,700-second allowance per start
as a sensitivity. The enlarged CRT and per-start
projected unaries have no measured setup price.

| Wheel | Starts | Positions | Seed bytes | Before setup, s | At 4,700 s/start, s |
|---|---:|---:|---:|---:|---:|
| \(W_1\) | 45 | 8,388,608 | 1,245,723,255 | 20,070,113.09 | 19,858,613.09 |
| \(W_2\) | 42 | 8,388,608 | 1,162,675,038 | 20,070,113.09 | 19,872,713.09 |
| Either | 48 | 8,388,608 | 1,328,771,472 | 20,070,113.09 | 19,844,513.09 |
| \(W_1\) | 56 | 7,340,032 | 1,550,233,384 | 20,071,161.98 | 19,807,961.98 |
| \(W_2\) | 54 | 7,077,888 | 1,494,867,906 | 20,071,424.21 | 19,817,624.21 |
| Either | 64 | 8,388,608 | 1,771,695,296 | 20,070,113.09 | 19,769,313.09 |

The residual must cover wheel and CRT preparation,
both projections at every start, acquisition of
all answers, transfer, decoding, records and
overruns. No training or labeled holdouts enter
the argument. The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one
T4 plus one M4 thread under its assumptions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_free_period.py
~~~

The final replay took 1.50 wall, 1.45 user and .02
system seconds with 23,281,664 bytes peak RSS.
All eight small allocation optima agreed with
enumeration, and 169,344 mask checks agreed.
Reversing the sign changed 7,002 answers.
Independent validation of the enlarged physical
calendar remains open. The next decisive test
is the cost of an actual parity reply including
all starts a block uses.
