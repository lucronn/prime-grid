# A direct test on the final output at a fixed origin

## Protocol · 2026-12-19

To avoid passing from individual bins to a full root by a
rank claim, try bounding a different class of algorithms
directly. Fix the center. Read a long low part of the
variable \(v\) of the [lag-24 draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md).
Keep at most \(b\) bits about it, then use the high part
and the center to choose one index. Test the prospect of a
small deterministic binary state or a randomized one. The
target is an unconditional upper below .50 for as many
bits \(b\) as the bound supports. Include the case where
the final decoder knows the complete input for its checks.

For a fixed index, a prime must avoid two shifted residues
per split prime at which \(y\) is a unit. Test a joint
bound using a rectangle of \(r\) random low rows and \(s\)
random high columns. Charge all indices and state choices.
Try conditional occupancy bounds, power moments and exact
local counts on small primes. Check the complete-product
size, incomplete intervals, carry, repeated rows, randomized
choices and the cost of passing readouts to a decoder.
Distinguish one pass with bounded memory from binary linear
rank, multiple passes and random access. Restrict pilot
computations to scalar constants and short intervals.

## Refinement before the production constant check

The [entropy alternative](quadratic_line_radius_strip_singular_grid_cmspinoddeisentropy.md)
suggests a way around poor estimates from treating all
pairs of rows independently. Test unequal charges for
the row state and the shorter answer index. Use the
pointwise KL costs \(2/5,15/4\) in nats, and allow
interactive protocols with a separate budget in each
direction. Include the low carry, the index selected by
the high side and the dyadic choice bits. Target a half
ceiling for nine or ten passes of 100 state bits each,
with early termination permitted. Keep \(p^2\) tests
through 65,536 and ordinary residues thereafter. Bound
the exceptional square-cofactor contribution analytically.
Use split primes through nearly 38 million, stopping
before the binary length of the CRT product reaches the
shorter input length less 128 bits. Check the logarithm
and probability products with directed rounding and the
pointwise inequality analytically. Still compare a direct
finite rectangle bound on small primes as a control.

## Result for the first recovered mark

On the [lag-24 population](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md),
consider a low and a high part of the start. Allow unlimited
local computation, public center and public random coins.
Let \(L\) and \(H\) count the total bits sent from low to
high and from high to low, **in addition** to a six-bit
low carry and a final 27-bit high answer. The answer names
one of the 126,541,687 selected indices. The bounds below
are for the probability that this index is a true raw mark,
averaged over the original draws and coins.

| \(L\) | \(H\) | Deficit budget in nats, rounded up | Probability upper |
|---:|---:|---:|---:|
| 280 | 0 | 150 | .439335898 |
| 900 | 8 | 343 | .492336173 |
| 1,000 | 9 | 373 | .497755231 |

A raw mark can be a prime or a composite with an odd
representation count. The bounds require **no genuine-prime
moment hypothesis**. They apply when a first marked index
can be named before the late small-prime check. After that
name the procedure can use both inputs freely. The success
event of interest must imply that this first name was a
mark. The bound permits errors elsewhere, arbitrary local
memory, repeated rounds, and shared work on either side.

### How the decoders fit the model

Write \(v=A+2^\ell D\) at \(\ell=27499962\). The two parts
are uniform independent integers of widths \(\ell\) and
\(54999925-\ell\) bits. At the cut of the physical address
after \(111490646-2+\ell\) bits the high word is
\(45D+\lfloor(27+90A)/2^{\ell+1}\rfloor\).
The carry takes 45 values. The center \(y\) is independent
of the two parts and is known to both parties.

* For a single [280-bit vector](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
  computed by passing at most 280 state bits across the
  cut, the high side runs the locator. It names the first
  recovered index or a fixed selected default. On the
  credited event the support is nonempty, within capacity
  and correctly recovered.
* For the [quadratic tree](quadratic_line_radius_strip_singular_grid_cmspinoddeislow.md)
  suppose each vector costs at most 100 bits across this
  cut in the forward direction. At each split, the child
  to read is fixed by public coins, and the high side
  infers the sibling by XOR. After inspecting both it needs
  at most one bit to tell the low side which branch to
  continue down. Before the first checked nonempty short
  list there are no recovered tags to strike. Name a tag
  from that first list, even if the late screen would
  remove it and continue. On every credited correct path
  this is a raw mark. With nine or ten total reads, eight
  or nine reverse bits suffice.

Use a publicly scheduled protocol, with the sender at
each step specified by the public data and preceding bits.
A high side stopping early stores its name and pads its
remaining choices, ignoring further replies. Any information
conveyed by timing, lengths or other decisions must also
be included in the two budgets. This is a restriction
on **transmitted state**. Output size by itself gives no
such restriction. Reading the whole start during evaluation
or sending larger intermediate data can escape the bound.

## The local condition

Use primes \(p=\pm1\bmod8\) through 38,062,351.
Test valuation exactly one in \(N_i=2y^2-x_i^2\) through
\(L_0=65536\), and ordinary divisibility above that.
Ignore primes dividing \(y\). For any remaining prime there
are two simple roots in \(x_i\bmod p\). Both \(A,D\) have
unit slopes. Thus the forbidden pairs of residues are
disjoint permutation graphs, \(2(p-1)\) graphs modulo
\(p^2\) for the first test, and two modulo \(p\) for the
second. The uniform forbidden fraction in each case is
at least \(w_p=2/(p+2)\).

The [ideal parity identity](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
forces every mark to have \(N_i=P b^2\) with \(P\) prime.
For \(b\le2^{192}\), \(P>2^{332981295-27-384}\) exceeds
the entire prime list. Hence the tests exclude a mark
except when \(b>2^{192}\) or some prime above \(L_0\)
divides \(b\). Bound these exceptions **over the entire
original group**, allowing any data-dependent choice.
The [upper sieve and large-square estimates](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
give, with \(B=2^{20},\ I_0=15981772.7206008\),
\[
 \begin{aligned}
 t&=\frac4{(L_0-1)^2}+\frac1{2(L_0-1)}+\frac4B,\\
 \epsilon&=126541687\left(
 \frac{(1+2^{-256})1.154\cdot1.0701}{I_0}
                \frac{t}{1-t}
 +3\cdot2^{-64}+28\cdot2^{-96}+2^{-120}\right)
 <.000111909 .
 \end{aligned}
\]
Here the nonempty Euler product tail costs at most
\(t/(1-t)\). The full prefix of possible small cofactor
primes has mass at most \(1+.070002138<1.0701\).
This extra multiplier allows a large cofactor prime to
occur together with smaller primes. The slack absorbs
the finite lattice error.

## A weighted inequality for two residue distributions

Let \(h(u)=u\ln u-u+1\) with \(h(0)=1\). Put
\(\alpha=2/5,\ \beta=15/4\). For all nonnegative \(u,v\),
\[
    \alpha h(u)+\beta h(v)+(u-1)(v-1)\ge0 .                  \tag{1}
\]
For fixed \(v\) minimize over \(u\) at
\(\exp((1-v)/\alpha)\), leaving
\[
 g(v)=\beta h(v)-\alpha\left(e^{(1-v)/\alpha}-1-
                                      (1-v)/\alpha\right).
\]
The sign of \(g''(v)\) is the sign of
\(\alpha\beta-v e^{(1-v)/\alpha}\). The subtracted function
increases to \(v=\alpha\) and then decreases. It is below
\(\alpha\beta=1.5\) at .2 and 1 and above it at .4.
Thus \(g\) is convex, concave and convex in order, with
the two changes strictly in \((.2,1)\). At .1 its value
exceeds .016 and its slope lies between \(-.15\) and
zero. The tangent therefore gives \(g>.001\) throughout
\([0,.2]\). Since \(g'(.2)>0\), the first convex piece
stays positive to its endpoint. The last convex piece has
\(g(1)=g'(1)=0\), and the intervening concave piece is
bounded below by its endpoints. The replay brackets these
comparisons by rational exponential and logarithm series.

For each permutation graph, take \(u,v\) to be the two
densities relative to uniform, with the second permuted
to match the first. Each has mean one. Averaging (1)
bounds their product mean below by
\(1-\alpha d_A-\beta d_D\), where \(d_A,d_D\) are the
two relative entropies in nats. This gives a smaller
charge to information about the longer forward transcript.

## Interactive transcripts

Condition on the public data \(Y\) and the entire transcript
\(\Pi\), including the returned index. Each nonempty class
is a rectangle in \((A,D)\). This holds at every prefix
by induction, since the next bit restricts only the sender.
Consequently the inputs remain independent after conditioning,
including after separately exposing all earlier residues
of each input. A low bit conveys at most \(\ln2\) nats
about \(A\) and a high bit conveys zero about \(A\) given
the prefix and public data. Interchanging the parties gives
\[
 I(A;\Pi\mid Y)\le(L+6)\ln2,\qquad
 I(D;\Pi\mid Y)\le(H+27)\ln2 .
\]

At successive primes let \(d_{A,j},d_{D,j}\) be the
conditional relative entropies of the next two residues
against uniform, given the public data, transcript and
all previous residues. Put
\[
 \delta_j=\min(1,\alpha d_{A,j}+\beta d_{D,j}+[p_j\mid y]),
                     \qquad a_j=\mathbb E\delta_j .
\]
The [CRT entropy chain rule](quadratic_line_radius_strip_singular_grid_cmspinoddeisentropy.md)
sums the mean deficits on each side. Independence in the
rectangle lets us omit the other side's exposed residues
in computing each marginal. The sum for \(A\) is at most
the information bound above plus \(\ln(1+Q/2^\ell)\),
where \(Q\) is the product of the test moduli. This last
term bounds the initial interval bias by its largest
density. The analogous bound holds for \(D\).

Through \(B\), the center is a unit. Above it the chance
of \(p\mid y\) is at most \(1/p+2^{-108648096}\) by the
affine center law. The replay gives 1,160,988 primes,
\(\log_2 Q<27499817\), and the sum of reciprocals above
\(B\) below .115105. Thus
\[
  0\le a_j\le1,\qquad
  \sum_j a_j\le
   \big(.4(L+6)+3.75(H+27)\big)\cdot .693148+.116
                  ={\cal D}.                                 \tag{2}
\]
The last .116 includes the interval and bad-center errors.
For a fixed center the actual bad primes and a separate
square-exception bound would be needed.

Let \(P_j\) be the probability of passing the first \(j\)
local tests, \(P_0=1\). Earlier survival is already
determined by the exposed information. The permutation
bound and \(\mathbb E[1_{\rm earlier}\delta_j]\le a_j\)
give
\[
                 P_j\le(1-w_j)P_{j-1}+w_j a_j .
\]
The final coefficients \(w_j\prod_{k>j}(1-w_k)\) are
nonincreasing because \(1/w_{j+1}-1/w_j\ge1\).
Rounding (2) up to \(m\) and spending on the earliest
\(m\) primes therefore gives the upper
\[
           \Pr(\text{named index is marked})
                   \le\epsilon+\prod_{j>m}\frac{p_j}{p_j+2}.
\]
The three budgets before rounding are 149.5933662,
342.2885102 and 372.6137352. The last integer expenditure
still giving an upper below half for this product is 386
at prime 5,927. The argument was independently checked
on paper, including early stopping and the cofactor prefix.
The numerical product uses one implementation.

## Finite rectangle control and replay

At a prime with two forbidden shifts, rescale their difference
to one. For \(r\) low rows occupying \(d<p\) distinct
vertices in \(k\) cyclic runs, exactly \(d+k\) high residues
are forbidden. The number of possible occupied subsets is
\[
   \frac pk\binom{d-1}{k-1}\binom{p-d-1}{k-1}.
\]
Choose the start of one run and compose the occupied and
unoccupied lengths into positive parts, dividing by the
\(k\) choices of marked run. Multiply by the number of
surjections from the \(r\) rows to those \(d\) vertices
and by \((p-d-k)^s\) for \(s\) allowed columns. Summing
over \(d,k\) counts ordered rectangles including repetitions.
This is a small exact control. The production bound uses
conditional entropy.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisrect.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisrect.py)
matched sixteen complete rectangle counts and 2,601
scalar inequalities. For a prime of at least seven bits,
write \(p< (k+1)2^r\) using the leading seven bits \(k\).
Round \(\log_2(k+1)\) up in units of \(1/1024\) by the
bit length of \((k+1)^{1024}-1\). Use whole bit lengths
for smaller primes. Stop before the accumulated width
exceeds 27,499,833 bits. Round each product and reciprocal
upwards on a \(2^{-56}\) grid. The pilot and final replay
used **1.15 M4 CPU seconds**, 1.18 summed wall, peak RSS
63,668,224 bytes. No target exponentiations, accelerator
or cloud. A larger-state method must still meet the
[whole acquisition budget](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
of 180.70372–203.84772 T4-days including retries.
