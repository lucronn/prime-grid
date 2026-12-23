# Two arms of wrapped affine panels

## Protocol · 2026-12-20

Keep the fixed passing lower residue of the
[raw wrapped line](prime_norm_window_wheel_wrap.md),
the period \(J=2^{173058889}-1\), zero prior exclusions
and no upper strikes. A panel has one independent
uniform intercept \(v_j\bmod J\) and a slope \(w\)
shared across panels. At most \(2^{22}\) slots per
arm. Ask the parity of arm A, then the 22-bit address
XOR on A if odd and B otherwise. Credit a singleton
on the selected arm. Retain every guard, proof,
digit, false-mark, seed, setup and position debit.

First condition on the common slope. Bound the
singletons by products of single-panel empty and
singleton estimates and the parity by its generating
function. Average the panel losses by exact pair
independence. Try balanced and unequal widths, from
one to eight disjoint panels per arm. Compare a
common slope with independent slopes and with both
arms sharing a panel intercept. For shared panels
allow independent slopes between arms if needed.
Try to reduce the number of large random words with
limited independent intercepts, keeping a short sum
of products for each exact binary shift mask. Check
whether panels can be separated into two axes using
a low-order polynomial evaluation law.

Require .50 after all debits and an explicit arithmetic
description of both masks. Test all small seeds at a
tiny odd period, repeated and zero slopes, the average
pair moments, singleton and parity inequalities, signed
norm marks, repeated positions and the address with
zero tag. Compare direct binary products with factored
shifts. Include incorrect conditioning and missing
carry controls. Reject a bound using unconditional
independence of whole panels or unpriced query access.
One low-priority M4 thread, tiny integer checks, no
production draws, labels for fitting, predictive
holdouts, GPU or cloud.

### Limited independence check before optimization

The elementary lower bound first crosses .50 at
five balanced A and three balanced B panels on one
common slope. Try a polynomial minorant on the two
arm counts with terms of total degree 3, 4, 5 or 6.
Use a small moment LP only for discovery, then check
any selected polynomial on the full integer quadrant.
Compare ideal small independent ranks with grouped
panels. Try replacing four-independent intercepts by
three-independent ones and controlling one or more
remaining mixed moments. Charge pad, mask expansion,
degree of the panel seeds and every slot.

### Reducing the large random inputs

The finite LP at arm mean .562207 gave optimistic
cubic through sextic values .26094, .47864, .48160
and .52722. Retain these as discovery controls only.
Try one common uniform lift \(v\), a common slope
and independent offsets from a distribution with small
nontrivial Fourier coefficients on the additive group
modulo \(J\). Use a uniform prime \(q\) between
\(2^{100}\) and \(2^{101}\) not dividing \(J\),
and a uniform \(b<q\). Take the shift
\(b q^{-1}\bmod J\). Count bad denominators by
counting large prime divisors of \(k+aJ\) at a fixed
frequency \(k\). Use a geometric sum on the others.
Require bias below \(2^{-30}\). Include finite
sampling, prime certification, expansion and the
cost of all modular inverses and shift products.

Bound each panel's deviation from its ideal law by
averaging over the common word, with Fourier squared
error for its first moment and the pair bound for
the within-panel loss. Try retaining the sharper
original panel singleton proof with additive errors.
Compare the balanced 5+3 case with 4+4 and smaller
totals, and test nearby unequal arm sizes. Verify
each identity on a tiny complete lift group for
arbitrary flags, including a concentrated mask.
Recheck the least prime divisor of \(J\), the
conditional input sizes, proof budget and the two
adaptive shift-mask products. Require explicit
certification or a rigorously charged generation error.

### Sharing a single short denominator

Also let every slope and offset share one prime \(q\).
Bound the second moment over \(q\) by summing inverse
squares over all possible residues \(a\). Test a first
absolute moment bound using the harmonic sum. Charge a
4096-candidate cap in the prime rejection step, early
stopping on composite witnesses and a cap of 16,384
base trials. For exact masks, multiply the common
phase by \(q\) first. Try short positive shifts without
a single wrap on the transformed input. Use a dyadic
layout grid in units \(2^{22-t}\) for \(t=0,\ldots,8\).
Compare the first passing balanced layout, the maximum
bound and a short-sum layout with more panels.

### Exact code and coupling before the main replay

Delete the last position of each full arm and use
the nonzero 22-bit additive-address orbit so a single
weighted range gives the whole word. Compare the
balanced eight-panel case and an 8+8 arrangement
with one 19-factor product shared between arms.
Clamp each panel's conditional nonempty probability
at its unconditional mean count. Pay the total removed
mass and the remaining singleton loss by the absolute
first-moment deviations. Bound smaller panel totals
by splitting the continuous first-arm mean into 512
intervals. Use exact prime flags only in the proof,
and arbitrary subsets in all toy marginal checks.

## Result

**One parity bit followed by one 22-bit address word**
suffices on 8,388,606 raw ranks. The net discovery floor
is **.50068780364** for five panels in the first arm
and three in the other. With eight in each arm the floor
is **.51549460894** and all panels share one 19-factor
shift product per weight. Both bounds assume Dirichlet
GRH, the stated execution and proof prices, and timely
correct replies. The explicit evaluator still visits
over \(2^{166096399}\) horizontal entries.

After drawing the common lower residue, only one random
lift needs the full 173,058,889 bits. A single random
101-bit prime denominator handles every panel intercept
and the common slope. The whole mask then lies in
an ordinary interval of fewer than \(2^{123}\) positions
after changing the unary phases once.

### Law and decoder

Let \(m=173058889,\ J=2^m-1,\ K=2^{22}-1\).
Trial division checks \(m\) prime. The order of two at
any prime divisor of \(J\) is \(m\), so each such
prime is at least \(2m+1>2^{22}\). With \(P\) the
wheel from five through \(2^{25}\), the [measured
bit length of \(3P\)](quadratic_heath.md) gives
\[
       2^{221461804}<PJ<2^{221461807}.
\]
Use \(T=2^{166096404},\ X=T^2,\ D=2^{110730965},\ A=D/4\).
Draw one uniform passing \(c\bmod P\) as before and
keep it fixed in both arms. For lift \(z\) put
\[
 N(z)=X+1+D(3+18(c+Pz)),\qquad 0\le z<J.
\]
There are no upper strikes or prior exclusions.
At any fixed passing \(c\), the [conditional prime
estimate](prime_norm_window_wheel_conditional.md) gives
prime fraction \(p\in[p_-,p_+]\), with
\[
 p_-=(1-10^{-6})13404079617/10^{17},\quad
 p_+=(1+10^{-6})13404080092/10^{17}.
\]
Indeed its endpoint error after division by \(J\)
is at most \(2^{166096404+32}/J\), its logarithmic
range is unchanged and the false-mark errors in
\(1/J\) also fit. There are over \(2^{m-25}\)
prime lifts under that hypothesis. Every marginal
lift below is uniform at this fixed \(c\).

First consider independent uniform intercepts \(v_j\)
and one independent uniform slope \(w\) modulo \(J\).
The raw lifts in panel \(j\) are \(v_j+iw\bmod J\)
for \(0\le i<n_j\). Every pair within a panel is
independent after averaging over the slope, including
the possibility of equal values. Panels are independent
conditional on \(c,w\). A different independent uniform
slope per panel gives the same certificate.

In the shorter-input law take \(v\) uniform modulo \(J\).
Take one uniform prime \(q\in[2^{100},2^{101})\)
coprime to \(J\), and conditionally independent uniform
\(d,b_1,\ldots,b_g\bmod q\), also independent of \(v\).
Use
\[
              z_{j,i}=v+q^{-1}(b_j+i d)\bmod J.        \tag{1}
\]
Both arms have \(K\) slots, concatenating their
respective panels in a fixed order. Ask for the XOR
of all rank marks on arm A, then the XOR of addresses
on A if odd and B otherwise. The mark is the parity
of every signed site of the exact norm. Use the
[nonzero 22-bit code](prime_norm_window_wheel_additive.md)
\(\xi^t\) for address \(0\le t<K\) in the binary
quotient by \(Z^{22}+Z+1\). Its period is \(K\)
by the four prime-divisor checks in the replay.
On a singleton the answer specifies its unique address.
An empty or multiple result can give an arbitrary
nomination or zero. Charge a full guarded deterministic
proof and independent replay for the proposal.

### Why one small denominator works

Set \(Q=2^{100}\). The standard Rosser–Schoenfeld
prime-count bounds give more than
\[
  2Q/\log(2Q)-1.25506 Q/\log Q-2^{21}
          > Q/100 > 2^{93}
\]
eligible primes. The subtraction covers all prime
divisors of \(J\) of at least 100 bits. At a fixed
nontrivial frequency with centered representative
\(k\bmod J\), write \(r=kq^{-1}\bmod J\) centered,
so \(qr=k+aJ,\ |a|\le Q\). For any given \(a\),
the nonzero integer \(k+aJ\) has magnitude below
\(2^{m+101}\) and hence fewer than \(2^{21}\)
such prime divisors. If \(\nu_q\) is the distribution
of \(q^{-1}b\bmod J\) with \(b\) uniform modulo \(q\),
the geometric sum and \(|\sin(\pi r/J)|\ge2|r|/J\)
give
\[
 |\widehat\nu_q(k)|\le
 \min(1,J/(2q|r|))\le (2|a|-1)^{-1}
 \quad(a\ne0).
\]
Use one at \(a=0\). Summing the squares over
all possible integers \(a\) costs at most four,
by an integral bound for the odd reciprocal squares.
Summing absolute values costs at most
\(3+\log(2Q)<128\). Thus at every such \(k\)
\[
  E_q|\widehat\nu_q(k)|^2<2^{-70},\qquad
  E_q|\widehat\nu_q(k)|<2^{-65}.                      \tag{2}
\]

Let \(f\) be the prime indicator on all \(J\) lifts
at fixed \(c\). Conditional on \(q,v,d,c\), panel
counts \(X_j\) are independent. Write \(m_j=E[X_j
\mid q,v,d,c]\) and \(\theta_j=n_jp\).
For each rank, averaging over \(b_j\) convolves
\(f\) with the uniform shift law \(\nu_q\), followed
by a translation. Average the squared deviation
over the common uniform \(v\), then over \(q,d\).
Parseval and (2) bound it by \(2^{-70}p(1-p)\).
The triangle inequality gives
\[
        E|m_j-\theta_j| \le n_j\,2^{-35}\sqrt p.
\]
For a pair in one panel the first lift is uniform
and independent of \(d\) at fixed \(q\) after averaging
over \(v\). The difference is \((i'-i)q^{-1}d\).
The rank difference is a unit modulo \(J\), permuting
all the nontrivial frequencies. Expanding the
autocorrelation by (2) gives
\[
 E[X_j(X_j-1)]\le n_j(n_j-1)(p^2+2^{-65}p).
\]
This argument allows all panels to reuse the same
denominator and slope. The Fourier calculation bounds
the sampling error and requires no transform in the
reader.

### From panel counts to two replies

Condition on the common inputs. In each panel move
mass \((\Pr(X_j>0)-\theta_j)_+\) to zero if needed,
keeping the modified panels independent. This costs
at most \((m_j-\theta_j)_+\) per panel in total
variation. In the modified law, empty probability
is at least \(1-\theta_j\), odd probability at most
\(\theta_j\), and singleton probability at least
\[
 \theta_j-E[X_j(X_j-1)\mid q,v,d,c]-(\theta_j-m_j)_+ .
\]
Indeed the original singleton probability is at least
the first moment minus the second factorial moment.
The two deviation charges together cost at most
\(E|m_j-\theta_j|\) after averaging.

On an arm \(U\), sum over the choice of its unique
nonempty panel, requiring one prime there. On the
first arm the probability of an even total is
\((1+\prod_j(1-2\Pr(X_j\text{ odd})))/2\). Every
panel of that arm in the proposed layouts has
\(\theta_j<1/2\). Arm B is independent of A under
the conditional law. Thus put
\[
 S_U=\sum_{j\in U}
 \left[n_jp_--n_j(n_j-1)p_+(p_++2^{-65})\right]
 \prod_{h\in U,\ h\ne j}(1-n_hp_+),\qquad
 E_A=\frac{1+\prod_{j\in A}(1-2n_jp_+)}2 .
\]
For \(N=2K\) the net floor is
\[
 S_A+E_A S_B-N2^{-35}\sqrt{p_+}
 -.002002-N(13404080092/10^{17})2^{-23}
 -2^{-59}-2^{-259}-2^{-108}.                         \tag{3}
\]
The singleton credit counts the disjoint events
of a singleton in A and of even A with a singleton
in B. A positive factorial loss is already charged
even when a panel lower bound is negative. The
[wrapped debits](prime_norm_window_wheel_wrap.md)
cover execution, ordinary composite marks, the proof
guard, the original draws and the digit tail. The
last term covers short-seed sampling below. The
prime calculation is conditional on every passing
\(c\). The sharper digit budget uses the one uniform
draw of \(c\) across all arms.

| Panels A, B | Uniform panel inputs | Shared short denominator |
| --- | ---: | ---: |
| 3, 5 | .49232471 | .49232462 |
| 4, 4 | .49907683 | .49907674 |
| 5, 3 | .50068789 | .50068780 |
| 6, 2 | .49664910 | .49664902 |
| 8, 4 | .51088031 | .51088022 |
| 8, 8 | .51549469 | .51549460 |

These numbers round down and use sizes differing
by at most one inside each arm. In the 5+3 case,
using equal subdivisions into eighths before assigning
the panels gives .49825815. In sixteenths, lengths
\((3,3,3,3,4)\) and \((5,5,6)\) in units of \(2^{18}\),
deleting the last slot of each arm, give .50022533.

For this certificate seven panels cannot suffice even
with unequal sizes. At ideal common prime rate \(p_+\),
the singleton expression on \(g\) panels of total mean
\(x\) is at most \(x(1-x/g)^g+2^{22}p_+^2\).
This follows by factoring \(x\prod(1-\theta_j)\)
and bounding the remaining diagonal terms. The
even-probability expression is at most
\((1+(1-2x/g)^g)/2\), by arithmetic-geometric mean
when all factors are nonnegative. If one factor is
negative use zero for the product upper when \(g>1\)
and the exact formula at \(g=1\). Empty panels can
pad a shorter layout. Maximize the B term at its
clipped optimum \(g/(g+1)\). Split the A range
\([0,2^{22}p_+]\) into 512 intervals, using the
clipped optimum on each and the even upper at its
left endpoint. The upper after just the .002002
charge is **.49598320** over all splits of seven.
This concerns the displayed lower certificate.
Stronger criteria or additional information on the
prime set have a separate question of optimality.

### Short masks and an explicit reader

Use \(H=AP,\ B=(X+3D-16)/72+Ac\). A signed site at
\(F=f(x)+g(z)\) meets the ordinary annulus
\(B\le F<B+HJ\) and \(F=B\bmod H\). Its transformed
index is
\[
          q((F-B)/H-v)\bmod J=b_j+i d .
\]
The right side is an ordinary integer below \(2^{123}\).
Every integer carries its own rank multiplicity,
including collisions between different panels.

In the 8+8 layout set \(L=2^{19}\). Concatenate eight
length-\(L\) panels on each arm then remove its final
slot. For parity take \(a=1\), and for the address
take \(a=\xi\). The exact mask on one arm is
\[
 \left(\sum_{j=0}^7 a^{jL} Z^{b_j}\right)
 \prod_{\ell=0}^{18}\left(1+(a Z^d)^{2^\ell}\right)
       +a^{8L-1} Z^{b_7+(L-1)d}.
\]
The final addition deletes the endpoint in characteristic
two. All terms share the indicated 19-factor product
at fixed weight. For arbitrary lengths, use the binary
decomposition of each geometric series, at most 22
products per panel. The replies are scalar products
with the actual parity tape in the transformed index.
The change of variables is an exact permutation.

For an explicit implementation, divide
\(f-B=H u+\alpha,\ -g=H h+\beta\) with nonnegative
remainders. Sweep the ordinary annulus as in the
[wrapped reader](prime_norm_window_wheel_wrap.md).
Match \(\alpha=\beta\) and put \(s=q(u-v)\bmod J\),
\(y=q h\bmod J\). For \(d>0\), try \(s'=s,s+J\).
In the bucket \(y=s'-b_j\bmod d\) ask for the range
\[
    s'-b_j-(n_j-1)d\le y\le s'-b_j.
\]
The rank is
\(\lfloor(s'-b_j)/d\rfloor-\lfloor y/d\rfloor\).
Store parity and \(\xi^{-\lfloor y/d\rfloor}\) in
each vertical payload. A query gives the full
address XOR after scaling by
\(\xi^{t_j+\lfloor(s'-b_j)/d\rfloor}\), where
\(t_j\) is that panel's address origin. For \(d=0\)
use one point lookup and the complete repeated
geometric weight. Repetitions can cancel under parity
and still have a nonzero address component.

One moving ordered tree per remainder and residue
supports logarithmic updates and interval queries.
At most 16 ordinary interval queries per horizontal
visit suffice in the 5+3 plan, or 32 in 8+8, including
both possible arms in one sweep. This includes empty
ranges. The reader still has to build and process the
two signed unaries. Even \(0\le x<T/16\) costs
\(2^{166096400}\) visits. The shorter shift description
does not calculate their aggregate.

### Sampling and calendar

Draw \(v\) in \(m\) bits and abort on the all-ones
word. Use up to \(48,402,918+86\) bits for the lower
residue, with mixed-radix decoding and incomplete-block
rejection as before. For \(q\), sample odd numbers
in the specified interval by 99 fair bits each. Discard
nonunits by the remainder of \(2^m-1\) modulo the
proposal. In the ideal sampler accept the first
eligible prime. This is uniform, and 4,096 failed
attempts cost below \(.98^{4096}<2^{-119}\).

Couple to that ideal sampler using 64 independent
strong probable-prime rounds with uniform bases at
each candidate, stopping at the first witness.
By the standard one-quarter composite bound an
incorrect acceptance costs at most \(4096\cdot4^{-64}\).
Cap total base draws at 16,384. On exhaustion at
most 4,096 trials witnessed a composite, and at
most 64 were on a prime. At least 12,224 were
composite passes. The union bound
\(2^{16384}4^{-12224}=2^{-8064}\) covers that event
on the coupled path. Use 229 fair bits for each
uniform base, offset and slope and abort on an
incomplete multiple, at cost below \(2^{-128}\)
per draw. Together these new losses are below
\(2^{-108}\). Only the small sampler uses this test.
Every prize candidate requires the full deterministic
proof and independent replay.

The capped input is **28,202,675 bytes** for eight
panels or **28,202,904 bytes** for sixteen. With fixed
\(c\), any law guaranteeing a hit for an arbitrary
prime-flag set of size near \(pJ\) must touch over
\((1-p)J\) possible lifts across its random tapes,
or a flag set can avoid their union. At \(N<2^{23}\)
slots the log base two of tape support must therefore
exceed \(m-24\). The single uniform word alone comes
within 24 bits of this support requirement. The byte
totals include all extra seeds and sampling overhead.

Charge 75 reserve days, 332,192,807 squares and
110,880,932 products in each proof ladder. The powers
at bases 3 and 6 cost 4,999,094.86 projected T4 seconds
plus one CPU second. The independent marginal draw
of each slot and \(PJ<2^{221461807}\) keep the previous
digit tail below \(2^{-259}\). At .0010003 seconds
per raw slot and 9,400 assumed setup seconds for
the single common draw, **20,060,713.02 seconds**
remain for both replies, or 872,204.91 seconds per
bit if equally priced. At 9,400 seconds per panel
the remaining budgets are 19,994,913.02 and
19,919,713.02 seconds respectively. These margins
must cover setup overruns, short-prime generation,
formation of all tags, the entire query evaluator,
transfers, decoding and records. Forming the final
candidate uses one modular inverse of the small
denominator modulo \(J\), obtainable by one inverse
of \(J\bmod q\) at 101 bits and an exact division
of \(1+aJ\) by \(q\). The address decoding tables
cost at most 32 MiB if precomputed. The margins are
conditional allowances. No timed end-to-end saving
at 50% follows.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_panels.py
~~~

The [replay](prime_norm_window_wheel_panels.py)
checked 6,272 uniform pair records, 7,168 conditional
clamp laws and all 128 flag sets at period seven.
Fixing the zero slope violated the averaged pair
claim on all seven one-flag controls. On the signed
grid at period 31, 3,875 arm evaluations agreed with
literal lists, including 599 singletons, 775 zero
slopes and 5,250 cancellations. All 16,384 paired
supports agreed with the decoder. Among 19,220
range comparisons, omitting the circular carry lost
460 hits. The short-input certificate uses analytic
uniform bounds. The miniature frequencies supply
identity tests and do not estimate physical odds.

The exploratory degree 3–6 LP over count pairs in
\([0,13]^2\) used factorial moments of independent
Poisson counts at .562207, with objective singleton
on A or even A and singleton on B. Its truncated
grid and heuristic law were set aside. That LP
and two arithmetic replays used .80 CPU seconds,
.99 summed wall seconds and 80,756,736 bytes peak
RSS, including the SciPy import. The next test is
to contract the common 19-factor product against
the actual annular tape before walking either axis.
