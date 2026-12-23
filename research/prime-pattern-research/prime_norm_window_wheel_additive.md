# Additive interval columns on a long wrapped line

## Protocol · 2026-12-20

Use the [long-line draw](prime_norm_window_wheel_wrap.md)
with the prime \(q=2^{24}-3\) as the repeated factor and
as the number of ranks. Keep the first exponent bringing
the full period to \(2^{221461813}\), the conditional
lower-wheel sampler, and no prior exclusions or extra
strikes. Check that the new prime and all slope cases
preserve the pair law, endpoints and proof costs.

For each of three independent masks choose a uniform
nonconstant affine permutation modulo \(q\). Partition
the resulting phase into \(B=4,8,16,32,64,128,256\)
dyadic bins on the padded 24-bit grid, leaving just
three holes at the end. Choose \(B/4\) distinct bins
uniformly. Read the first two mask parities and then
the XOR of the selected addresses on the first odd
mask or the third by default. Test whether this uses
22 address bits and directly additive unary phases.

Before testing examples, bound the recovery probability
uniformly for any set of at most six distinct prime ranks
using occupancy partitions and the exact expected
number of within-bin pairs. Compare the worst compatible
laws with a quadratic minorant at each bin count. Require
at least .50 conditional credit after the actual draw,
mask, guard, proof and false-mark debits. Count actual
range boxes, unary work and input sizes. Try reducing
the bin count or using a sharper conditional law when
the basic certificate fails.

Use small exhaustions to check the bucket law, sampler,
rank inverse, nonunit slopes, wraps, axis subtraction,
address carries and both masked replies. Compare direct
norm enumeration with the range predicates. Removing
carry or padding controls must change some answers.
Use one low-priority local thread, without production
draws, label fitting, predictive holdouts, GPU or cloud.

### One interval after the first price scan

Four bins cleared .50. Couple the random bin to one
fixed interval of length \(2^{22}-1\), paying for all
three endpoint discrepancies. Test the simple quadratic
minorant with coefficients \(239/512,55/512\). Encode
an address by an orbit of the 22-bit binary recurrence
with polynomial \(Z^{22}+Z+1\), so a selected address
weight factors into horizontal and vertical multipliers
on each of two carry pieces. Check the period by its
prime divisors. Count a fused three-mask sweep even when
only two replies are released.

## Result

Each mask can be a **single additive interval**. On
16,777,213 raw ranks the two replies of 2 and 22 bits
give a conditional net floor of **.504484074064**.
All three masks together need at most **12 ordinary
two-dimensional range queries per horizontal visit**,
with one parity and one 22-bit XOR per rectangle.
The [earlier bit expansion](prime_norm_window_wheel_wrap.md)
had an upper bound of 106,312 ordinary boxes per visit
and a higher .55007255 credit. The new reader still
visits at least \(2^{166096400}\) horizontal entries.
The improvement in the inner query count leaves the
one-year acquisition problem open.

### Draw and one interval

Set
\[
 L=2^{22},\quad K=L-1,\qquad q=4L-3=4K+1.
\]
Trial division verifies \(q\) prime. Let \(P\) be the
wheel through \(2^{25}\), \(W\) the wheel through
105,250,000, both starting at five. Use \(M=W q^k\)
at the first \(k\) with \(M\ge2^{221461813}\). Then
\(M<2^{221461837}\). Draw uniform passing \(c<P\)
and independent uniform \(v,w\bmod J=M/P\), using the
[conditional long-line law](prime_norm_window_wheel_wrap.md).
For \(0\le i<q\) set
\[
 u_i=c+P((v+iw)\bmod J),\qquad
 N_i=X+1+D(3+18u_i).
\]
Here \(X=2^{332192808},\ D=2^{110730965},\ A=D/4\).
No upper strikes or prior exclusions. The smallest
prime of \(J\) is \(q\), so all distinct rank pairs
are exactly independent given \(c\), including repeated
labels. The endpoint bounds and \(J>2^{172461813}\)
of the previous line hold. Use the same conditional
prime-rate interval
\[
 p_-=(1-10^{-6})13404079617/10^{17},\qquad
 p_+=(1+10^{-6})13404080092/10^{17}
\]
under Dirichlet GRH. Each passing class has over
\(2^{172461789}\) distinct prime lifts.

Each mask draws \(a\ne0\) and \(b\) uniformly modulo
\(q\). At rank \(i\) use just
\[
            t=(ai+b)\bmod q,\qquad 0\le t<K .
\]
Choose three independent such masks. Draw 230 fair
bits, rejecting the incomplete last multiple of
\((q(q-1))^3\) and using mixed radices on acceptance.
Rejection costs less than \(2^{-86}\). No dense
random table is needed.

The mark at a rank is the parity of all true signed
sites. Return the parities of the first two masks.
Choose the first odd one or the third by default.
Return the XOR of the 22-bit address codes of the
marked ranks in that mask. If there is one marked
rank, its code determines its phase \(t\) and hence
\(i=a^{-1}(t-b)\bmod q\). Any nomination requires
the full guard, deterministic proof and independent
replay. A zero word can be discarded.

### Why one interval passes

First analyze a coupled mask. Partition the padded
24-bit range into \(B\) equal bins of width \(h=2^{24}/B\)
and choose a uniform subset of \(B/4\) bins. Use
an independent random affine permutation modulo \(q\)
before applying the bin test. The last bin is shorter
by three. For any fixed set of \(j\) distinct prime
ranks, let \(\lambda\) be the partition of their
occupancies among nonempty bins and put
\(d_\lambda=\sum_{m\in\lambda}\binom m2\).
The affine group is transitive on ordered distinct
pairs with uniform multiplicity. Thus
\[
 E d_\lambda=\binom j2
       \frac{(B-1)\binom h2+\binom{h-3}2}{\binom q2}.
\]
For each partition let \(s_\lambda,e_\lambda\) be
the probabilities of choosing one or an even number
of prime ranks in the mask, respectively. Enumerate
subsets of occupied bins, multiplying by the binomial
count of choices on empty bins. For \(B=4\) these
probabilities are simply the fractions of all four
bins with occupancy one or even, including empties.
For the mixture write \(s=E s_\lambda,\ e=E e_\lambda\).
Independence of successive masks gives credited
singleton recovery \(s(1+e+e^2)\).

Minimize over all partition laws with the displayed
pair moment, allowing more laws than the actual
affine distribution. A minimum occurs at a vertex.
On a line segment \(s,e\) are affine. With \(e\)
varying write \(s=u+ve\). A positive interior
stationary point of \(s(1+e+e^2)\) has second derivative
\[
  2s\left(1-\frac{(1+2e)^2}{1+e+e^2}\right)\le0.
\]
The function is linear if \(e\) is fixed. The zero
cases also attain a minimum at an endpoint. Reduce
to vertices, each supported on one or two partitions
by the two constraints. This checks all possible
higher dependencies without assuming independent
hash values at three or more ranks.

The four-bin minima rounded downward are

| Prime ranks \(j\) | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Credit | .578125 | .75585940 | .75585945 | .57812522 | .43359387 | 0 |

The exact fractions dominate
\((239j-55j(j-1))/512\), nonpositive from six
onward. The optimized untrimmed four-bin bound is
.50448465 after the ordinary debits. For comparison,
8, 16, 32, 64, 128 and 256 bins gave .54443054,
.54981754, .55093823, .55122441, .55130979 and
.55133922 before pricing their extra bin addresses.
Only four bins are needed here.

To remove the bin label, for a uniformly selected
quarter \(r\) replace the random intercept by
\(b'=b-rL\bmod q\). This is again uniform independent
of \(r\). In that phase the old selection is an
interval from zero of length \(L,L,L,L-3\) according
to \(r\). Replace each by length \(K=L-1\).
For any rank the mean symmetric-difference probability
is \((1+1+1+2)/(4q)\). Across three masks the probability
that any prime membership changes is at most
\(15p_+/4<5.027\cdot10^{-7}\). This couples singleton
success, which needs only the memberships and an
injective address within each mask. Composite odd marks
are separately debited.

Apply the conditional two-rank law before dropping
any exceptional slope. The gross minorant is
\[
       \frac{239 q p_- -55 q(q-1)p_+^2}{512}
       = .5064868447996\ldots .
\]
Subtract
\[
 .002002+q(13404080092/10^{17})2^{-23}
 +2^{-59}+2^{-259}+2^{-80}+15p_+/4 .
\]
The [ordinary charges](prime_norm_window_wheel_wrap.md)
cover execution, false marks, the guard, input and
the digit tail. The extra \(2^{-80}\) covers mask
rejection and the exceptional slope below. The
net is **.5044840740645646** conditional on timely
correct acquisition. No same-row collision debit
is needed because the selected phase is injective.

### Pullback to separate unary phases

Set \(H=AP,\ B_0=(X+1+3D-17)/72+Ac,\ t_0=B_0+Hv\).
Keep the ordinary annulus
\(B_0\le f+g<B_0+HJ\), with \(f=2x^2+x,\ g=9z^2-2z\).
Use \(d=\gcd(w,J),\ R=J/d,\ U=Hd\). Abort when
\(q\nmid R\), equivalently when \(q^k\mid w\),
including the zero slope. This costs \(q^{-k}<2^{-92}\)
since \(k\ge4\) by the wheel size. On all other
slopes use \(E=(w/d)^{-1}\bmod R\). Divide with
nonnegative remainders
\[
 f-t_0=U h_x+\alpha,\qquad -g=U h_z+\beta.
\]
Require \(\alpha=\beta\). Write
\(s=E h_x\bmod R,\ y=E h_z\bmod R\). The exact rank
is \(i=(s-y)\bmod R\) when this value is below \(q\).
The annulus, remainder and rank gates together are
equivalent to genuine signed sites, by the
[wrapped equation](prime_norm_window_wheel_wrap.md).
Inside this gate \(q\mid R\) gives the additive phases
\[
  \sigma=(a s+b)\bmod q,\qquad
  \eta=a y\bmod q,\qquad t=(\sigma-\eta)\bmod q .
\]
The same \(\sigma\) works on both sides of the rank
wrap. Even without alignment a nonzero slope on the
original period works by using \(a(s+R)+b\bmod q\)
on the wrapped piece.

One can form the mask phase before the full reduced
quotient. If \(l=\nu_q(w)<k\), divide the two energies
above by \(Hq^l\) instead and take their quotient
residues modulo \(q\). Multiply by
\((w/q^l)^{-1}\bmod q\). On any genuine pair their
remainders match and the difference of these two new
tags still gives \(i\bmod q\), since \(q^{l+1}\mid J\).
The full rank gate is needed to exclude other lifts.

### A weighted interval returns all address bits

Use the binary polynomial quotient with
\(\xi=Z\bmod(Z^{22}+Z+1)\). Its nonzero orbit has
length \(K=4194303=3\cdot23\cdot89\cdot683\).
The [replay](prime_norm_window_wheel_additive.py)
checks that \(\xi^K=1\), and the four powers at
\(K/p\) in this order have coefficient words
2166039, 1277210, 365139 and 3278329. Thus the
codes \(\xi^t\) for \(0\le t<K\) are distinct and
nonzero. A shift and conditional XOR with 3 generates
the next word. At most \(K\) such steps build the
tables, or scan the orbit once to decode a word.
Storing the powers and inverse address table in
32-bit slots costs at most 32 MiB in total.

Sweep horizontal energies downwards and maintain
vertical entries inside the moving annulus, grouped
by the matching low remainder. For each mask index
the active vertical entries by \((y,\eta)\) with
payload \((1,\xi^{-\eta})\), added by XOR. Query
the product of the two circular intervals
\[
   y\in[s-q+1,s]\bmod R,\qquad
   \eta\in[\sigma-K+1,\sigma]\bmod q .
\]
There are at most four ordinary rectangles. For
each, \(h=1_{\eta>\sigma}\) is constant, and the
address contribution equals
\[
  \xi^{\sigma+h}\ \mathop{\rm XOR}_{\rm rectangle}
             \xi^{-\eta}
\]
with multiplication applied to the entire XOR.
Indeed \(t=\sigma-\eta+hq\) and \(q=4K+1\), so the
carry is exactly one recurrence step. The first
payload component gives the unweighted parity.
XOR all rectangles and horizontal visits. All
representations at the same rank have the same
address and cancel in pairs. The reader may acquire
all three weighted sums in one pass, charging them
all, and disclose only the requested two parities
followed by the chosen 22-bit word.

With \(V\) vertical entries and \(U_x\) horizontal
ones, a compressed two-dimensional range tree per
mask and remainder supports point toggles and XOR
queries in \(O(\log^2 V)\) word operations, using
\(O(V\log V)\) stored words after preprocessing.
There are at most \(6V\) active-set updates, \(12U_x\)
rectangle queries and \(12U_x\) field scalings, in
addition to forming, sorting and storing the large
unary tags. Even just \(0\le x<2^{166096400}\)
lies in the horizontal clip. Thus the explicit sweep
cannot fit the calendar, even at one bit per visit.

### Costs and checks

Allow at most 55,365,492 input bytes for the long
line plus 230 selection bits. Charge .0010003 seconds
per slot and 9,400 seconds of assumed setup. Keep
332,192,807 squares and 110,880,932 small products
per proof ladder. The deterministic base-3 proof
and separate base-6 replay cost a projected 4,999,094.86
T4 seconds plus one CPU second. After 75 reserve days
about 20,052,321.89 seconds remain for acquisition,
all unpriced preprocessing, decoding and records.
This is a conditional allowance. No annual speedup
is inferred from the box counts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_additive.py
~~~

The replay checked 18 small affine bucket laws, 3,780
endpoint changes, 36 physical code identities and
the exact finite minorants. At 13 ranks the aligned
pass checked 72 accepted draws and 36 aborts. Its
28,749 ordinary boxes gave 597 selected occurrences,
216 rank wraps, 48 phase wraps and 48 singleton
recoveries. Omitting the phase multiplier changed
33 draws. On an unaligned period, 48 accepted draws
and six zero slopes gave 10,422 boxes, 423 selected
occurrences, 83 rank wraps, 32 phase wraps and 32
singleton recoveries. Omitting the carry changed
27 draws. The toy implementation directly scans each
rectangle to check its range predicate against full
integer levels.

Three low-priority local runs used .39 CPU and .85
summed wall seconds, peak RSS 17,825,792 bytes.
No fitted model, production labels, GPU or cloud.
Independent physical validation remains open. The
next test is to aggregate the low-remainder matches
and adjacent high-rank buckets without materializing
the horizontal list.
