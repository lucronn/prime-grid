# A search using only unweighted binary interval sums

## Protocol · 2026-12-19

Replace the [two-block selector](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.md)
and all field tags by unweighted parity. Use the
same [enlarged wheels](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md), allowing
the two split cutoffs independently at binary
exponents \(16,18,20,21,22,23\). Take two heights
and widths \(q=2^s,\ s=7,\ldots,14\). Compare
a cap of 23 calls with 22. Keep both the ordinary
and reflected marks available by charging the
larger of the two false bounds.

With \(d_0\) binary answers available take a root
capacity \(2^{d_0-1}\). Concatenate whole fresh
grids up to a predictable stopping rule on height
slices. On a zero parity try half the capacity
with fresh grids. On a one halve the current list
on every remaining answer. Count all queries,
all origins, every admitted slot, endpoint terms
and setup. Seek a conditional floor above .50
under Dirichlet GRH after .002 joint read loss,
and test whether 22 calls could ever suffice for
this complete-grid protocol on the registered
wheels. Compare minimum worst-case starts and
minimum wheel digits. Include the cost of a
second proof path.

The initial paper estimate at \(s=10\) with just
the first split cutoff extended to 23 gave a
floor near .515. Pair adjacent height slices to
make conditional parity biases nonnegative even
at \(s=14\). Use a supermartingale bound on parity
after stopping. Compare worst-case padding by a
single maximum. Do not assume independence between
the parity and the number of positions on one grid.

On small finite laws compare the stopping bound
with direct convolutions including positive and
negative association between length and primality.
Try replacing the length by its mean with naive
rounding as a negative control. Test the complete
binary protocol with repeated draws, unused padded
leaves, odd lists of size three or more and the
last partially filled grid. Require an example
where excluding a contributing position loses a
prime. Check both interval boundaries in the
unweighted implementation. Use short, single-core
low-priority arithmetic. No target powers or
candidate-scale search.

## A complete search using unweighted parities

The best simultaneous start and local-wheel-digit
counts among the passing registered schedules occur
at \(q=8192\) and cutoffs \((20,20)\). The maximum is
**1,209 independent starts**. There are at most **23
binary answers** including every unsuccessful root,
with at most **8,388,607 slot appearances** counting
repeated work at descendants. The conditional success
lower is **.5021035028**. Getting the answers at this
size remains open.

For the [wheel sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
use \(K=166490646,\ d=111490646,\ D=2^d,\)
\(T'=M2^{K-\lceil\log_2 M\rceil},\ X={T'}^2\),
two rows at \(y_0,y_0+3T'/8\) and \(x_i=x_0+iT'/q\).
Keep \(|x_i|<y,\ X/8\le N=2y^2-x_i^2<X,\ 3\nmid x_i\).
Use increasing row then increasing signed index.
The mark can be either the parity of the positive
\(4u^2+3v^2=N\) count or the
[reflected coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Both mark every prime. Use one convention throughout.
All marked composites on the path are charged even
when an answer could still recover a prime.

### Allocating the root capacities

Let \(m_i\) be the 256 deterministic upper cell counts
from the pair sieve. The 128 paired slices are uniform
under the exact sampler. Give a draw of label \(z\)
exactly \(M_z=\max(m_{2z},m_{2z+1})\) places, filling
unused positions with zero. Put
\[
       a=\min M_z,\quad c=\max M_z,\quad
       \mu=\frac1{128}\sum_z M_z .
\]
For successive capacities \(h=2^{22},2^{21},\ldots\)
while \(h\ge c\), draw complete fresh grids with
replacement until their cumulative padded length \(S\)
first reaches \(t=h-c+1\). Then \(S\le h\) and the
number of draws is at most \(\lceil t/a\rceil\). Fill
the remaining suffix to length \(h\) with zeros. Read
the parity of this entire list.

On a zero discard the list and move to the next fresh
capacity. On a one read just the left half. Retain that
half on a one and the other half on a zero. Continue
until a marked position is determined. The retained
half always has odd parity, even when there were three
or more marks. Repeated draws are separate occurrences.
A root with an even positive count may be lost. Neither
zero answers nor this loss certify that a list contains
no prime.

Every successive query uses half as many places, whether
it is a new root or a child. The final leaf requires
no further query. The path uses at most \(2^{23}-1\)
places summed over all calls. No field multipliers,
integer squares of multiplicities or rank-dependent
weights are needed.

### Why the stopping rule is valid

Use \(A,U,B_2,f\) in the units and directions of
the [enlarged-wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md).
They bound the prime first moment below and above,
the ordered pair moment above, and the total per-draw
false and implementation debit above, respectively.
For a draw with \(Z\) primes define
\[
  \rho=A-B_2,\qquad
  \alpha_z=E[(-1)^Z\mid z],\qquad
  b=1+\frac{2\rho}{\mu+2\rho c}.
\]
The pointwise bound \([Z\text{ odd}]\ge Z-Z(Z-1)\)
gives \(E\alpha_z\le1-2\rho\). Every paired label
has mass \(1/128\), so \(\alpha_z\ge1-256U>0\)
on all 288 plans. The positive sign is important
when multiplying these quantities. For \(0\le m\le c\)
the binomial series bounded by a geometric series gives
\[
 b^m\le 1+\frac{m(b-1)}{1-c(b-1)}
     = 1+\frac{2\rho m}{\mu}.
\]
Consequently \(E[\alpha_z b^{M_z}]\le1\).
The product of these nonnegative variables on the
independent labels is a supermartingale starting at
one. The stopping time has the deterministic bound
above. Conditional on the stopped label sequence, the
underlying grids are still independent with their
respective conditional laws. Thus the expected sign
of the prime count in that root is
\[
 E\!\left[\prod_{j\le\tau}\alpha_{z_j}\right]
 \le b^{-t} E\!\left[b^S\prod_{j\le\tau}\alpha_{z_j}\right]
 \le b^{-t}.
\]
This argument permits correlation between the length
and prime count on a grid.

Preassign an independent draw stream to each root.
The all-even probability on true prime counts is bounded
by the product of the individual even probabilities.
Couple the actual reader to those counts up to the first
error. With \(n_*=\sum_h\lceil(h-c+1)/a\rceil\) the
credited probability is at least
\[
 \boxed{1-\prod_{h\ge c}\frac{1+b^{-(h-c+1)}}2
           -.002-n_* f.}
\]
Each possible draw is charged once by the union bound,
including any exceptional position it may contain.
The fixed-padding control uses \(\lfloor h/c\rfloor\)
starts per root and replaces the exponential above
by \((1-2\rho)^{\lfloor h/c\rfloor}\), charging that
schedule's draw count. The replay rounds inverse bases,
powers, miss probabilities and debits up in units of
\(2^{-96}\).

### A 22-answer limit for this procedure

Even the unpadded physical length is at least \(19q/24\)
on every grid. To see this, let \(t=y_0/T'\), \(w=t+3/8\)
and put
\[
 f_0=\min(t,\sqrt{2t^2-1/8}),\qquad
 g_0=w-\sqrt{(2w^2-1)_+}.
\]
The two intervals on each sign have lengths \(q f_0,q g_0\).
We have \(f_0+g_0\ge5/8\). If \(w\le1/\sqrt2\) this
follows from \(w\ge5/8\). For \(w>1/\sqrt2,\ t<1/\sqrt8\)
we have \(f_0>1/4,\ .70<w<.73\) and the subtracted
square root is below .26. For \(t\ge1/\sqrt8\), use
\(f_0=t\) and \(\sqrt{2w^2-1}\le 2w-1\).
Rounding endpoints and removing one class at three
loses at most \(4/3\) from two thirds of each interval
length. This gives \(5q/6-16/3\ge19q/24\) for \(q\ge128\).

With 22 answers the root capacities sum to at most
\(2^{22}-1\). Concatenate fresh draws along the path
where all prior roots return zero. Before the first
successful root, at most
\(n_{22}=\lfloor24(2^{22}-1)/(19q)\rfloor\) whole
consecutive draws can be admitted, including that root.
Even a perfect decoder requires a prime somewhere in
this deterministic maximum prefix. Independence of
fresh draws and \(\Pr(Z>0)\le U\) give the upper
\(1-(1-U)^{n_{22}}\). Its maximum over the sweep
is below **.468397**. This limit is specific to these
complete consecutive grids and root capacities.
Selective discards, additional side information or
a different sampling law would require another bound.

### Cost of unweighted intervals

Use the [reflected recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeisrecurrence.md).
Let \(J=T'/(4q),\ \alpha=y/2-1,\ \beta=(x_0-1)/4\)
and \(F=G(U,V)G(U^3,V^{-3})\). For every cut encountered
in the physical list, compute
\[
 T_y(i)=[U^\alpha V^{\beta+Ji}]F
                (1+V^{-J})^{4q-1}\pmod2 .
\]
The multiplier lists all shifts \(0,\ldots,4q-1\)
once. For \(-q\le i\le q\), the discarded copy at
\(i+4q\) is beyond \(\sqrt2 y\) in the signed
coordinate. This is a right tail, so \([i,j)\)
costs \(T_y(i)+T_y(j)\). Holes at three vanish
identically. The first row has at most one real
interval and the second at most two. The same
formula works across signs with no change of weights.

An aggregate query may sum the endpoint monomials
before coefficient extraction. A chunk of capacity
\(h\) touches at most \(\lfloor h/a\rfloor+2\)
draws, hence at most \(6(\lfloor(2^{23}-1)/a\rfloor+46)\)
endpoint appearances over all calls. If scalar tail
coefficients are obtained separately, keep the two
ends of each run and cumulative parities. Every new
bisection then adds at most one cut. A sufficient
cache budget is \(6n_*+22\) scalar coefficients.
These are different ways of pricing the computation.

### Results and reproduction

| Cutoffs | \(q\) | \(a,\mu,c\) | Maximum draws | Stopped lower | Fixed lower |
|---|---:|---:|---:|---:|---:|
| 20,20 | 8,192 | 6862, 8004.40625, 11152 | 1,209 | .5021035028 | .4094912624 |
| 23,23 | 512 | 432, 503.59375, 698 | 19,402 | .5680848344 | .4713728688 |
| 23,16 | 1,024 | 860, 1002.65625, 1396 | 9,738 | .5140910504 | .4180119689 |
| 23,16 | 16,384 | 13720, 16005.578125, 22298 | 600 | .4581024597 | .3707404900 |

Of 288 shapes, **190** cross .50 under the stopping
bound. The fixed-padding bound peaks below .471373.
At the widest grid all 36 stopped bounds fall short.
The first row minimizes both maximum starts and
the product of maximum starts by wheel primes among
passing schedules. Its wheel contains 41,092 primes
and has at most 773,044 bits. Its nine potential
roots use at most 49,680,228 local digits and
267,782,326,422 random start bits. It needs at
most 7,608 endpoint appearances or 7,276 cached
scalar coefficients in the two implementations.
The second row has the largest probability lower.

The [production supply and proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
still give more than \(2^{221490615}\) distinct
eligible primes under Dirichlet GRH and a deterministic
trace-four proof with independent replay. Reserve
75 days, two setup and decode hours and a modeled
86.06894–109.21294 T4-days for the two proof paths.
Of the 15,612,801–17,612,443 acquisition seconds,
equal allocation across all 23 answers gives
678,817–765,758 seconds per answer. Charging by
slot instead gives 1.861–2.100 seconds per appearance,
or by cached tail gives 2,145–2,421 seconds per
coefficient on the first row. These are alternative
break-even prices. They must cover all acquisition
work including starts, CRT, roots, masks, addressing,
coefficient extraction, excess setup, validation and
retries. No acquisition has been timed at target size.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfill.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfill.py) checked the sign recurrence
on 384 exact finite cases with increasing, decreasing
and concentrated conditional probabilities. Replacing
the draw count by the ceiling of threshold over mean
gave an invalid sign upper in 174 cases. In these
tests the exact stopped bias at remaining threshold
\(t>0\) is the mean of \(\alpha_z F(t-M_z)\), with
\(F(t)=1\) for \(t\le0\).

On the 1,344 miniature grids the 6,704 active positions
included 2,406 prime occurrences. The ordinary square
table and the reflected product each matched their own
divisor counts. The 3,347 holes had both counts zero.
The repeated-draw tests used 17,333 queries and decoded
2,256 marks, including 2,041 from lists with at least
three marks. Of the decodes, 2,013 were primes.
In 196 singleton-prime lists removing the contributing
slot loses the only mark. Dropping either end changed
individual interval answers. The miniature repetitions
test the decoder, with no prediction fitted or inferred
from their prime rates. One low-priority run used
.57 M4 CPU seconds, .60 wall and 32,735,232 bytes peak RSS.

### Independent arithmetic

A separate replay used a full odd sieve through \(2^{20}\)
with 60-place decimal products and square roots, as in
the [independent wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md).
It confirmed \(J=51176956\) and the following
per-root ceilings, in descending order of capacity.
\[
              610,304,152,75,37,18,8,4,1.
\]
The true-count miss upper before debits was
.495827200454298 rounded up. At 1,209 starts the
probability lower reproduced to 15 decimals.
Fixed padding used 747 starts. Independent cost
.20 M4 CPU seconds, .23 wall and 17,891,328 bytes
peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, getcontext
from math import ceil, isqrt
getcontext().prec = 60
top = 2**20
pmap = bytearray([1])*(top//2)
for p in range(3, isqrt(top)+1, 2):
    if pmap[p//2]:
        start = p*p//2
        pmap[start::p] = bytes(len(pmap[start::p]))
split = inert = D(1)
bits, count = 47693, 0
for i in range(2, len(pmap)):
    p = 2*i+1
    if not pmap[i]:
        continue
    if p%8 in (1, 7):
        split *= D((p-1)**2)/(p*p)
        if p > 65536:
            bits += p.bit_length()
    elif p <= 1024:
        inert *= 1-D(1)/(p*p)
    else:
        continue
    count += 1
q, K = 8192, 166490646
sizes = [0]*256
for row in range(512):
    lo = D(1)/4+D(3)*row/2048
    hi = lo+D(3)/2048
    a = int(q*max(D(0), 2*lo**2-1).sqrt())
    b = ceil(q*min(hi, (2*hi**2-D(1)/8).sqrt()))
    sizes[row%256] += 2*ceil(D(2)*(b-a)/3)
pads = [max(sizes[i:i+2]) for i in range(0, 256, 2)]
low, c, mu = min(pads), max(pads), D(sum(pads))/128
density = split*inert
level = min(51900000, 51950000-bits)
A = (1-D(2)**-256)*7*q/(4*K*D('.693147181')*density)
U = (1+D(2)**-256)*7*q/(2*(2*K-5)*D('.693147180')*density)
cost = D('1.197660572')*65537/65536/(D('.6232')*D('.6931')/2*(level-40)*split)
B = 2*cost**2*sum(x*(x-1) for x in sizes)/256+D(2)**-256
f = 7*q*D('.00006745555')/(2*(2*K-325)*D('.693147180')*density)+D(2)**-95
rho = A-B
b = 1+2*rho/(mu+2*rho*c)
print(count, bits, level, low, mu, c, density)
assert 0 < rho and 256*U < 1
miss = fixed = D(1)
nstops = nfixed = 0
for j in range(22, -1, -1):
    h = 2**j
    if h < c:
        break
    target = h-c+1
    n = ceil(D(target)/low)
    assert (n-1)*low < target <= n*low <= h
    nstops += n
    nfixed += h//c
    miss *= (1+b**(-target))/2
    fixed *= (1+(1-2*rho)**(h//c))/2
    print(j, target, n, float(miss))
print('stopped', nstops, D('.998')-miss-f*nstops)
print('fixed', nfixed, D('.998')-fixed-f*nfixed)
print('wheel digits, input bits', nstops*count, nstops*(2*K-111490646-13-3+128))
PY
~~~
