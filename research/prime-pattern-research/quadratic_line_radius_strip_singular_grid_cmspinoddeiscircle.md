# A single 48-bit coefficient on the centered wheel

## Protocol · 2026-12-19

Replace projection and descent in the [bundle](quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle.md)
by the existing [48-bit two-mark code](quadratic_line_radius_strip_singular_one_word.md).
Give every admissible slot a distinct position in
order of draw, row and signed address, even when
two draws coincide. Delete the single forbidden
class modulo three in each row before assigning
the ranks. Predict one common product of \(s\)
binomials for the entire word, with at most eight
endpoint terms per row. Require the maximum tag
count to fit \(2^{24}+1\) **before drawing**.
Use the maximum of the 256 upper slice counts in
the [wheel pair proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).

Compare two criteria at the same widths and up
to 4,096 independent starts. First credit one
or two singleton grids with every other grid
empty using separate bounds for the empty and
singleton probabilities. Then include two primes
on one grid and retain the link between the empty
and singleton probabilities through a shared
excess parameter. Debit every false mark, proof
exception, failed sampler and ambiguous endpoint
on all starts. Require .503 after .002 joint
read loss. Minimize total endpoint allowance,
then start count. Compare with fewest starts
and smallest upper tag population. Price all
long inputs, indexing, coefficient extraction,
verification and replay. Check the leading result
by independent arithmetic. A single coefficient
can cost more than the original adaptive plan.

For finite validation compare the shifted
constant term to direct enumeration over actual
small grids at \(k=6,d=3,s=2,b=1,M=7\).
Use seed 35249 for 128 batches of one through
four grids in cyclic order. Include repeated
draws. Check every recovered support of size at
most two against the actual odd labels. Compare
dropping one residue run and advancing a tag by
one on a step of three. Check the production
circle on endpoint tags and test the probability
inequalities by direct convolution of small
laws including triple and larger occupancies.
Reject any exact identity on one failed case.
Use one local core, no large lifts or full
production table.

### Longer runs after the pilot

The registered \(q=4\) replay reached the negative
control assertion with no exact identity failure.
An individual signed interval has length at most
\(q/\sqrt2<3\), so its step-three runs cannot
distinguish an increment of one from two. Retain
the original sample, check deletion in both samples
and require the increment control to fail on the
longer sample only. Use \(k=7,d=3,s=4,b=1,M=7\)
and seed 35250 for 128 additional batches with the
same draw sizes. This still gives 576 possible starts.

### Refinement after the 32-piece calculation

The immediate endpoint winner was \(s=14,b=1,n=684\).
A decimal check also gave a monotone lower in the
excess parameter at these widths. Check \(n=680\)
through 684 with this improvement. Next try allocating
a tag even to each omitted position at three. The
coefficient vanishes there. Keep a single step-one
binomial product and merge signed intervals when
they meet. The first row always permits this merge.
Expect at most six endpoints per grid. Unlike the
original schedule, charge overflow by an explicit
tail bound on the independently drawn 256 slices.
Compare the registered worst-case plan. Test rational
generating function bounds with bases \(1+2^{-j}\)
for \(j=11,\ldots,18\). Check the changed coefficient
on the same two small samples and deliberately keep
a wrong rank across a gap. Include the extra field
powers and the skipped-batch risk. Prefer the smallest
confirmed draw count at the same .503 threshold.

## Encoding one or two marks

Use the [original 48-bit code](quadratic_line_radius_strip_singular_one_word.md)
with the [wheel law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md). Take
\(a\in\mathbb F_{2^{48}}\) of order \(Q=2^{24}+1\).
Assign successive powers \(a^l\) to all retained
positions in draw, row and increasing signed index
order, starting with \(l=0\). Require at most \(Q\)
positions and keep distinct ranks for repeated draws.
The requested 48-bit word is the sum of weights at
odd coefficients of
\(F=G(U,V)G(U^3,V^{-3})\) in these positions.

Conjugation \(z\mapsto\bar z=z^{2^{24}}\) inverts
every tag. For a pair of different tags \(u,v\)
with sum \(w\), the product is \(w/\bar w\).
Their sum cannot itself be a tag since this would
imply \(u/v+v/u=1\), an element ratio of order
three, whereas \(3\nmid Q\). The nonzero answer
therefore identifies a singleton by its norm or
the two roots of a known quadratic. Use the prior
binary linear solve, validate the roots and sum
and match each root against the enumerated field
powers. An unmatched answer fails. Select just one
decoded position for a deterministic proof and
independent replay. Larger supports may alias valid
words. The probability calculation charges all of
them, regardless of output.

## One constant term

For a start \(g\) set \(\alpha_g=y_{0g}/2-1\),
\(\beta_g=(x_{0g}-1)/4,\ H_0=C'/2,\ L=R'/4\).
In a signed interval of row \(j\), the eligible
indices omit one residue modulo three. Split their
ordered list into two alternating runs. Each run
has step three and its ordinal rank increases by two
on every step. For a nonempty run of length \(h\)
starting at \(i=v\) with first rank \(l\), add
\[
 U^{-\alpha_g-H_0j}V^{-\beta_g-Lv}
 \left(a^l+a^{l+2h}V^{-3Lh}\right)
\]
to \(E\). Sum over all draws, rows and runs. The
single word is
\[
 \boxed{
 [U^0V^0]\,F(U,V)\,E
   \prod_{r=0}^{s-1}
      (1+a^{2^{r+1}}V^{-3L\,2^r}).}
\]
There are at most \(8nB\) endpoint monomials. The
binomials expand to a geometric progression of length
\(q\). Cancellation leaves the desired run and a
second run starting at \(v+3q\ge2q\), beyond the
support \(|x|<\sqrt2 y\). This proves the identity
including repeated draws. The rank offsets require
only the counts of the eligible residues in the
previous intervals. All common factors must still
be evaluated on the requested shifts.

## Probability of decoding a prime

For one exact draw write \(Z\) for the prime count,
\(p_j=\Pr(Z=j)\) and \(A\le\mu=\mathbb EZ\le U_0\).
Use \(A,f,e\) from the [count proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
and \(B_2\) from the [pair proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).
The upper follows by the same Dirichlet GRH
endpoint argument, now with
\[
    U_0=(1+2^{-256})\frac{7qB}{4\delta(2K-5)\log2}.
\]
The full interval is above \(2^{2K-5}\), and the
absolute endpoint errors were already charged
against the smaller main term. For \(n\) independent
draws, the probability of a total of one or two
prime positions is exactly
\[
 n(p_1+p_2)p_0^{n-1}+\binom n2 p_1^2 p_0^{n-2}.
\]
This independence is across draws with replacement,
including the possibility of repeated starts. From
any lower subtract
\[
       .002+n(f+e+2^{-99}+2^{-128})
\]
for the joint read, false marks, proof exceptions,
uncertain boundaries and skipped residue ranks.

For the separate comparison use \(p_0\ge1-U_0\),
\(p_1\ge(A-B_2)_+\), omitting \(p_2\).
For the linked comparison put
\(t=\mu-\Pr(Z>0)=\mathbb E[(Z-1)_+]\).
Then
\[
 0\le t\le B_2/2,\qquad
 p_0\ge1-U_0+t,\quad
 p_1\ge(A-2t)_+,\quad
 p_1+p_2\ge(A-B_2/2)_+.
\]
The singleton inequality uses \(z\le2(z-1)\)
for \(z\ge2\), and the last uses
\(z-z(z-1)/2\le[1\le z\le2]\).
Partition the range for \(t\) into 32 equal pieces.
Use the left endpoint for \(p_0\) and the right
for \(p_1\), then minimize over the pieces.
These inequalities require no model for dependence
among positions on a grid. A separate paper review
derived the linked bound and the monotonicity test
below.

## Worst-case tag allowance

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.py) charges the full
\(n\max_z M_z\) physical capacity from the 256
slices. It evaluates the powers by successive
multiplication rounded down at 96 binary places
and all losses upward. Eleven shapes reach the
target under separate bounds, 23 under the linked
bounds. The reported counts are the first passing
values of these specific conservative bounds.

| Bound and objective | \(s,b\) | Grids | Tag upper | Endpoint upper | Conditional floor, down |
|---|---|---:|---:|---:|---:|
| Separate, endpoints | 13,1 | 1,428 | 15,925,056 | 22,848 | .50306923 |
| Separate, starts | 11,3 | 1,419 | 11,562,012 | 90,816 | .50309482 |
| Separate, tags | 9,4 | 2,572 | 10,416,600 | 329,216 | .50304774 |
| Linked, endpoints | 14,1 | 684 | 15,251,832 | 10,944 | .50315853 |
| Linked, starts | 13,3 | 409 | 13,311,314 | 26,176 | .50303435 |
| Linked, tags | 9,4 | 2,448 | 9,914,400 | 313,344 | .50308802 |

## An exact minimum at the leading width

For \(s=14,b=1\) the input values are approximately
\(A=.001360304596,\ U_0=.001360304618,\)
\(B_2=.0001575918722,\ f=4.815483\cdot10^{-9}\).
Put \(x=1-U_0+t,\ y=A-2t,\ z=A-B_2/2\).
Here \(y>0\) throughout. The derivative of
\(nzx^{n-1}+\binom n2 y^2x^{n-2}\), divided by
\(n(n-1)x^{n-3}\), is
\[
     (z-2y)x+(n-2)y^2/2
     \le -(A-3B_2/2)(1-U_0)+(n-2)A^2/2<0
\]
for the tested sizes through 684. Thus direct
substitution \(t=B_2/2\) removes the partition
loss. At 681 grids the compressed plan has
15,184,938 tags at most and floor .50311344.

## Fewer terms by retaining the gaps at three

Return to step one. Assign tags to **all** integers
inside each selected real interval. When \(3\mid x\)
the integer coefficient vanishes by the
[modulo-three argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md), so the prime and
false-mark counts are unchanged. In the first row
\(y/T'\le5/8<1/\sqrt2\). The inner radius vanishes
and the two signed intervals form one interval.
In the second row keep at most two disjoint runs.
Merge only touching pieces. For each run take
the same endpoint expression with \(l+h\) in
place of \(l+2h\) and \(Lh\) in place of \(3Lh\).
The common product is now
\[
                   \prod_{r=0}^{s+1}
                        (1+a^{2^r}V^{-L\,2^r}).
\]
Its length \(4q\) pushes the extra run beyond
support. There are at most **six endpoint terms
per grid**, including the translations of all rows.

Let \(R_z\) be the upper for all the addresses on
slice \(z\), namely \(2\sum_j n_j\) in the
[slice calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md) before removing
one class at three. These integers range from
20,578 to 33,446 with mean 23,954.9296875.
Count the requested ranks before evaluating and
abandon the whole batch if the count exceeds \(Q\).
For any \(v>1\), by independent uniform slices
the probability of this loss is at most
\[
     \left(\frac{\sum_{z=0}^{255}v^{R_z}}
                 {256\,v^{\lfloor Q/n\rfloor}}\right)^n .
\]
This is Markov's inequality on the exponential
of a sum, with the threshold rounded down.
The code uses \(v=1+2^{-j},\ 11\le j\le18\)
with upper rounding for the numerator and final
power and lower rounding for the denominator.
Subtracting this unconditional overflow upper
requires no independence between overflow and
prime locations.

| Grids | Compressed floor, down | \(j\) | Overflow upper, up | Step-one floor, down |
|---:|---:|---:|---:|---:|
| 680 | .50281274 | 14 | .000006334 | .50280640 |
| 681 | .50311344 | 14 | .000027786 | **.50308565** |
| 682 | .50341314 | 15 | .000110085 | .50330306 |
| 683 | .50371185 | 15 | .000230037 | .50348182 |
| 684 | .50400957 | 15 | .000481751 | .50352782 |

The 681-grid result is one 48-bit constant term
with at most **4,086 monomials times 16 binomials**
multiplying the two original theta factors.
The binomials alone expand to 65,536 terms.
The closed expression has a short list of shifts.
The two original series still have enormous support.

## Price and verification

The 681 independent starts consume 150,835,203,474
random bits, about 18.85 GB if buffered. Charge 681
rank conversions, CRT lifts and long dyadic roots,
1,362 phase divisions, up to 5,448 endpoint square
roots, all endpoint weights and the coefficient.
The positions can be matched to either of two
decoded tags in a single pass through at most
16,777,217 successive field powers, with storage
for the current power, ranks and decoded values
besides the inputs. Larger supports and all invalid
words already incur full loss in the bound. Confirm
the chosen label with the [trace-four proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
and independent replay. Charge setup and final
decoding inside the two-hour allowance or debit
any overrun to the evaluator.

After 75 reserve days, two hours and 86.06894–
109.21294 modeled T4-days for proof and replay,
the one complete computation must fit
**15,612,801–17,612,443 T4 seconds**, about
.9306–1.0498 seconds per tag at capacity if
processed serially. The common coefficient, all
inputs, verification, data movement and retries
must fit together. This is a threshold under
Dirichlet GRH and a .002 total read-error budget.
There is no timed production coefficient or
measured improvement in years to discovery.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.py
~~~

The final [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.py) passed 232
convolution comparisons, 256 compressed and 256
step-one word comparisons, 42 decodes inside the
capacity and 29 boundary decodes on the actual
48-bit circle. The other 214 miniature samples
exceeded capacity. Deleting a residue run changed
204 answers. The wrong increment changed none
at the shorter size and 127 at the longer one.
Closing a genuine real gap changed 191 answers.
These controls verify the identities on small
inputs. No probability was fitted to the samples.

The pilot, replays and two decimal checks together
used **5.89 M4 CPU seconds**, 5.97 summed wall
and peak RSS 38,912,000 bytes. The independent
calculation below uses trial division, decimal
square roots and the looser inert bound. At 681
grids it gives .50308565661 after overflow and
all losses. It also confirms the 684-grid crossing
in the registered 32-piece comparison.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
getcontext().prec=55
K, q, bands = 166490646, 2**14, 2
sieve = 2*(D('1.197660572')/(D('.6232')*D('.6931')/2*51899960))**2
split = inert = D(1)
seen = 0
for p in range(5,65537,2):
    if any(p % v == 0 for v in range(3,int(p**.5)+1,2)):
        continue
    if p%8 in (1,7):
        split *= (1-D(1)/p)**2
    elif p<=1024:
        inert *= 1-D(1)/p**2
    else:
        continue
    seen += 1
delta = split*inert
print("Wheel factors, densities",seen,float(delta),float(split))
sizes = [0]*256
raw = [0]*256
for j in range(512):
    lo = D(1)/4+3*D(j)/2048
    hi = lo+3*D(1)/2048
    inside = (q*max(D(0),2*lo**2-1).sqrt()).to_integral_value(rounding=ROUND_FLOOR)
    outside = (q*min(hi,(2*hi**2-D('.125')).sqrt())).to_integral_value(rounding=ROUND_CEILING)
    raw[j%256] += 2*int(outside-inside)
    sizes[j%256] += 2*((2*int(outside-inside)+2)//3)
pair = sieve*(D(65537)/65536/split)**2*sum(m*(m-1) for m in sizes)/256+D(2)**-256
first = (1-D(2)**-256)*7*(q*bands)/(8*K*D('.693147181')*delta)
late = 7*D(q*bands)*D('.00000354')/(4*(2*K-325)*D('.693147180')*delta)+D(2)**-96
upper = (1+D(2)**-256)*7*(q*bands)/(4*(2*K-5)*D('.693147180')*delta)
print('Capacity, A,U,B,f', max(sizes), *map(float, (first,upper,pair,late)))
for n in range(680,685):
    assert (first-3*pair/2)*(1-upper) > (n-2)*first**2/2
    def chance(t, v):
        x = 1-upper+t
        return n*(first-pair/2)*x**(n-1)+n*(n-1)//2*(first-2*v)**2*x**(n-2)
    loss = D('.002')+n*(late+D(2)**-220+D(2)**-99+D(2)**-128)
    floor = min(chance(i*pair/64, (i+1)*pair/64) for i in range(32))-loss
    tight = chance(pair/2, pair/2)-loss
    j = 14 if n <= 681 else 15
    base = 1+D(2)**(-j)
    overflow = (sum(base**v for v in raw)/256/base**((2**24+1)//n))**n
    print(n,n*max(sizes),float(floor),float(tight),float(overflow),float(tight-overflow))
    assert (tight-overflow > D(".503")) == (n >= 681)
    assert (floor>D('.503')) == (n==684)
print('Time, per tag and per bit')
for days in ('180.70372','203.84772'):
    seconds = 86400*D(days)
    print(seconds, seconds/((2**24+1)), seconds/48)

print('Random bits, endpoint terms',681*(2*(K-47693)-111490646-17+95511),681*6)
PY
~~~
