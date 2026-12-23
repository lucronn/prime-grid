# Reading several coordinates at the root and one in each child

## Protocol · 2026-12-19

On the [full and centered grids](quadratic_line_radius_strip_singular_grid_cmspinoddeisstop.md)
return the first \(w\) coordinates of the same
[random field projection](quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.md)
at each fresh root. At a nonzero answer choose any
one of its set bits for all physical descendant
queries. Test whether four or eight bits approach
the price of the full 50-bit answer. Compare
\(w=1,2,4,8,16,50\). Use one 100-bit seed per
root evaluation. Count whole calls and output bits
separately. Compare a strike through 65,536 inside
the weight with late screening and deletion, charging
all forming, masking, decoding and checking costs.
Aim for fewer than 125 whole calls on the centered
law, with one proof and replay and the same .505
threshold before .002 acquisition loss.

Use the [sharper pair upper](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md)
to bound the chance of a prime in a grid. For an
initial comparison use \(b=3,4,5,6\) and
\(s+b=18,19,\ldots,24\), subject to \(s\le20\).
For late deletion allow up to 16 rejected leaves
with cap failure on the last one. First test one
fresh root response per deletion, then allow two
or six at narrow widths. Minimize the total call
count with ties by larger floor. Use only small
integer and rational calculations.

Verify all projection widths through eight on the
physical eight-bit grids of the random-mask test,
using seed 34121. Compare all requested child bits
to direct evaluation, including a fresh response
after each rejected leaf and the same fixed list of
previous deletions. Compare the centered and full
masks, the zero root and a deliberately fixed wrong
output bit. Verify the projected zero count by an
independent complete small-field enumeration. Reject
a claimed identity on one discrepancy. Price the
separate costs of a root and one-bit children.

## A nonzero vector supplies its own descent bit

At a fresh root form one polynomial on the odd tags
of the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Use \(q=2^s,\ B=2^b\), height index \(0\le j<B\)
and signed slot index \(i\). Take \(Q=4q\) on the
full shell and \(Q=2q\) inside the centered mask.
Then \(u=j+B(i\bmod Q)\) is injective on the selected
positions and \(0\le u<2^m=BQ\).
Let \(S\) be the active odd tags after any requested
strike and deletions. Return the first \(w\) binary
coordinates of
\[
                c P_S(a),\qquad P_S(z)=\sum_{u\in S}z^u ,
\]
with independent uniform \(a,c\in\mathbb F_{2^{50}}\)
and \(0^0=1\). A root call must supply the entire
requested vector. It can use the [twisted
folds](quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.md). For the centered window
apply the real cuts to the integer output first and
use the preliminary Laurent period \(QR/4=T/2\)
in place of \(T\), with \(R=T/q\). The coefficient
still has residue \((x_0-1)/4\) modulo \(R/4\).
Strike selection, when used, also precedes the folds.

Put
\[
        \tau=1-2^{-w},\qquad
        \rho=\tau(1-(2^m-1)/2^{50}).
\]
A nonempty support gives a nonzero answer with
conditional probability in \([\rho,\tau]\). The
polynomial is nonzero of degree at most \(2^m-1\).
If \(P_S(a)\ne0\), multiplication by uniform \(c\)
makes the entire field output uniform. This holds
after any past history before sampling the current
seed. For the empty support the answer is always zero.

Choose one set bit of a nonzero answer, for instance
the least. Keep that coordinate and seed for the
entire descent. The sum at this coordinate is one.
At each step query its value on the first physical
child and proceed to that child if one, and to the
second otherwise. After \(m\) steps the selected tag
has odd multiplicity and its projected bit is one.
Only the root asks for multiple bits. The method
never needs individual labels in the descent except
for already rejected tags, whose weights are XORed
out with the current seed. A zero projection is a
possible missed opportunity. It supplies no certificate
of compositeness or empty support.

## Bound for the entire schedule

Use \(A,B_2,f,f_L,e\) on the [same clipped or
unclipped population](quadratic_line_radius_strip_singular_grid_cmspinoddeisstop.md). For
\(r=1+\lfloor B_2/A\rfloor\) define
\[
      H=\frac{2rA-B_2}{r(r+1)}\le\Pr(Z>0).
\]
Indeed \(z(2r+1-z)\le r(r+1)[z>0]\) for nonnegative
integers. This uses the [sharper pair sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md)
and the first moment conditional on Dirichlet GRH.
The credited supply exceeds \(2^{221490616}\) distinct
primes. There is no assumption of independence inside
a grid.

In the preliminary-strike plan remove all labels with
a divisor among the primes through 65,536. Every
credited prime is larger. With late screening only,
reject a recovered leaf failing that screen and delete
it. Try up to \(k\) fresh vector projections on the
remaining tags in that grid. Abandon it if all are
zero. Repeat at each newly rejected leaf. On either
plan a zero initial vector goes to the next independent
grid. Check the final eligibility and proof conditions
and take at most one proof attempt.

For the proof pessimistically terminate unsuccessfully
if a grid with any exceptional tag or late false mark
produces a nonzero initial vector. This places an upper
\(b_*=\tau(f_L+e)\) on a bad stop. First allow unlimited
deletions. The expected number on a reached grid is
at most \(d_*=\tau(f+e)\), since outside that pessimistic
termination they are bounded by the number of false
marks times the indicator of a nonzero initial response.
The extra \(e\) is slack. On a grid still containing a
prime, the chance of abandonment after any one deletion
is at most \((1-\rho)^k\). By conditional expectation,
a good-stop lower is
\[
            g=\rho H-b_*-(1-\rho)^k d_* .
\]
Set \(d_*=0\) for the preliminary strike and omit
the final term.

Stop at the \(J\)-th rejection across the entire search.
For \(n\) fresh grids the success floor is
\[
      \frac{g-d_*/J}{g+b_*}
           \big(1-(1-g-b_*)^n\big)-.002 .                    \tag{1}
\]
For actual good and bad probabilities \(G,U\), expected
grids reached in the unlimited process are
\(\sum_{j<n}(1-G-U)^j\). Multiply by \(G\) for success,
and by \(d_*/J\) for an upper on cap loss by Markov.
The resulting difference increases with \(G\) and
decreases with \(U\) when \(G>d_*/J\), as in the
[one-bit proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.md). This proves
(1) with the joint coupling debit for read errors.
The replay rounds missed powers upward. A separate
paper audit checked both the conditional vector
probabilities and the rejection argument, including
immediate pessimistic termination on flagged grids.

For late screening allocate \(n+(J-1)k\) vector
reads, \(Jm\) one-bit children and at most \(J\)
screens. For the preliminary strike put \(J=1,k=0\)
and include all \(n\) strikes. Each fresh grid costs
\(2K-d-s-b-2\) random bits regardless of the mask,
with 100 further bits per projected root or retry.
All register counts below refer to output lengths.
Intermediate field operations and memory are additional.

## Arithmetic results

Each entry is the maximum number of complete calls
under the registered sweep and the .505 pre-debit
target. The two strike columns use \(s=19,b=5\).
The two late columns use \((16,4)\) and \((18,4)\)
respectively. The cost of one vector call can depend
on \(w\), so the columns compare query counts only.

| Root bits | Full, strike | Full, late | Centered, strike | Centered, late |
|---:|---:|---:|---:|---:|
| 1 | 550 | 984 | 168 | 269 |
| 2 | 375 | 702 | 121 | 195 |
| 4 | 306 | 575 | 102 | 164 |
| 8 | 289 | 544 | 97 | 156 |
| 16 | 288 | 541 | 97 | 155 |
| 50 | 288 | 541 | 97 | 155 |

For the centered struck grid \(r=12\),
\(A>.12720747,\ B_2<1.521468,\ H>.00981738\)
and \(f_L<.000003883\). A 55-digit calculation
using the looser inert-product upper and degree
loss \(2^{-25}\) independently recovers every
centered strike count. With eight bits, 71 initial
grids give a floor of .50008692 after the joint
debit and 72 give .50495217. The former misses the
registered .503 floor. It also shows that the extra
draw is a choice of margin in this comparison.

| Centered plan | Fresh draws | Vector reads at most | Child bits at most | Total bits returned | Floor after debit |
|---|---:|---:|---:|---:|---:|
| 1-bit strike | 143 | 143 | 25 | 168 | .50303481 |
| 2-bit strike | 96 | 96 | 25 | 217 | .50589273 |
| 4-bit strike | 77 | 77 | 25 | 333 | .50712396 |
| 8-bit strike | 72 | 72 | 25 | 601 | .50495217 |
| 8-bit late | 109 | 110 | 46 | 926 | .50504108 |
| 16-bit late | 108 | 109 | 46 | 1,790 | .50373686 |

Both listed late plans have \(J=2,\ k=1\). The
eight-bit late plan takes 24,142,488,798 random
bits. The eight-bit strike plan takes 15,947,331,840.
Its conservative [strike model](quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.md)
uses the full signed index span, with at most
291,379,253 strikes and one reusable 8 MiB table per
grid. At 52 microseconds per long reduction, 10 ns
per odd scanned and 50 ns per strike, including
one extra final leaf screen the debit rounds up to
1,098.309 seconds for 72 grids.

Allow 86.06894–109.21294 modeled T4-days for a
deterministic proof and independent replay, 75
reserve days and two setup and final decoding hours.
Let \(t_8,t_1\) include all other costs of a root
and a child respectively, in T4 seconds. For the
eight-bit centered strike result the requirement is
\[
       72 t_8+25 t_1 \le
       86400\,(180.70372\ \text{to}\ 203.84772)-1098.309 .
\]
Equal pricing allows **160,945–181,560 seconds per
call**. Under fully serial per-bit pricing the same
budget must cover 601 bits. Acquiring the unweighted
integer terms, both masks, each projection, validation,
carries, retries and data movement must all be priced.
The late version has no preliminary strike, pays two
leaf screens and allows 100,082–112,900 seconds per
equally priced call. These allowances are targets.
There is no production timing or affordable extraction
of either kind of query.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.py
~~~

All 64 complete small-field projection histograms
agreed. On 48 grids with two masks and eight tested
widths there were 366 full and 349 centered descents,
66 deletions and 119 zero responses. Choosing the
fixed lowest bit despite a nonzero vector would
have lost 308 of those descents. This is exact
arithmetic on prior toy inputs. There are no fitted
labels or inferred enrichment factors. The
[replay](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.py) used **5.09 M4 CPU seconds**,
5.23 wall and 33,996,800 bytes peak RSS. The alternative
calculation used **.05 M4 CPU seconds**, .07 wall
and 16,334,848 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
getcontext().prec=55
K, q, bands = 166490646, 2**19, 32
sieve = 2*(D('1.197660572')/(D('.6232')*D('.6931')/2*51899960))**2
sizes = [0]*256
for j in range(8192):
    lo = D(1)/4+3*D(j)/32768
    hi = lo+3*D(1)/32768
    inside = (q*max(D(0),2*lo**2-1).sqrt()).to_integral_value(rounding=ROUND_FLOOR)
    outside = (q*min(hi,(2*hi**2-D('.125')).sqrt())).to_integral_value(rounding=ROUND_CEILING)
    sizes[j%256] += 2*((2*int(outside-inside)+2)//3)
pair = sieve*sum(D('1.0064')*m*m+26*127*m for m in sizes)/256+D(2)**-256
first = (1-D(2)**-256)*7*(q*bands)/(8*K*D('.693147181'))
late = 7*D(q*bands)/(4*(2*K-323)*D('.693147180'))*((D(65537)/65536)**2-1)+bands*D(2)**-45
r = 1+int(pair/first)
hit = (2*r*first-pair)/(r*(r+1))
print("Range, r, first, pair, hit, late",min(sizes),max(sizes),r,*map(float,(first,pair,hit,late)))
for bits, n in ((1,143),(2,96),(4,77),(8,72),(16,72),(50,72)):
    upper = 1-D(2)**(-bits)
    detect = upper*(1-D(2)**(-25))*hit
    win = detect-upper*(late+bands*D(2)**-256)
    def floor(draws):
        return (win/detect)*(1-(1-detect)**draws)-D('.002')
    print(bits,n,float(floor(n-1)),float(floor(n)))
    assert floor(n-1)<D('.503')<floor(n)
PY
~~~
