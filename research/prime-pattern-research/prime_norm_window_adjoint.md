# The projected shear and the signed cyclic product

## Protocol · 2026-12-20

Use the [signed schedules](prime_norm_window_bilateral.md)
and [joint selector](prime_norm_window_selector.md).
Keep all endpoints and rank weights, including the
opposite end with equal absolute triangular index in
the shorter word. Price the scalar separately from
the arrays used to compute it. Use tiny exact controls,
one low-priority M4 thread and the real wheel modulo
small integers. No predictive holdouts or production
primality tests.

1. Compute the adjoint for **all** triples. Test the
   prime-researcher formula including even slopes
   and the derivative clip, and reduce the true input
   to a single binary coefficient. Reverse the ranks
   from the right endpoint. Test the centered masks
   with the actual quadratic shift, tags and signs.
   Check the isolated low mask 49,151 in both actual
   schedules. Price complete Boolean subcubes only
   after summing them. Challenge the reduction by
   reversing the complement sign.
2. Test the low versus high rank of the **already
   multiplied** polynomial at the actual period.
   Start from the prime-researcher's high corner
   \(x=61T_w-u,\ v=-29T_w+1\). The extra bit
   avoiding wraparound in the first argument is
   expensive. Try killing all lower aliases with
   inert wheel primes by fixing \(u\) modulo their
   squares so only ranks congruent to \(-1\) escape.
   Require the product of the selected primes to
   exceed the rank count. Check both root branches,
   the lifts over all ranks, the near-end exception
   and the corner with a separate short enumeration.
   Target a triangular minor of size above
   \(2^{83046000}\) without a distribution hypothesis.
   Compare with the same low versus high rank after
   centering. A large rank in this test can coexist
   with an inexpensive individual entry.
3. Test direct recovery by hashing the signed rank
   and second coordinate. Include even counts,
   cancellation after subtracting previous sites,
   and repeated starts. Check the gcd at a recovered
   pair without constructing the first coordinate.
   Charge every projected coefficient and the data
   for hashing before applying a speedup.

### Refinement after the small-prime pilot

The first two-prime products are 66,299 and 65,953.
The second schedule's exceptional displacement in
units of \(T_w\) has fractional part in \((1/4,1/2)\).
Try \(u\le 2^{r/2-4}\) in both schedules. Test a
change of exponent by the inverse of the wheel as
well as the undilated split. For any bounded odd
divisor of the coordinate differences, hold the
quadratic residuals constant modulo that divisor.
Allow a further translation and either sign. Check
both the normalized large linear coefficient and
the wheel-only version on tiny examples. Preserve
the distinction between a high rank of the full
cyclic product and the work of one coefficient.

### Stronger normalized test before the full replay

The prime-researcher suggests fixing the corner
parameter modulo \(W2^{1427}\) and the two prime
squares together. In the chart divided by
\(c=W(1+2m)\), the low-column displacement becomes
the residual difference divided by \(W\). After
pullback it is multiplied by \(1+2m\), so a mixed
entry may overshoot the whole real clip. Test the
actual normalization including signs, translations,
both extreme rank ranges, and the false shortcut
that would drop the new congruence. Require rank
above \(2^{83045000}\) in this chart as well.

### Prefix and output refinements after the first replay

Fix any requested low residue first, including a
draw-dependent one. The corner residual is a dyadic
permutation. Combine its inverse with the two odd
guard congruences. Test every prefix through nine
bits on a small cycle and three unrelated prefixes
up to 2,000 bits at the larger control. Aim above
\(2^{760}\) even after 83,046,000 fixed low bits
in the normalized chart. Test the failure of
assuming all Hasse sections select just one class.
For output recovery minimize the bound on expected
hash cells by changing the rounding threshold before
taking the next power of two. Test \(3k/2\) in place
of \(2k\), retaining the even-count controls.

## Result

The projected adjoint is a single congruence with
a slope restriction. In centered coordinates one
subcube with \(2^{2175}\) nonzero rank coefficients
collapses to \(2^{15}\) ordinary parity reads. Taking
all complete subcubes gives exactly one ordinary read
per original rank. Those reads still need an evaluator.

The full **cyclic product after all three factors**
has low versus high binary rank above \(2^{83045335}\)
even in the normalized signed chart. Fixing any
83,046,000 requested low bits first still leaves rank
above \(2^{762}\). These statements are unconditional
for each block. They apply to the ordinary and centered
arrays, including the complete signed tag. They rule
out certain explicit intermediate arrays and separated
representations. The cost of obtaining one scalar from
the array remains open.

## Pulling back the two tests

All variables have period \(L=D^2\), \(D=128S\),
\(S=T_w=2^{r-w}\), \(r=166096404,\ w=0,1\).
Pair polynomials by the constant term of their product.
The substitution
\(\tau(q,y,t)=(q,q^2y,qyt)\) has adjoint \(\tau^{-1}\).
Projection at \(t=1,\ y^D=1\) and extraction at
\(q^0 y^0\) pairs against
\((1+y)^{L-D}(1+t)^{L-1}\). Indeed the factors sum
all multiples of \(D\) and all powers respectively
in characteristic two. Thus the adjoint of the
[whole sum of shears](prime_norm_window_selector.md)
on the projector is
\[
 K=\sum_{z=0}^{D-1}
   (1+q^{-2z}y)^{L-D}(1+q^{z^2}y^{-z}t)^{L-1}.
\]
On a monomial \(q^g y^e t^a\) its value is
\[
                 [4\nmid a]\,[ag=e^2\bmod L].            \tag{1}
\]
In fact a hit requires \(H_z=az+e=0\bmod D\)
and \(G_z=g+2ez+az^2=0\bmod L\).
Use \(aG_z=H_z^2+ag-e^2\). For odd \(a\) the
first equation selects one address. For \(4\mid a\)
the shift by \(D/2\) pairs hits with hits, since
\(G\) changes by \(DH_z+aL/4\). For \(a=2u\)
with \(u\) odd the congruence in (1) forces even
\(e\). There are two derivative roots. At either
\(G_z=0\bmod L/2\), and shifting by \(D/2\)
toggles the last bit. Exactly one contributes.

Only odd \(a\) occurs in the physical input, and
\(ag-e^2=-9(F-\nu_j)\bmod L\), where
\[
 F=2x^2+x+9v^2-2v,\quad |x|<61S,\quad |v|<29S.
\]
Let \(W\) be the wheel through 1,024 omitting 2 and
3, \(h=2^{r-1428},\ Q=3Wh,\ b=4/2^w,\ P=bQ\).
Reverse from \(j_+=\lfloor(n-1)/2\rfloor\)
by \(l=j_+-j,\ 0\le l<n\) with \(n=65535,65528\).
Write \(m=Q(bj_++1)\), \(\nu_{\rm base}=\nu_{j_+}\)
and
\[
 \Delta_l=\nu_{j_+-l}-\nu_{\rm base}
   =P l(1+2m-P l)/6,\qquad
 \omega_l=1\ \text{or}\ \gamma^{j_++w-l}.
\]
The original [word fields and generators](prime_norm_window_bilateral.md)
are used throughout. Because \(0\le F,\nu_j<L\),
the requested result is exactly coefficient
\(\nu_{\rm base}\) in the cyclic product
\[
 A(q)=\left(\sum_x q^{2x^2+x}\right)
      \left(\sum_v q^{9v^2-2v}\right)
      \left(\sum_l\omega_l q^{-\Delta_l}\right).          \tag{2}
\]

### The centered scalar and exact cancellation

Put \(H=P/(6W)=2^{r-1427-w}\), so
\(L/(2H^2)=2^{2867}\). With the odd unit
\(c=W(1+2m)\) put \(s=(F-\nu_{\rm base})/c\bmod L\)
and
\[
 A_l=\Delta_l/c=Hl-6WH^2l^2\bmod L .
\]
The omitted inverse of \(1+2m\) on the quadratic
term equals one at the remaining 2,867 bits.
Write \(Y=1+Z\) modulo \(Z^L\). Then (2) gives
the coefficient of \(Z^{L-1}\) in
\[
        \sum_{x,v}Y^{-1-s}\sum_l\omega_l Y^{A_l}.
\]
Use \(a\preceq b\) for inclusion of all one bits
of \(a\) in \(b\). For \(E(t)\) the parity of
the raw pairs with \(s=t\), the actual scalar is
\[
 \sum_{k=0}^{L-1}
   \left(\sum_{l:k\preceq A_l}\omega_l\right)
   \left(\sum_{s\preceq k}E(s)\right).                    \tag{3}
\]
Indeed the \(L\)-residue of \(-1-s\) is the bitwise
complement of \(s\), and the complementary centered
order is \(L-1-k\). This fixes both the sign and the
offset.

For \(a=49151\) the only 16-bit supersets are \(a\)
and 65535. The latter is absent in both schedules.
Take \(k=Ha+2H^2 d\) for all
\(d\preceq\beta=(-3Wa^2\bmod 2^{2867})\). Since
\(a<2H\), the first parenthesis of (3) always equals
the nonzero \(\omega_a\). The actual \(\beta\) has
2,175 ones. Nevertheless, summing the second
parenthesis on the whole subcube gives just
\[
           \sum_{u\preceq a} E(Hu+2H^2\beta).
\]
Each proper high submask occurs an even number of
times. There are \(2^{15}\) low terms. Opening (3)
by rank and summing both masks leaves \(E(A_l)\)
once per rank. A price per explicit mask would
overcharge this method. The next argument concerns
the product **after** all such cancellations.

## A minor surviving wraparound and normalization

Use the ordinary coefficients of
\[
                 q^\sigma A(q^{\epsilon/c})
       \pmod{q^L-1},\quad \epsilon=\pm1,
       \quad c\in\{1,W,W(1+2m)\}.
\]
Here and below division of an exponent by an odd
number uses its inverse. This includes the sign
and translation for the centered scalar. Split each
index into its low residue modulo \(S\) (column)
and remaining quotient (row). We may restrict first
to any low \(d\)-bit residue, \(0\le d\le83046000\),
and omit those fixed bits from the columns.

### A corner with a private diagonal

Let \(M=2^{r/2-4}\) and \(1024\le u\le M\).
The point \(x=61S-u,\ v=-29S+1\) gives
\[
 E_u=15011S^2-(244u+403)S+B(u),\qquad B(u)=2u^2-u+7 .
\]
Every ordinary site in the box has \(F<15011S^2\).
For a competitor write \(x=\alpha(61S-i)\),
\(v=\delta(29S-t)\) with positive \(i,t\) and
signs \(\alpha,\delta\). Its deficit from this
ceiling is
\[
 (244i+522t-61\alpha+58\delta)S
             -(2i^2+9t^2-\alpha i+2\delta t).
\]
It is at least \((122i+261t-119)S\) by bounding
the quadratic deficits and linear terms separately.
Any unwrapped competitor with \(F\ge E_u\)
has \(i\le3M,\ t\le M\). Its residual is positive
and below \(32M^2\le S/4\).

The rank gaps obey \(0\le\Delta_l<L\). For \(b=4\)
the factor \(2m-P l\) is at least \(2Q\). For
\(b=2\) it is at least \(P\) up to \(l=n-2\).
Thus all positive gaps there exceed \(2^{-23} S^2\)
and force \(E_u+\Delta_l\) above the ceiling.
For the remaining \(b=2,\ l=n-1\), the gap is
\(m/3=hW(n-1)\). The integer wheel satisfies
\[
             245\cdot2^{1425}<W\cdot65527<246\cdot2^{1425}.
\]
Thus its fractional part in units of \(S\) lies
between \(1/4\) and \(1/2\), impossible for a
difference of the two residuals.

For \(l=0\), the high deficit must agree exactly,
so
\[
 244i+522t-61\alpha+58\delta=244u+403 .
\]
It implies \(i\le u\). Equality forces \(t=1\)
and the original signs. If \(z=u-i\ge1\) then
\(t\le1+244z/522\le1+15z/32\).
Subtract \(B(u)\) from the competitor residual
and multiply by 1,024. The result is at most
\[
 4073z^2+(8576-4096u)z+2048u+4096 .
\]
This convex quadratic has endpoint values
\(16745-2048u,\ -23u^2+6574u-407\) on
\(1\le z\le u-1\), both negative. Hence the
diagonal has just one unwrapped site, and replacing
its residual with any larger \(B(u')<S/4\) gives
no unwrapped site at any rank. The same proof
uses \(F\ge E_u\) for this mixed entry.

### Two small primes remove all aliases

A cyclic coefficient at \(E\) may also see
\(F=E+\Delta_l-L\). At an inert wheel prime \(p\)
we have \(p\parallel P,\ p\mid m\), so
\(72\Delta_l=12P l\bmod p^2\).
Require
\[
 72(E_u-L)+17=12P\bmod p^2 .
\]
With \(U=12u-732S-3,\ C=8-261S\) this is
\(U^2=72L-8C^2+12P\bmod p^2\).
For the primes below the right side is a nonzero
square modulo \(p\), and either simple root lifts.
One simultaneous choice from the [replay](prime_norm_window_adjoint.py)
is given for each schedule.

| Word | Primes | Residue of \(u\) | Modulus |
| --- | --- | ---: | ---: |
| 16 | 167, 397 | 1,908,968,881 | 4,395,557,401 |
| 13 | 101, 653 | 452,242,618 | 4,349,798,209 |

For a mixed entry congruent to the same \(E_u\)
modulo both squares, the wrapped norm is
\(12P(1+l)\bmod p^2\). An inert prime dividing
\(U^2+8C^2\) must divide both coordinates and
therefore its square divides the norm. A surviving
alias would need \(l=-1\) modulo **both** primes.
Their products 66,299 and 65,953 exceed \(n\).
No such \(l\) occurs. This argument also covers
the diagonal.

### A specified low residue in the actual chart

To fix column prefix \(\rho\bmod 2^d\), require
\[
                 B(u)=\epsilon c(\rho-\sigma)\bmod 2^d .
\]
The difference quotient \(2(u+u')-1\) is odd, so
this determines one class. In the normalized chart
extend that class to \(g=\max(d,1427)\) bits in any
one way. Use \(g=d\) in the other charts.
Hold \(u\) fixed modulo the two prime squares,
and for \(c\ne1\) also modulo \(W\), using a
compatible lift. The odd modulus \(J\) is at most
the product of the two squares for \(c=1\), below
\(2^{33}\). Otherwise it is \(W\) times the two
primes, below \(2^{1434}\). The full progression
has step \(2^g J\).

Write \(a=1\) for \(c=1\), and \(a=W\) otherwise.
For two selected values \(u_i<u_j\) their column
difference modulo \(S\) is
\[
              \epsilon\, (B(u_j)-B(u_i))/a .
\]
The quotient is integral. In the normalized chart
its product with \(2m\) is a multiple of \(S\),
by the additional 1,427 bits. The range of these
unreduced differences has length less than \(S\)
as \(u\) runs upwards from the first value. Keep
at least half the indices with the same carry.
Mixing row \(i\) with column \(j>i\) and undoing
the chart therefore gives the ordinary exponent
\[
           E'=E_{u_i}+\frac{c}{a}(B(u_j)-B(u_i)).
\]
For the first two charts this is the excluded
larger residual above. For the normalized chart
\(64S<m<192S\) and the residual increment is at
least \(4u_i+1\). Thus \(15011S^2<E'<L\), excluding
all unwrapped contributions. The increment is a
multiple of both prime squares in every chart,
so the previous alias test applies. As
\(E',\Delta_l<L\) there is at most one wrap.

Every diagonal equals \(\omega_0\ne0\), and the
strict upper triangle vanishes. Columns are distinct,
and equal rows would contradict these two properties.
The number retained exceeds
\[
 \begin{cases}
   2^{83048163-d}&c=1,\\
   2^{83046762-d}&c=W,\\
   2^{83046762-\max(d,1427)}&c=W(1+2m).
 \end{cases}
\]
Indeed there are at least \(M/(2^g J)-2\) elements
before the carry split. This proves the rank bounds
over either binary field. It works separately for
every start and each of the actual parity and tag
blocks. Grouping several blocks can cancel entire
blocks, for example on a repeated start.

### Centering after the prefix

With \(P_0=2^d\), rotate by \(P_0-1-\rho\) before
centering. At orders \(P_0-1+P_0 i\) only the selected
prefix occurs. There is no carry on it. The high
array is the centered form of the selected section
by \(Y^{P_0}=1+Z^{P_0}\). A lower order need not
select a unique class. On the remaining split of
width \(S/P_0\), centering acts by invertible Pascal
matrices on each index separately. This follows by
splitting each power into low and high bits again.
Thus the rank survives, including in the section
selecting the requested coefficient.

The bound excludes evaluating that whole section
as a short sum of products of a low function and
a high function. Evaluating only the final entry
could bypass every auxiliary diagonal in this proof.

## An output-sensitive alternative

A prime-researcher proposed recovering sparse sites
with binary hashes. Encode \((j,v)\) by offsetting
both intervals to zero, using 16 bits and
\(\lceil\log_2(58S-1)\rceil\) bits respectively.
The pair determines at most one \(x\) by the odd
difference quotient for \(2x^2+x\). A recovered
singleton needs only the rank for its weight. It
passes the primitive test precisely when
\[
           \gcd(72\nu_j+17,9v-1)=1 ,
\]
since the norm equals \(U^2+8(9v-1)^2\).
No square root is needed to apply this test.

First obtain the count for a block. For \(k>0\)
remaining sites, choose a fresh uniform binary linear
map of the keys to \(B\) buckets, with \(B\) the
least power of two at least \(3k/2\). Require the
count and the XOR of the keys in each bucket.
These can be attached to the initial rank and
coordinate factors, adding the bucket indices by
XOR. On products the count multiplies, and the
second component uses
\((a,x)(b,y)=(ab,(a\bmod2)y\oplus(b\bmod2)x)\).
Subtract every already recovered site's contribution
under the new map. Each count-one bucket gives its
key. Plain parity can erase occupied buckets.

Each key collides with probability at most
\((k-1)/B\) by a union bound, conditional on all
earlier maps. For \(3/2\le B/k<3\),
\[
 B\ \le\ \tfrac92 k(1-k/B)
      \ \le\ \tfrac92\,\mathbb E[\text{new keys}\mid k].
\]
Summing gives at most **4.5 expected table cells per
site**. The earlier threshold \(2k\) gave a bound
of eight. The proof needs no independence between
sites. The rounds terminate almost surely since
the expected remaining count is at most \(2k/3\)
after one round. Charge the input count,
hash maps, rehashing, gcds and table construction
separately. The replay supplies exact sites to test
the recovery step.

### A price for explicit bucket output

Use the [ordinary site expectation](prime_norm_window_selector.md)
upper bound .99548008205132 per slot and debit
.0004 probability **once**, on total table cells
over all blocks and random maps. Markov gives the
caps below. On the good event the number of sites
is smaller than this cap, since each nonempty
block's initial table has at least as many cells as
sites. Counts modulo \(2^{38}\) therefore suffice
even if intermediate counts wrap. An over-budget
path may stop. In bounding the probability, couple
to the ideal count process before any stopping.
Charge the 256 initial counts to the remaining time.

| Word | Cell cap | Available µs per cell | One read at 320 GB/s, seconds at cap |
| --- | ---: | ---: | ---: |
| 16 | 187,887,707,071 | 101.108 | 12,190,424 |
| 13 | 187,867,638,192 | 12.115 | 12,189,122 |

Each full cell occupies 20,762,058 bytes including
the count. A single uncompressed read takes 64.881 µs
at this assumed bandwidth. This is already above the
second schedule's price at the cap. For the first
schedule a read leaves under 37 µs for every other
operation per cell at the cap. The expectations are
much smaller. These are sufficient-budget tests for
this explicit output format. A compressed evaluation
of the needed counts and XORs is still missing.

## Checks and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_adjoint.py
~~~

The [replay](prime_norm_window_adjoint.py) checked
266,304 adjoint triples. Dropping the slope test
admitted 2,984 extra triples. All 30 centered
blocks, 2,331 live mask checks and 30 complete
subcubes matched. Reversing the complement sign
changed 23 blocks. All 1,022 low-prefix tests passed.
Lowering the Hasse order by one changed 740 replies.

There were 41 and 52 available inert wheel primes
for the two physical corners. Both branches at both
selected primes were checked on every rank, 524,252
comparisons. The high-deficit enumeration found 167
competitors including the 32 selected diagonals.
All 1,056 mixed entries in 36 signed and translated
charts at \(r=6000\) agreed. Removing the extra
spacing broke both normalized controls. At \(r=7200\)
all 54 prefix pairs passed through depth 2,000.

Both hash schedules recovered 386 sites on 68
blocks, including 343 primitive sites. The original
and refined runs used 1,306 and 1,274 cells, 120 and
146 rounds and 191 and 276 prior-site subtractions.
They encountered 52 and 90 occupied even buckets.
The smaller expected bound does not imply fewer
rounds. Independent prime-researcher replays checked
266,304 triples, 46 signed contractions, 8,804 masks
and 197 hashed sites. A second agent audited the
normalized minor, its signs and the prefix count.
Three measured parent invocations including the
pilot used 2.55 CPU seconds, 2.99 summed wall seconds
and 65,486,848 bytes peak RSS on the low-priority M4
thread. Timed agent controls reported about .37 CPU
seconds plus short scalar and hash checks. No GPU,
Colab, production labels or predictive holdouts.

Keep the [signed proof costs](prime_norm_window_bilateral.md)
and 256 independent blocks with no prior exclusions.
Under Dirichlet GRH the supply exceeds \(2^{166096547}\)
prime choices per position. Ordinary parity floors
are .500543965115 and .500516202520 before any new
acquisition loss. The [primitive floors](prime_norm_window_selector.md)
after the .0004 cell debit exceed .50017395 and
.50014618 if all remaining work fits. The time limits
are 18,997,023 and 2,276,072 seconds after inputs,
position costs, one or eight primaries, independent
verification and 75 reserve days. At the assumed
rates one primary costs about 2,388,706 seconds and
the independent replay 2,471,887. The optimistic
[direct median](prime_norm_window_reciprocal.md)
is still about 138,222 years on one T4 with a
concurrent M4 thread.

Next test whether the rescaled quadratic orbits can
be summed **on the single requested high index**
without a table on every prefix. Use the actual rank
weights and compare the first few incomplete Boolean
subcubes with the complete cancellation in (3).
A method that simply recovers every \(E(A_l)\)
has to price the original parity queries again.






