# A pair in the first group or a singleton in the second

## Protocol · 2026-12-19

Use the [ordinary marks and fixed wheel](prime_norm_half_words.md).
Try to reduce the number of distinct strides and anchors
in the one-batch search. Retain a single primary and
independent signed replay. Take **one common slope**
for all rows, with a deterministic first slope computed
at the maximum width. Conditional on that slope the
row anchors are independent. Singles have uniform bounds
but the pair bound applies after averaging the slope.

* Assign distinct binary field elements to the addresses
  within each group. Read the parity of A, the ordinary
  address XOR of A and a word containing the XOR of
  cubed A addresses plus raw B addresses. Use one batch
  of 45 private bits, without a public post-sieve.
  Credit a singleton in A, an empty A and singleton B,
  or exactly two hits in A and empty B. Require a net
  floor above .502 after all losses. Compare the earlier
  parity control using both raw words, and the stronger
  two-hit credit. Check an adverse common-slope mixture
  for one row per group before multiplying any rates.
* Preliminary arithmetic and an independent prime-researcher
  audit suggest two rows per group suffice, and just
  one A row and two B rows should also work. Compare
  A of \(2^{22}\) slots at full width with one less
  to permit pure geometric weights. Each B row has
  \(j\cdot2^{16}\) slots, \(1\le j\le32\), with
  a maximum joint address space of \(2^{22}\). The
  first calculation suggested \(j=26,29,32\) for
  distinct cost and probability targets. Compare
  every grid point by rational arithmetic and solve
  the smooth width optimization. Price all generation,
  decoding and geometric contributions even if one
  output contains several of them.
* Check every pair of binary masks on two eight-slot
  groups. Include all zero addresses, nonempty groups
  that cancel, the wrong parity, a false pair, a pair
  with an occupied backup, and a missing cubic term.
  Verify the physical field at the first and last
  powers and a short list of interior positions.
  On the same width-eight A and two width-four B
  rows, test the three words against independent
  positive norm labels on all \(4^3\) anchor choices
  with \(N_i=127+480(a+i\Delta)\) and
  \(\Delta=5,7,9,11\). Also check finite geometric
  masks at origins above the step, and deliberately
  omit the endpoint correction.
* Verify the moment proof on rational conditional count
  mixtures including zero, single, double and triple
  mass as well as explicit slope mixtures. Test the
  dimension of a binary recurrence generating all
  address channels together. Price the corrected
  formula with \(2^{22}-1\) addresses and no zero in A.
  Grant no annual discovery credit unless there is
  an evaluator meeting the entire budget.

## Three rows and a single stride

**One 45-bit answer on three arithmetic progressions**
gives a conditional discovery floor of **.5033616033**.
One row A has 4,194,303 slots. The two B rows have
1,896,083 slots each. Their starts are independent,
and every row uses the same stride. The
[previous 44-bit calculation](prime_norm_half_tags.md)
used 16 independent rows and one public check through
TF28. The new design drops that public check. Its
missing input is still a fast procedure for acquiring
the answer on 100-million-digit labels.

Use the [fixed TF25 wheel progression](prime_norm_prefix.md)
with residue three at seven and \(n_*\) equal to the
maximum width. Set \(H=332192840=2k,\ X=2^H,\ L=2^{21}\).
Draw one slope word from \(J=2^{k+368}\) possibilities
and one anchor word per row from \(K=2^{k+400}\)
possibilities. All draws are independent. Every slot
has over \(2^{k+377}\) eligible prime anchors at each
slope under Dirichlet GRH. Assume zero prior exclusions.
Within any individual row the [single and pair bounds](prime_norm_split.md)
are \(U/L\) to \(V/L\) and at most \(C/L^2\) respectively,
with
\[
     U=.2811038975,\quad V=.2811039304,\quad C=.0790194197.
\]
The single bounds are uniform in the slope. The pair
bound must be averaged over slopes. Conditional on
the slope, the two B counts have a common law and
are independent of one another and of A. This
independence is of the random input words, without
an assumption of independent prime flags.

### Sharing the second field word

Use the field of dimension 22 over the binary field,
with the [verified generator](prime_norm_half_tags.md)
\(\gamma\) given by the variable modulo \(t^{22}+t+1\).
Within A and again within B, assign distinct addresses
\(x\) to the positions. Use the same address space in
both groups. With sums over all ordinary marked slots
in the indicated group, read
\[
        P=|A_{\rm marked}|\bmod2,\quad T=\sum_A x,
            \qquad U_*=\sum_A x^3+\sum_B x .
\]
The word \(U_*\) serves two different purposes.

1. On \(P=1\), return address \(T\) from A. Every
   A singleton succeeds no matter how many marks
   are in B.
2. On \(P=0,T=0\), return address \(U_*\) from B.
   This works when A is empty and B has one mark.
3. Otherwise try to recover two A addresses. With
   A addresses \(x,y\) and B empty, \(T=x+y\ne0\)
   and \(U_*=T^3+xyT\). Thus \(z=x/T\) solves
   \(z^2+z=1+U_*/T^3\). Binary elimination gives
   both \(z\) and \(z+1\). Return either decoded A
   address. A target outside the address table,
   unsolvable equation or invalid pair can abort.

Verify the proposed integer deterministically. Other
patterns can give spurious outputs, including an
extra B mark when A has two marks. We give credit
only to the three events above for prime counts and
subtract the cost of any extra ordinary marking
over the entire population once.

## A common-slope lower bound

For fixed slope write \(s,d,e\) for the probabilities
that A has one, two and zero primes. Write \(s',e'\)
for one and zero in a **single** B row. If the widths
are \(n,l,l\), put
\[
 v=nV/L,\quad w=lV/L,\quad r=1-s/v,\quad t=1-s'/w,
 \qquad y=1-v+vr/2,\quad x=1-w+wt/2 .
\]
Let \(\mu\) be the A mean, \(f=E[Z_A(Z_A-1)]\)
and \(D_A=E[Z_A\,;\,Z_A\ge3]\), with \(f',\mu'\)
the analogous B-row moments. The single upper bounds
give \(e\ge y,\ e'\ge x\), since \(\mu\ge 2-2e-s\)
and likewise for B. Further
\[
  2d=vr-(v-\mu)-D_A,\qquad
  vr\le f+(v-\mu)-D_A,\qquad wt\le f'+(w-\mu').
\]
The second inequality uses \(j(j-1)\ge2j\) for \(j\ge3\).

The probability of the three credited events satisfies
\[
 \begin{aligned}
 G&=s+2es'e'+d(e')^2\\
  &\ge g(r,t)-((v-\mu)+D_A)/2,\\
 g(r,t)&=v(1-r)+2w y(1-t)x+vr x^2/2 .
 \end{aligned}
\]
This function is linear in \(r\), and concave in
\(t\) since \(g_{tt}=w^2(-2y+vr/4)<0\).
Let \(a,b,c,d_*\) be its values at \(00,01,10,11\).
The lower chord in \(t\) has mixed coefficient
\(d_*-b-c+a=vw(5w/8-1/2)<0\).
Using \(rt\le t\) gives
\[
 g\ge a-\alpha vr-\beta wt,\quad
 \alpha=(1+w^2)/2,\qquad
 \beta=2-3v/2+(11v/8-2)w .
\]
In particular \(\alpha>1/2\), so the remaining
\(D_A\) has nonnegative coefficient. Average only
now. With \(F_j=j(j-1)C/L^2,\ \delta_j=j(V-U)/L\),
the net is at least
\[
 a-\alpha F_n-(\alpha+1/2)\delta_n
   -\beta(F_l+\delta_l)
   -.002002-2^{-60}-(n+2l)\epsilon/L .
\]
Here \(a=v+(1-v)2w(1-w)\) and
\(\epsilon<8.4\cdot10^{-9}\) is the
[ordinary composite charge](prime_norm_prefix.md).
The other terms pay for execution and the distance
condition on the proof. The derivation covers zero
group addresses and repeated labels across rows.
An independent prime-researcher derived the same
conditional corner inequality and checked the
full-width scores.

### Widths and controls

| A width | Each B width | Rounded net floor |
|---:|---:|---:|
| 4,194,304 | 1,638,400 | .5018140664 |
| 4,194,304 | 1,703,936 | .5025082883 |
| 4,194,304 | 1,900,544 | .5033611678 |
| 4,194,304 | 2,097,152 | .5024741661 |
| 4,194,304 | 1,896,082 | .5033616163 |
| 4,194,303 | 1,896,083 | .5033616033 |

For both A widths the first passing grid index
was 26 and the best 29. The net expression is cubic
in \(l\). Its second derivative is negative throughout
\([1,L]\) by the signs at the endpoints, and the
first derivative crosses zero between 1,896,082
and 1,896,083. Exact comparisons with the two neighbors
confirm each integer optimum for this bound and
the fixed A width. The last row removes all zero
addresses. The reduction in the modeled floor is
under \(1.3\cdot10^{-8}\).

**Four-row comparison.** At two rows of length \(L\)
in each group and common slope, let \(s,e,d\) now
denote the probabilities for one row. The same
credited events give
\(2se+(2s+2d)e^3+s^2e^2\).
Put \(v=V,\ x=1-(v+s)/2\).
A lower bound is \(g(s)-(v-\mu+D_A)\), where
\(g(s)=2sx+(v+s)x^3+s^2x^2\). Here \(D_A\) refers
to one row. Direct differentiation gives
\[
  g''(s)=-2-x^2+(1.5v-2.5s)x+s^2/2<0 .
\]
The chord slope \(c_0=(g(v)-g(0))/v>1\) gives
the lower \(g(v)-c_0F_L-(c_0+1)(V-U)\) before
execution and composite debits. The net is .5182383624.
The old rule choosing A on odd and B on even, with
raw addresses and the simpler uniform credit
\(2(U-F_L)(1-V)(3+(1-2V)^2)/2\), gives .4616754787
after debits. The latter is a sufficient bound.

**Two-row adverse law.** At one full row of length
\(2L\) per group let \(v=2V\). On a proportion
\(F_{2L}/v\) of common contexts the row has two
primes with probability \(v/2\) and zero otherwise.
On other contexts it has a singleton with probability
\(v\) and zero otherwise. Draw locations uniformly
and groups independently conditional on the context.
The single and pair assumptions hold, but the three
credited events have total probability .4674976227.
This rules out relying on just those event and
moment bounds at equal full widths. This synthetic
law is a stress test for extrapolating across slopes.

## What the answer costs

Use the last line of the table and number slots in
reverse order \(j=0,\ldots,\text{width}-1\) within
each row. A and the first B row use \(\gamma^j\).
The second B row uses \(\gamma^{l+j}\). With
\(I_i=(N_{i,\rm last}-7)/24\),
\(T_z=z^{\text{stride}/24}\), and the
[ordinary Euler product](prime_norm_prefix.md), put
\[
       Q_a(i)=[z^{I_i}]E(z)^7/(1+\gamma^a T_z).
\]
The full answer is
\[
        P=Q_0(A),\qquad T=Q_1(A),\qquad
        U_*=Q_3(A)+Q_1(B_1)+\gamma^l Q_1(B_2).
\]
The anchor lies below the stride. This takes five
geometric contributions with only three phase choices.
Equivalently align at \(I_*=\max I_i\) and multiply
each series by \(z^{I_*-I_i}\) before adding it to
the appropriate output coordinate. At a higher origin
multiply each fraction by \(1+(\gamma^aT_z)^{n_i}\)
for row length \(n_i\). The [shared random translation](prime_norm_half_bases.md)
uses these finite corrections.

The A weights \((1,\gamma^j,\gamma^{3j})\) have a
shared binary recurrence of order **45**. The
denominator is the product of \(1+T_z\) and both
Frobenius orbits of the other two factors. The
two orbits each have length 22 and are disjoint,
as checked by the replay's rank and the binary
weights of the exponents \(2^i\) and \(3\cdot2^i\)
modulo \(2^{22}-1\). Applying the binary shift
test to the first 100 weights already excludes
order 44. Prepending the zero-address weight
\((1,0,0)\) raises this minimum to 46. This
comparison concerns the mask in slot units.

A 32-bit reverse table of 16 MiB covers all three
rows. Fill it with \(2^{22}-1\) shift and reduction
steps, then use at most two inverse lookups and
compare each decoded index with the actual bounds.
The binary pair solve uses 21 image pivots with
their preimages. Price its small field operations,
one inverse, table generation and handoffs within
the setup and remaining reader allowances.

The three anchor words and shared slope require
83,048,406 packed bytes. At .001 seconds per raw
position charge 7,986.469 seconds. Allow 16–80
input seconds, 10,800 seconds setup and 75 days
reserve in a 365-day year. Use the [trace-three
primary and independent signed replay](prime_cube_compact.md),
each with 546,863,877 squares at .0066899224 s
and 761,534,917 linear steps at zero to .001 s
on the T4 model. This leaves **16,197,109–17,720,243
seconds**, or 37.49–41.02 days per geometric
contribution for all remaining work. At 89 separate
binary coefficients the allowance is 50.55–55.31
hours each. This includes any unpriced generation,
traffic, acquisition, recovery and retries. A short
recurrence by itself provides no acquisition timing.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_mix.py
~~~

The [replay](prime_norm_half_mix.py) checked 3,675
rational conditional laws, 3,657 strict. On all
65,536 binary mask pairs the rule recovered a hit
on every one of 2,084 credited patterns. In total
25,600 patterns returned a hit. There were 7,168
false pair proposals and 6,272 failures with a
pair in A and an occupied backup. Dropping the
cubic term broke all 28 clean pair decodes in the
three-bit field. Flipping the singleton decision
and reading the other group instead lost 1,024
cases. All 45 pair checks on the large address
field passed including zero and endpoint powers.

The toy progression test used distinct powers in
a four-bit field and 512 exact comparisons with
positive norm counts. The finite correction changed
227 answers, all on the enlarged origins. These
tests check identities on overlapping small integers.
The low-priority replay used .21 M4 CPU seconds,
.27 wall seconds and 34,668,544 bytes peak RSS.
No physical search, fitted prediction, GPU or cloud.

### End-to-end follow-up

The mask test used the four-bit field while the
exhaustive decoder used the three-bit field. Connect
the geometric words to the decoder using the intended
22-bit field on small labels. Use the first 32
eligible wheel starts \(127+3840j\) with \(7\nmid N\).
Take groups of lengths 15, 7 and 7, common step
\(26880\Delta\), \(\Delta=1,3,5\), and start indices
\(j_0,j_0+1,j_0+2\bmod32\) in the ordered eligible
list. Decode with offsets 0 and 7 in B. Require
exact agreement with positive representation counts
and success on every credited pattern. Verify proposed
labels by deterministic FLINT and distinguish ordinary
composite marks. Force each of the three successful
cases on the same 22-bit addresses if natural draws
miss a case. Include all endpoints and a rejected
invalid word. Measure this as an integration check
on overlapping progressions.

The 96 group words from the finite geometric filters
matched all direct norm sums. Only one group satisfied
a credited event on these dense small labels. The
decoder returned one proposal, a FLINT prime.
There were zero marked composite proposals. A separate
forced panel recovered all 15 A singletons, 14 B
singletons and 105 A pairs in the same field, and
rejected both invalid endpoint controls. The small
panel provides no estimate of physical prime density.
The full rerun including this check took 1.06 M4 CPU
seconds, 1.11 wall seconds and 36,306,944 bytes peak
RSS. Combined with the first run this gives 1.27
CPU seconds and 1.38 wall seconds.
