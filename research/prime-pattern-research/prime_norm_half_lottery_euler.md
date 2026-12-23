# Shorter mask products and a power-of-two row

## Protocol · 2026-12-20

First keep all sampler and pricing assumptions of the
[three-group experiment](prime_norm_half_lottery_children.md).
Check the infinite Euler prefix through both endpoints, the
reversed finite product and a descending Frobenius chain.
The short product should take at most 33 full-tape shifts
at the same 912 coefficient reads, versus 171 shifts. Check
a first parity pass with 17 shifts and retained intermediate
results. Track the costs of accessing the original series.

* Work in degree \(S\) and independently use exponent \(4S+1\)
  of the seventh Euler power. On the reduced grids take
  \(F=3,4,10,16,20\), \(R=2,4,16,\ m=2^b,\ b=2,3,4\),
  \(n=4Rm\). Test \(E=\lfloor F/2\rfloor,\ nF+1,\)
  and \(\lfloor49nF/32\rfloor+1\). Use all three groups
  in each of the constant, cyclic and fixed random shift
  patterns, with seed 156. Compare positive counts, signed
  unary products and the Euler expansion on small panels.
  Check all individual residue prefixes, each address bit,
  their common low section and the error of dropping the
  lower endpoint or using the wrong orientation. Check
  the alternative contiguous permutation with adjacent
  block endpoints. Use separate control words through
  \(b=18\) to exercise all 22 bits without huge input tapes.
* Derive the dimension over rational functions of the
  aligned Euler continuations at each new split through
  the exposed high address bits, accounting for the missing
  default parity. Check by binary rank on reduced masks and
  compare to the number of active residues. Require the
  operation counts to include the last parity and address
  bits. Test the cost of skipping an entire group.

### Pure binary spacing

Change both the sieve and the proof. Use \(H=332192840\),
\(X=2^H,\ d=117521287,\ D=2^d,\ F=2^{H-40}\).
Take independent starts with \(49F/64\le E<54F/64\),
\(96E+31=D-1\bmod 2D\) and a full power-of-two run
of \(2^{H-40-d}\) admissible starts. Use all consecutive
slots \(i<2^w\) of degree \(E+iF\), initially \(w=16,17,18,20\).
Require **one** numerator section per start, indexed only at
\(0,\ldots,2^w-1\), with neither an odd denominator nor a
lower correction. Cost trace four on the one proposed label
including the signed independent replay. Charge every
composite mark, every input and every slot.

* Check the two-root sieve on differences using the harmonic
  single-root correction, comparing its divisor expansion
  with exact weighted averages at lengths through 512.
  Check an upper bound 1.12 via primes below 100 and an
  explicit tail. Use the finite prime interval bound under
  Dirichlet GRH on each slot. Use the unrestricted square
  cofactor sum coprime to six, including a tail by counting.
  Compare independently drawn batches, first odd batch
  with a single address XOR, against parity descent. For
  exactly \(2^{26}\) slots predict that width 16 in groups
  of 64 passes .50 with 38 adaptive bits, and width 18
  ungrouped misses .50 using the same moment calculation.
  Compare widths 12 through 22, total slots through
  \(2^{28}\) and powers of two in each batch. Include the
  smallest total number of section starts in this grid.
  Check the pointwise continuation inequality including
  false marks, and compare to direct stopping probabilities
  on small dependent laws. Never infer independence of
  positions within one start.
* For \(F=64,128,256,512,\ D=32,64,128\), take every
  legal reduced start on the indicated short power-of-two
  run and all widths two through five. Use signed unary
  multiplication, direct positive solutions and elementary
  primality checks. Test binary folding and reading the
  parity and the bit sums as Taylor coefficients at one.
  Compare the true triangular cut with multiplying the
  separate rectangular clips. Require genuine errors on
  omission of the cut and on omission of the leading address
  bit. Verify the guard against an explicit prohibited
  factorization on small inputs. Compare trace four and
  its signed replay using direct modular arithmetic.
* Bound the number of nonzero entries left if the common
  prefix is expanded for all starts. The tests measure
  identities and operation counts only. Do not fit a prime
  rate on these panels. Reject any arithmetic identity on
  a mismatch and any one-year claim lacking a measured
  acquisition algorithm. Use one low-priority local process,
  no accelerator or production-size primality work.

### Checks added before running

Use the prime-researcher's alternative packet schedule
\(64,32,16,8,4,2,1\) at width 20. On the first odd packet,
bisect the rows by parity before taking one address XOR.
Prove or refute a .54 floor with 27 adaptive answers. Compare
charging errors on the chosen row with the whole-packet debit.
Check the probability of finding an odd packet by multiplying
even probabilities, a telescoping formula and small enumerated
parity laws. Verify the bound on selecting a clean singleton
by a chord or a derivative on the whole permitted interval.
Check whether the preceding 26-answer schedule can pass.

For a toy pair with \(D>F\) the indicated power-of-two run is
empty. For the others use exactly \(F/D\) consecutive origins
from the least legal one above or at \(49F/64\). Check each
against \(F\) before using the one-ended formula. Allow the
tiny rounding interval to exceed \(54F/64\) and count such
exceptions separately. Test the distance with the actual
cofactor at small sizes. Include all toy labels in the
arithmetic checks, even when the distance guard would reject.

### Mixed pairs in 26 answers

The prime-researcher suggests bounding co-occurrence on a
single row by sieving the first label and the divided second
label after fixing its square divisor. Before computing the
floors, test whether the new pair bound is at most .124 of
the prime pair bound plus the long square tail. Retain one
root at gap or cofactor primes. Test the local root count
for gaps 1 through 16, cofactors through 100 coprime to six
and primes through 97. Compare the clean-singleton estimate
at widths 12 through 20 and the final default on a fresh
row. Predict width 14 passes at 26 answers. Charge the full
input even if the search stops early and include the cost
of constructing the coefficients in the remaining budget.

### A shorter single rectangular product after the pure-row replay

The initial cases passed. The extra terms from a rectangular
product affected 161 reduced rows. Try protecting every such
turn with a different inert prime at exact valuation one.
Take a full 15-bit multiplicative address alphabet of length
\(n=32767\) and 2,048 independent starts in the same packets.
Try \(F=2^{H-v},\ v=55,56,57,58,59\), and a common start
at degree \(49\cdot2^{H-46}\) rounded upwards in the chosen
class. Keep the 26-answer target and a single pair of unary
polynomials per field for **all** starts. Read a parity and
then just one degree-15 field coefficient on the chosen row.
A singleton must give a unique answer, with the final
untested start also included.

* Allocate an inert prime per unwanted turn, every prime
  above \(2^{24}\) through \(2^{25}\) or \(2^{26}\).
  Use a conservative count from the same progression
  inequality. Try a separate cheap cover only if needed.
  Set \(d=110731001\). Compute a uniform word length
  from a product bit upper bound. Recheck every moment,
  mixed-root estimate, supply, input and certificate cost
  with the new modulus. Compare using a common ratio
  \(V/3\) for the ideal bounds with assigning opposite
  extremes independently. Aim for \(v=58\) or better.
* At toy \(F=64,128,256\), take \(n=3,7,15\), start
  near \(aF,\ a=0,1,3,7\). Check guard interval arithmetic,
  local modular exclusions at every unwanted turn in
  these cases and direct field and binary coefficients
  with and without imposing the exclusions. For integrated
  tests on actual starts with small primes use one or more
  guards when possible. Test binary Taylor substitution,
  every singleton power through 32766, the endpoint error
  at 32767, a wrong power or omitted origin factor and
  the signed exponent for negative turns. Reject any
  count disagreement. Bound even the cost of explicitly
  expanding one common unary input.


### Removing the independent-origin sum after the guard replay

The single-rectangle guard check passed through \(v=59\).
A prime-researcher proposed replacing each batch of 256
independent starts by 256 terms of **one** random arithmetic
progression with a controlled field increment. Apply the
same guard geometry at \(v=59\), but shorten the start
word to 178,011,516 bits. Use the odd slope word in a
specified progression modulo \(2(2^{23}-1)\). Test whether
the whole packet parity and its 23-bit singleton word are
a single Taylor coefficient of a product of two unaries
after odd dilation, with **no** explicit 256-term mask.
Try ten independent packets, one primary and one replay.
Price 256, 128 and 512 rows per packet in fields of degrees
23, 22 and 24, respectively, if the chosen multiplier fits.
Test whether the field coordinate alone suffices, using
a debit for every nonsingleton nonempty packet. Keep the
ordinary cofactor loss, the single-root correction inside
a row and the frozen-slope error across rows. Compare a
joint 24-bit read per packet with the adaptive bit price.

* Verify the tag periods and inverses at full dimension
  using tiny modular computations. For \(F=64,128,256,512\)
  and odd steps \(1,3,5,7\) take two, four and eight rows.
  Test a contiguous rank step modulo a small field order
  coprime to the step. Include a nonzero extra turn and
  direct point enumeration without omitting aliases. Use
  only panels with separated origins modulo the step
  period of the tape. Require the lower-order coefficient,
  the direct sum of translated reads and explicit pairs
  to agree. Check a wrong dilation sign, a missing origin
  weight and an order off by one. For a small corresponding
  sampler compare every direct pair with the frozen count,
  including multiple row gaps, a unit failure and a clipped
  range. Validate the fixed-slope calculation by an
  independent prime-researcher. Keep joint acquisition,
  CRT construction, transforms and retries in the price.

Before measuring this extension also include 1,024 rows
in a 25-bit field. Adapt the slope word length to the
field degree and row count so that the frozen range stays
short. Bound the extra nonunit cost in the second count
after summing over its column by inclusion-exclusion.
Test the continuation inequality for an ordinary parity
stop with success only on a clean singleton, with separate
charges for the field-only stop. Seek four or five joint
coefficients. Price a complete read on each visited packet.
Check the aggregate rank map on the first and last addresses
and verify the exact unit-count bound for every row gap.
Use the earlier T4 prices without a speed credit.

### Reporting cost and support after the affine replay

The four joint coefficients passed the probability test.
For the 25-bit field take four through eight packets and
price a global \(2^{30}\) cap at .005 seconds per actual
pair. Compare charging all packets with stopping on the
first odd one. Use the [signed divisor estimate](prime_norm_budget.md)
to bound the number of raw events, including after revealing
eleven million low anchor bits. Check the exact short-divisor
count against every positive representation through the
first 2,048 degrees. Require a conditional floor above .50
after cap loss for at least one choice with ten million
seconds left. Compare the number of events to the cost
of listing the transformed inputs. Adapt the average over
odd dilations to a slope constrained modulo the field order.
Check the divisor second-moment exponents and the residual
order after truncation. Test every dilation in reduced
panels, with low-key occupancy and the truncated high block.

A preliminary arithmetic screen at .955 mean gives only
about 9.87 million remaining seconds for six packets at the
full \(2^{30}\) cap. Retain that comparison. Also test
\(10^9,\ 9\cdot10^8,\ 8\cdot10^8\) events, charging the
whole cap each time. Check the least of those four caps
that passes for each packet count. Use rational thresholds.

## Results

The period-64 filter takes **33** full shifts at the old
912-read allowance. A different sampler removes both
endpoint corrections and the entire row mask from the
coefficient. It asks for at most **four 26-bit answers**
on a path, one for each independent packet of 33,553,408
candidate labels. The probability calculation gives a
conditional .50888450 lower bound. It needs Dirichlet GRH,
zero prior exclusions, reliable extraction of those answers
and the specified proof and execution budget. No extraction
method has been shown to meet that budget.

### The original Euler endpoints

Write \(A(z)=\sum_S a_S z^S\), where
\[
 a_S=[x^{4S+1}]\prod_{j\ge1}(1+x^j)^7
\]
over the binary field. It is the parity of the positive
representations of \(96S+31\) by \(4x^2+3y^2\), or
equivalently the coefficient of the product with exponents
\[
 f(u)=u(3u-1)/2,\qquad g(t)=8t^2+3t,\quad u,t\in\mathbb Z .
\]
This uses the [sign and section identity](prime_norm_half_lottery_cut.md).
Unselected terms of this infinite series matter when
forming prefixes.

For now keep the original \(E,F\) and TF25 conditions of
the [period sampler](prime_norm_half_lottery_period.md).
Write \(L=64,\ m=2^b,\ b=18,\ n=Lm\). For a group \(j\)
and low address \(y\), let
\[
 r=4y+(j\mathbin{\rm xor}c_y),\qquad
 H_r=E+(n-L+r)F,\qquad T=z^{LF}.
\]
Apply the linear functional
\([z^{H_r}]+[z^{H_r-nF}]\) to the following series.

| Query on that residue | Series |
|---|---|
| Parity | \(A/(1+T)\) |
| Bit \(k\) of turn \(s\), starting at zero | \(A/((1+T)(1+T^{2^k}))\) |

The latter denominator has inverse coefficients
\(1+\lfloor j/2^k\rfloor\bmod2\) at \(T^j\). For \(s\)
in the window the backward turn is \(j=m-1-s\), with
all \(b\) bits complemented. Earlier turns cancel since
\(2^{k+1}\mid m\). The four \(y\) bits just restrict
the parity sum. In the original Euler variable replace
\(E,F\) by \(4E+1,4F\). Both endpoints share the same
section through the full two-part of the stride. The
second endpoint is positive in the original geometry,
where \(E/F\) is about \(49n/32\).

After clearing both endpoints the high bit masks are
\[
 C_k=\frac{1+T^m}{(1+T)(1+T^{2^k})}
      =(1+T)^{m-1-2^k}.
\]
Obtain \(A C_{b-1}\) by \(b-1\) binary shifts and XORs.
Two reads per residue at offsets \(0,m/2\) from the
upper endpoint give its top bit and parity. Descend by
\(C_{k-1}=C_k(1+T^{2^{k-1}})\), stopping at \(C_1\).
Use a second read there, shifted back one turn, to get
\(C_0\) by XOR. This costs \(2b-3=33\) shifts and
\(b+1=19\) reads per retained residue. The 48 residues
share every shift. The first two group parities alone
use 17 shifts and 64 reads. Keeping that state leaves
16 shifts to finish an address. For the original circular
orientation the masks have an extra monomial per bit,
absorbed in the read index. These count full tape operations.
With the selected coefficients already available as a
stream, XOR reduction of the 12,582,912 marked-or-blank
positions avoids those tape shifts entirely.

A prime-researcher proposed a fixed permutation
\(i=s+m(4y+x)\). The group probabilities are unchanged
since the old pair bounds are uniform in the gap. All
groups now share at most 65 boundary positions
\(E+(jm-1)F,\ 0\le j\le64\). Use \(T=z^F\) above and
difference adjacent boundaries to get each block. A
shorter denominator still requires the first boundary.

For the original ordering, take the common binary section
through the two-part of \(F\), then six more binary digits
and another \(0\le l\le b\). The remaining odd stride
permutes the \(64\cdot2^l\) residue indices. At each
depth normalize the finite endpoint by its quotient shift
as in [the section identity](prime_norm_half_lottery_sections.md).
Each of the three groups uses \(16\cdot2^l\) distinct
residues, disjoint across groups. In one group the parity,
four \(y\) bits and \(l\) exposed bits of \(s\) are the
independent affine coordinate functions on the exposed
addresses. All unexposed bits give nonzero rational
multiples of the constant direction, by summing the
remaining upper turns with their own bit restrictions.
This supplies the missing default parity direction until
the last bit. By the rational independence of the underlying
Euler sections, the joint dimensions are \(3(5+l)\) for
\(l<18\) and 68 at the end. At \(l=0\) the two parity
answers occupy two directions among 32 distinct sections.
Excluding the fourth group saves 16 of 64 initial residue
classes. Rank does not price a scalar read.

### Independent power-of-two rows

Start afresh with \(X=2^H,\ H=332192840,\ k=H/2\),
\(F=2^{H-40},\ D=2^d,\ d=117521287\). Set \(E_0\)
to the least integer at least \(49F/64\) with
\(96E_0+31=D-1\bmod2D\). The row has labels
\[
 N_i=96(E+iF)+31,\qquad E=E_0+(D/16)a,
 \qquad 0\le a<K=2^{H-40-d}.
\]
Draw \(a\) uniformly, independently per row. The range
of \(E\) is inside \([49F/64,54F/64)\), and the step in
the label is \(6D\). Keep the units at two and three alone.
Every label is seven modulo 24 and a unit at this step.
For all widths through 22 the labels are between \(X/2^{34}\)
and \(X/2^{10}\). The lower endpoint of the actual range
exceeds \(9X/2^{37}>10^{99999999}\) by the
[directed digit comparison](prime_norm_half_lottery_linear.md).
At every slot the number of eligible prime anchors exceeds
\(2^{214671486}\) under Dirichlet GRH.

For \(n=2^w\) slots, take the section of \(A\) at residue
\(E\) modulo \(F\). Only indices zero through \(n-1\)
enter. Equivalently write \(B=A\bmod z^{nF}\). In
\((1+Z)^{F-1-E}B(1+Z)\), read the coefficients at
\(F-1\) and \(F-1+2^j F\) for \(0\le j<w\).
Lucas gives the parity and XOR of the natural addresses.
Terms with low digits other than \(F-1\) contribute
nothing. Multiplying independently clipped unaries instead
can introduce another turn. In that rectangle XORing each
read with the read \(nF\) higher removes the spill, since
the matched turns belong to \([0,2n)\).

For the density calculations define
\[
 p_-=1.30288\cdot10^{-8},\quad p_+=1.30289\cdot10^{-8},
 \quad e=1.259\cdot10^{-9},\quad c=3.643\cdot10^{-15}.
\]
The first two bracket every slot's prime probability by
the [two-endpoint GRH estimate](quadratic_line_radius_strip_grh.md),
using \(3/(H\log 2)\) and \(3/((H-34)\log2)\) with
absolute error below \(2^{-200}\). A composite ordinary
mark requires \(pf^2\) with \((f,6)=1,\ f>1\). For
\(f\le 2^{128}\) divide both endpoints by \(f^2\) and
use the corresponding unit class. The logarithm is at least
\((H-290)\log2\) and the sum of \(1/f^2\) is at most
\(\pi^2/9-1\). Beyond the cut, sum \(K/f^2+1\) up to
\(2^k\). The long tail per slot is below \(2^{-127}\).
The endpoint errors plus tail fit \(2^{-126}\). This
gives the upper \(e\) including all cofactor sizes.

The upper \(c\) holds **on average over ordered distinct
slots**. Apply the [two-root large sieve](prime_norm_prefix_message.md)
at \(Z=2^{107335500}\). At a prime \(p\ge5\) dividing
the gap \(h\), retain one forbidden root. The harmonic
sum over \(uv\le Z\) restricted by \((u,6)=(v,6h)=1\)
gives the upper
\[
  \frac{18(1+Z^2/K)}{\log^2 Z}
  \prod_{p\mid h,\ p\ge5}\frac p{p-1}.
\]
The product expands over squarefree divisors \(s\) of
\(h\) coprime to six with coefficients \(1/\varphi(s)\).
The fraction of distinct ordered positions equal modulo
\(s\) is at most \(1/s\), by balanced occupancy. Thus the
average multiplier is at most
\(\prod_{p\ge5}(1+1/(p(p-1)))<1.12\).

For a prime and a different composite mark impose the
second label's divisibility by \(f^2\) first. The anchor
interval has at least \(2^{214671256}\) surviving terms
at step \(f^2\) in \(a\). Sieve the first label and
the divided second. Away from \(6fh\) there are two
roots. At a prime of \(fh\) outside six, the second
form supplies at least one. Apply the same argument
with \(fh\) in place of \(h\). The extra multiplier is
bounded after summation by
\[
 \sum_{\substack{f>1\\(f,6)=1}}\frac1{f^2}
             \prod_{p\mid f}\frac p{p-1}
 =\prod_{p\ge5}\left(1+\frac{p}{(p-1)(p^2-1)}\right)-1
 <.124 .
\]
Both products were bounded by the primes through 97
and integer tails from 100, using \(e^x\le1/(1-x)\).
The factor \(1+2^{-190}\) used in the pair calculation
absorbs both the shortened-interval rounding and sieve
overhead. Write \(Z_p,L\) for prime and false-mark counts,
\(\mu=np_-,\ \nu=n(n-1)c,\ \epsilon=ne\).
Then
\[
 \Pr(Z_p=1,L=0)\ge g=\mu-1.124\nu-n2^{-127},
 \quad
 \Pr(\text{odd and not clean singleton})\le b_*=\epsilon+\nu/6 .
\]
The first follows from \(1_{z=1}\ge z(2-z)\) and the
mixed bound. The second requires an extra or at least
three primes.

### Finding one address

In a packet test the parity of the ordinary marks. If
it is odd, either take the XOR address directly or first
bisect the rows by their ordinary parity. Always credit
only clean singletons of the selected unit. For a fixed
packet with future success bound \(0\le t\le3/4\),
the pointwise payoff is at least
\[
         t+(1-t)Z_p(2-Z_p)-L .
\]
Indeed it is \(t\) on an empty packet and one on a
clean singleton. Without extras the right side is \(t\)
on two primes and nonpositive from three on. Any extra
costs at most one. With \(m\) independent rows per packet
replace \(\mu-\nu\) by
\(a=m(\mu-\nu)-m(m-1)(np_+)^2\) and \(\epsilon\)
by \(m\epsilon\). From zero, iterate \(t\mapsto
(1-a)t+a-m\epsilon\) through the first crossing. At
\(2^{26}\) slots, the width-16 groups of 64 give .50422516
after charges in 38 bits. The single-row width-17 and
width-18 plans give .51044590 and .49586746. The width
and batch grid had 227 passing choices. Among powers
of two the fewest rows were 128. The 39-bit version
at that count used 16 groups of eight at width 20.

Now use disjoint packets of \(m/2,m/4,\ldots,1\) rows
where \(m\) is a power of two. On the first odd one use
parity bisection to select an odd row. Conditional on
that row's parity, the other row flags convey no further
information about its quality, by independence of the
anchors. For actual odd probability \(\theta\le1/2\)
the chance of reaching some odd row is
\[
 G_m(\theta)=1-\prod_{j=1,2,4,\ldots,m/2}
     \frac{1+(1-2\theta)^j}{2}
 =1-\frac{1-(1-2\theta)^m}{2m\theta}.
\]
This is increasing and concave since the miss probability
is the mean of the first \(m\) powers of \(1-2\theta\).
An unqueried last row on failure changes \(G_m\) to
\(\Omega=1-(1-\theta)(1-G_m)\), also increasing and
concave. In this case always try its XOR, even without
knowing that it is odd. Given actual clean probability
\(x\) and bad odd probability \(y\), the score is at least
\(x\Omega(x+y)/(x+y)\). This increases in \(x\) and
decreases in \(y\) by concavity. Use \(x=g,y=b_*\).
Each prefix of the schedule and its row bisection use
at most \(\log_2 m\) replies in total.

At width 15 and \(m=2048\) this gives **.50101773** after
charges on 26 replies, or .50082874 without the final
row. At width 16 the corresponding 26-reply floor falls
to .49776340. A fixed list of \(2^{25}\) positions has
mean below .438 under this unguarded law.

An alternative 27-bit schedule takes \(m=128,w=20\)
without the default. Write \(a=\mu-\nu\) and
\(T=np_++\epsilon\). If \(b=\Pr(Z_p\ge3)\), then
\(x\ge a+3b-\epsilon,\ y\le b+\epsilon\).
For \(\theta\le a\) use \(x\ge a-\epsilon\) and the
decreasing ratio \(G_m(\theta)/\theta\). Above \(a\)
use \(x/\theta\ge3/4+(a/4-\epsilon)/\theta\).
The chord of \(G_m\) on \([a,T]\) has slope 21.73938,
greater than \((a/4-\epsilon)G_m(a)/(a(a-\epsilon))\).
The product of the chord and this last quality bound
is increasing. Differentiating gives its smallest
possible derivative at \(a\) if the intercept is
nonnegative, and a positive derivative otherwise.
The resulting floor \((1-\epsilon/a)G_m(a)\) less
the charges is **.54083052**. This uses 127 starts
and one 20-bit address XOR.

### Excluding both ends of the rectangle exactly

Use length \(n=32767\), \(d=110731001,\ D=2^d\),
\(F=2^{H-v}\) with \(55\le v\le59\), and
\(E_*=49\cdot2^{H-46}=hF\). Restrict \(E\) to
\([E_*,E_*+F/4)\). Use the **same** two unary lists
through \(I=E_*+(n-1)F+F/4-1\) on every draw.
The desired pairs all fit and every pair satisfying
\(S=f(u)+g(t)=E+jF\) has
\[
                    -h\le j\le h+2n-2 .
\]
There are \(b_0=2h+n-1\) unwanted turns outside
\(0\le j<n\). Assign in increasing order one distinct
prime \(p_j=2\bmod3,\ 2^{24}<p_j\le2^a\) per such
turn. The [modulus-three count](prime_norm_half_lottery_moves.md)
under GRH guarantees at least 315,561 primes at \(a=25\)
and 1,180,627 at \(a=26\). The former bound is insufficient
at \(v=58,59\). Use 26 for the last two.

Set \(G=\prod p_j^2,\ M=6DG,\ C=M/96=2^{d-4}G\).
Take the least degree \(E_0\ge E_*\) giving the earlier
two-adic condition and
\[
           96E_0+31=p_j-96Fj\bmod p_j^2
\]
at every guard. CRT gives one class modulo \(C\).
For \(E=E_0+Ca\), each unwanted label has exact
valuation one at its inert prime. There are no solutions
of the norm equation there, even in a partial rectangle.
Every core label is a unit because \(p_j\) exceeds all
core-to-guard distances. The support of the sieve step
is two, three and the assigned primes. Smaller odd
primes can still divide a candidate.

The independent version takes \(a\) uniform in a word
of \(H-d-2a_* b_0-v+2\) bits where \(a_*\) denotes the
upper prime bit bound. This ensures \(CK<F/4\) for the
number \(K\) of starts, including the original rounding.
The multiplier on the marginal rate and extra bound is
\[
       1+b_0/2^{a_*}\le V=\prod_j p_j/(p_j-1)
                       \le (1-b_0/2^{24})^{-1}.
\]
Use the preceding pair bound with \(V^2\) and a new
sieve exponent \(\lfloor(\log_2 K-257)/2\rfloor-110\),
including after conditioning on a square cofactor.
A contributing cofactor is coprime to \(M\). The same
mixed bound holds. Divide the interval for \(V\) into
64 equal parts, taking the lower and upper endpoints
conservatively on each part.

| \(v\) | Guard bits up to | Guards | Independent word bits | 26-answer floor |
|---:|---:|---:|---:|---:|
| 55 | 25 | 82,942 | 217,314,686 | .50175218 |
| 56 | 25 | 133,118 | 214,805,885 | .50207337 |
| 57 | 25 | 233,470 | 209,788,284 | .50270451 |
| 58 | 26 | 434,174 | 198,884,735 | .50216871 |
| 59 | 26 | 835,582 | 178,011,518 | .50275128 |

Here a 15-bit field element replaces the address XOR.
For a primitive element \(\beta\) of order 32767, set
\(\xi=\beta^{F^{-1}\bmod32767}\). In the binary and
field components separately, take \(Y=1+Z,\ Z^F=0\).
For the field, take
\[
 [Z^{F-1}]\xi^{-E}Y^{F-1-E}
    \left(\sum_f \xi^fY^f\right)\left(\sum_g \xi^gY^g\right).
\]
The binary component uses unit weights. Lucas selects
exactly \(S=E\bmod F\), and the guards leave a weight
\(\beta^j\) on slot \(j\). The full exponent goes into
the field weight before cyclic reduction. Slot 32767
would imitate zero. Both common products can be reused
across independent starts, at the price of evaluating
the translated coefficients.

### One coefficient for a packet of progressions

Keep \(v=59,\ h=401408\) and all 835,582 guards. Write
\(B=2^{d-4}\), so \(C=BG\), and take a field of degree
\(q=22,23,24,25\), \(P=2^q-1,\ R=2^{q-15}\).
In each packet use independent uniform
\(0\le a<K=2^{178011516}\) and \(0\le b<J=K/2^{2q-14}\).
Take
\[
 \begin{aligned}
 &C\lambda_0=nF\bmod P,\qquad
          0<\lambda_0<2P,\quad\lambda_0\text{ odd},\\
 &\lambda=\lambda_0+2Pb,\qquad E=E_0+Ca,\qquad
 E_r=E+C\lambda r,\quad 0\le r<R .
 \end{aligned}
\]
All prime divisors of \(P\) are below \(2^{24}\), so
\(C\) is invertible modulo \(P\). The odd lift is unique.
The full inequality \(2PRJ<K\) gives
\(E_r-E_*<2CK<F/8\) using \(G<2^{52\cdot835582}\).
Every slot \(96(E_r+iF)+31\) is distinct within the
packet and lies between \(9X/2^{37}\) and \(X/2^{33}\),
giving exactly 100 million digits. Distinct independent
packets can overlap. At fixed slope, each slot has more
than \(2^{178011489}\) proof-eligible prime anchors
under Dirichlet GRH. This uses the same marginal and
distance estimates as before.

The following contraction was proposed by a prime-researcher.
Use the direct product of the binary field and the field
of size \(2^q\), with
\(\tau=(1,\beta^{F^{-1}\bmod P})\) for primitive \(\beta\).
Put \(c=-(G\lambda)^{-1}\bmod F\) and \(Y=1+Z\).
The complete reply is
\[
 \boxed{
 [Z^{F-1-(R-1)B}]\,
 \tau^{-E}Y^{F-1-cE}
 \left(\sum_f \tau^fY^{cf}\right)
 \left(\sum_g \tau^gY^{cg}\right).}                          \tag{1}
\]
To verify it, start at order \(F-1\) and sum the translates
by \(Y^{-cC\lambda r}=Y^{Br}\). Their sum is
\(Z^{B(R-1)}\) since \(B,R\) are powers of two.
Lucas imposes \(S=E_r\bmod F\) and the guards leave
only \(S=E_r+iF\) for a core slot. Its weight is
\((1,\beta^{nr+i})\). The \(Rn\le P\) possible exponents
are distinct. Thus a singleton gives a rank which can
be recovered by [baby and giant steps](theta_decode.py)
and divided by \(n\). Check the field value, rank range
and the actual candidate. Stop on the first odd packet,
with at most one proof attempt. For the field-only
variant stop on the first nonzero field answer. A sum
of many tags can imitate a singleton. The estimates
credit only a clean one.

### Cross-row probability and prices

For any two rows \(r<s\), freeze \(z=a+\lambda r\).
Fewer than \(2K\) values occur. The allowed \(b\)'s
form an interval. At fixed \(z\) the first label at
column \(i\) is fixed, and each second label at column
\(j\) runs at step \(Q=2PM(s-r)\). The nonunit classes
give no primes, since all prime divisors of \(Q\)
are too small. Let \(L\) be the radical on primes
above three of \(P(s-r)\). These extra primes are
disjoint from the support of \(M\). Since the column
step \(96F\) is a unit at \(L\), at most
\(n\varphi(L)/L+2^{\omega(L)}\) columns give unit
classes by inclusion-exclusion. Summing over the second
column cancels the factor \(L/\varphi(L)\) up to
\[
 \delta_q=\frac1n\max_{1\le h'<R}
                  2^{\omega(L)}L/\varphi(L),\qquad
 L=\operatorname{rad}_{>3}(Ph').
\]
Regroup the main terms by slope to apply the marginal
upper on the first label. The endpoint error per
averaged pair is at most \(2^{k+30}/J<2^{-200}\).
This argument uses the **additive** large sieve for
within-row pairs, with overhead \(1+Z^2/K\), and the
GRH count for different rows. No independence within
a packet enters either estimate.

Use \(V_-,V_+\) from the undivided guard interval,
\(Z=2^{89005648}\) and \(n=32767\). With only prime
pairs needed within a row, the bounds per packet are
\[
 \begin{aligned}
 \mu&=Rn p_- V_-,\qquad \epsilon=Rn e V_+,\\
 \nu&= Rn(n-1)\frac{18(1+2^{-190})1.12 V_+^2}{\log^2 Z}
       +R(R-1)n^2\big((p_+V_+)^2(1+\delta_q)+2^{-200}\big).
 \end{aligned}
\]
Use \(a_*=\mu-\nu\) in the previous continuation
inequality. For a field-only stop, additionally subtract
\(t Z_p(Z_p-1)/2\) pointwise to cover stopping on two.
Thus the exact lower recursion starts at zero and uses
\[
        t\longmapsto a_*-\epsilon+(1-a_*-\eta)t,
 \qquad
 \eta=0\text{ for parity},\quad \eta=\nu/2\text{ otherwise}.
\]
Deduct .002002 for execution and \(2^{-60}\) for distance
once. All continuation bounds used are below .75.

| Field bits | Rows | \(n\delta_q\) upper | Packets with parity | Floor | Packets field-only | Floor |
|---:|---:|---:|---:|---:|---:|---:|
| 22 | 128 | 49.415 | 16 | .50520976 | 17 | .51729883 |
| 23 | 256 | 23.841 | 9 | .52507080 | 9 | .51092178 |
| 24 | 512 | 250.518 | 5 | .51168355 | 6 | .53278745 |
| 25 | 1,024 | 106.325 | 4 | .50888450 | 7 | .50514348 |

The registered ten 256-row packets give .55928692 with
parity and .54269851 without it. At width 25 the maximum
excess occurs at gap 385. The lower mean is .4426037914,
the within-row and cross-row second moment bounds are
.0064496874 and .2121512167, and the extra debit per
packet is below .0444579497.

Use the [trace-four proof and independent signed
replay](prime_cube_certificate.md). For \(N=Dc'-1\)
the cofactor \(c'\) is odd and uniform on the odd classes
modulo \(D\) at each fixed slope and position. Require
distance at least \(2^{H-2d}\) from \(D\mathbb Z\).
As \(3d-H=163\), even \(2^{29}\) labels cost less than
\(2^{-60}\) in total. The certificate works for all
eligible primes seven modulo 24 regardless of the
residue at five. Budget \(2b'+z'\) squares and
\(4b'+z'+2\) linear steps per path, \(z'=d-2\).
The independent-row prices use \(b'=H-d-1\). All affine
packets fit \(b'=H-d-34\), giving **553,654,609 squares
and 996,578,221 linear steps per path**.

On the inherited pilot model use .0066899224 T4 seconds
per square, zero to .001 per linear step, a 365-day year,
75 days reserve, 10,800 seconds setup, 16–80 seconds
per 41,524,201 input bytes rounded up and .001 per
prepared position, packed visit and output bit. The
independent plans cache all row parities, charging two
more actions per row and a further row of address visits.
The joint plans charge a full packed visit to every
position in every budgeted packet.

| Plan | Input bytes | Positions | Remaining seconds |
|---|---:|---:|---:|
| Independent binary, 127 starts | 3,407,910,269 | 133,169,152 | 15,501,871–17,459,538 |
| Independent binary, 2,048 starts | 54,955,907,328 | 67,108,864 | 15,535,691–17,572,808 |
| Independent guards at 59 | 45,570,948,608 | 67,106,816 | 15,422,182–17,485,575 |
| Five 25-bit joint answers | 222,514,374 | 83,883,520 | 15,476,034–17,469,534 |
| Four 26-bit joint answers | 178,011,498 | 134,213,632 | 15,375,460–17,368,890 |

These budgets must cover obtaining and checking the
guard primes, CRT, constructing labels, field and inverse
work, coefficient extraction, memory, decoding, handoffs
and retries. The timings of the required coefficients
and of sustained verification on these inputs are unknown.

### Actual hits and the cost of expanding the factors

For a fixed slope, row and column the mean number of
positive representations over the uniform anchor is
\[
 \frac{\pi}{2\sqrt3}\prod_j(1+1/p_j)
     \quad\text{to within }2^{-900000}.
\]
Indeed use the [short signed divisor count](prime_norm_budget.md)
on this unit progression. The two contributes \(3/2\)
in the character product, the three contributes one
and each guard is inert. Even after fixing eleven million
low anchor bits the step has the same prime support and
the length is \(2^{167011516}\). The divisor rounding
error is at most \(2^k\) divided by that length. The
character tail is below \(2^{835585}/2^{k-17}\).
Using \(355/113\) above pi and 1.73205 below \(\sqrt3\)
gives a mean below .955. All ordinary matches in the
guarded rectangle are included. No independence of
the individual representations is used.

In the degree-25 plan one ideal packet stops on odd
parity with probability at least \(g=a_*-\epsilon\).
The next packet has fresh independent anchor and slope.
For at most \(m\) packets the mean number attempted is
at most \((1-(1-g)^m)/g\). Multiply by \(.955 Rn\)
for a bound on the expected number of pairs through
the stopping time. This multiplies the unconditional
next-packet mean by the chance of reaching the packet.
It does not assume that a packet's own cost is independent
of its result. Apply Markov to this ideal prefix, then
couple the capped execution to it until overflow.

| Packets | Attempts upper | Net at \(2^{30}\) reports | Least passing cap tested | Net at that cap | Remaining seconds |
|---:|---:|---:|---:|---:|---:|
| 4 | 3.046 | .41798655 | — | — | — |
| 5 | 3.500 | .46956886 | — | — | — |
| 6 | 3.871 | .50899540 | 1,000,000,000 | .50047710 | 10,241,074–12,234,643 |
| 7 | 4.176 | .53909704 | 900,000,000 | .51504000 | 10,673,881–12,667,518 |
| 8 | 4.427 | .56205113 | 800,000,000 | .51685424 | 11,106,690–13,100,394 |

Charging all eight packets in the mean would give only
.45539461 at \(2^{30}\). At six the original cap leaves
9,872,364 seconds at the slow prices, below the ten-million
screen. All passing caps in the last columns charge the
entire cap at a hypothetical .005 seconds per report and
keep the original preparation and slot fees. Finding all
those events or certifying overflow still needs a price.

**Full transformed list cost.** Consider degree 25 and let
\(U=2^k\). Each unary has more than \(2^{k-24}\) terms
and fewer than \(U\), by the real cut. The low degrees are
distinct modulo \(U\) on each side since
\[
 2(f(u)-f(v))=(u-v)(3(u+v)-1),\qquad
 g(t)-g(s)=(t-s)(8(t+s)+3).
\]
The first two factors have opposite parity and are too
short for \(2U\) to divide the nonzero even factor. The
second quotient is odd. Translation and odd dilation
preserve distinct low keys.

Fix the full inverse \(c\) in (1). Split its translated
cyclic exponents at \(U\). Two different terms sharing
a high block require a degree difference \(t\) with
\[
 0<|t|<2^{20}F,\qquad
 t=-G\lambda r\bmod F,\qquad 0<|r|<U .
\]
A given difference has at most \(8\tau_{\rm div}(|t|)\)
ordered realizations by the two factorizations above,
where \(\tau_{\rm div}\) denotes the divisor function.
Repeat the [inverse-dilation count](prime_norm_half_lottery_hasse.md)
with \(m=\lambda r,\ W=2PJU\). A nonzero signed \(m\)
has at most \(\tau_{\rm div}(|m|)\) such decompositions.
The congruence allows at most \(2^{21}\) values of \(t\)
per \(m\) and \(3W/F\) values of \(m\) per \(t\).
The squared divisor sums on the relation are bounded
by \(2^{22}W2^{84}\) on the \(m\) side and
\(2^{23}W2^{84}\) on the \(t\) side. This uses
\(\tau_{\rm div}^2\le d_4\) and \(1+\log W<2^{28}\).
By Cauchy–Schwarz the total is below \(2^{110}W\).
Divide by \(J\) and add the diagonal to get fewer than
\(2^{137}U\) pairs in expectation, uniformly over shifts.

Except on probability below \(2^{-66}\) over both sides
and eight draws, each pair count is at most \(2^{207}U\).
Hence each side occupies more than \(2^{k-255}\) high
blocks by Cauchy–Schwarz. Each such block survives Taylor
substitution at one. Its own source term survives on a
unique low key, and the low Pascal transform is invertible.
Only the final block can be clipped by \(B(R-1)<U\).
Thus expanding either transformed factor through the
requested order still needs over **\(2^{166096164}\)**
nonzero entries, even for the parity component. At one
bit per entry and 320 decimal GB/s this takes over
\(2^{166096097}\) years. This restricted bound applies
to listing one full side. The selection probability
does not rely on the occupancy event.

### Reproduction and interpretation

Run [the arithmetic replay](prime_norm_half_lottery_euler.py)
in the [offline environment](prime_norm_half_mix.md) with
Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.
Two prime-researchers independently audited the mask
contractions, the guard interval, the prime and mixed
bounds, the stopping formula and the occupancy estimate.
The additive large sieve supplies the stated overhead.
Even the separate Selberg-square endpoint estimate at
the affine sieve level fits within the margin from
1.11990949 to 1.12 in the mean gap multiplier.

* The Euler product, signed unaries and positive counts
  agreed on 52,001 degrees. All 7,920 residue tests, 810
  grouped words, 540 rank checks and 1,088 long masks
  passed. Omitting the lower correction changed 6,052
  residue words and the wrong orientation changed 3,952.
* The binary grids had 3,120 slot checks with repeats,
  including 687 prime occurrences, 148 composite marks
  and 491 accepted distance tests. Omitting the triangular
  cut changed 161 words. Dropping the top bit changed 95.
  All 3,072 explicit factorizations failed the distance
  test as required. The harmonic and local controls
  covered 511 gaps and 11,776 local tests.
* The guard checks covered 462 local assignments, 422
  Taylor coefficients and 16 integrated small guarded
  cases. All 32,767 singleton tags were distinct. Omitting
  guards changed 111 field sums. The 96 affine products
  included 1,268 extra turns to test the identity before
  exclusion. Wrong sign, order and weight caused 73, 77
  and 35 failures. The 54 frozen panels matched on 496
  prime pairs with 378 nonunit second classes. The support
  test checked 8,438 blocks in 1,792 panels.
* No miniature rate is extrapolated. The [direct search
  projection](prime_near_precision.md) is still **139,017
  to 159,354 years at 50%** on one M4 thread and one T4
  assuming pilot prices and independent final survivors.
  This study has no physical coefficient timing or
  qualifying prime.
