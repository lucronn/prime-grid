# Several short affine reads inside an odd block

## Protocol before the checks · December 21, 2026

On the [ordinary circle panel](gfn_theta_line_circle_project.md)
substitute several variable-width digits for the
single five-bit terminal moment. Descend by contiguous
unweighted parity to a block of \(2^b\) positions.
Read a low digit of r bits by summing the zero-based
local index times its ordinary count modulo \(2^r\).
Continue on that residue, in progression order. Also
try high digits first, using constant weights on
subblocks. The aim is **at most 17** sequential
calls including parity and moments, keeping 23 output
bits and the same modeled threshold .500087571661
at nominal and .99 density under the .34 concentration
condition. Measure costs against 23 parity calls and
18 parity plus a single five-bit word. Charge every
visited rank with a nonzero weight, setup, proof,
independent replay and the ordinary square risk. Price
each precision and stride separately.

Test the integer compositions for b from two through
14 using digit widths two through seven, and add a
one-bit digit inside the terminal descent as a control.
Use the ordered prime-companion bounds at the largest
effective bit count on their shared prefix. Compare to
a union over all steps and to a smaller search by
hand. A two-bit first moment with thousands of slots
may be affordable in risk because only primes and
split semiprimes can affect it. Check the joint count
by direct enumeration of ordered addresses in small
blocks. Exhaust small count patterns, retain an unseen
width for transfer, include two-prime cancellations,
a prime at address zero and several simultaneous
contaminants. Verify literal counts on small, disjoint
progressions against division. Reject any discrepancy
within the promises. Aim at one low-priority M4 CPU
second without cloud, GPU, physical labels or fitting.

### Refinement after the digit pilot

The floating digit recurrence gave a first pass at
16 calls with digits \(2,2,3,4\), and a miss at 15.
For 15 try an extra output bit in the last moment.
Give each positive odd-even representation \(x^2+y^2\)
the sign \((-1)^{y/4}\). Check whether conjugating
a Gaussian factor cancels the whole contribution
whenever any split prime is five modulo eight. Accept
a prime address up to sign by using nine bits on
256 ranks. Try 13 parity queries, two ordinary bits
on the remaining 1,024 ranks, then the nine signed
bits on a single residue of length 256. Include a
direct signed read on twice that many ranks and a
contiguous alternative.

Before the rational check predict that the reciprocal
Euler product over primes one modulo eight between
the physical wheel and the mixed sieve limit is below
50. Use an enlarged range starting at \(2^{16}\),
the product of the three real nonprincipal characters
at modulus eight, and a small explicit L-series check.
Reject the score if the bound including rounding
does not suffice. Compare both signs on literal norms
one modulo eight, including unseen larger norms, an
inert square, two different split signatures, and
every physical local address. Keep the cost of the
extra bit explicit.

## Ordinary digits on nested progressions

Use the [25-bit wheel and 112M shift](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
with \(n=2^{23}\) slots and over \(2^{171700000}\)
uniform starts. A slot satisfies \(N=1\bmod8\)
and \(N=2\bmod3\). Keep the ordinary count
\(A(N)=\#\{(x,y)>0:x^2+y^2=N,\ x\text{ odd},\
y\text{ even}\}\). Deduct .000291 for any nonsquarefree
positive count on the whole panel, as [previously
bounded](gfn_theta_line_circle_project.md#a-single-ordinary-circle).
Else the count is zero or \(2^{\omega(N)-1}\) with
all prime divisors one modulo four. Parity identifies
the primes.

Stop the [adaptive parity descent](gfn_theta_line_circle_project.md#selection-costs-and-evidence)
at blocks of width \(2^b\). With \(23-b\) queries
this visits at most \(n-2^b\) positions. If any group
on the all-even path is odd, the chosen block contains
a prime. In that block let \(j=0,\ldots,w-1\) denote
the current local addresses. For a digit of width r
put \(d=2^r,\ h=w/d\). Read
\[
        V=\sum_j j A(N_j)\pmod d.
\]
Retain the h ranks congruent to V modulo d and
renumber them in order. Their spacing is now d times
the old spacing. A contiguous alternative takes
\(\lfloor j/h\rfloor\) as tag and retains the
corresponding subblock. The two orientations permute
the address digits and have identical error bounds.
Either has \(w-h\) nonzero weights, telescoping
to \(2^b-1\) for the complete decode. Charging all
intervening zeros separately may change the cost.

### The shared prefix of a prime and a companion

For a prime i in the terminal block and distinct
companion j, follow the path prescribed by i through
their first unequal digit inclusive. At each digit
let a be the tag of j. An address with \(a=0\)
cannot contribute. Otherwise a nonzero contribution
requires \(\omega(N_j)\le r-v_2(a)\). Thus charge
the maximum k of these thresholds for this pair,
or zero if none are positive. Every two primes
are charged in at least one orientation because
their first unequal digit has a nonzero tag in
at least one direction. With no charged pair in
a prime-bearing block every reply gives the right
digit by induction.

Write \(K_0=0\) and use the [conditioned pair factors](gfn_theta_line_circle_project.md#conditioning-on-the-small-split-divisors)
\(K_1,\ldots,K_7\) rounded up to multiples of
\(10^{-9}\). Let \(P_t(w)\) count ordered pairs of
distinct addresses with \(k\ge t\). For
\(s=\min(d,2^{t-1})\) there are s tags that are
safe at this digit for threshold t, including zero.
Exactly h choices of j have each such tag. Hence
\[
 P_t(1)=0,\qquad
 P_t(w)=(d-s)h(w-1)+sP_t(h).
\]
The first term allows every i other than j. In
the second, i and j need the same current digit
to continue. For \(B=85849936,\ D=.0224 B,\
L=1+2^{-128}\), the [mixed sieve](gfn_theta_line_circle_project.md#a-mixed-large-sieve-for-the-same-start)
and the \(n/2^b\) possible blocks give panel loss
at most
\[
   \frac{2Ln}{D^2\,2^b}
       \sum_{t\ge1}(K_t-K_{t-1})P_t(2^b).
\]
Counting all blocks in advance covers adaptivity.
No multiplicity correction is required at read time.

The [checker](gfn_theta_line_circle_local.py) scans
538 schedules of digits two through seven with
\(2\le b\le14\), then 7,935 schedules also allowing
interior or final one-bit digits. A leading one-bit
digit belongs in the parity descent. The best scores
at 15 to 17 calls agree on both grids. These are
minima of this particular loss bound on the tested
grids. The separate column sums the corresponding
loss bounds one digit at a time, before accounting
for overlapping faults.

| Calls | Initial parity | Digit widths | Separate loss upper | Joint loss upper | Nominal lower | .99 lower |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 15 | 11 | 2, 2, 3, 5 | .198555 | .173757 | .417893 | .415073 |
| 16 | 12 | 2, 2, 3, 4 | .087904 | .075809 | .515840 | .513020 |
| 17 | 14 | 2, 3, 4 | .036544 | .032459 | .559191 | .556371 |

## Alternating the sign on an ordinary circle

On this progression \(4\mid y\), since \(x^2\)
is one modulo eight. Use
\[
              S(N)=\sum_{x,y}(-1)^{y/4}
\]
on exactly the positive pairs of A. On squarefree
inputs
\[
 |S(N)|=
 \begin{cases}
     2^{\omega(N)-1} & p=1\bmod8\ \text{for every }p\mid N,\\
     0 &\text{otherwise}.
 \end{cases}
\]
If a prime is three modulo four, even the ordinary
count vanishes. Otherwise choose for each prime
a Gaussian factor \(a+ib\) with a odd and b even.
Choose a conjugate independently at every prime.
The products give all representations up to units,
and the two global conjugate choices give the same
positive pair. Both negation and conjugation preserve
the sign since the imaginary part is divisible by
four. No axis occurs as N is a nonsquare. If the
other factors multiply to \(c+id\) then c is odd.
Flipping the selected factor changes the imaginary
part by \(2bc\), toggling the sign exactly when
\(b=2\bmod4\), or equivalently the chosen prime
is five modulo eight. Such a toggle pairs all choices
with opposite sign. Otherwise all choices agree.
For example 65 has pairs \((1,8),(7,4)\) with
opposite signs. A prime can have either sign, as
17 and 73 illustrate.

At a prime-bearing block of 256 positions read
\[
            R=\sum_{j=0}^{255}j S(N_j)\pmod{512}.
\]
Return \(\min(R,(-R)\bmod512)\), rejecting 256.
When no other nonzero weighted term intervenes this
is the prime address, including at zero. The extra bit
keeps the two signs disjoint between addresses.
Without it addresses one and 255 with opposite signs
can coincide. The sign can be implemented in a
theta product by using
\(\sum_{v>0}(-1)^v q^{16v^2}\)
for the even coordinate. A divisor-only routine for
the unsigned count need not have access to this sign.

### An explicit product bound for the second digit

Put \(X=2^B,\ W=2^{16}\). The required product is
\[
 C=\prod_{\substack{2^{25}<p\le X\\p=1\bmod8}}
                         (1-1/p)^{-1}.
\]
Enlarge the range down to W. The nonprincipal real
characters modulo eight on \(1,3,5,7\) have rows
\((+,-,+,-),(+,-,-,+),(+,+,-,-)\). Write
\(P_\chi(x)=\prod_{p\le x}(1-\chi(p)/p)^{-1}\),
and \(P(x)\) for the unrestricted product including
two. At an odd prime the product of all four local
factors is \((1-1/p)^{-4}\) at one modulo eight,
\((1-1/p^2)^{-2}\) elsewhere. Thus
\[
       C^4\le
       \frac{P(X)\prod_\chi P_\chi(X)}
            {P(W)\prod_\chi P_\chi(W)}.
\]
The product over \(\chi\) here and below uses the three
nonprincipal characters. Compute the reciprocal
denominator starting at \(1/2\), multiplying the
reciprocals of the indicated local products through W
and rounding up at each step in units of \(10^{-12}\).

For an upper endpoint use [Rosser–Schoenfeld Theorem 8](https://doi.org/10.1215/ijm/1255631807)
for \(P(X)\). The other three products need only a
coarse approximation. Each row has interval sums of
absolute value at most two. Then \(L(1,\chi)\) differs
from the sum of \(\chi(k)/k\) through 1024 by at most
\(2/1024\) by partial summation. Add \(512\cdot10^{-12}\)
for integer rounding. All three lower bounds exceed
.6. The [signed prime-power argument](gfn_theta_line_circle_project.md#split-prime-constants-without-a-progression-asymptotic)
gives, for each row,
\[
 \left|\sum_{d\le x}\frac{\chi(d)\Lambda(d)}d\right|
 \le \frac{2\log(3)/3+4}{.6}<8.
\]
Indeed the original sum of \(\chi(n)\log(n)/n\)
is bounded by \(2\log(3)/3\) starting at three,
and replacing the inner harmonic sums costs
\(2\psi(x)/x\le4\).

Partial summation with \(1/\log x\) now bounds
the log-series tail on powers above X by
\(16/\log X\). The series converges, and its sum is
\(\log L(1,\chi)\) by taking the limit from exponents
above one in the Euler product, using partial summation
for the convergent series. Changing the cutoff from
prime powers to prime bases costs at most
\(2/\sqrt X+1/\lfloor\sqrt X\rfloor\).
Thus \(P_\chi(X)\) is at most
\[
 L(1,\chi)\exp\left(\frac{16}{.69314B}+4\cdot2^{-64}\right).
\]
The [rational replay](gfn_theta_line_circle_local.py)
gives **\(C<49\)**. This bound requires just 6,542
small primes and three short reciprocal sums.

## Fifteen sequential calls and prices

After 13 parity queries take the selected 1,024
positions. Read their low two-bit ordinary digit.
Keep the 256 positions in the indicated class, or
use the high-digit alternative with a contiguous
quarter. Apply the signed nine-bit moment to the
remaining 256. Charge the first digit by its
ordinary bound, then charge **any** additional
all-split rank in a prime-bearing quarter, including
one at offset zero. With C bounded by 49 these cost
at most
\[
 \frac{2Ln}{D^2}\frac{1023}{4}(K_1+2K_2)
 <.025667696,\qquad
 \frac{2Ln}{D^2}\,255\cdot49<.056686569 .
\]
If the first digit leaves a choice between multiple
primes, both must be in the selected class or an
ordered error has already been charged. An extra
prime there is included in the second bound.
These debits do not require independence of signs,
primes, or adaptive choices.

For all the above adaptive scores keep the [same
fresh-column and independent terminal model](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies).
Put \(t=np_{25}\) at \(\rho=1,.99\). Assume actual
modeled mean between t and 1.2 and squared all-even
path group means totaling at most .34 times the
squared mean. Equal rates satisfy this since the
group fractions are \(1/2,1/4,\ldots,2^{-q},2^{-q}\),
with q the number of parity replies. Assume no prior
exclusions and charge sampling, execution, gate,
square and pair errors. The net comparison is
\[
 1-\exp(-t+.17t^2)-.0040042001
 -1.2^2/(2^{25}-1)-2^{-127}-.000291-\text{pair loss}.
\]
The resulting floors for **13 parity, two ordinary
bits and nine signed bits** are .509295 nominal and
.506475 at .99. A direct signed terminal on 512
ranks gives only .475234 at .99 by the same 49
bound. The 15-call route uses 24 answer bits, one
more than the ordinary routes.

For price let \(Q,V\) cover the fixed and per-rank
times of a parity call and let \(A_r(w,s)\) be the
whole price of an ordinary r-bit digit on w positions
with stride s in units of the original progression.
Use \(J_r(w,s)\) for a signed digit. Charge generation,
the full wheel, sampling, incidents, retries and handoff
in the [75-day allowance](gfn_theta_line_circle_cofactor.md#price-and-validation),
plus 7,390,834.534344016 seconds each for one proof
and independent replay. Let E cover all excess setup,
validation and other costs. On the low-digit paths
the two reader constraints in seconds are
\[
 \begin{aligned}
 E+13Q+(n-1024)V+A_2(1024,1)+J_9(256,4)
   &\le10295930.931,\\
 E+12Q+(n-2048)V+A_2(2048,1)+A_2(512,4)
   +A_3(128,16)+A_4(16,128)&\le10295930.931.
 \end{aligned}
\]
For high digits use stride one everywhere and charge
the constant-subblock weights on the nonfinal reads.
The 15-call route beats 23 parity calls on these
price ceilings if the two terminal costs together
are below \(10Q+1023V\). Against 18 parity calls and
a five-bit digit the threshold is
\(5Q+992V+A_5(32,1)\). This is 34.78% fewer
sequential calls than 23 (ratio 1.5333) and 21.05%
fewer than 19 (ratio 1.2667). Nonzero tag visits
remain at most \(n-1\). At zero marginal and extra
cost the equal-call allowance is 686,395.395 seconds
for 15 and 643,495.683 seconds for 16. Equal prices
for different precisions, signs and strides are
unverified. **No end-to-end time credit**, 0% and
1.0000× against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
The next test is joint acquisition of the ordinary
and alternating theta coefficients on the same block,
including the cost of retaining y modulo eight.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_local.py
~~~

The 16-call ordinary route has
\(P_t(2048)=(3354865,2408208,141568,15360)\)
through four. For a hand check at digits two and two
the single-digit pair counts 9 and 6 at width four
give \(3\cdot4\cdot15+9=189\) and
\(2\cdot4\cdot15+2\cdot6=132\) at width 16.
The [checker](gfn_theta_line_circle_local.py)
matched 43,520 ordered address pairs in both digit
orders. All 408 clear boards among 12,960 boards
with a prime succeeded. Outside the guarantee 5,018
failed, including 4,284 with multiple entries of two.
Signed and unsigned comparisons used distinct inputs
\(1+H(1+3j)\) at \(H=40,3112,\ 0\le j<128\).
Of 239 squarefree cases all matched, with 38 negative
prime signs and 40 cancellations of a positive
ordinary count. The other 17 went to the square
debit. At \(17\cdot11^2\) a composite has signed
count −1, and at \(17\cdot41\) the absolute value
is two. All 4,096 sign, address and orientation
fixtures at 1,024 positions passed.

The main M4 run took .51 CPU / .56 elapsed seconds,
peak 22,003,712 bytes. Additional literal checks
took .05 CPU / .06 elapsed. Exploratory floating
arithmetic was unmetered. There was no fitted
model, use of sample rates as physical labels,
target-size test, GPU or cloud computation.

An independent review confirmed the sign and product
bounds. A separate generating-product expansion
modulo 512 matched the signed counts at all 4,097
norms \(24h+17,\ 0\le h\le4096\), including 3,740
squarefree cases, 1,179 primes and 807 cancellations.
This small check was additional unmetered arithmetic.
