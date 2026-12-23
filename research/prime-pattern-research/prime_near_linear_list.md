# Can one fixed batch of parity answers locate a prime?

## Protocol · 2026-12-20

Use the same near-square labels, global density lower bound,
zero prior exclusions, public sieve and annual clocks as
in the [adaptive experiment](prime_near_parity_budget.md).
The goal here is to test whether linear aggregation over
the binary field can deliver the same guarantee if all
masks are fixed together before the first answer. Success
means that one of the final proof attempts is on a prime.
The physical cost of computing a batch is separate.

* For \(q\) binary outputs and \(m\) guesses try grouping
  equal columns of the measurement matrix. Under independent
  flags of common rate \(p\), use symmetry to keep at most
  \(m\) possible guesses per group and absorb the rest as
  independent noise. Try to bound success with exactly one
  remaining mark by \(1/(e(1-p))\) and with multiple marks
  by \(2^q m^2p^2/(1-p)\). Require a proof for randomized
  masks, arbitrary multiplicities including zero columns,
  and all-miss proof lists. Test whether 34 bits fail even
  with ten guesses and a free complete TF48 screen. Transfer
  to worst fixed placements by the same inflated-rate
  argument. Contrast with the adaptive and OR controls.
* Verify the inequalities by exact enumeration of all
  multisets of up to six columns for one and two rows,
  including repeated columns. Compare optimal decoders
  on the full and shortened populations by brute force,
  with \(m=1,2,3\) and \(p=1/10,1/3\). Check the joint
  multiple-mark bound per guess. Plant a counterexample
  by omitting the multiplicity allowance or the shortening.
  Check a sparse correlated control separately. Reject
  if any claimed upper bound fails.
* Seek a positive comparison using the binary field
  moments \(x,x^3\) on distinct nonzero group tags,
  recovering one marked group when there are one or two
  marks in distinct groups. Check all singles, pairs and
  triples in a small field, including collisions with a
  repeated group and false output from a triple. Measure
  or bound performance at the lower density and test
  whether treating it as a uniform guarantee at higher
  density is defensible. Use the four TF43 blocks and
  seven-proof budget first. Charge any needed changes
  in setup, verification or sampling and state the gap
  to a working acquisition method. No new prime labels,
  training, GPU, cloud or high-volume sieves.

### Refinements before the replay

A prime-researcher proposed counting the successful
pairs and triples together. Charge a loss in the triple
bound for each syndrome used to cover a pair outside the
column support. Try to exclude 35 bits at TF48. Check
the continuous envelope by its derivative signs on
either side of the four-mark crossover, with a separate
grid control. Verify the combinatorial inequality on all
the shortened toy panels.

For the two-moment decoder use \(2^{19}-1\) nonzero
tags, seven positions per tag, dropping a uniform group
of seven after padding. Verify the interval from the
density floor to mean one half per block by Bernstein
coefficients on two subintervals or finer subdivisions.
Check recovery by an independent sum/product calculation
and check a full finite field as a high-density failure.

For a second construction covering all higher densities,
test the independently proposed 143-bit priority sequence.
Use four TF43 blocks of \(2^{24}\) raw positions and a
total padded cap of 4,800,000. Grow each prefix from \(h\)
to at most \(\lfloor8h/3\rfloor+1\), coding the new
bucket alone with a nonzero group ID per seven positions.
Check the recursion for the largest cap at 142 and
143 bits, all toy subsets for a short prefix and the
minimum over all admissible densities. Charge the full
ordering, scans and a further two hours for final
decoding on both routes. The order and group masks are
independent of all prime answers.

### Additional controls after the fixed replay

Independently check the suggested 37-bit construction
under the comparison prior alone by projecting out one
cubic coordinate in odd degree and comparing exact image
sizes for all nonzero projection directions in degree
three. Test a high-density placement on the 38-bit design
by including each TF43 survivor with probability \(1/64\).
Check a uniform upper bound for all decoders using the
minimum weight of the nonzero character rows, and debit
overlap, a shortage of assigned positions and failure of
the global density requirement. Include the seven slots
discarded on the original clock.

## Results

A fixed batch needs **at least 36 bits** against all
allowed placements, even granting the complete TF48
sieve and ten guesses. In the same independent comparison
prior, 37 bits suffice. With actual sampling and costs,
38 bits and seven proofs clear .50 over a restricted
density interval. A 143-bit construction clears .50
with only the previous density lower bound. This counts
information. The time to obtain those bits is unknown.

### A fixed binary measurement matrix

Fix all the algorithm's randomness. Write \(Q=2^q\),
and let \(v_i\) be the binary column of site \(i\).
A transcript is the XOR of the columns of marked sites.
All proofs follow the measurements. On each transcript
the guesses until the first success can be replaced by
the all-failure list of at most \(m\) sites. For independent
Bernoulli marks of rate \(p\), permuting sites within
a column class preserves both transcript and law. Thus
each list can use only the first \(m\) copies of each
class, with no loss. All discarded sites contribute
independent additive noise to the transcript of the
retained \(K\le mQ\) sites. Their effect can be simulated
by the decoder. It suffices to bound a deterministic
decoder for the retained sites alone. The argument
also covers zero columns, unused sites and empty lists.

For one success with a unique mark the mass is bounded
by \(Kp(1-p)^{K-1}\le1/(e(1-p))\). For a fixed pair
of transcript \(t\) and guessed site \(i\), a successful
multiple-mark outcome includes some other marked \(j\).
After removing \(i\), the required syndrome is
\(w=t+v_i\). Deleting \(j\) costs odds \(p/(1-p)\)
and changes that syndrome to \(w+v_j\). Summing the
probabilities of these changed syndromes costs at most
\(m\) by the multiplicity cap. Including the original
\(p\) for \(i\), each edge contributes at most
\(mp^2/(1-p)\). Hence
\[
  \Pr(\text{hit})\le\frac{1/e+Qm^2p^2}{1-p}.
\]
Use the [inflated TF48 probability](prime_near_parity_budget.md)
\(p=2.57524593383\ldots\cdot10^{-7}\), which converts
an average bound to a bound for some allowed fixed
placement with a factor below \(1/(1-2^{-1900})\).
At 34 bits and ten attempts this gives **.48181460**.
This step relies on independent comparison flags. Four
equiprobable singleton states plus an equally likely
empty state have success .8 at \(q=2,m=1,p=.2\),
exceeding this formula.

### Charging the same decoder for pairs and triples

The following refinement from a prime-researcher excludes
35 bits. Take \(m=10,\ Q=2^{35},\ s=p/(1-p)\) and
\(x=Ks,\ b=(1-p)^K,\ A=Qm^2s^2\). Ignore the trivial
empty population. For column multiplicities \(c_w\)
with support \(S\) put
\[
 y_w=\frac{\sum_v c_v c_{v+w}}{mK},\qquad d_w=1-y_w .
\]
A transcript-guess edge \((t,i)\) with \(w=t+v_i\)
accounts for at most \(m\) pairs and at most \(mK y_w/2\)
triples. For each successful unordered pair with
transcript outside \(S\), assign exactly one guessed
endpoint. Denote their number by \(\alpha K^2\). Let
\(u_w\) be the number assigned with *other* endpoint
of type \(w\), divided by \(Kc_w\). Take expectations
over \(w\in S\) with weights \(c_w/K\).

Then \(Eu=\alpha,\ 0\le u_w\le d_w,\ Ed\ge2\alpha\).
Indeed \(y_w\) is at most the fraction of sites with
\(v_i+w\in S\). Each counted pair gives two orientations
outside \(S\). Since
\(ud\ge u^2/(1-d+u)\) pointwise, with zero assigned
when the denominator vanishes, Cauchy gives
\[
 E(ud)\ge\frac{\alpha^2}{1-Ed+\alpha}
          \ge\frac{\alpha^2}{1-\alpha}
\]
for positive \(\alpha\), and zero suffices otherwise.
Each edge is assigned at most \(m\) pairs, so the sum
of \(d_w\) over all edges is at least
\(K^2\alpha^2/(m(1-\alpha))\). At most \(m^2K\)
successful pairs have transcript in \(S\). Thus the
total successful mass at sizes one through three is at most
\[
 b\left[x+x^2\alpha+m^2sx+Ax/2
                  -\frac{x^3\alpha^2}{2(1-\alpha)}\right],
 \qquad \alpha\le\min(1/2,A/x^2).
\]
For \(k\ge2\), at a given edge remove one of the other
\(k-1\) marks, leaving at most \(\binom{K-1}{k-2}\)
choices besides the guessed site. Restoring the deleted
mark forces its column, with at most \(m\) choices.
Summing over all edges and also using the trivial
count bounds the size-\(k\) mass by
\[
 b\min\{x^k/k!, A x^{k-2}/(k-1)!\}.
\]

For \(x\le.69\), any success costs at least one mark
so has probability at most \(1-e^{-x}<.499\).
For \(x\ge1.5\), summing the deletion count *before*
relaxing binomial coefficients gives
\(xb+A(1-b)/x\). In detail, the deletion contribution is
\(b A\sum_{j=0}^{K-2}\binom{K-1}{j}s^j/(j+1)\),
at most \(A(1-b)/x\) by integration. Both \(xb\)
and \((1-b)/x\) decrease there, giving less than .453.

On the middle interval enlarge \(A\) to \(a=.227871\).
The joint bound increases in \(\alpha\) until
\(1-\sqrt{x/(x+2)}\). Multiplying this threshold by
\(x^2\) gives an increasing function exceeding \(a\)
already at .69. Use \(\alpha=a/x^2\), the better
four-mark bound and the ordinary exponential tail
from five onward. The result is bounded by
\(1-e^{-x}h(x)+.000040\), where
\[
 h(x)=1+x^2/2+x^3/6-a(1+x/2)+
       \frac{a^2x}{2(x^2-a)}+(x^4/24-ax^2/6)_+ .
\]
Indeed \(e^{-x}\le b\le e^{-x/(1+s)}\), and
\(e^{1.5s}-1+150s<.000040\) covers all rounding
and the exceptional pairs. On the left and right of
\(x_*=2\sqrt a\), \(h-h'\) respectively equals
\[
 1-x+x^3/6-a(1+x)/2+J,\qquad
 1-x+x^4/24-a(1/2+x/6+x^2/6)+J
\]
with \(J=(a^2/2)(x/(x^2-a)+(x^2+a)/(x^2-a)^2)\).
Both expressions decrease on their respective intervals
by differentiation. At the crossover their signs are
positive and negative (.06716 and −.00535). The peak
before slack is .499452965462. Including all margins,
the fixed-placement upper bound is **below .499494**.
A fixed batch with fewer rows can be padded with zeros.
This does not constrain masks chosen after earlier replies.

### A nearby independent comparison

In the binary field of size \(D=2^{19}\), give ten sites
each nonzero tag \(v\). Use columns \((v,\pi(v^3))\),
where \(\pi\) removes the line generated by a fixed
nonzero \(u\). Singletons identify their tag. For a pair
of sum \(w\ne0\), the unprojected cube sum divided by
\(w^3\) is \(1+t+t^2\) with \(t=v/w\). This runs once
per unordered pair over a trace hyperplane, omitting the
pair \(\{0,w\}\). The projection is injective when
\({\rm Tr}(u/w^3)=1\), and otherwise identifies pairs
of values. Cubing permutes the nonzero field elements.
Thus the number of distinct pair syndromes is
\((D/2-1)(D/2+D/4)\). Reserve all singleton syndromes,
and from each remaining pair syndrome choose one
representative pair and try one endpoint's entire group.
For \(K=10(D-1)\), success on these cases alone is at least
\[
 (1-p)^K\left[Ks+100s^2\big((D/2-1)(D/2+D/4)-(D-1)\big)\right]
 >.52714713 .
\]
One can check both lifts and solve \(t^2+t=c\) by
the odd-degree half-trace when \({\rm Tr}(c)=0\).
This **37-bit** comparison grants the complete TF48
sieve and the independent prior. TF48 already exceeds
the [wrapped annual budget](prime_near_parity_budget.md).
The 36-bit optimum remains open.

### Thirty-eight bits with a density interval

Use the same four independent 13-million TF43 blocks,
pad to \(C=7\cdot2^{19}\), order uniformly and discard
the last seven. Give each successive group of seven
a distinct nonzero tag \(v\) in the degree-19 field,
modulo \(X^{19}+X^5+X^2+X+1\). Obtain the two sums
of \(v,v^3\) over marked slots. This is the
[primitive moment decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
on groups. For one or two distinct marked groups add
a zero dummy for a singleton. The two tags have sum
\(s_1\) and product \((s_1^3+s_3)/s_1\), so one
nonzero root identifies a group to prove. On these
support sizes, dropping a mark or a duplicate group
costs at most \(14/C+6/(C-1)\).

Assume the actual mean per block is
\(z\in[13000000\rho,1/2]\), an extra upper-density
assumption. The only other distributional constraints
are independent block draws and \(E[Y(Y-1)]\le z^2\).
The minimum probability of one or two marks in total
is bounded below by
\[
 4a^3(1-a)+6a^2b^2,\qquad a=1-z+z^2/2,\quad b=z-z^2 .
\]
To prove it, replace each block in turn by masses
\((a,b,z^2/2)\) at \(0,1,2\). Let \(P_j\) be the
probabilities for the sum of the other three blocks.
The success function at counts \(0,1,2\) is
\((P_1+P_2,P_0+P_1,P_0)\), zero thereafter. Its
quadratic interpolant has nonpositive second difference
\(P_2-P_1-P_0\) and value \(P_2-2P_1\le0\) at three.
It therefore minorizes the function on all nonnegative
integers. Taking expectations and replacing the second
factorial moment by \(z^2\) gives the claim.

For those signs, in each other block denote the ratios
of the one and two masses to the zero mass by \(r_i,s_i\).
Since \(p_0\ge1-z,\ p_1\ge z-z^2,\ p_2\le z^2/2\),
one has \(2s_i\le r_i\) and \(r_i+2s_i\le1\).
With \(R_1=\sum r_i=P_1/P_0\),
\(P_2/P_0=\sum s_i+\sum_{i<j}r_i r_j\le3R_1/2\).
For \(R_1\le1\) this is at most \(1+R_1\).
For \(R_1\ge1\) instead use \(\sum s_i\le(3-R_1)/2\le1\)
and \(\sum_{i<j}r_i r_j\le R_1\).
The [exact Bernstein check](prime_near_linear_list.py)
on four subdivisions gives the lower endpoint value
**.51028328823** throughout. Net success is **.50537029**.

Higher densities can defeat this code. Independently
mark TF43 survivors at rate \(1/64\), with overwhelming
probability above the density floor. The chance of
cross-block repetition is at most \(6n^2/2^{2040}\).
Cantelli bounds the probability of fewer than \(.9C\)
survivors by .000035673. Aborted excesses get zero
credit. Every nontrivial character of the full column
span is a nonzero binary polynomial of degree at most
two in the tag bits. Such a polynomial has weight at
least \(D/4\), by taking a nonzero derivative and
inducting on degree. The value at zero is zero. Thus
after blank slots, discards and conditioning on any
seven guessed flags, at least \(.15C-14\) independent
bits contribute to each such character. The syndrome
probability at any given point differs from uniform
on the span by at most \((31/32)^{.15C-14}\) by Fourier
inversion. Apply this separately to each transcript's
fixed all-miss list, then sum over at most \(2^{38}\)
transcripts. The result, including the debits and
conditioning on sufficient global density, is below
**.104416** for some admissible placement. This is a
counterexample in the hidden-flag model.

### An all-density batch

Take four independent wrapped TF43 blocks of \(2^{24}\)
raw positions and a joint cap of 4,800,000. Shuffle the
padded slots uniformly. Grow a priority prefix from one
slot, appending a bucket each time. Give each group of
at most seven in a bucket a different nonzero binary
tag. Read the XOR of marked tags in each bucket and try
the indicated group in the first nonzero bucket, treating
invalid codes as failures. All measurements are fixed
before the first answer.

For a prefix extended from \(h\) to \(M\) require
\(8h\ge3(M-1)\). Conditional on \(t\ge2\) marks in the
extended prefix, let \(X\) be the count in the old one.
If \(\Pr(X=0)>0\) then
\[
  \frac{\Pr(X=1)}{\Pr(X=0)}=\frac{th}{M-h-t+1}
                      \ge\frac65.
\]
A singleton is certain success. By induction the event
that the first occupied bucket is a singleton has
probability at least \(r=6/11\) for every \(t\ge2\),
since \((1-r)\Pr(X=1)\ge r\Pr(X=0)\).
Starting with \(M_1=1\), the greatest capacity under
this extension rule and \(k\) bits is
\[
 M_k=\max_{1\le j<k}
       \min\{\lfloor8M_j/3\rfloor+1,\ M_j+7(2^{k-j}-1)\}.
\]
The last two capacities are 4,705,459 and 4,869,449
at 142 and 143 bits. Clip the last bucket. The replay
prints all 17 sizes.

For \(z\in[2^{24}\rho,1]\), write \(a=\Pr(Y=0)\).
Then \(1-z\le a\le1-z+z^2/2\) and \(\Pr(Y=1)\ge z(1-z)\).
The resulting gross floor
\(r(1-a^4)+4(1-r)z(1-z)a^3\) is minimized at an
endpoint in \(a\) by differentiation. Exact Bernstein
coefficients on eight subintervals verify both endpoint
polynomials are at least \(45/88\). For \(z\ge1\),
Cauchy gives \(a\le1/(1+z)\le1/2\), yielding the same
bound from occupancy alone. Net success is **.50805768**.

### Serial clocks and controls

Use [the adaptive calculation's rates](prime_near_parity_budget.md),
one M4 thread, one T4, 4 GiB host allowance for screening
and ordering, seven full proofs, a signed independent replay,
75 reserve days and 7,200 additional seconds for decoding.
Charge the entire random ordering and two more scans at
.001 second per padded slot each. Debit .002002 for
execution, \(4/4096\) for dispatch, \(2^{-70}\) for
ties, and Cantelli overflow .001928988 or .000327393.
The 38-bit row also pays .000005450 placement loss.

| Bits | Fixed CPU seconds | Reader seconds, 0 ms | Reader seconds, 1 ms |
|---:|---:|---:|---:|
| 38 | 4,126,301.24 | 3,150,601.35 | 492,983.14 |
| 143 | 4,198,928.69 | 3,077,973.90 | 420,355.69 |

The reader must include all feature work, extra memory,
validation, retries and handoff. There is no measured
way to obtain these primitive-representation sums at
the prices shown. The two schedules assume correct
answers and the previous unproved global density.
No new prime labels or extrapolated predictive gain.

* The replay compared 1,416 optimal decoders, with 466
  strict improvements after removing surplus copies.
  It checked 8,216 multiple-mark and 530 joint inequalities.
  Omitting the multiplicity factor failed 4,248 times,
  omitting shortening 1,862 times. The continuous
  envelope agreed with an 8,101-point control.
* It recovered 120 singletons and pairs in degree four,
  found 180 triple aliases and checked all 15 tags
  cancel together. All seven degree-three projection
  directions matched the formula. The 65,535 nonempty
  toy masks gave minimum singleton-event probability
  \(1237/1820\). An oversized last bucket gave \(1/8\).
* One prime-researcher checked 50,625 configurations
  and 25,088 transcript-list choices at \(p=1/8\),
  including 175 panels with extra copies, and verified
  projected pair images in degrees 3, 5, 7 and 9.
  A second checked the priority induction, the toy
  masks and exact binomial probabilities through 128
  marks at full capacity, minimum .550354518666.
  The 143-bit capacity claim is specific to the stated
  recursion. Global optimality is open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_linear_list.py
~~~

Two low-priority M4 runs took .87 CPU seconds, .99
summed wall seconds and 60,194,816 bytes peak RSS.
Auxiliary checks untimed. No GPU, cloud or full tests.
