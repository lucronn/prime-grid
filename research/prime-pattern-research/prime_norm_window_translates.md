# Four real translates in one cyclic coefficient

## Protocol · 2026-12-20

Use the [signed rank formula](prime_norm_window_bilateral.md)
and [proof guard](prime_norm_window_quartets.md). Compare
four genuine translates at distance \(P=X/32\) in the norm
index. With the previous rank stride, price the cubic
characteristic-two mask and the separated high-coordinate
tests needed if the low equality is done last. Test a
different construction with a **finite** signed mask,
\(Q=3W^2 2^a\), to put every unshifted target in \([0,P)\).
Fix the start on a progression modulo \(W^2\). Prescribe
one inert prime to exact valuation one on each excess
level 4 through 7, while retaining unit residues for
the four real translates on the entire wheel.
No prior exclusions. Check the price of losing the
untruncated bilateral product.

* Verify integer bounds for both geometries, all wheel
  congruences, the cuts on both unaries and both ends of
  the signed ranks. Compare the ordinary coefficient,
  the cubic mask, the length-\(P\) cyclic product, two
  locator projections at \(2P,3P\) and the coded reply.
  Drop guards and interchange the sign of a shift.
  Require a detected error on each faulty method.
* Test the prime-researcher's single 18-bit field word.
  Try a twisted cycle whose wrap multiplies by a generator,
  to avoid exponentiating the full unary exponents.
  Verify the entire physical codebook and include empty
  replies, multiple hits, aliases and a wrong wrap.
  Test whether unused inert primes permit shorter
  periods \(P/M\), \(M\) dyadic. Require all
  excluded shifts to be covered for every rank.
  Seek a limit for forcing zeros by this wheel alone.
* Use the fixed wheel progression under Dirichlet GRH.
  Bound ordered pairs for the **whole** four-translate
  group by counting roots at each off-wheel prime.
  Count independent groups with the all-right selection
  law. Compare 71 and 72 groups with seven binary
  decisions and one coded reply. Check six-decision
  alternatives, charge false marks, digit tails, guard
  losses and execution, and require .50 net.
  Reprice the two Euler powers, one proposal, input,
  setup, per-position charges and 75 reserve days.
* Use only tiny exact offline experiments on a single
  low-priority M4 thread. No predictive holdouts,
  target-size primality tests, GPU or cloud. Price
  explicit input lists even if a cyclic contraction
  succeeds. A smaller period or transcript earns no
  calendar gain without a costed coefficient algorithm.

### Refinement before the first parent run

Two further calculations are worth testing on the same
population. First bring the four real translates closer,
to \(P=X/2^{18}\), and take \(g=2r-a-20\). Force
the unshifted targets into the **same** high bin 3,640.
Use only one extra copy of each prime assigned to an
unwanted level. Compare wheel endpoints \(2^{18}\)
through \(2^{21}\) with the fully squared wheel and
the original 1,024 control. Check that every possible
wrap is either a real translate or impossible, including
the negative wraps. Test an explicit limit on any guard
scheme which forbids levels using a bounded product of
primes. For the coded query, bound all three possible
first-product lists after cancellation in the reduced ring.

Second, the prime-researcher suggests conditioning the
counting sieve on the first slot being prime. Recheck
each progression by the same explicit Dirichlet GRH
bound. Compare the Selberg quadratic form, its exact
diagonalization and its error budget to the two-root
sieve on identical groups. Include a wrong local density
and a finite test of the majorant. Check 40 through 44
groups when the estimate permits it. For the digit cap
bound the high-word probability by interval length as
well as using uniform low bits. Preserve the original
six- and seven-level controls.

### Refinement after the first replay

The fixed progression cleared .50 with 41 groups at
the wheel through \(2^{21}\). Try the existing wheel
through \(2^{25}\) without expanding it. Keep the
7,284 guard squares fixed, and sample the other
passing residues uniformly by mixed radix. Check
the marginal and false-mark estimates on each
individual passing class. For pairs use an even
Bonferroni upper bound at degree 128 for the three
remaining forbidden classes after taking the first
prime. Multiply by the Selberg square **before**
expanding. Recheck the common modulus, all signed
errors, prime supply, digit concentration, rejection
and calendar. Compare 35 through 37 groups at six
and seven levels. Test the exact restricted law
and the main-term cancellation on a miniature.

The first old-height diagnostic included the maximum
triangular offset but omitted the smallest triangular
term in the center. Subtract it and recheck the bin.
Use the integer interval bound for the whole squared
wheel and for a single extra guard copy.

## Result

Four actual translates can share **one cyclic answer**.
The six-decision plan now uses 37 quartets, down from 61
in the [shared-start plan](prime_norm_window_quartets.md).
It needs one additional 18-bit word, also a single
coefficient, to identify a marked position on a singleton.
With seven decisions the count drops to 36 quartets.

| Binary decisions | Quartets | Slots | Net lower bound | Input cap in bytes | Seconds left |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 37 | 9,699,180 | .501377861777 | 1,023,187,825 | 19,373,148 |
| 7 | 36 | 9,437,040 | .500415093136 | 995,534,100 | 19,392,210 |

These are conditional on Dirichlet GRH, the stated
execution costs and **timely exact coefficients**.
The remaining time has to pay for acquisition and any
other unpriced work. Explicit intermediate lists still
fail even with the reduced period. No empirical prime
enrichment or target-scale speedup is credited.

## Choosing the four real translates

Write \(r=166096404,\ X=2^{2r},\ a=110730965,\ D=2^a\)
and \(n=65535\). Use the [signed rank identity](prime_norm_window_bilateral.md)
with \(i=j+32767,\ 0\le i<n\) and
\[
 \begin{aligned}
 m&=Q(2n-1),\qquad k_j=Q(4j+1),\\
 N_0(u)&=X+1+D(3+18u),\\
 t_j&=(N_0(u)+12[m(m+1)-k_j(k_j+1)]-17)/72,\\
 N_{j,d}&=72(t_j+dP)+17,\qquad 0\le d\le3 .
 \end{aligned}
\]
The subscript zero on the base refers to its displacement.
The starts are \(u+4dP/D\). Every label is 17 modulo 72.
A unit increase in \(t_j\) multiplies the formal
monomial by \(q\). Put
\[
 f(x)=2x^2+x,\quad b(v)=9v^2-2v,\quad F=f(x)+b(v).
\]
An ordinary mark is the parity of the solutions of
\(F=t_j+dP\), \(x,v\in\mathbb Z\). Every prime has a
mark and any false mark requires \(N_{j,d}=p s^2\),
\(s>1\), by the sum-of-two-squares formula in the
[signed construction](prime_norm_window_bilateral.md).
All marks used to choose candidates are subject to a
deterministic proof.

### Why change the rank spacing?

First take the old \(W\) through 1,024 excluding 2 and 3,
\(Q=3W2^{r-1428}\) and \(P=X/32\). The nearest
outside triangular term costs \(48nQ(2Q-1)>12.36X\).
The last base is below \(8.30X\). Thus the old bilateral
product still works. In characteristic two the extra
mask is \(1+q^P+q^{2P}+q^{3P}=(1+q)^{3P}\).
The central target divided by \(P\) lies between
180201.00725 and 180201.24662 after subtracting the
central triangular term.

For a set \(I\) of translate indices, put
\(c=\lfloor(t_j-f(x))/P\rfloor,\ e=\lfloor b(v)/P\rfloor\).
On matching low residues the remaining condition is
\(e-c\in I\). For a universal gate on the high bins
\(c=-\max I,\ldots,180201\) and
\(e=0,\ldots,180201+\max I\), the indicator is triangular
with diagonal one at \(e=c+\max I\). Its rank is
\(180202+\max I\). All these bins occur before low
equality, since either unary can step through this range
with increments smaller than \(P\). Splitting the gate
into separated high-bin filters therefore needs 180,205
terms for the quartet. This prices that decomposition,
leaving open methods acting on the joint arithmetic.

Instead use a finite rank polynomial with vastly smaller
spacing. This gives up the automatic cutoff of the infinite
bilateral product. Explicitly specifying 65,535 indices
or their formula suffices. Let \(W\) be the product of
primes from 5 through \(2^{25}\). The
[primorial bound](quadratic_line_radius_strip_grh.md)
and [reciprocal calculation](prime_norm_split.md) give
\[
 W<2^{49000000},\quad B=W/\varphi(W),\qquad
 .03240017066179<1/(3B)<.03240017180909.
\]
Take the first 7,284 primes above 4,096 congruent to
5 or 7 modulo 8. They run from 4,111 through 165,229.
Their product \(J\) has \(j_0=116055\) bits.
Put \(C=W/J,\ \ell_C=\operatorname{bits}(C)\) and
\[
 \begin{aligned}
 Q&=3DWJ,\quad P=X/2^{18},\quad g=2r-a-20,\\
 w&=g-2j_0-1=221229712,\quad L=w+1-\ell_C,\quad T=C2^L,\\
 u&=c+J^2 y,\qquad 0\le c<J^2,\quad 0\le y<T .
 \end{aligned}
\]
Here \(u<2^g\). The rightmost rank attains the largest
\(k_j(k_j+1)\), namely \(m(m+1)\), and the whole
rank displacement is below \(2^{2r-100}\) since
\(2(a+49000000+j_0+19)+5<2r-100\). Therefore
\[
 3640+\frac89< t_j/P
 <3640+\frac89+\frac1{16}+2^{-80}<3641 .
\]
All four labels lie strictly between \(X\) and \(2X\)
and have at least 100 million digits. Different ranks
have label difference at a common translate
\(-48Q(j-j')(Q(4(j+j')+2)+1)\) with valuation
\(a+4+\nu_2(j-j')\). A nonzero translate difference
has valuation at least \(2r-15\). Thus all \(4n\)
slots within a group are distinct. Repeats across
independently drawn groups are allowed.

### Making every unwanted level impossible

Clip each unary separately to \([0,3644P)\) in its
exponent. This retains every true solution. A cyclic
match must have \(F=t_j+hP\) for
\(-3640\le h\le3647\). Assign the guard primes in
increasing order to these integers in increasing order,
skipping \(0,1,2,3\). For the prime assigned to \(h\)
choose \(c\) by
\[
               N_0(c)\equiv -72hP+p\pmod {p^2}.
\]
The slope \(18D\) is a unit. Both the rank shift
and the \(J^2 y\) increment vanish modulo \(p^2\).
The resulting norm at level \(h\) is divisible by
\(p\) exactly once. But
\[
             72F+17=9(4x+1)^2+8(9v-1)^2,
\]
and \(-8\) is a nonsquare at that prime. Divisibility
forces both coordinates to vanish modulo \(p\), a
contradiction even for a partially clipped level.
Every real translate remains a unit because
\(0<|d-h|<p\). Each other wheel prime excludes
exactly four distinct \(y\) residues, independently of
rank. No historical exclusions are used.

Let \(A(q),V(q)\) be the clipped sums of \(q^{f(x)}\)
and \(q^{b(v)}\). A binary query on any group set is
the constant coefficient modulo \(q^P-1\) of
\[
           A(q)V(q)\sum_{\text{groups}}\sum_j q^{-t_j}.
\]
At the terminal group use \(\gamma\), the image of
\(z\) modulo \(z^{18}+z^7+1\) over the binary field.
The [replay](prime_norm_window_translates.py) traverses
all 262,143 nonzero elements once, proving primitivity
and the field property. Take the constant coefficient
modulo \(q^P-\gamma\) of
\[
                   A(q)V(q)\sum_j \gamma^{4i}q^{-t_j}.
\]
For \(E\) of either sign reduce \(q^E\) to
\(\gamma^{\lfloor E/P\rfloor}q^{E\bmod P}\).
The rank prefactor from this reduction is always
\(\gamma^{-3641}\). Each true site contributes
\(\gamma^{4i+d}\). The 262,140 possible singleton
codes are distinct. A table of \(2^{18}\) 32-bit entries
takes 1 MiB. A zero or unused code can stop with
failure. Multiple hits may imitate a singleton.
The success calculation credits only genuine singletons.

As a check at the original \(P=X/32\), now with
\(Q=3DW^2\) and the small wheel, \(0<t_j<P\).
After the four excess levels are killed, ordinary
periods \(2P\) and \(3P\) at the unshifted target
select pairs \(\{0,2\}\) and \(\{0,3\}\). Their
two indicator bits distinguish the four translates
on a singleton. The new tag folds the two decisions
into the rank word.

### How much smaller can this make the period?

For the small wheel take \(R_0=P/16\) and use the
full box \(0\le F<8P\). In \(F=t_j+hR_0\) cover
\(-15\le h\le127\) except \(0,16,32,48\).
For the first ten assignments in the replay impose
\(N_0(c)=-72sR_0\bmod p^2\). This removes
\(h=s\bmod p\) except \(h=s\bmod p^2\). The 71
remaining unwanted levels take distinct inert primes
above 128 with the previous valuation-one prescription.
At period \(P/32\) or smaller, the interval for
\(h\) contains 256 consecutive integers. The sum over
all 88 inert wheel primes of
\(\lceil256/p\rceil-\lfloor256/p^2\rfloor\)
is 250. At least six integers remain. This excludes
any further dyadic halving by the same valuation-one
test on that box.

There is a broader limit even allowing guards at
arbitrary primes above three. Suppose their distinct
product is below \(2^{2r+4}\), and each can forbid
one entire residue class of levels. At most \(2^{24}\)
primes are available, counting the two possible classes
modulo six below \(2^{22}\) and charging 22 bits each
above. By the [Rosser–Schoenfeld product estimate](https://doi.org/10.1215/ijm/1255631807)
at \(2^{31}\), then counting larger primes, the inverse
surviving density is at most
\[
 \frac{1.782}{3}\left(t+\frac{.5}{t}\right)
       \exp(2^{24}/(2^{31}-1))<13,\qquad t=31\log 2.
\]
Thus the reciprocal sum is below \(\log13\). Apply
odd Bonferroni through order seven on \(H\) consecutive
levels. The density contribution exceeds
\(1/13-(\log13)^8/8!>1/34\). Endpoint errors cost
at most \(\sum_{i=0}^7 {2^{24}\choose i}<2^{156}\).
At \(H=2^{162}\) this leaves more than four levels.
In particular a dyadic period at most \(X/2^{169}\)
would already have too many potential levels between
zero and the first target. This bounds a proof by
residue guards alone. It says nothing about the parity
of levels not covered by those guards.

## Conditional supply and pair estimate

### Drawing a quartet

Let \(P_4=\prod_{p\mid C}(1-4/p)\) and \(A_4=CP_4\).
Use an \(\ell_C+86\)-bit word, failing on its last
incomplete multiple of \(A_4\). Reduce modulo \(A_4\).
Decode mixed-radix digits with bases \(p-4\) into
the increasing permitted residues modulo each \(p\),
then combine by CRT into \(y_0<C\). Append \(L\)
independent bits \(v_0\) and take \(y=y_0+Cv_0\).
This is exactly uniform among passing starts conditional
on acceptance. The cap is \(w+1+86\) bits per group
before padding. A product tree can implement the conversion.
The 4,700 seconds per real start and the remaining
acquisition allowance must cover the actual preparation.

We have \(P_4\ge B^{-8}>2^{-28}\), since
\(1-4x\ge(1-x)^8\) on \([0,1/5]\) by concavity
of the difference and the two endpoints. The full accepted
population has \(TP_4>2^{w-28}\) starts.

Put \(H=2r+1,\ \rho=3/(H\log2)\). For numeric bounds
use \(\mu=4nB_+\rho=.03513745555293438\ldots\),
where \(B_+=1/(3\cdot.03240017066179)\).
Fixing any passing \(y_0\) leaves \(2^L\) consecutive
terms in a reduced class modulo \(18DWJ\), with
\(L>r+6000000\). On Dirichlet GRH the
[two-endpoint estimate](quadratic_line_radius_strip_grh.md)
gives absolute count error at most \(2^{r+32}\).
Use the real interval from the first term up to the
term one step after the last. Its length is the
modulus times \(2^L\). Its logarithms lie between
\(2r\log 2\) and \(H\log 2\). Thus the true prime
mean per quartet lies in \((1\pm10^{-6})\mu\)
even at fixed \(y_0\). Each slot has more than
\(2^{w-51}=2^{221229661}\) prime choices on the
whole draw, since its rate exceeds \(2^{-23}\).

A false mark has \(p s^2=N\) with \(s>2^{25}\)
coprime to \(6W\). Through \(s=2^{60}\) use the
same endpoint estimate divided by \(s\) for its
absolute error on the prime argument. The main
term costs at most \(H/((2r-120)2^{25})\) times
the nominal rate, by summing \(s^{-2}\). For larger
\(s\) there is one class of the free variable
modulo \(s^2\). Sum \(s^{-2}+2^{-L}\) to
\(\sqrt{2X}\). The endpoint errors and the
accumulated \(2^{-L}\) cost less than \(2^{-128}\)
together before normalization. The total relative
charge is below \(2.981\cdot10^{-8}<2^{-23}\).
Debit the union over every slot in the complete draw.

### Putting the first prime into the counting measure

For a given ordered pair let \(\Delta\ne0\) be the
second label minus the first. Count over the longer
interval \(0\le y<T\) before conditioning on \(C\).
The modulus of the first form is \(m_0=18DJ^2\).
Write \(A_0\) for the logarithmic integral of its
band divided by \(\varphi(m_0)\).

On values with the first label prime, the wheel at
each \(p\mid C\) has just **three** forbidden classes
left. In the reduced classes these have total weight
\(3/(p-1)\). The exact main-term multiplier is
\[
 P_3=\prod_{p\mid C}(1-3/(p-1))
     =P_4\,C/\varphi(C).
\]
Use the even inclusion-exclusion sum through degree
128 as an upper bound on the passing indicator. At
\(t>0\) violated primes its value is
\({t-1\choose128}\). At zero it is one. The sum
of local weights is at most \((15/4)\log B<9\).
The main-term overestimate is below \(9^{128}/128!
<2^{-310}\) absolutely by the adjacent truncation,
and below \(2^{-282}\) relatively.

For the second form use squarefree \(d\le Z\)
coprime to \(6W\Delta\), with
\[
     z=\lfloor(w-r)/2\rfloor-2000=27564654,\qquad Z=2^z .
\]
Forcing its divisibility by \(d\) selects a reduced
class of the first form, giving relative density
\(g(d)=1/\varphi(d)\). Set \(b(d)=\prod_{p\mid d}(p-2)\)
and \(G=\sum_d 1/b(d)\). Use the Selberg square
\((\sum_{d\mid N_{2}}\lambda_d)^2\) with
\[
 \lambda_d=\frac{\mu_{\rm Mob}(d)}{g(d)b(d)G}
     \sum_{\substack{m\le Z/d\\(m,d)=1}} \frac{1}{b(m)}
\]
on the same squarefree allowed set, where
\(\mu_{\rm Mob}\) is the Möbius function. The coefficient
at one is one. Each \(m\) in the numerator times every
divisor of \(d\) occurs distinctly in \(G\), with
total weight \(1/(g(d)b(d)b(m))\). Thus
\(|\lambda_d|\le1\). Any prime in the second slot
exceeds \(Z\), so its weight is exactly one.

The main quadratic form is
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
   =\sum_l b(l)\left(\sum_{l\mid d}\lambda_d g(d)\right)^2
   =1/G .
\]
The first identity uses \(1/g(t)=\sum_{l\mid t}b(l)\)
for squarefree \(t\). Inversion gives the inner sum
\(\mu_{\rm Mob}(l)/(b(l)G)\). Define
\(g_1(\Delta)=\prod_{p\mid\Delta,\ p>2^{25}}p/(p-1)\).
For each radical \(d\), all reciprocal integers
with that radical sum to \(\prod_{p\mid d}1/(p-1)
\le1/b(d)\). Stripping forbidden prime parts in
the harmonic sum gives
\(G\ge\log Z/(3B g_1(\Delta))\).

Multiply the pointwise upper wheel sum by the
nonnegative square **before** expanding. Every
\([d,e]\) is coprime to the wheel. CRT therefore
factors the main term as the upper approximation
to \(P_3\) times \(A_0/G\). Only the endpoint errors
pay for the number of signed terms. There are fewer
than \((1+3\cdot2^{25})^{128}<2^{3456}\) wheel terms
and at most \(Z^2\) sieve pairs. Each combined modulus
is below \(2^{a+5+2j_0+3200+2z}<2^r\).
The accumulated error divided by \(T\) is at most
\(2^{r+32+3456+2z-w}\le2^{-512}\). Division by
\(P_4\) and the squared nominal rate costs less
than \(2^{74}\). No sieve at this formal level
is executed in a search.

### Averaging the gap factor

Fix a first slot and the translate of the second.
At each \(p>2^{25}\) the gap is quadratic in the
second rank with nonzero leading coefficient
\(-192Q^2\), hence at most two roots modulo \(p\).
There are at most \(2(n/p+1)\) possible second
ranks per translate, including any overcount of
the excluded diagonal. The [log-product argument](prime_norm_window_triangular.md)
with \(Y=2^{25}\) gives, for \(t=40\log2\),
\[
 \begin{aligned}
 v&=\log(1.782(t+.5/t)/(3B_-)),\qquad
      B_-=1/(3\cdot .03240017180909),\\
 L_0&=2/Y^2+1/(3Y),\qquad \eta=H/(40(2^{40}-1)),\\
 L_1&=8(n L_0+v)/(4n-1)+\eta .
 \end{aligned}
\]
The possible prime residues modulo six give \(L_0\)
for the sum of \(1/(p(p-1))\). Larger prime divisors
above \(2^{40}\) cost at most \(\eta\) since
\(|\Delta|<2^H\). The mean of \(\log g_1\) is at
most \(L_1\) and its maximum is below \(v+\eta<\log4\).
The exponential chord on this interval yields
\(\mathbb E g_1\le1+3L_1/\log4\).

Let \(C_1\) count primes in a quartet. The preceding
bounds on \(A_0/G\), after dividing by \(TP_4\)
and normalizing, give
\[
 \frac{\mathbb E[C_1(C_1-1)]}{\mu^2}
 \le \frac{H^2}{2r z}\left(1+\frac{3L_1}{\log4}\right)
       +2^{-200}<12.051978 .
\]
Use \(K=12.052\). The first-prime sieve, the larger
wheel and the four dependent translates are priced
together.

### Fixed-residue comparisons

In these controls use \(u=c+My\), \(M=W^2\) or
\(WJ\), \(Q=3DM\), fixing all passing residues.
Outside the guards one may set \(N_0(c)=72P\bmod p\).
There are \(2^{g-\ell}\) choices for \(y\), using
\(\ell=2\operatorname{bits}(W)\) for the square or
\(\operatorname{bits}(WJ)\) for one extra guard copy.
There is no inclusion-exclusion loss. In the preceding
pair calculation replace \(w\) by \(g-\ell\), 2,000
by 200 and \(Y\) by the wheel endpoint. For comparison
apply the [two-root sieve](prime_norm_window_fibres.md)
at exponent \(\lfloor(g-\ell)/2\rfloor-200\)
with the identical gap correction. Retain the
conservative .00013 false ratio. The table gives
the pairs of coefficients rounded up to .001 and
the first successful group counts in a six-level tree.

| Endpoint | Square or guard copy | Two-root constant | Groups | First-prime constant | Groups |
| ---: | --- | ---: | ---: | ---: | ---: |
| \(2^{18}\) | square | 18.125 | 57 | 12.167 | 44 |
| \(2^{18}\) | guard | 18.082 | 57 | 12.109 | 44 |
| \(2^{19}\) | square | 18.250 | 57 | 12.338 | 43 |
| \(2^{19}\) | guard | 18.144 | 57 | 12.193 | 42 |
| \(2^{20}\) | square | 18.503 | 58 | 12.694 | 42 |
| \(2^{20}\) | guard | 18.269 | 57 | 12.365 | 42 |
| \(2^{21}\) | square | 19.026 | 61 | 13.473 | 43 |
| \(2^{21}\) | guard | 18.523 | 59 | 12.723 | 41 |

The fixed \(2^{21}\) guard law gives .501341741138
at 41 groups and .494118649147 at 40. The original
1,024 square uses \(g=2r-a-5,\ H=2r+4\). On the
seven-level tree the two-root factor 18.05 gives
.501955649476 at 72 groups and .497744931232 at 71.

## Selection, proof and calendar

The [all-right decision proof](prime_norm_window_quartets.md)
applies to independent quartets. Use the disjoint
group sizes \(11,10,8,4,2,1,1\) or
\(7,7,7,7,4,2,1,1\). Query a group parity, descend
an odd group using left parities, or go to the next
group on an even result. Try the last single quartet
without a parent question. Every descent fits the
remaining depth. Different independent draws can
coincide. The moment bound handles all dependencies
inside a quartet.

For group sizes \(m\) along this path, put
\[
 \mathcal H(q)=1-\prod_m\frac{1+(1-2q)^m}{2},
 \qquad R_2=K\mu^2,\quad G_0=(1-10^{-6})\mu-R_2.
\]
First follow prime-only parities. If \(d\) is the
probability of an odd count at least three, the
singleton probability is at least \(G_0+3d\) and
\(d\le R_2/6\), by the integer factorial moment.
Selection depends only on quartet parities before
the last tag. Thus the singleton credit is at least
\((G_0+3d)\mathcal H(G_0+4d)/(G_0+4d)\).
Its derivative in \(d\) is at least
\(4\mathcal H'(G_0+4d)-\mathcal H(G_0+4d)/(G_0+4d)\)
by concavity. On the entire relevant interval,
\(4\mathcal H'(G_0+4R_2/6)-\mathcal H(G_0)/G_0\)
exceeds 18.34 and 20.38 respectively. The worst
credit is therefore \(\mathcal H(G_0)\).
For \(b\) quartets deduct
\[
        .002002+2^{-23}b\mu+2^{-60}+2^{-260}
\]
for execution, any false mark, input plus proof
guard and digit cap. Removing one quartet gives
.493237536770 with six decisions and .491419854527
with seven, using balanced sizes at the smaller count.

The exact two-part of \(N-1\) is \(D\). As in the
[deterministic guard](prime_norm_window_quartets.md),
let \(s\) be the remainder of \((N-1)/D\) modulo
\(D\). Skip \(s\le 2^{H-2a}=2^{110730879}\).
For an accepted proposal require
\(3^{(N-1)/2}=-1\bmod N\) and independently
replay using 6. Both work on primes by \(N=17\bmod24\).
Either Euler pass forces every prime divisor to be
one modulo \(D\). A composite would split into
\((1+Dx)(1+Dy)\) with \(x+y\le xy+1\le2^{H-2a}<D\).
It would have \(s=x+y\), already skipped. Even a
prime can be skipped. At fixed \(y_0\), the remainder
is uniform on odd residues because \(L>a\) and
the free step divided by \(2D\) is odd. It is shared
by all four translates. The union loss together with
sampling failure is below
\(38n2^{H-3a}+38\cdot2^{-86}<2^{-60}\).

Write the Euler exponent as \(D(C_{j,d}+9J^2 y)+D/2\).
Charge all 20 quotient bits above the low \(g\).
The latter bits are identical across the translates
because the quotient step is \(36P/D=144\cdot2^g\).
Before wheel conditioning \(2^w\le T<2^{w+1}\).
The low \(w\)-bit word has point mass at most
\(2/2^w\) by odd slope. With \(k=g-w=232111\),
the next \(k\)-bit word has point mass at most
\[
           10(2^w/(9J^2)+1)/T<9/2^k
\]
by intersecting the progression with at most ten
intervals in a span shorter than \(9\cdot2^g\).
Wheel conditioning costs at most \(2^{28}\).
Hoeffding on the two individual words with excesses
155,000 and 5,700 and a union over \(38n\) ranks
gives total risk below \(2^{-263}\). The leading
bit and the extra remainder bit balance. The caps
are 110,891,631 small products and 332,192,807 squares.

Use the prior projected T4 prices .0066899224 seconds
per square, .001 per linear action, two actions per
primary small product and three per replay product.
With a handoff second each, the primary costs
2,444,128.362668 seconds and the replay 2,555,019.993668.
Deduct both from 365.25 days along with one CPU second,
75 reserve days, \(4b\cdot4700\) seconds for setup and
.0010003 seconds per slot. The remaining budgets in the
table include all exact replies, sampling overruns,
decoding, records, transfer and other unpaid costs.
No extra hardware throughput is assumed.

## What still prevents a search?

Consider the actual 18-bit terminal product, after
folding and all cancellations. The following counts
apply to algorithms listing the nonzero coefficients
of a full first product.

* **Both unaries first.** Fix one rank. Every passing
  start with a prime at \(d=0\) gives a nonzero
  coefficient at \(t_j\bmod P\). Up to a common
  nonzero factor its four possible contributions
  have weights \(1,\gamma,\gamma^2,\gamma^3\), linearly
  independent over the binary field. The guards kill
  every other level and the first bit is one.
  Distinct starts have distinct addresses since all
  \(t_j\) lie in one bin and increase strictly.
  The fixed unary product thus has over
  \(2^{221229661}\) nonzero entries under Dirichlet
  GRH, even though the current draw asks for only one
  contracted answer.
* **Either unary and the rank mask first.** Fix a rank
  and take \(0\le x<2^{r-6}\) or \(0\le v<2^{r-6}\).
  Each unary is injective on all integers before folding.
  A collision with any other term requires a difference
  \(\delta=t_j-t_{j'}+zP\) with \(|z|\le3645\).
  Distinct ranks have different targets less than one
  period apart, so the only zero difference is the
  identical term. For each nonzero difference the
  factorization of the unary difference is
  \((x-x')(2(x+x')+1)\) or
  \((v-v')(9(v+v')-2)\). At most \(2\tau(|\delta|)\)
  ordered solutions occur. By the
  [elementary divisor bound](prime_norm_window_bilateral.md),
  \(\tau(m)\le2^{16}m^{1/4}\). Here \(|\delta|<X\).
  Even summing over all rivals and shifts removes fewer
  than \(2^{r/2+46}\) terms. Both products retain over
  \(2^{r-7}\) private nonzero entries unconditionally.

Even one bit per entry exceeds the annual transfer
budget of \(2^{67}\) bits at 320 GB/s. None of these
arguments lower-bounds the work of evaluating the
single scalar directly.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_translates.py
~~~

The [offline replay](prime_norm_window_translates.py)
checked 6,048 miniature target positions. Among them
129 had direct inert certificates at all unwanted
levels, including 18 with negative levels. These
arithmetic controls used all qualifying toy targets
regardless of primality. The code checked 141 prime
labels, 24 empty words, 55 singleton words and 105
multi-hit words. A missing guard changed 266 parities
among cases with one uncovered level. Omitting the
wrap weight failed 59 guarded targets and switching
the sign failed 67. The complete 262,140-slot
singleton codebook passed.

The exact Selberg check used 38 divisors, 406 first
primes and 187 prime pairs, with a weighted upper
count 222.930902. Replacing the reduced-class density
by the unrestricted density failed. The mixed-radix
control recovered all 21 classes and an exact squared
sum of 2,100 bounded by 4,800 at degree two. A separate
prime-researcher checked 756 passing starts, 28 ordered
gaps, 18,557 first-prime cases and 1,024 prime-pair
hits. Independent checks covered the guard count,
field, prime estimates, moment inequality and prices.

Three low-priority M4 runs including the corrected
center diagnostic used 2.40 CPU seconds, 2.71 summed
wall seconds and 81,772,544 bytes peak RSS. The last
two produced identical numerical results. Agent checks
included a retired 7.89 CPU-second strip experiment and
small arithmetic controls. Cumulative timed parent CPU
on this branch is 1,494.16 seconds. No GPU, Colab,
target-size primality tests or predictive holdouts.

The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on one T4 with one
concurrent M4 thread. No qualifying discovery under
the December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).
An award needs a distinct deterministically proved prime,
verifiable UTC priority at the proof, full screening,
hardware, timings and certificate, unrestricted replication,
independent verification and publication in a refereed
journal approved by EFF.

Next test a linear rank increment of \(18DWJ\)
in the labels. Its **entire** span over 65,535 ranks
is below \(2^{r-6000000}\), so at each ordinate
away from the ends a single neighboring square can
cover the whole rank strip. Check whether an exact
weighted boundary count can skip long runs of ordinates
while retaining the guards, the true selection law
and the independent proof.
