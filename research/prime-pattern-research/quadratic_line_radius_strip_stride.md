# Four unwrapped progressions and one coefficient per answer

## Protocol · 2026-12-18

Keep \(N_h=N_0+mh,\ 0\le h<H\), from the
[cube-root progression](quadratic_line_radius_strip_grh.md).
For each group draw **both** a fresh starting
index and a positive stride. Take \(B=2^{166096600}\),
\(L=2^u,\ 0\le u\le6000000\) and independent
\(b\in[1,B]\), \(t\in[0,H-(n-1)LB)\), uniform
integers. Query the \(n\) indices \(t+iLb\)
in increasing order. Test whether the same
Dirichlet GRH estimate that controls each
population also controls distinct prime pairs
by fixing the earlier index and varying \(b\).

* Use \(n=2^{22},2^{21},2^{20},2^{19}\).
  Compare three, four and five independent
  groups under the 23-answer ceiling. Minimize
  first-group work at the four-group threshold,
  and maximize the same lower certificate
  over first-group sizes. Charge endpoints,
  step construction, random bytes, composite
  marks, proof, replay and every binary descent.
  Keep the regular power-of-two option. Check
  the cost of literal series construction and
  any oversampling needed to invert a fold.
* Check every binary support on ten indices,
  every fitting \(n=2,\ldots,5\), \(L=1,2\),
  and \(B=1,2,3\) where the full rectangle
  fits. Check the start restriction, the
  enlarged ordered-pair domain at fixed earlier
  position and every odd descent including
  non-dyadic sizes. Check the actual marker on
  all four classes at \(a=5\) from the preceding
  study using \(n=3,4,7\) and \(B=2\). Seek
  counterexamples to using only the mean, or
  replacing the stepped coefficient by an
  equal-length consecutive window. No fitting,
  target powers or accelerators.

Before running, also minimize total planned slots
for a fixed group count by balancing all uncapped
widths. Require a proof of the discrete optimum
for this lower certificate, including the charge
for each group's possible binary descent. Compare
the four- and 23-group minima and a schedule
using 22 answers.

## Uniform pair control

The same proof allows any fixed positive integer
\(L\le2^{6000000}\) whose prime divisors divide
\(m\). This includes an odd product of wheel
primes. Write \(J=H-(n-1)LB\), \(e=2^{-120}\),
\(\alpha=1.1219496/2^{23}\) and
\(\beta=1.1296183/2^{23}\). The [population proof](quadratic_line_radius_strip_grh.md)
gives \(\alpha<\rho<\beta\) under Dirichlet GRH
for the actual prime fraction \(\rho\).
Here \((H-J)/J<2^{-365240}\). For each fixed
\(b\) and offset the permitted starts cover
exactly \(J\) different indices, hence at least
\(H\rho-(H-J)\) primes.

For \(i<j\), put \(h=t+iLb,\ d=j-i\).
The map \((t,b)\mapsto(h,b)\) is injective.
Enlarge its image to all \(0\le h<H,\ 1\le b\le B\)
and retain only the \(H\rho\) prime earlier
labels. At each such \(h\), later labels are
precisely the integers in one class modulo
\(q=mLd\) in \((N_h,N_h+qB]\). All prime
divisors of \(Ld\) already divide \(m\), since
\(d<2^{22}\) and the wheel covers primes through
\(2^{25}\). Thus the class is reduced and
\(\varphi(q)/q=V=\varphi(m)/m\).

The new upper endpoint is below \(2X\) since
\(qB\le mnLB<X\). Apply the same explicit GRH
inequality at these two endpoints. The count
divided by \(B\) is at most
\[
 \frac1{V\log(X/2)}
   +\frac{2\sqrt{2X}\log(2X)}B
 <\beta .
\]
Indeed the error is below \(2^{-160}\), much
smaller than the outward rounding of \(\beta\).
Thus the joint prime probability is bounded by
\((H/J)\rho\beta\). This uses the true fraction
at the earlier position, retaining the common
factor in both moments.

For \(K\) primes in a group, odd parity has
indicator at least \(K-K(K-1)\). Therefore
\[
 \Pr(K\text{ odd})\ge
 \frac HJ n\rho[1-(n-1)\beta]-n\frac{H-J}J
 \ge g(n)=n(\alpha-e)-n(n-1)\alpha\beta .
\]
The bracket is positive on every tested size.
There is no independence assumption about primes.
The draws for different groups are independent.
The same per-position \(H/J\) charge as for
contiguous windows gives a total false-mark
debit below \(10^{-7}\) over all planned positions.
Use 166,096,600 uniform bits for \(b-1\), and
174,000,128 bits reduced modulo \(J\) for \(t\),
aborting on an incomplete final multiple. Charge
\(2^{-104}\) for all groups combined. Two
prime-researchers independently checked the
domain enlargement, conductor and endpoint bounds.

## Decoding and price

For a group use step \(M=mLb\) and \(A=N_t\).
A single reply is
\[
 [q^{A+(n-1)M}]\Delta(q)^5
    (1+q^M+\cdots+q^{(n-1)M})\pmod 2 .
\]
The coefficient has exactly the desired shifts.
In a nonempty odd group bisect and query the
first half. Continue in the odd half, updating
\(A\) on a move to the right. For the \(j\)-th
group require \(n_j\le2^{23-j}\), so even an
unequal bisection costs at most 23 replies
including the first \(j\). For \(n=2^k\) the
geometric factor consists of the \(k\) binomials
\(1+q^{2^iM}\) multiplied together. A general
length uses disjoint shifted dyadic segments.

The certified success floor is
\(1-\prod_j(1-g(n_j))-10^{-7}-2^{-104}\).
The [rational check](quadratic_line_radius_strip_stride.py)
gives the following bounds rounded down.

| Groups | Dyadic slots | Dyadic floor | First width 3,713,028 |
| ---: | ---: | ---: | ---: |
| 3 | 7,340,032 | .46898357 | .47191429 |
| 4 | 7,864,320 | .50359053 | .50633025 |
| 5 | 8,126,464 | .52038071 | .52302777 |
| 23 | 8,388,607 | .53680705 | .53936345 |

Four groups use 170,048,364 random bytes.
The dyadic plan uses at most 8,388,607 visits
if the positions are expanded again at every
descent. At most 7,864,320 distinct slot
occurrences need to be generated. A stored
flag list would occupy 983,040 bytes. It still
needs to be obtained.

For optimal allocation write \(g(n)=An-Cn^2\).
The maximizing integer is nearest to \(A/(2C)\),
here 3,713,028. Larger widths can be reduced
before minimizing cost. The log miss
\(\log(1-An+Cn^2)\) is strictly convex on the
increasing branch of \(g\), since its second
derivative has numerator
\(2C-A^2+2Cn(A-Cn)>0\). At fixed total the
best integer allocation therefore balances all
uncapped widths within one. Saturate smaller
caps first, then bisect the total. For every
reported minimum the preceding total fails
this certificate.

| Groups | Least slots | First width | Second width | Certified floor |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 6,651,482 | 2,981,466 | 2,097,152 | .5000000034 |
| 5 | 6,225,679 | 2,293,519 | 2,097,152 | .5000000110 |
| 23 | 6,009,649 | 1,956,249 | 1,956,249 | .5000000252 |

Subsequent widths equal their caps. With 22
answers in this independent-group architecture,
even granting success whenever any draw contains
a prime, the union probability is at most
\(1-\prod_{j=2}^{23}(1-2^{23-j}(\beta+e))<
.466736\). Each factor uses a union bound within
a group and independence between draws. This
does not constrain other decoding schemes.

For the four dyadic groups use the
[sum proof and cheaper independent replay](quadratic_line_radius_strip_third.md).
Both terminal paths cost 90.23–101.97 days
under the fused T4 rates. With 75 days for
preparation, endpoints, starts, gap arithmetic,
reconstruction, validation and retries and
1 ms per planned slot, the allowance is
706,007–750,102 seconds per answer. The direct
model still needs about 636,000–717,000 T4-years
on this family.

## Cost of simple folds

Writing all positive odd squares for the first
series through the target already costs over
\(2^{166096402}\) entries. Consider taking the
tape of \(H\) population bits and folding it
cyclically with period \(K Lb\) in index units
before asking the progression. A complete
stride-period fold with \(K=1\) makes the even
number of requested shifts cancel. More generally
any interior tap is indistinguishable from its
translates modulo \(K Lb\) under this single
fold. For every \(K\le2^{365000}\) the period
is less than \(H/4\), while the requested span
is below \(H/4\). At least one translate of a
tap outside its requested span lies in the
population, by continuing toward the farther
edge. Flipping those two cells preserves the
fold and changes the answer on arbitrary tapes.
Avoiding this alias for every singleton requires
\(K Lb\ge H\), hence \(K>2^{365268}\) even at
the largest \(L,b\). This bounds the literal
general-purpose fold. A calculation that uses
additional identities of the theta series
remains open.

## Controls

The [replay](quadratic_line_radius_strip_stride.py)
verified all 45 small allocation optima, 18,432
binary support and draw-domain combinations,
157,696 draws and 78,848 odd descents. Extending
the earlier-index domain was strict in 12,455
cases. There were 633 nonempty support and
domain combinations with no odd draw. On the
four actual classes, all 47 primes among 141
labels were marked and there were no composite
marks. Across 670 legal draws the 331 odd
descents succeeded. Replacing stepped queries
by consecutive ones changed 157 answers.
One M4 run used .25 CPU seconds, .26 wall
seconds and 19,169,280 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_stride.py
~~~

A next test can exploit a square-rich fixed
part of \(M\) by completing the wheel primes
in \(L\). The random odd and even factors of
\(b\) must still be enforced, as must both
endpoints of the norm interval.
