# How many independent constraints do additional odd levels give?

At \(E=29\), separate signed residue tables reconstructed all 16 binary
and 27 ternary test marks before the square-complement tables did.
The experiment simulated the table inputs with divisor counts.
The [viewer](<../../../../../../Explore Prime Grid.html>)
and FLINT independently agreed on all 43 answers. [Replay](grid_sphere_tracelevels.py)

For the two 100-million-digit strips, a large number of independent
measurements of the whole space can still leave **zero independent
constraints on the target bits**. This result holds even for nonlinear
combinations of the allowed residues inside each query, including
arbitrary products across levels. It assumes arbitrary binary marks on
labels outside the strip. Relations specific to arithmetic marks or
linking different exponents could supply additional information.

## Two actual pairs of pixels

Set \(N(t)=2^E-t^2\), with signed odd \(t\), and take \(E=29\).
The binary pair has the same trace modulo 16 and every odd modulus
through seven. The ternary pair agrees modulo four, nine, and every odd
modulus through seven. All four labels survived trial primes through 127.
Coordinates start at zero in the upper half.

| Pair | Trace | Pixel | Number | Check |
|---|---:|---:|---:|---:|
| Binary | −15,359 | (9,248, 7,198) | 300,972,031 | Prime |
| Binary | −6,959 | (30,822, 1,476) | 488,443,231 | \(521\cdot937511\) |
| Ternary | −11,117 | (23,332, 3,770) | 413,283,223 | Prime |
| Ternary | −13,637 | (15,044, 5,674) | 350,903,143 | \(193\cdot1818151\) |

Keep \(0<|t|<2^{14}\), \(3\nmid t\), \(N(t)\le536838145\), and remove
all possible smaller-order traces using the recurrence below. The binary
panel fixes \(t=1\bmod16\), targeting \(t=1\bmod512\). Each ternary panel
fixes \(t=61\bmod9\) and one residue modulo four, targeting
\(t=61\bmod243\). Here \(61^2=2^{29}-1\bmod243\).
For each target form all eligible companions \(t'=t+d(1+ak)\) in its panel
with \((a,d)=(2,1680)\) or \((3,1260)\), respectively. Prime flags differed
in 41 of 91 binary pairs and 55 of 132 ternary pairs. The panels overlap,
with 1,102 distinct labels checked in both halves against FLINT.

For each odd \(m\le M\) request the parity of marks in each residue
of \(t\bmod m\) or each residue of \(N(t)\bmod m\). Use the mark
\(w(t)=\tau(N(t))/2\bmod2\), where \(\tau\) counts positive divisors.
[These marks](grid_sphere_tracegroup.md) include every prime and some
prime-times-square composites. The table shows the first cutoffs giving
additional independent target equations after eliminating the other
columns. The replay solves the final equations by binary elimination.

| Panel | Labels | Targets | Signed cutoff → rank on targets | Square cutoff → rank on targets |
|---|---:|---:|---:|---:|
| Binary | 556 | 16 | 57 → 11, 59 → 16 | 89 → 16 |
| Ternary, \(t=1\bmod4\) | 363 | 13 | 49 → 13 | 73 → 13 |
| Ternary, \(t=3\bmod4\) | 372 | 14 | 49 → 9, 53 → 14 | 73 → 14 |

## Exact rank of separate tables

Fix the exponent and use either signed traces or square complements. Let
\(C_p(h)\) be the number of allowed observed values modulo \(p^h\)
after local screening, with \(C_p(0)=1\). For any divisor-closed set
of odd levels \(\mathcal M\), the rank is at most
\[
 R(\mathcal M)=\sum_{m\in\mathcal M}
       \prod_{p^h\parallel m}\big(C_p(h)-C_p(h-1)\big).
\]
Equality holds if all allowed residue combinations occur. Indeed the
spaces of functions of the observed values at one prime form a nested
chain. Extend a basis at each step. Products of these basis functions
across primes are independent on a Cartesian product and span functions
at each joint level by the Chinese remainder theorem. Each such product
first occurs at the product of its local levels. This works over
\(\mathbf F_2\) including when the number of allowed values is even.

For odd \(p\ne3\) within the trial screen and \(h\ge1\), put
\(b=p^{h-1}[p=1,7\bmod8]\). Since E is odd, exactly these primes admit
two roots of \(t^2=2^E\bmod p\). The signed and square dimensions are
respectively
\[
 C_p(h)=p^h-2b,\qquad
 C_p(h)=1+\tfrac12\sum_{0\le 2i<h}\varphi(p^{h-2i})-b .
\]
The sum counts each possible even valuation and the leading one counts
zero. Every lift of a nonzero square modulo p is a square. Removing the
forbidden value modulo p therefore removes b square residues at level h.

For binary panels require \(3\nmid t\). The two dimensions at \(3^h\)
are \(2\cdot3^{h-1}\) and \(3^{h-1}\). In a ternary panel fixing a unit
trace modulo \(3^u\), both dimensions are \(3^{\max(0,h-u)}\), since
the sum of two such traces is a unit. Thus adding any level dividing
\(3^u\) alone gives **no new equations**. These formulas also apply to
the scaled controls. Direct elimination agreed with the rank formula
at every odd cutoff through 31 in all six runs.

The following ranks are exact within one large cell at the precision
in the next section, even after removing all targets. For the last
column instead grant all off-strip bits and take the whole strip with
its shared prefix only, including the fixed parity of the traces.
It shows the first M for which the dimension bound reaches the
number of surviving targets. This is necessary for determining
**every arbitrary bit** from separate tables. It says less about finding
just one member of a sparse set.

| Family | Observed value | Rank through 4,096 | Surviving targets | Necessary M |
|---|---|---:|---:|---:|
| [Binary](grid_sphere_cross.md) | \(t\) | 2,846,148 | 12,266,668 | 8,503 |
| Binary | \(N(t)\) | 886,113 | 12,266,668 | 15,787 |
| [Ternary](grid_record_ternary_diagonal.md) | \(t\) | 2,401,391 | 25,378,687 | 13,313 |
| Ternary | \(N(t)\) | 848,343 | 25,378,687 | 23,417 |

## Joint filters at prize size

Allow a query to select by **any** function of all listed residues
simultaneously, real sign and exact ideal order. A query returns the
parity of the selected marks over the full trace interval. Grant any
bits eliminated by the trial screen. This strengthens the
[linear mask test](grid_record_level7_mask.md) in the types of query
and exclusions allowed, at the cost of a larger gap in precision.

Let \(J=\mathrm{lcm}(1,3,5,\ldots,4095)\), so \(3^7\parallel J\).

* Binary. Take \(E=332192841\), \(r=166096393\),
  \(t=1+2^r j\), and the [signed indices](grid_translate_family.md).
  Fix \(t=1\bmod 2^{r-6144}\) and require \(3\nmid t\).
  With all odd levels through 4,096
  the joint modulus is \(d=2^{r-6144}J\). Use the full trial screen
  through \(2^{29}-1\) for off-strip labels. For the target count
  in the table, apply the later difference screen inside the strip.
* Ternary. Take \(E=332192859\), \(r=104795162\) and
  \(t=x+2\cdot3^r j\) from the [lift](grid_record_ternary_center.md).
  Fix \(t=x\bmod 3^{r-4096}\) and any odd residue modulo \(2^{256}\).
  The joint modulus is \(d=2^{256}3^{r-4096}(J/3^7)\). Screen through
  \(2^{22}-1\).

Write \(a=2\) or 3 respectively. For any admissible joint residue y
modulo d choose \(t'=y+d(c+ak)\) with \(k\in\mathbf Z\). At most one
choice of c modulo a lifts to the next required target digit, so use
\(a-1\) other choices. When y is represented by a target itself use
\(1\le c<a\). Choose either real sign and
\(0<|t'|<(4/3)2^{(E-1)/2}\). This ensures
\(N(t')>(2/9)2^{E-1}>10^{100000000}\).
Distinct targets are distinct modulo d because their index differences
are smaller than \(J/3^7\) in magnitude and \(J/3^7\) is coprime
to both strides. The orientation
\(t=1\bmod4\) or \(t=1\bmod3\), respectively, prevents duplicates up to sign.

**Exact order.** Write \(N(t')=nf^2\) with n squarefree. Since
\(n=7\bmod24\), two splits in \(\mathbf Q(\sqrt{-n})\) and the
only units are the signs. The odd trace makes
\((t'+f\sqrt{-n})/2\) a generator of the \(D=E-2\) power of a prime
above two. If the order were \(b<D\), \(b\mid D\), the
[descent](grid_sphere_order.md) gives
\(t'=V_{D/b}\), with \(V_0=2,\ V_1=z,\ V_i=zV_{i-1}-2^bV_{i-2}\)
for odd \(|z|<2\sqrt{2^b}\). Order one forces \(n=7\), eliminated by
screening. The ternary D is prime. For binary
\(D=11\cdot2389\cdot12641\) the remaining proper divisors satisfy
\(11\le b\le D/11<r-6144\). Then \(z^{D/b}=1\bmod2^b\) forces
\(z=1\bmod2^b\) by odd powering and \(z=1\) by the size bound.
The recurrence gives \(V_i=1-i2^b\bmod2^{2b}\) for \(i\ge2\),
contradicting the fixed binary precision. Every surviving label in
these cells therefore has order D.

**Screening.** For each choice of c the k interval has length
\(L=(4/3)2^{(E-1)/2}/(ad)\). Primes through 4,096 have already
been handled by admissibility. Each remaining trial prime excludes
\(m_p\le2\) residues in k. With \(M(z)=\prod_{p\le z}(1-1/p)^{-1}\),
\[
 S=\sum m_p/p \le 2\log(M(2^{29})/M(4096))<1.762.
\]
The replay evaluates the denominator by a finite product and bounds
the numerator by \(e^\gamma\log z(1+0.2/\log^2 z)\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Truncate inclusion-exclusion after seven primes for a lower bound.
On the independent product the gap is at most \(S^8/8!\) by the
next Bonferroni bound. Each simultaneous choice of excluded residues
costs at most one in interval rounding by the Chinese remainder theorem.
There are fewer than \(8(2^{30})^7=2^{213}\) such terms. At least
\[
 (a-1)\left[(L-1)\left(\exp(-S/(1-2/4096))-S^8/8!\right)-2^{213}\right]
\]
labels survive. Arb gives lower bounds of **\(2^{255}\) binary**
and **\(2^{358}\) ternary**, per joint residue, even with a specified
sign. This proves the full Cartesian support used above.

Every target can be paired with a different off-strip label having
the same answers to every allowed predicate. Flipping both bits of
any subset of these disjoint pairs preserves all parity observations,
even adaptively. With ordinary integer counts, a singleton mark could
also be moved between its two positions. The argument leaves open the
cost of producing real table inputs and the use of identities
particular to the divisor counts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_tracelevels.py
~~~
