# Raw cube bounds for independent midpoint rounding

## Result · December 23, 2026

Fix at most \(D=2^{21}+683\) exact states before drawing a table.
Each table coordinate is an independent uniform 13-bit midpoint.
The same table may serve all D states. For each state the error
in each inverse coordinate, including its carry tail, must have
magnitude strictly below \(2^{-14}\). Errors can depend on every draw.

Let \(c=x^3\bmod(X^n+1)\) be the integer convolution before the trit
multiplier or any carry. The bounds hold simultaneously over all
coordinates and frozen states for each schedule.

| Schedule | Upper bound on \(\max_t\lvert c_t\rvert/(n B^3)\) | Probability of any exception |
| --- | ---: | ---: |
| [Full](gfn_discovery_full_trits.md), \(n=2^{21}, B=C\) | 7.299 | \(<1.083\cdot10^{-11}\) |
| [Half](gfn_discovery_trits.md), \(n=2^{20}, B=C^2\) | 6.772 | \(<1.559\cdot10^{-11}\) |

For the original half-length segment of \(2^{20}+683\) states the
exception bound is \(7.80\cdot10^{-12}\). The earlier Fourier
bounds exceed \(1731.91n B^3\) and \(1165.71n B^3\), respectively.
The new widths are smaller by factors above 237 and 172 within
the \(2\cdot10^{-11}\) segment budget. The bound concerns arithmetic
range. There is zero measured time credit.

For \(H=BI-J\), with J the signed shift, \(Q=ST\), and
\(d=(c-Hk)/S\) with s centered cofactor terms in k, use

\[
 \|d\|_\infty/T \le \|c\|_\infty/Q + s(B+1)/(2T).
\]

Each new field set still needs its own lift, projection and tail
checks. The [16-field counterexample](gfn_discovery_trit_guard.md)
continues to apply to that specific uniform tagged lift.

## One possible threshold bin per coordinate

The proof needs only \(B\ge n\) at the two stated lengths. The
fractional parts r of \(H^{-1}y\) depend only on the exact residue
of y evaluated at B modulo \(B^n+1\). Indeed H maps integer vectors
into the kernel of evaluation and has determinant \(B^n+1\), equal
to the index of this kernel. Equivalent integer encodings have
inverse coordinates differing by integers. Thus the exact scaled
trajectory fixes r before the table, up to the first range loss.
A new segment needs a valid initial recoding and the same conditional
independence hypothesis. Adaptive selection of residues after viewing
the table falls outside this argument.

Put \(L=8192\). For one coordinate write \(Lr=m+\theta\),
\(0\le\theta<1\), \(U=(j+1/2)/L\), and \(j_*=L-1-m\).
Under the [midpoint hypothesis](gfn_midpoint_guard.md),
\(w=r-\lfloor r+U+e\rfloor\) with \(|e|<1/(2L)\).
The floor is zero below \(j_*\), one above it and either zero
or one at \(j_*\). This includes exact grid fractions, where the
draw at \(j_*\) can be counted conservatively.

Let \(\rho\) take values \(0,1/2,1\) below, at and above \(j_*\).
Then \(p=E\rho=(m+1/2)/L\) and
\(z=p-\rho\) is centered in \([p-1,p]\).
The vector z has independent coordinates, \(|z_i|\le1\) and
\(\operatorname{Var}z_i\le1/4\).
Writing \(x/B=(I-J/B)w=z+\delta\) gives

\[
 \delta_i=(r_i-p_i)+(\rho_i-\lfloor r_i+U_i+e_i\rfloor)
             -(Jw)_i/B.
\]

The middle term is bounded by \(1/2\) on the threshold bin and
vanishes elsewhere. This pointwise statement is simultaneous for
all allowed choices of errors. For any one fixed state the count of
threshold bins hit has law \(\operatorname{Bin}(n,1/L)\). For
\(\mu=n/L\) and \(K>\mu\), Chernoff and a union over states give
exception probability at most \(D e^{K-\mu}(\mu/K)^K\). Outside this
event, as \(\|w\|_\infty\le1\),

\[
 \|\delta\|_1\le h=1+(K+\mu)/2,\qquad
 \|\delta\|_\infty\le 1/(2L)+1/2+1/B\le1.
\]

## The distinct triples

For a fixed output t take the unordered distinct triples E whose
indices sum to t modulo n, with wrap sign
\(\sigma_E=(-1)^{\lfloor\sum_{i\in E}i/n\rfloor}\).
There are \(M=(n-1)(n-2)/6\) such triples. Put
\(U_t=6\sum_E\sigma_E\prod_{i\in E}z_i\).
Each even power of \(U_t\) is convex in any one coordinate with
all others fixed, since the coordinate enters affinely.

First apply the chord bound on \([p-1,p]\) to replace each \(z_i\)
by the centered Bernoulli endpoint law. Write \(a=\max(p,1-p)\),
\(b=1-a\). Up to reflection the two values are \(a,-b\)
with probabilities \(b,a\). Apply the chord bound on \([-a,0]\)
to the value \(-b\). This gives the symmetric variable Z equal
to \(a,-a,0\) with probabilities \(b,b,1-2b\). Iterating the
two bounds coordinate by coordinate can only increase the even
moment. Independent Z coordinates have zero odd moments and

\[
 E Z^{2j}=2ba^{2j}\le 2(1-a)a^2\le v=8/27\qquad(j\ge1).
\]

Thus in the paired expansion each distinct index used incurs
at most a factor v, regardless of multiplicity. To modify the
[connected moment proof](gfn_discovery_trit_guard.md#finite-moment-bounds),
fix the final moment order \(2m\) and use

\[
 \begin{split}
 f&=\min(n,nv+3m),\qquad
 b_1=\min(1,v^3+9m/(n-2)),\\
 b_r&=\frac{(6r-1)!!\,f^{r+1}}{6^{2r} M^r}\quad(r\ge2),\\
 A_0&=1,\qquad
 A_j=\sum_{r=1}^j\binom{2j-1}{2r-1} b_r A_{j-r}.
 \end{split}
\]

Here \(E U_t^{2m}\le (36M)^m A_m\). To see this, pair equal
indices in the \(6m\) slots. Every surviving term has a pairing
and at most \(3m\) different indices. Count absolute weights,
charging v once per fresh index. Process the connected components
in order of their first vertex.

* A two-vertex component repeats one unordered triple. At most
  \((n-1)/2\) of the M triples contain a specified index, since
  specifying one further index determines the last. At most
  \(3m(n-1)/(2M)=9m/(n-2)\) of the triples as a fraction meet a
  previously used index. Grant these weight one and charge the
  others \(v^3\). This gives \(b_1\) after dividing by M.
* A connected component of \(2r\ge4\) vertices has \(3r\) edges.
  Choose a spanning tree. The \(r+1\) edge indices outside it
  are free. At each choice at most \(3m\) previously used indices
  can have weight one, and every fresh index costs v. Their total
  weight is at most f. The remaining tree indices are determined
  by successively solving leaf equations. Grant their additional
  weights one and retain the labels for later components. There
  are at most \((6r-1)!!\) slot pairings. Each valid unordered
  tuple admits all \(6^{2r}\) permutations of its slots with
  transported pairings. Each ordering has at least the original
  absolute weight under these relaxations. Dividing by this
  factor and \(M^r\) gives \(b_r\).

The component bounds are uniform in the previous labels, so the
partition by the component of the first remaining vertex gives
the displayed recurrence. Markov's inequality and a union over all
nD outputs give the bound
\(nD A_m[36M/(4.3n)^2]^m\) for \(\max_t |U_t|>4.3n\).

## Repeated triples, squares and perturbations

Write \(R_t=(z^3)_t-U_t\). The two-equal terms have the form
\(3\sigma z_i^2 z_j\) with \(2i+j=t\bmod n\), \(i\ne j\).
The single all-equal term is \(\pm z_{j_0}^3\) where
\(3j_0=t\bmod n\). Thus \(|E R_t|\le1\). Changing one
coordinate can change its occurrence as repeated index by at
most three. As singleton it has at most two matching repeated
indices, differing by \(n/2\) with opposite wraps. Their
coefficient is a signed difference of squares times three,
of magnitude at most three. At \(j_0\) the all-equal term and
the one remaining singleton term together change by at most four.
So each coordinate diameter is at most six. McDiarmid gives

\[
 \Pr(|R_t|>q)\le2\exp(-(q-1)^2/(18n)).
\]

For \((z^2)_t\), remove up to two diagonal entries of magnitude
at most one. The remaining unordered pairs are disjoint, hence
independent. Their terms \(\pm2 z_i z_j\) are centered with
variance at most \(1/4\) and magnitude at most two. The total
variance is at most \(n/8\). Bernstein gives, with \(s=u-2>0\),

\[
 \Pr(|(z^2)_t|>u)\le2\exp(-s^2/(n/4+4s/3)).
\]

Take both exponents at least 56. Each union costs at most
\(2nD e^{-56}\). On the joint good event the negacyclic
convolution norm inequalities and the cubic expansion give

\[
 \frac{\|c\|_\infty}{B^3}
 \le 4.3n+q+3hu+3h^2\|z\|_\infty+h^2\|\delta\|_\infty
 \le 4.3n+q+3hu+4h^2 .
\]

| n | K | h | m | q | u | Final bound divided by n |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(2^{21}\) | 440 | 349 | 53 | 45,979 | 5,496 | 7.29811125 |
| \(2^{20}\) | 278 | 204 | 50 | 32,512 | 3,909 | 6.77124100 |

| n | Threshold count | Distinct triples | Each of two concentration tails |
| ---: | ---: | ---: | ---: |
| \(2^{21}\) | \(<5.475\cdot10^{-18}\) | \(<2.411\cdot10^{-12}\) | \(<4.207\cdot10^{-12}\) |
| \(2^{20}\) | \(<6.697\cdot10^{-23}\) | \(<1.138\cdot10^{-11}\) | \(<2.104\cdot10^{-12}\) |

The [replay](gfn_discovery_trit_envelope.py) adds the four bounds
as rationals before rounding. The exponential estimates use a
Taylor enclosure \(2.71828<e<2.718282\). The union over states
requires only the fixed-state marginal laws, allowing table reuse.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_trit_envelope.py
~~~

At lengths 4 and 8 the replay exhausts unequal Bernoulli endpoints
and symmetric replacements. It checks four even moments per output
and every single-coordinate flip on 272 repeated-term vectors.
The four-bin toy case exhausts 500 admissible draw and recoding
combinations, including a zero fraction and all simultaneous
ambiguity choices. The M4 run took 0.14 CPU seconds and 0.17 elapsed,
with 20,660,224 peak resident bytes on one low-priority thread.
The calculation used no candidate labels or GPU time.
