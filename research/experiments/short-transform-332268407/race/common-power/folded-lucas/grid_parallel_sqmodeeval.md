# Reading the cycle multiplicities with fixed-point traces

The [cycle method](grid_parallel_sqmodes.md) can read every prime
position using only traces modulo five along one smooth exponent
chain. Grouping positions in threes gave **470 trace queries** across
39 reduced rows, including the extra queries to identify all 35 primes
in their 1,050 covered positions. The implementation still computes
large modular powers and gcds. Separate prime tests were faster.
[Single-thread replay](grid_parallel_sqmodeeval.py)

## A trace difference that identifies one mark

Use the [cross exclusions](grid_parallel_sqcross.md). Let P be the
product of the selected labels and A the permutation of all residues
under multiplication by five. Work on either side with
\(D=\ell^s,\ K=D/\ell,\ q=5-\ell\). A marked prime label has
\(p_i-1=\ell^{a_i}q^{b_i}\), where \(a_i\ge s\). Between marks,
\(a_i\) and \(b_i\) are strictly oppositely ordered. Write
\(m_i=(p_i-1)/D\). Define, for \(n\ge1\),
\[
 g_n=\operatorname{Tr}A^n=\gcd(P,5^n-1),\qquad
 \Delta_n=g_{Dn}-g_{Kn},\qquad c_n=\Delta_n^4\bmod5 .
\]
The equality counts solutions of \((5^n-1)x=0\bmod P\). For every
prime power in the product outside the marked primes, the order of
five has \(\ell\)-valuation below s, so its contribution to the two
gcds is identical. At a mark, five has order \(p_i-1\). Therefore
\[
 \frac{g_{Dn}}{g_{Kn}}=
 \begin{cases}p_i& n=m_i j,\quad\ell\nmid j,\\
               1&\text{otherwise.}\end{cases}
\]
At most one i qualifies since \(v_\ell(n)=a_i-s\). At such n,
\(\Delta_n=(p_i-1)g_{Kn}\), whose q-valuation is exactly \(b_i\)
and whose residue modulo five is nonzero. Thus \(c_n\) is the
indicator of these positions. With \(v_q(0)=\infty\), the multiplicity
w of the primitive \(\ell\)-th root in the cycle method satisfies
\[
 v_q(w)=\min_{n\ge1}v_q(\Delta_n)=\min_i b_i .
\]
The minimum of an empty set is infinity here.

## Reaching the output without a full period

Restrict n to the two smooth directions. The resulting formal series
over the field of five elements is
\[
 (1-y)\sum_{a,b\ge0} c_{\ell^a q^b}x^a y^b
                  =\sum_i x^{a_i-s}y^{b_i}.
\]
Each row a is zero or a step function in b. To recover the exact
normalized multiplicity, fix \(B\ge\max_i b_i\),
\(G_a=g_{\ell^a q^B}\). Then
\[
 \sum_{a=s}^{a_{\max}}
      \frac{G_a-G_{a-1}}{\ell^a G_{s-1}}
   =\sum_i q^{b_i}\prod_{a_j<a_i}p_j
   =\frac{w}{K(u-w)} .
\]
Indeed each step multiplies the gcd by one marked prime or leaves
it unchanged. The last identity is the product decomposition in
the [multiplicity formula](grid_parallel_sqmodes.md). Modulo D this
is the digit sum \(\sum_i q^{b_i}\).

For positions alone, use the two cutoffs \(s_2,s_3\). Start at
\(2^{s_2-1}3^{s_3-1}\), increase the two-exponent to the largest
selected one, then increase the three-exponent. The nonvarying
coordinate already covers all marks on the side being traversed.
Every crossed prime multiplies the trace by \(2\bmod5\), since
\(p_i=2\bmod5\) on the balanced grid. All traces are units modulo
five. The ratio of two traces three candidate positions apart is
\(1,2,4,3\) according as the block contains 0, 1, 2, 3 primes.
At most two further probes inside a mixed block recover its positions.

Using separate groups of three per side at the
[6,834,896-label snapshot](grid_parallel_sqholdout.md) takes
2,278,301 initial and block-end probes, plus at most two for each
mixed block. Four positions could hide four marks behind a ratio
of one. For an oracle giving only prefix counts modulo four of an
arbitrary bit string, the all-zero case must leave no unprobed gap
of length four, by comparison with a string containing those four
ones. This restriction concerns the prefix oracle.

## Recovering both unnormalized multiplicities

Choose R bounding the q-valuation of every cycle length, for example
the maximum of the opposite cutoff minus one and the q-exponents
of all selected labels, by the cross exclusion. Set
\(z=5^{K q^R}\bmod P\). Average over \(j=1,\ldots,\operatorname{ord}_P(z)\).
Then
\[
 u=\operatorname{mean}_j\gcd(P,z^j-1),\qquad
 w=\frac{\operatorname{mean}_j\gcd(P,z^{\ell j}-1)-u}{\ell-1}.
\]
A cycle of \(A^K\) of length \(q^\beta d,\ q\nmid d\) splits into
\(q^\beta\) cycles of length d after raising to \(q^R\). This is its
root multiplicity at one. Raising again to \(\ell\) splits each of
these cycles into \(\ell\) exactly if \(\ell\mid d\), the condition
for the primitive root to contribute. Averaged fixed counts equal
cycle counts. This is an exact algorithm, but the period is divisible
by \(\ell^{a_i-s+1}\) for every mark.

## Cost of an ordinary power series

With \(c_0=0\),
\[
 \sum_{n\ge0} c_n T^n
 =\sum_i\left(\frac{T^{m_i}}{1-T^{m_i}}
             -\frac{T^{\ell m_i}}{1-T^{\ell m_i}}\right).
\]
If there is a mark, the first nonzero degree is \(\min_i m_i\).
Every primitive \(\ell m_i\)-th root is a simple pole belonging only
to its term. Indeed all periods are coprime to five and the \(m_i\)
are pairwise incomparable by divisibility. Hence the reduced
denominator degree is at least
\(\sum_i\varphi(\ell m_i)=\sum_i\ell m_i/3\).

This degree is also the dimension over the field of five elements of
the span of the Cartier sections \((c_{5^e n+j})_{n\ge0}\),
\(0\le j<5^e\). With \(L=\operatorname{lcm}_i(\ell m_i)\),
\(c_{5n}=c_n\), so each section is the translation by
\(5^{-e}j\bmod L\). Every translation occurs once \(5^e\ge L\).
On one period the dimension of the cyclic span of the coefficient
polynomial F is \(L-\deg\gcd(F,1-T^L)\), exactly the denominator
degree. The full-size lower bounds follow from
\(p_i-1\ge36\cdot2^{4\cdot83048203}\).

| Side with a mark | First nonzero degree exceeds | Base-five section dimension exceeds |
|---|---:|---:|
| Binary | \(2^{166096307}\) | \(2^{166096306}\) |
| Ternary | \(2^{166096364}\) | \(2^{166096364}\) |

For mixed shifts let \(f(a,b)=c_{\ell^a q^b}\) and let V contain
all forward translates of f. The difference \(f(a,b+1)-f(a,b)\)
has one point \((x,y)=(a_i-s,b_i-1)\) per mark. Suppose there are
M marks. Take its shifts by \(0\le i\le x,0\le j\le y\), evaluated
at the complementary points \((x-i',y-j')\) of the same rectangle.
The square matrix has diagonal one and at most M entries per row.
A basis of its rows must cover every column. Thus
\[
              \dim V\ge (a_i-s+1)b_i/M .
\]
When the point maximizes either coordinate the matrix is triangular
in the corresponding order, giving the full rectangle. For a single
mark in either \(13050000\le r\le13150000\) or
\(39250000\le r\le39350000\), the corresponding dimension exceeds
\(4.3\cdot10^{15}\). These bounds apply to linear spaces containing
the indicated sections. They leave direct arithmetic on a chosen
coefficient open.

## Checks

* At \(P=73\cdot97\cdot13^2\cdot37,\ D=8\) the ordinary series
  had period 72 and Cartier rank 36. Averaging over 104 steps gave
  \((u,w)=(844525,843600)\). At
  \(P=433\cdot2917\cdot13^2\cdot37,\ D=27\) the series had period
  1,296 and rank 360. Averaging over 1,053 steps gave
  \((14553025,14552100)\). Independent CRT cycle counts agreed.
* On 141 three-label products through height 33, both normalized
  multiplicities agreed with the cycle calculation. All 1,269
  section checks agreed with FLINT. At height 33 the two binary
  rectangles had matrix ranks 638 and 594, both full.
* For odd heights 7 through 83, the initial and block-end probes
  numbered 414 and the additional probes 56. Five sides had multiple
  primes. Median CPU milliseconds over three trials, including
  forming the modulus for the aggregate methods, were as follows.

| Height | Covered labels | Triple scan | Two gcds | Separate tests |
|---:|---:|---:|---:|---:|
| 33 | 19 | 0.488 | 0.298 | 0.077 |
| 51 | 31 | 2.872 | 2.105 | 0.203 |
| 83 | 50 | 19.430 | 16.013 | 0.713 |

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqmodeeval.py
~~~
