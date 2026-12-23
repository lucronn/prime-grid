# Reading a flat row with two square series

In the [flat progression](grid_reciprocal_flat.md) every position in one row has the same residue at each small prime of the wheel. This permits a single choice of quadratic form for the whole row. The two binary readings use positive squares, one of 36 small primes p and a scale \(K\le81\). Conditional on producing the readings and completing verification, the fresh capped search has success probability above **50.003415626%**.

The expected number of contributing positive pairs is below **12,650,922** even when charging all 50,000 proposals, including admissible ones beyond the stopping point. That bound concerns the successful matches. The current matching algorithm still builds a list with more than \(2^{166096405}\) entries at the prize height. On 1,680 reduced positions the shared square calculation took 75.28 ms and the direct prime checks took 0.24 ms. [Executable replay](grid_reciprocal_flat_theta.py)

## Choosing one quadratic form per row

Take \(R=qW,\ A=1+qc,\ n_d=A+Rd\) with \(1\le d\le T=5000\) and \(0\le c<W\). Here W is the squarefree primorial at the first cutoff Y for which \(qW\ge 2^N,\ N=332192810\). Each retained row has \((A,W)=1\). A raw ticket t gives \(c=(z+t)v^{-1}\bmod W\), uniform for fixed v and t before observing the uniform z.

For every prime \(p\le947,\ p=3\bmod4\), compute the class number h of discriminant \(-p\) by counting reduced forms. Keep the following choices.

* If \(h=1\), take \(K=1\).
* For \(h=3,5,7\), use the first \(\ell\in\{2,3,5,7\}\) with \(4\ell<p,\ (\ell/p)=1,\ K=\ell^{h-1}\le81\), if one exists.

Order the resulting 36 choices by increasing \((K,p)\), moving \(p=3\) to the end since each prime gives three pairs there. The counts for \(h=1,3,5,7\) are respectively 7, 13, 11 and 5. Select the first j with \((A/p_j)=1\). Omit a row with no such j. Every \(n_d\) in the row has the same character as A since \(p_j\mid W\).

The character can also be read directly from an existing sieve residue \(r_p=-z-v/q\bmod p\), using \(A=q(t-r_p)/v\bmod p\). Thus assigning a level needs only the small residues of q, v and the ticket. No full candidate has to be expanded to make this choice.

## Why the coefficient works

Let \(\Theta(Z)=\sum_{x\ge1}Z^{x^2}\) and
\[
 C_p(n)=[Z^{4Kn}]\Theta(Z)\Theta(Z^p)
       =\#\{x,y>0:x^2+p y^2=4Kn\}.
\]
For odd n coprime to \(pK\), write \(I_p(n)=\sum_{d\mid n}(d/p)\). Then
\[
 2C_p(n)+[n\text{ square}]=
 \begin{cases}
 3 I_p(n) & p=3,\\
 I_p(n) & p>3 .
 \end{cases}
\]

To see this, work in the full ring of integers of \(\mathbf Q(\sqrt{-p})\). The discriminant character at every prime is \(\chi_p(\ell)=(\ell/p)\), including 2. The ideal count at norm n is \(I_p(n)\), by multiplying the split, inert and ramified local counts. For \(h>1\) the chosen split prime \(\ell\) has nonprincipal prime ideals. A principal ideal of norm \(\ell\) would give \(x^2+p y^2=4\ell<p\), forcing \(y=0\) and \(\ell\) a square. Since h is prime, either ideal class generates the class group. Writing one such ideal as \(\mathfrak l\), the h ideals of norm K are
\[
 \mathfrak l^a\bar{\mathfrak l}^{h-1-a},\qquad 0\le a<h .
\]
Their class exponents \(2a-(h-1)\) cover all residues modulo h because h is odd. Each ideal of norm n consequently has exactly one partner of norm K making the product principal. Coprimality of K and n gives the inverse correspondence by unique ideal factorization. For \(h=1\) the partner is the unit ideal.

The generators of the resulting principal ideals have form \((x+y\sqrt{-p})/2\). The equation modulo four already forces x and y to have the same parity. There are two units for \(p>3\) and six for \(p=3\). The axis \(x=0\) is impossible since \(p\nmid Kn\). The axis \(y=0\) supplies two signed points exactly for square n, since K is a square. Grouping the other points by the four sign choices proves the formula.

For a nonsquare n on the selected row, complementary divisors have the same sign under \(\chi_p\). Thus \(I_p(n)/2\) modulo two equals the parity of the number of unordered divisor pairs. The possible factor three is odd, giving
\[
 b(n)= C_p(n)\bmod2=\tau(n)/2\bmod2 .
\]
Every prime is marked. A composite mark requires either a square or \(n=r s^2\) with r prime and \(s>1\), by the exponent criterion for \(\tau(n)=2\bmod4\).

## Reading all positions of a row

Use the [binary decoder](grid_reciprocal_binary.md#geometric-masks) with \(\xi\) of order \(2^{23}-1\). Set \(B=4KR,\ D=4KA\) at the chosen level. The read for \(a=1,3\) on a single row, with coefficients in the binary field, is
\[
 \sum_{d=1}^T \xi^{ad} b(n_d)
  =[Z^{D+BT}]\ \Theta(Z)\Theta(Z^p)\,
       \xi^{aT}\frac{1-(\xi^{-a}Z^B)^T}{1-\xi^{-a}Z^B}.
\]
The quotient is a geometric polynomial. Multiply the result for zero-based row j by \(\xi^{ajT}\) and add across the 1,098 rows. The two 23-bit results identify up to two marked ranks. Higher counts can alias. Every proposal still needs the [order certificate](grid_radial_order_tree.md#certificate).

The replay groups every positive \(x^2<B(T+1)\) by residue modulo B, storing its quotient k. For each positive y with \(p y^2<D+BT\), write \(D-p y^2=B e+s\) with \(0\le s<B\). Only bucket s matters and the position is \(d=k-e\). XOR its two field weights when \(1\le d\le T\). A pair need never be stored. All rows of the same scale K reuse the square table. There are eight possible scales.

## Losses under the capped draw

For one uniform c the chance of admission is \(1/C=\varphi(W)/W\). Conditional on admission, the 36 symbols are independent fair signs by the Chinese remainder theorem. The chance of any admitted uncovered row in all 50,000 raw proposals is at most \(50000/(C2^{36})<2.168\cdot10^{-8}\). The union bound uses the uniform marginal of each raw c, regardless of dependencies through z.

For a composite mark \(n=r s^2\), admission implies \(s>Y>153330000\). When \(s\le 2^{100}\), the prime r belongs to the class \(s^{-2}\bmod q\) in an interval of length \(qW/s^2\). For larger s charge all positions divisible by \(s^2\), including perfect squares. Applying the [summatory calculation's square-tail argument](grid_reciprocal_divisor.md#bounding-composite-marks) directly to the raw uniform c, with \(H=2^{N+44}\), gives the respective upper bounds
\[
 \frac{2\cdot50000\,T(1+2^{-492})}{153330000(221243946-200)\log 2}
   <2.127\cdot10^{-8},
 \qquad
 50000\,T(2^{-100}+\sqrt H/W)<2^{-72}.
\]
Here each count is divided by W since all proposals are charged. Subtracting the three unrounded losses from the flat locator bound of 0.5000341992 leaves more than **0.50003415626**.

## How many matching pairs are there?

Count all positive pairs on admitted covered rows among the 50,000 raw tickets. The bound below is an expectation under their common random start. It also applies before any good-q discrepancy assumption, provided q has the required distinct certified factors.

Fix a level j with parameters \(K,p,h\) and put \(P=\prod_{\ell\le65536}\ell\). A pair satisfies
\[
 x^2+p y^2<4K R(T+1),\qquad x^2+p y^2=4K\bmod q.
\]
Its value \(n=(x^2+p y^2)/(4K)\) determines at most one pair \((c,d)\), by dividing \((n-1)/q\) by W. Hence the expected contribution to this level per raw ticket is bounded by a lattice point count divided by W.

Modulo each prime \(r\mid q\) the conic has \(r-(-p/r)\) points. For example, summing the quadratic character of \(4K-p y^2\) over y gives \(-(-p/r)\) by the usual difference-of-squares count. The density of this condition modulo q is at most \((1+2^{-492})/q\).

At the small primes require \(4K\mid x^2+p y^2\), that n is a unit modulo P and that the previous \(j-1\) choices give negative signs. The exact density modulo \(4KP\) is
\[
 \rho_j=\frac{h}{2K}\,2^{1-j}
        \prod_{\ell\le65536}(1-1/\ell)(1-\chi_p(\ell)/\ell).
\]

* The required parity \(x=y\bmod2\) costs one half. Given parity, \(a=(x-y)/2,\ b=y\) are uniform modulo KP. Their norm is \(F=a^2+ab+(p+1)b^2/4\), and \(n=F/K\).
* For \(\ell\nmid K\), nonzero norms have density \((1-1/\ell)(1-\chi_p(\ell)/\ell)\). In the split case the norm is a product of two uniform residues. In the inert case it is a finite-field norm. Both are uniform on units after excluding zero. At the ramified p only squares occur, as required by the level choice.
* For \(\ell^e\parallel K\), the chosen prime is split. The two distinct linear factors lift modulo \(\ell^{e+1}\), giving a product of independent coordinates even at \(\ell=2\). Its valuation is e with probability \((e+1)\ell^{-e}(1-1/\ell)^2\), and the quotient after removing \(\ell^e\) is uniform on units. The additional factor is \(h/K\).
* Each earlier sign costs exactly one half by unit uniformity at its own prime, including when that prime divides K.

To bound edge effects, tile the positive quadrant by squares of side \(M=4KPq\). Every tile meeting the ellipse lies within the quarter ellipse with radius enlarged by \(M\sqrt{1+p}\) in the norm \(\sqrt{x^2+p y^2}\). Since P has 94,027 bits, \(\log_2 q<110948864,\ K\le81,\ p\le947\), the relative radius increase is below \(2^{-54000000}\). The enlarged area and the q-density correction together cost less than \(1+2^{-490}\).

Multiplying the area by the local densities and dividing by W gives the bound over all proposals
\[
 50000\,\pi(T+1)(1+2^{-490})
       \sum_{j=1}^{36}\frac{K_j\rho_j}{\sqrt{p_j}}
   < 12650921.904 .
\]
The small-prime restrictions in this estimate can be strengthened by increasing P while the period remains small compared with the ellipse. Finding only the contributing pairs efficiently is the remaining computational problem.

## Limits on a cheaper read

For any fixed admissible A, R and chosen level, extend the row to \(n_d=A+Rd\) for all positive d. The number of marks through \(d\le U\) is \(\Theta(U/\log U)\). The lower bound follows from the prime number theorem for the fixed reduced progression. For the upper bound, use \(n\le A+RU=X_0\). Squares contribute \(O(\sqrt{X_0})\). Sum \(\pi(X_0/s^2)\) through \(s\le X_0^{1/4}\) to obtain \(O(X_0/\log X_0)\). Larger s contribute \(O(X_0^{3/4})\) even on dropping primality. Constants here may depend on the progression.

The entire sliding row read \(S(k)=\sum_{d=1}^T \alpha^d b(n_{k+d})\), for \(\alpha=\xi\) or \(\xi^3\), has the same support growth. A mark affects at most T windows, and
\[
 S(k)+\alpha S(k+1)=
 \alpha b(n_{k+1})+\alpha^{T+1}b(n_{k+T+1}).
\]
Since \(\alpha^T\ne1\), every mark at \(k+1\) forces one of those two windows to have nonzero output.

Consequently a fixed finite automaton reading digits of k in any base \(b\ge2\) cannot produce the exact read for all k. Allow leading zeros. The fraction of nonzero outputs on all length-m strings would be a fixed finite matrix power between two vectors, using the average digit transition. Such a sequence tending to zero decays exponentially by its finite linear recurrence. The support estimate gives order \(1/m\). The argument concerns fixed machines over unbounded heights. It leaves height-dependent algorithms open.

## Checks

The replay counted 15,536 coefficients directly across all 36 levels and compared 7,279 split nonsquare cases with ordinary divisor parity. It also checked 178 local densities and unit distributions by enumeration. For \(q=29\cdot31,\ W=2310,\ T=4\), the applicable levels 7, 11 and 3 covered 240, 120 and 60 rows. The other 60 admissible shifts were skipped. All 420 pairs of geometric readings agreed with independent character sums. Their 2,041 positive pairs gave 540 actual prime marks and 19 additional marks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_flat_theta.py
~~~
