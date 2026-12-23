# One quadratic sequence of addresses on the wheel

A single random grid of **8,388,608** eligible numbers gives a **50.70474%**
lower bound on proposing a prime under Dirichlet GRH, **if** the first
marked label can be found exactly. It needs 28 levels of the even
coordinate and at most one primality proof plus its independent repeat.
Compared with the [112-row construction](proth_diffusion_pascalorbit.md),
this reduces the number of possible positions by a factor of 14.
The earlier [two-wheel construction](proth_diffusion_pascalwheel.md)
already had this total count across two draws.

I computed the branch of every address, certified isolation across the
whole grid and constructed one complete row and degree. The coefficient
values remain unknown. A sweep took 0.075213 CPU seconds after setup.
The [row separation test](#where-can-the-rows-be-reused) shows why
reusing identical intermediate rows in this calculation runs into
trouble long before it reaches the shared prefix.

[Replay](proth_diffusion_pascalarc.py) ·
[Contraction of whole blocks](proth_diffusion_pascalbasis.md)

## Grid and selection rule

Use the [wheel with random origin and step](proth_diffusion_pascalwheel.md)
with twice its width. Set
\[
\begin{gathered}
 m=332192807,\quad s=117000001,\quad r=s-2,\quad T=2^{23},\quad H=28,\\
 Z=2^{25},\quad W=\prod_{5\le p\le Z}p,\quad F=2^s W,\quad
 L=2^{166789890},\qquad J=L/1024 .
\end{gathered}
\]
The product is over primes. Draw independent uniform integers
\(0\le u<L,\ 0\le v<J\). Use
\[
 w_t=W(4L+1+3u+3t(L+v)),\quad k_t=2^r w_t,\quad
 N_t=1+4k_t,\qquad 0\le t<T .
\]
With \(b=5+3T(1+1/1024)=25190405<2^{25}\), all satisfy
\[
 10^{100000000}<2^{m+3}<N_t<bFL<2^{m+27}<2^{3s-1}.
\]
They are \(17\bmod24\), coprime to all primes through \(Z\).
This uses \(17\cdot2^{m+1}/16<FL<2^{m+2}\) and \(W=1\bmod3\).

Call a label marked if the number of positive solutions of
\(N_t=X^2+Y^2,\ 2\le\nu_2(Y)<H+2\) is odd. Reject the draw if
the isolation check below fails. Otherwise find the least marked
label, returning no proposal if empty. Apply the [base-three proof](proth_diffusion_pascalwheel.md#certificate-for-this-family)
to the proposed integer. It requires \(3^{(N-1)/2}=-1\bmod N\).
Writing \((N-1)/2^s=x+2^s y,\ 0\le x<2^s\), require \(y=0\)
or \(x^2-4y\) negative or nonsquare. The proof is unconditional.
Repeat independently on a discovery.

## Reading one bit

Use \(h=m+60,\ P=2^h\) and \(z\) formal. Write \(t_0=\Delta(z)\)
for the positive odd-square series over the binary field. Use
\[
 f(t_0)=\sum_{a=0}^{H-1}t_0^{2\cdot4^a},\qquad G=t_0 f(t_0)^8 .
\]
The coefficient of \(z^{N_t}\) in \(G\) is the mark. At these
exponents both coordinates are necessarily prime to three. For other
exponents we keep the unrestricted square series.

Build the [binary table](grid_parallel_pelldiskmix.md) conceptually,
injecting a single \(t_0\) in row zero just before steps
\(1,3,\ldots,2H-1\) numbered from zero. The even powers in each
input term halve until its injection. At height \(h\) write the
polynomials as \(C_g(t_0)\). The
[isolation argument](grid_parallel_pelldisklowrank.md#isolating-a-coefficient)
uses only \(G=t_0 f^8\) with \(f(0)=0\), as in the
[general-input proof](grid_parallel_pelldiskreversebound.md#leading-term-of-the-selected-projection).

For each \(k=k_t\) put \(x=k^2\bmod P,\ e=\lfloor k^2/P\rfloor\bmod2\).
Require \(x\ge 2^{m+26}\) on the entire grid. This gives \(x>3k/2\).
Since \(3r>h+1\), the inverse of \(j\mapsto j(j+1)\) on the even
branch is \(k-k^2\bmod 2P\). The linear approximation \(k\) alone
would give the wrong residue on every accepted label. Put \(d=x-k\).
Folding the inverse by \(a\mapsto\min(a,2P-1-a)\) gives
\[
 j=\begin{cases}d-1&e=0,\\ P-d&e=1.\end{cases}
\]
Indeed the unfolded residue is \(-d-eP\bmod 2P\). Both \(d-1\)
and \(P-d\) are at least \(k/2\), so \(j(j+1)/2\bmod P=k/2\)
is isolated. With \(g(i)=i\mathbin{\rm XOR}(i\gg1)\) the result is
\[
 \boxed{\quad M=g(d-1)\mathbin{\rm XOR}(eP/2),\quad
 A=d-1-\frac{d^2-x}{P},\quad
 c_t=[t_0^{(A-\operatorname{wt}(M))/2}]C_M.\quad}                 \tag{1}
\]
Reflection across \(P-1\) toggles only the top Gray bit and leaves
\(A=j-(j(j+1)-k)/P\) invariant. The low **116,999,998** mask bits are
zero because \(2^r\mid d\). A one in (1) is the first nonzero bit
of this row. The two possible orientations have the same weight
formula. The quotient in (1) is the high part of \((d/2^r)^2\)
after dropping \(h-2r\) bits. Reading the location still requires an
algorithm for its value.

### Testing all folds without a large square per label

Put \(n=h-2r=98192869\). Only \(w_t^2\bmod2^{n+1}\) is needed
for \(x,e\). Write \(w_t=w_0+Bt\) and take the three coefficients
of this quadratic modulo \(2^{n+1}\) separately. The corresponding
normalized fractions, each truncated down to 112 binary places,
give the phase \(k_t^2/(2P)\bmod1\) with a one-sided error below
\[
                   (1+t+t^2)2^{-112}<2^{-65}.
\]
The high 64 bits of the truncated sum, rounded down, are therefore
either exact or one unit low modulo \(2^{64}\). The implementation
evaluates the low three 16-bit limbs first and carries into a wrapping
64-bit high limb. The 16-bit products and sums fit since \(t<2^{23}\).
If the estimate could cross a half-turn or fail the guard, recompute
the phase from the exact coefficients. Otherwise the high bit gives
\(e\), and the low 63 bits must be at least \(2^{29}\).

The same sweep can remove additional layers. A positive guard
at a smaller modulus guarantees it for all larger moduli. At each
good parent of width \(P'\), the folded parent index \(j'\) obeys
\(k\le 2(P'-1-j')\). An offset \(a\ge1\) in the
[reverse step](grid_parallel_pelldisklead.md#one-step-back) would
require \(k>a(2P'-1-2j'-a)\). Already \(a=1\) fails and the cost
increases through the allowed offsets. Hence the parent is unique.
On the control draw the guard holds through **six** lower layers.

## Chance of selecting a prime

For fixed \(v,t\), \(w_t\bmod2^n\) is uniform since \(3W\) is odd
and \(2^n\mid L\). The guard fails when \(w_t^2\bmod2^n<2^{n-34}\).
Given \(\nu_2(w_t)=a\), the odd square part is uniform on residues
one modulo eight at width \(n-2a\) when this width is at least
three. Every such residue has four odd roots. For \(a\le49096416\)
the conditional failure probability is exactly \(2^{-34}\) by
counting a whole number of eight-term intervals. Charge the rest in
full. A union bound costs at most
\[
                 D=T(2^{-34}+2^{-49096417}).
\]

Let \(V=\varphi(3F)/(3F)\), \(\rho=\prod_{p\mid W}(1-\chi_4(p)/p)\).
The [wheel replay](proth_diffusion_pascalwheel.py) gives
\(.032396<V<.032401\) and \(.954<\rho<.955\).
Use \(\epsilon=2^{-1000}\) and
\[
 p_-=\frac1{.032401(m+27)\log2}-\epsilon,\qquad
 p_+=\frac1{.032396(m+3)\log2}+\epsilon.
\]
Under Dirichlet GRH the expected number \(Z_0\) of primes lies
between \(Tp_-\) and \(Tp_+\).
For a pair \(i\ne j\), condition on \(u+iv\). On this fiber \(N_i\)
is fixed and \(N_j\) runs in a progression of step \(3F|i-j|\).
All primes of the gap divide \(3F\), so the totient ratio stays
\(V\). The [two-endpoint bound](proth_diffusion_pascalwheel.md#prime-and-pair-probabilities)
still fits \(E_*=2^{166096419+30}\) at the increased upper exponent.
The marginal error is at most \(E_*/L\). The error after summing
fiber lengths and their endpoints is at most \((1024+T)E_*/L\)
per pair. Thus
\[
 \mathbb E Z_0(Z_0-1)\le T(T-1)(p_+^2+\epsilon),\qquad
 \Pr(Z_0>0)\ge\frac{4Tp_--T(T-1)(p_+^2+\epsilon)}6>0.53881855 .
\]
The integer inequality follows from \((Z_0-2)(Z_0-3)\ge0\) at
positive counts and equality of the indicator bound at zero.
The [full-composite and omitted-point counts](proth_diffusion_pascalwheel.md#full-composite-marks)
give losses at most
\[
 C=T\left(\frac1{.032396(m+3-100)\log2\ Z}+2^{-50}\right)+\epsilon,
 \qquad U_H=\frac{\pi b\cdot .955}{9\cdot2^H}+\epsilon.
\]
Here a composite full mark must be a prime times a square with
square root above the wheel limit, and each omitted point fits the
signed half disk of squared radius \(bFL\). The larger width is
included in both bounds. Even \(2^{100}E_*/L<\epsilon\).
On the complement of these losses and guard failure, the first mark
is a prime if there is one. Subtracting \(C+U_H+D\) gives the floors
below. They concern fresh random draws with exact readout. Independent
review reproduced the guard estimate and the 28-level calculation.

| Levels | Selection lower bound |
|---:|---:|
| 27 | 47.5764% |
| 28 | 50.70474% |
| 36 | 53.82080% |

## Where can the rows be reused?

On the deterministic control, all **8,388,608** reverse calculations
use disjoint sets of Gray rows through **166,096,421** reverse steps.
The test needs only three pairs of floor sums. It addresses explicit
reuse of identical rows. It leaves room for algebraic relations between
different rows of the actual polynomial.

At height \(c\) put \(Q=2^c\). Let \(j_t\) be the fold of
\(k_t-k_t^2\bmod 2Q\). For any possible contributing row \(I\),
the [order excess bound](grid_parallel_pelldiskreversebound.md#exact-row-test)
requires
\[
 k_t>E_I(j_t)\ge |I-j_t|\min(j_t,Q-1-j_t).
\]
For \(I<j_t\) use the excess \((j_t-I)(j_t+I+1)\), and for
\(I>j_t\) use \((I-j_t)(2Q-1-I-j_t)\).
The same proof applies to the corrected inverse at the high reading
since \(j(j+1)\equiv k_t\bmod 2P\) and
\(PA-j(P-1-j)=k_t\) at the high reading. Folding retains the
congruence modulo \(2Q\) at every cut. All folds from larger to smaller
widths are 1-Lipschitz and take endpoints to endpoints.

Set \(D_0=2^{166096417}\). Suppose all folded centers are at least
\(D_0\) from each endpoint and from each other. Then every contributing
row is within \(2^{166096415}\) of its own center by \(k_t<2^{m+25}\).
The intervals are disjoint here and at every higher cut up to \(h\).
For \(c=166096446\) we have \(c+1\le2r\), so the unfolded centers
are simply \(k_t\bmod 2Q\). It suffices to check three families of
distances from multiples of the indicated modulus, each strictly
above \(D_0\).
\[
\begin{array}{c|c|c}
\text{argument}&\text{index}&\text{modulus}\\\hline
 k_t&0\le t<T&Q\\
 2^r B i&1\le i<T&2Q\\
 2^r(2w_0+B i)&1\le i\le2T-3&2Q
\end{array}
\]
These cover endpoints, differences and reflected sums. Folding can
reduce a reflected distance by one. Divide the arguments by
\(2^{c-63}\) and round the two linear coefficients down, allowing
\(2T\) units for their accumulated errors. For an arithmetic progression
\(a+bi\), the number within integer radius \(R_0\) of a multiple of
\(M_0\) is the sum of
\[
 \left\lfloor\frac{a+bi+R_0}{M_0}\right\rfloor-
 \left\lfloor\frac{a+bi-R_0-1}{M_0}\right\rfloor
\]
over the indicated indices. Euclidean division evaluates these sums.
The replay checks \(c=166096442,\ldots,166096455\) until the first
success. A failed sufficient test tells us nothing about actual overlap.

At \(c=166096455\), the same separation holds on random draws
except with probability below \(2^{-12}\). In units of \(2^r\),
the initial value and slope are independent uniform residues modulo
\(2^{c+1-r}\). The endpoint probability is at most
\(2D_0/Q+2^{r-c}\) per label. Each difference or reflected sum is
uniform on multiples of a divisor at most \(2^{23}\) of the modulus,
costing at most \(D_0/Q+2^{r+23-c}\) per index. The union bound over
the three progressions suffices. This observation is independent of
the selection rule, which never requires separation.

At \(c=166096455\) each formal reading still has at least
\(2^{166096351}\) possible input rows by the
[aligned-block estimate](grid_parallel_pelldiskreversebound.md#how-many-rows-are-forced),
since \(3\cdot2^{c+166096351}<2^{m+1}<k_t\).
At \(c=166096446\) the same argument gives \(2^{166096360}\)
per reading and at least \(2^{166096383}\) distinct formal rows
on the control by separation. At \(c=166096403\), every row is
formally possible. The actual
polynomials have a different obstruction there. After the last
injection the weight \(A=2a+\operatorname{wt}(g(I))\) satisfies
\(A\le Q\) by the update \(2A'=A+I\), starting with weight two
at each odd insertion. Hence \(a\le Q/2\). The basis order at any
place is at most \(Q-1\). Thus every individual nonzero monomial
in the projected numerator begins below
\[
           (2Q)^2+8Q(Q/2+Q-1)<16Q^2=2^{m+3}<N_t .
\]
Leading terms alone miss the requested exponent. A useful contraction
must retain later coefficients or exploit cancellations between rows.

### A limit on sharing nearby powers at every cut

Across all levels, two different labels on the control cannot use the
same Gray row at degrees within \(E=2^{67903525}\) of each other
with both contributions within E powers of their respective leading
terms. On a fresh grid the same conclusion with \(E=2^{67903500}\)
holds except on a set of probability below \(2^{-12}\), counting the
preceding separation exception as well. This rules out one way of
sharing a short coefficient window across labels. A method combining
distant terms or exploiting the actual input can evade this test.

For the proof let \(C=166096455\) on fresh draws, \(166096446\)
on the control. The higher cuts have disjoint rows. For \(c\le C\)
use \(j=j_t\) and put
\[
 n_t=\frac{k_t-j(j+1)}{2Q},\qquad M_c=2^{2r-c-1}.
\]
A degree a of row I reaches the requested exponent after
\(\ell=n_t-a-\lambda_I(j)\ge0\) further normalized powers in the
projected product. This includes the projection of the odd-square
denominator. The leading term is at
\((2j+1)^2+8Q(a+\lambda_I(j))\), and subsequent increments are
multiples of \(8Q\).

We have
\[
 n_t\equiv\left\lfloor\frac{k_t+Q}{2Q}\right\rfloor\pmod{M_c}.
\]
Indeed take \(z=k_t\bmod 2Q\). The subtracted square in the quotient
is \(z^2/(2Q)\) for the low fold and \((2Q-z)^2/(2Q)\) for the
high fold. Both are multiples of \(M_c\) when \(c\ge r\). For
\(c<r\) we have \(j=0\) and the quotient is exact.

For fixed I the orders \(\lambda_I(j)\) for any two labels differ
by at most c in circular distance modulo \(M_c\). At \(c<r\)
they coincide. Otherwise \(j\) is zero or minus one modulo \(2^r\).
The [scalar orders](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
are constant for bits below \(r-1\) and zero or one modulo
\(2^{r-1}\) at the remaining bits. This modulus is divisible by
\(M_c\).

Check \(\operatorname{dist}(\delta B,2^r\mathbb Z)>2^{r-b_0}\)
for all \(1\le\delta<T\), with \(b_0=24\) on the control and
40 in the probability bound. The same two floor sums work, using
the top 64 bits of \(B\bmod2^r\) and adding T units to the radius
for truncation. The rounded quotients \(n_t\) for two distinct labels
are then at circular distance at least
\(M_c 2^{-b_0}-1\ge4E-1\). Two input degrees differing by at most
E and two tail offsets in \([0,E]\) would allow distance at most
\(2E+c<4E-1\), a contradiction.

The slope B is uniform modulo \(2^r\) on fresh draws. The gap test
fails with probability at most \(T(2^{-39}+2^{22-r})\) by counting
multiples of the two-part of each gap. Adding the earlier endpoint
and pair bounds gives less than 0.000168 in total. This estimates
the frequency of the structural obstruction over the draws. It adds
no loss to selection. An independent 128-bit floor-sum calculation
verified the control separation and the stronger slope check.
The reduced replay checked 2,097 pairs of formal degree endpoints,
including 694 reflected places.

## Replay and budget

* Direct counts agreed on **1,462** isolated positions, including
  619 marks. On short affine grids another **1,620** isolated readings
  agreed with direct enumeration and independent root lifting.
  Both orientations occurred, 909 and 711 times. All 483 eligible
  one-parent tests passed. There were 54 accepted lines, 48 with a
  mark, and 954 rejected by the reduced isolation test.
* The reduced table builds took 1.089047 CPU seconds. Short-grid
  reads took 0.001865 seconds, direct counts 0.009062 and all
  3,840 direct certificate decisions 0.001896. FLINT agreed on every
  decision. There were 8,192 independent phase comparisons, 2,642
  cyclic counts and 1,020 reverse-cut comparisons with 16,899 terms.
* Full-size test seed 947 gave 4,192,373 and 4,196,235 orientations,
  zero exact fallbacks and phase-estimate XOR 14453461404447763606.
  Setup took 1.395125 CPU seconds, the three modular products 0.797118
  and the scan 0.075213. Five independent reduced squares agreed.
  The first full address took 0.629879 seconds including checks. Its
  mask and degree have 332,192,866 and 332,192,864 bits respectively.
  The complete low-priority M4 replay took 6.587825 Python CPU seconds,
  7.13 elapsed, with 1,015,119,872 peak resident bytes. Pilots and
  independent reviews were additional. GPU and cloud use was zero.

The [direct baseline](grid_inspector.md) is still 165,480 T4 GPU-years
before confirmation for a modeled 50% discovery chance. At three
or four times the 2,256,001-second reference per proof, reserving
1,000 setup seconds and two proofs leaves **17,998,994** or
**13,486,992 seconds** in a year. A serial evaluator
visiting all labels would have 2.146 or 1.608 seconds per label
on average including overhead. The selection computation and the
actual proof time on this family are unmeasured. Priority and
publication are additional [award requirements](https://www.eff.org/awards/coop/rules).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalarc.py
~~~
