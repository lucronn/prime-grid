# Selecting a point that detects every prime in its assigned group

The [two fixed points](grid_eisenstein_curve.md) missed one of 30
known primes. Choosing the point by a small cubic character recovered
**all 30** on the same 1,600 labels. A separate check assigned a
suitable point to **every one of 21,235,644** full-size coordinates
in 2.34 CPU seconds after parameter setup. This assigns tests. The
large scalar multiplications needed for primality are still pending.

[Point selection and certificate](grid_eisenstein_descent.py) · [Independent count](grid_eisenstein_rotation.py) · [Independent coverage check](grid_eisenstein_rotation_cover.py) · [Grid parameters](grid_eisenstein_wheel.md)

## Choosing the group

Use the 75-million grid, \(h^2=-3,\ \omega=(-1+h)/2\),
\(\gamma=(a+bh)/2,\ \pi=1+Za/\gamma\), and
\(N=\pi\bar\pi=1+Z(Z+1)a^2/d\). Choose the sign of b so
\(a+b=0\bmod4\). This gives \(\pi=\omega\bmod2\) and
\(\pi=1\bmod3\). Use an auxiliary prime \(q=11\bmod12\) with
\(2B<q<4B\), and put
\[
 t=q-1,\qquad c=tq,\qquad
 \chi_q=\pi^{(q^2-1)/3}\bmod q .
\]
The residue field has \(q^2\) elements because q is inert. Assign a
coordinate to the first q giving \(\chi_q=\omega^2\).

For a prime N, cubic reciprocity gives
\(q^{(N-1)/3}=\chi_q\bmod\pi\). Also \(t/2\) is odd, prime to 3,
and below \(2B\). Every prime divisor of \(t/2\) divides A and hence
\(Z/d\). Thus \(\pi=1\) modulo each of those primes. Reciprocity
applied to each primary factor gives cubic symbol 1, including when
the rational prime splits. By the [base-two calculation](grid_eisenstein_monomial.md#why-one-power-works),
\(2^{(N-1)/3}=\omega\bmod\pi\). Therefore t is a noncube and c is a
cube at every prime in this group.

At \(q=131111\), \(Z=116859\bmod q\). The classification gave
7,052,942, 7,092,379 and **7,090,323** positions for
\(1,\omega,\omega^2\), respectively. This first group alone exceeds
the modeled sample of 5,628,696 in the two-hit calculation. That
comparison assumes the same unverified prime rate on this subgroup.

Using the first 46 eligible q through 133,283 covered the whole grid.
Four were redundant in that order. The last two assignments were
\((61781,32109)\) at 133,271 and \((4399,2341)\) at 133,283. These
counts precede the separate holdout exclusions.

## Why this fixes the missed prime

On the curve \(y(y+1)=x^3\), put \(P=(w,t)\) where \(w^3=c\).
The point is rational over every prime field in the selected group.
For \(\lambda=1-\omega\) and a finite point \(R=(u,v)\) with
\(u\ne0\), the secant through R and \(-\omega R\) gives
\[
 y([\lambda]R)=\left(\frac{v-\omega^2}{\lambda u}\right)^3 .
\]
When \(u=0\) the image is infinity. The noncube t therefore excludes
P from \([\lambda]E(\mathbb F_N)\).

As in the [curve proof](grid_eisenstein_curve.md#why-every-prime-passes-the-annihilation-check),
the group at a prime is killed by \(ZA=3^m KA\), with full 3-primary
subgroup \(E[3^m]\). On its prime-to-3 part the endomorphism
\(\lambda\) is invertible. On \(E[3^m]\) its image is
\(\ker[\lambda^{2m-1}]\), since \(\lambda^2=-3\omega\) and the two
subgroups have order \(3^{2m-1}\). Since \(KA\) is prime to 3,
\[
 Q=[ZA/3]P\in E[3],\qquad [\lambda]Q\ne O.
\]
This is precisely the part of the 3-torsion with \(x(Q)^3=-1\).

## Evaluating without finding a cube root

Use \(y(y+1)=c X^3\) and input \((1,t)\). Store the original x
as \(wX/W\) for projective coordinates \((X:W)\). All w factors
cancel from the differential ladder. For example, a degree-three
step is
\[
 (X:W)\longmapsto (-(cX^3+W^3):3cX^2W).
\]
Two steps give tripling. After the ladder for \(KA\), take \(2(m-1)\)
steps. The group certificate for a product L of assigned labels is
\[
 \gcd(L,cX^3+W^3).
\]
The multiplier c is invertible modulo every assigned N. The factors
of t are excluded by oddness and \(N=1\bmod A\). The inert prime q
cannot divide the norm of \(\pi\) since \(\chi_q\ne0\). Over an
algebraic closure at any prime divisor of N, scaling by a cube root
of c therefore preserves the [projective formulas](grid_eisenstein_curve.md#coordinate-arithmetic)
and excludes a simultaneous zero of X and W.

If a prime divisor r contributes, neither coordinate vanishes mod r,
and \(c=(-W/X)^3\bmod r\). The weighted curve thus identifies with
the original one over that field. Q and its rotation are independent
3-torsion points because \(x(Q)\ne0\). The [subgroup argument](grid_eisenstein_curve.md#a-gcd-that-only-returns-prime-labels)
forces a subgroup of size \(U^2\), \(r=1\bmod U\) by the Weil pairing,
and \(r\ge(U-1)^2\) by Hasse, with \(U=3^m\). A proper complement
would also be 1 modulo U and force \(N>5K^2U^2\) since \(U>64K^2\).
Thus every contributing r is a prime label, and every prime label
assigned to this q contributes.

## Checks and cost

The original sample of 1,600 labels used the same multipliers and m
values as the earlier test. For the smaller A, use inert primes above
40 with \(q=11\bmod12\) and \((q-1)/2\mid A\). All positions received
an assignment. The previously missed prime at
\(A=37182145,\ F=1,\ m=138,\ (a,b,d)=(17,9,133)\) used q=443.
The 1,181 assigned batches returned exactly all 30 prime labels.
A second sample included \((131111-1)/2\) in A. Of 1,600 positions,
522 qualified for that fixed q. All 10 primes among those 522 were
detected across 324 batches. FLINT checked primality, and independent
affine multiplication on \(v^2=u^3+16c^2\) verified the point results.

For the full grid the first implementation tabulated the character
as a function of \(b/a\) and streamed over all pairs. The second used
the two conjugate rotations of each split prime and added their
indices on the finite circle. It used direct powers on the small
unassigned tail. Both produced the same 46 group counts and no
unassigned positions. The first distribution also agreed with an
independent cyclic convolution that checked every Z modulo 71 on a
reduced grid.

Computing \(X^2,\ W(X+W),\ X^2W\) and
\((X-W)(cX^2-W(X+W))\) uses four full products. Adding
\((c+1)X^2W\) to the last one gives \(cX^3+W^3\).
The resulting implementation still uses **1,273,215,151** full
products for one group, **3.83 times** the base-two count ignoring
small constant multiples. The experiment resolves the misses at a
higher cost than the existing power test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_descent.py
~~~

Use the same command with `grid_eisenstein_rotation.py` and
`grid_eisenstein_rotation_cover.py` for the independent checks.
