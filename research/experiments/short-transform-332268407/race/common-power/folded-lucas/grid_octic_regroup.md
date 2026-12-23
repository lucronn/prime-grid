# Changing groups during the shared squaring chain

The [six-checkpoint method](grid_octic_powers.md) starts from seven and squares it \(8R=332192592\) times, storing six particular powers. Could a small collection of rational functions represent all those intermediate residues if labels moved freely between functions after every squaring?

For a batch of 4,457,949 of the [6,072,399 surviving labels](grid_octic_strips.md), any fixed dense format below needs on average **more than 94 full residue widths per step**, even with free assignment and free evaluation. At least one frame requires **over 15 TB** of coefficient data. For degree five with a full residue per coefficient the lower bound is **606 widths per step**. Using base 14 in the same method raises the latter bound to **772 widths**, over one year for writes alone at 320 GB/s.

These are lower bounds for a particular representation of the full chain. They count fresh writes of dense coefficients. Retaining values on chip, representing only selected checkpoints, variable precision, sparse coefficients and direct evaluation of the prime signal require separate models. The 4,457,949-label batch is a planning estimate for 50% probability under the local model. The bounds hold for every subset of this size regardless of its prime count.

[Replay, full-grid counts and interval arithmetic](grid_octic_regroup.py) · [Character calculation](grid_octic_characters.md) · [Direct shared-modulus estimates](grid_octic_batch.md)

## A working construction at smaller scale

For labels \(v_i\) with \(\gcd(v_i-v_j,N_{v_i})=1\) when \(j\ne i\), one can interpolate any given states \(z_i\bmod N_{v_i}\). Start with \(P=0,B=1\), then set
\[
 c_i=(z_i-P(v_i))B(v_i)^{-1}\bmod N_{v_i},\qquad
 P\gets P+c_i B,\qquad B\gets B(X-v_i).
\]
This polynomial has degree below the number of labels. Each new term vanishes at the earlier labels. The difference condition holds automatically after the full screen. The moduli themselves can share prime factors.

At \(R=93\), the replay ran 744 squarings of seven on twelve labels in groups of four, realigning the groups every seventh step. Each new state came from evaluating and squaring the preceding polynomial, then interpolating again. All twelve final values agreed with direct powering. Among the intersecting pairs of successive groups, 27 had identical polynomial transitions and 2,523 needed modular reduction. For every realignment and a sample of other steps, the replay checked that
\[
 \prod_{v\text{ in the intersection}} N_v
 \ \bigm|\ \operatorname{Res}_X\left(F(2^{93}X),P_{\rm old}^2-P_{\rm new}\right)
\]
whenever the difference was nonzero. Of these checks 109 included both 459 and 753, whose moduli have gcd 153,841. The multiplicity in this product matters. Interpolation worked but required individual evaluations and an increasing number of coefficients as groups grew.

## Which labels require a long chain?

Write \(T=332192809,\ R=41524074,\ D=2^R,\ t=Dv,\ N_v=F(t)>2^T\), with the [octic polynomial and labels](grid_octic.md). The chain uses \(y_j=b^{2^j}\bmod N_v\) for \(b=7\) or 14. Both have Jacobi symbol \(-1\), since \(N_v=1\bmod8\). The same proof of the Euler decision works for both.

The [cubic calculation](grid_octic_characters.md) uses \(\rho=X+Y(1+2\omega)\) of norm \(N_v\), where \(X=1-4t^3+5t^4\), \(Y=t^2(2-t)^2\) and \(\omega\) is the specified primitive cube root. In the orientation of that calculation the exponent of the cubic symbol of seven is \([t\ne1\bmod3]\). The exponent for two is \(2[t=1\bmod3]\). Indeed \(\rho=1\bmod2\) and the primary associate requires multiplication by \(\omega^2\) up to sign exactly when \(t=1\bmod3\). Reducing that associate modulo the inert prime two gives the claim by cubic reciprocity.

When \(N_v=1\bmod9\), every global sixth root of unity has trivial cubic symbol. This follows for \(\omega\) from the exponent \((N_v-1)/3\bmod3\), and \(-1\) is a cube. A nontrivial cubic symbol of the base stays nontrivial under all squarings. Consequently on the indicated labels **no** chain state is the reduction of a sixth root of unity in the octic field. This is a restriction on the representation of the states, not a compositeness test.

| \(t\bmod9\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Survivors | 674,221 | 674,605 | 675,389 | 674,604 | 675,294 | 674,964 | 674,978 | 673,467 | 674,877 |
| \(N_v\bmod9\) | 1 | 7 | 7 | 1 | 4 | 4 | 1 | 1 | 1 |
| Base 7 obstruction | yes | | | yes | | | yes | | yes |
| Base 14 obstruction | yes | | | yes | | | yes | yes | yes |

This covers 2,698,680 labels for seven and 3,372,147 for fourteen. Removing even the most favorable 1,614,450 labels to reach the modeled batch leaves at least 1,084,230 and 1,757,697 respectively. The replay checked the counts on the final mask. Among 785 scaled inputs, both bases agreed with FLINT on all 12 primes and 773 composites. For the indicated classes, 220,058 states for seven and 281,260 for fourteen avoided the six global roots.

## Model and arithmetic bound

At each of \(J=8R+1\) frames allow any number of formulas \(A(v)/B(v)\) with integer polynomials of degree at most \(d\) and coefficients of magnitude below \(2^h\). A formula may be assigned to any group on which the denominator is invertible and evaluation gives the required residue. Both the partition and all coefficients can change at each step. We count \(2(d+1)h\) bits per formula, ignoring sign bits.

Let \(\lambda\) be a root of \(Z^8F(1/Z)\), \(K=\mathbf Q(\lambda)\), \(\xi=1/(D\lambda)\) and \(\mathfrak a_v=(1-Dv\lambda)\). The [field calculation](grid_octic_characters.md#field-orientation-and-scope) gives norm \(N_v\) and a quotient isomorphic to \(\mathbf Z/N_v\mathbf Z\), with \(\xi\) reducing to \(v\). These ideals are pairwise coprime. A common prime ideal would imply \(v=w\) modulo a rational prime above the screen cutoff 536,838,145, larger than every nonzero label difference. Thus an agreement at several labels counts the **product** of their moduli in the height bound, even when these integers share a factor.

Use the absolute logarithmic height \(H\) in bits. For \(z\ne z'\) in \(K\), if their projective reductions agree at all the assigned ideals, then
\[
 \sum_v\log_2 N_v \le 8\big(H(z)+H(z')+1\big).
\]
Indeed divide the absolute value of their projective cross determinant at each place by the two local maximum norms. At finite places this ratio is at most one, with the indicated extra divisibilities at the assigned ideals. At infinite places it is at most two. Multiplying and using the product formula gives the inequality. Applied to \(z^{2^s},z'\) this replaces the first height by \(2^s H(z)\).

A formula used on an indicated label gives a finite nonzero \(z=A(\xi)/B(\xi)\) outside \(\mu_6\), the roots of unity in \(K\). There is a uniform height floor. Seven splits completely in this field since its Frobenius fixes \(K\) inside \(\mathbf Q(\zeta_{48})\). Modulo every prime above seven, \(z^7\) agrees projectively with \(z\), including at infinity. They differ in \(K\). The same inequality with total ideal norm \(7^8\) gives
\[
 H(z)\ge(\log_2 7-1)/8>0.2259 .
\]
Also \(H(\xi)=R+(\log_2 28)/8\) by the primitive polynomial \(F(DX)\), since all its roots have absolute value below one. Homogenizing the two polynomials yields
\[
 H(z)\le d H(\xi)+h+\log_2(d+1).
\]
For \(d=5,h=T\), take \(M=13,W=32\). Then \(8(H(z)+1)/T\le M\), and \(2^W\) times the height floor exceeds \(MT/8\). Thus any path of \(W\) steps has to leave exact squaring in \(K\) at least once.

## Counting the first departure with moving groups

Keep only formulas assigned to at least one of the \(n\) indicated labels. At frame \(i\) call their count \(k_i\), write \(w_x=8H(x)/(MT)\) for a formula value \(x\), and let \(u_i\) be the average of these weights. Put \(\epsilon=8/(MT)\), so \(w_x\le1-\epsilon\).

Fix any start \(i\le J-1-W\). For each label, let \(s\in[1,W]\) be the first step where the next field value is different from the square of its predecessor. Given the starting formula \(x\), the value just before departure equals \(x^{2^{s-1}}\). Hence \(I_s(x)=[2^{s-1}w_x\le1]=1\). For each destination \(y\) the agreement bound limits the number of such labels to \(M(2^s w_x+w_y+\epsilon)\). This uses exact propagation only up to the first departure. It allows a different partition at every intermediate step.

Writing angle brackets for the average over starting formulas at \(i\), set
\[
 U_{i,s}=\langle I_s\rangle(u_{i+s}+\epsilon),\qquad
 V_{i,s}=2^s\langle w_x I_s\rangle,\qquad c_{i,s}=U_{i,s}+V_{i,s}.
\]
Then \(0\le U\le1,\ 0\le V\le2\), and
\[
 \frac{n}{M k_i}\le\sum_{s=1}^W c_{i,s}k_{i+s}.
\]
To bound the sum, extend just the definitions of \(U,V\) cyclically over all \(J\) frames. Let \(\bar u\) be the mean of \(u_i\). Since \(I_s\le1-w_x+2^{1-s}\), and the mean of \((1-u_i)u_{i+s}\) is bounded by both \(\bar u\) and \(1-\bar u\),
\[
 J^{-1}\sum_{i,s} U_{i,s}\le W/2+2\bar u+W\epsilon,\qquad
 J^{-1}\sum_{i,s} V_{i,s}\le4-2\bar u.
\]
The latter bound sums a doubling series through its last term of size at most two. Two chord bounds for the square root give
\[
 \sqrt{3-U-V}\ge\sqrt3-(\sqrt3-\sqrt2)U-\tfrac{\sqrt2}{2} V .
\]
The cost of increasing \(V\) is greatest at \(U=1\). Consequently the sum of these square roots over valid starts is at least \(LJ-W^2\sqrt3\), where
\[
 L=W\sqrt3-(\sqrt3-\sqrt2)(W/2+W\epsilon)-2\sqrt2 .
\]
For \(q=\sqrt{n/(MW)}\) the square of \(\sqrt{(3-c)k}-q/\sqrt k\) is nonnegative, giving \(ck\le3k+q^2/k-2q\sqrt{3-c}\). Sum over all valid starts and lags. The reciprocal terms cancel except for an upper bound \(Wn/M\) from the last \(W\) frames, since every \(k_i\ge1\). The total formula count obeys
\[
 \boxed{\displaystyle \sum_i k_i \ge
 \frac{2q(LJ-W^2\sqrt3)-Wn/M}{3W}.}
\]

## Write cost and scope

The table uses \(T\)-bit widths, 320 billion bytes per second and 31,557,600 seconds per year. Entries use \(d=5,h=T\). The formula counts round up to integers and the other lower bounds round down. Comparing with separate writes for every label presumes the same squaring schedule.

| Base and coverage | Indicated labels | Formula occurrences, at least | Average widths per frame | Device-years for writes |
|---|---:|---:|---:|---:|
| 7, all survivors | 2,698,680 | 26,483,663,624 | 956.68 | 1.306 |
| 7, modeled batch | 1,084,230 | 16,786,629,041 | 606.39 | 0.828 |
| 14, all survivors | 3,372,147 | 29,604,346,816 | 1,069.41 | 1.460 |
| 14, modeled batch | 1,757,697 | 21,373,448,181 | 772.08 | 1.054 |

For a broader check allow any single fixed \(d\le2^{19}\) and \(h\ge1\). If \(h<T/4\), evaluation at the integer label has height at most \(h+29d\) since \(1+v\le2^{29}\). The cross product for consecutive expressions has magnitude below \(2^{1+3(h+29d)}<N_v\). Modular agreement forces rational equality at that label. The initial rational must be the base itself by the same size argument. Exact squaring soon exceeds the height cap. This excludes such a format for even a single complete path.

Otherwise charge \(u=2(d+1)h/T\ge1/2\) widths per formula. The same \(d,h\) apply throughout. Put \(M=4.01u\). Indeed \(8h/T\ge2\), \(\log_2(d+1)\le d\), and \(8(R+2)<T\) give \(8H(z)/T\le8h/T+d\le4u\), leaving the required slack for \(8/T\).

When \(u\ge734\), one formula per frame already costs over a device-year in this model. Below that, \(d\le1467\), so the single-label cross-product argument also excludes \(h\le0.333T\). In the range \(1.33\le u<734\) take \(W=40\), since even \(5\cdot734\,T/8\) is below \(2^{40}\) times the height floor. Multiplying the occurrence bound by \(u\) gives an increasing expression in \(u\). The leading term is a positive constant times \(\sqrt u\), the epsilon correction is a negative constant divided by \(\sqrt u\), and the endpoint loss is constant.

For \(u<1.33\), the bound \(h>0.333T\) forces \(d=0\). All formulas are then ordinary rationals. Their heights are below \(0.665T\) and at least one bit on the indicated labels. The first departure occurs within 28 steps. At a departure the nonzero integer cross product for the two rational formulas is below \(2^{1+3h}<2^{2T-1650}\) in absolute value. It cannot be divisible by two distinct labels' moduli, since their lcm exceeds this by the [pairwise gcd bound](grid_octic_batch.md). Each start formula determines its exact rational powers until departure. Thus \(n\le k_i\sum_{s=1}^{28} k_{i+s}\). Summing after division by \(k_i\) and applying Cauchy–Schwarz gives \(\sum k_i\ge(J-28)\sqrt{n/28}\). Even with charge 0.666 this exceeds the bound at \(u=1.33\).

Across all these formats the modeled batch requires more than **94.96 widths** for base seven and **120.91** for base fourteen per frame. The ratio of separate to shared write volume is below 47,000. This is a ceiling on compression under the given assumptions. GPU speed and discovery time depend on arithmetic and other costs as well.

## A single large frame

For this argument take **all** \(m=4457949\) labels in the batch. No cubic restriction is needed. Write \(B=dH(\xi)+h+\log_2(d+1)\). At the first \(j\) with \(2^j\log_2 b>B\), the common integer \(b^{2^j}\) has height above every formula value at \(\xi\). The agreement inequality thus applies to every formula, with at most \(8(3B+1)/T\le 3M\) labels per formula. The frame contains at least \(um/(3M)=m/12.03\) full widths, over 15 decimal TB. For \(u\ge m/12.03\) a single formula already has this size. Below it the threshold is crossed within 46 steps since \(B\le4uT/8<2^{46}\).

With \(d=5,h=T\) this happens at \(j=28\) for either base. Evaluating \(8(2^{28}\log_2 b+B+1)/T\) gives at most 31 labels per formula for seven and 37 for fourteen. The respective requirements are at least 143,805 and 120,486 formulas, totaling over 71.65 TB and 60.03 TB. This is aggregate data for one frame, which can be processed in chunks. A variable-size representation can simply retain the common integer at this early step. That possibility is why the fixed-format assumption matters.

## Reproduction

The replay regenerates the [full mask](grid_octic_strips.md), checks both bases and the interpolation path, then evaluates the bounds in 128-bit ball arithmetic. Use Python 3.12, python-flint 0.9.0, NumPy 2.5.5, Node, clang++ and RTK.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_regroup.py
~~~
