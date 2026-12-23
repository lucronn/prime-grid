# Inverse triangular series at the required pentagonal offsets

## Protocol · 2026-12-19

On the [actual square step](quadratic_line_radius_strip_square_budget.md)
test the reverse of the [triangular collapse](quadratic_line_radius_strip_triangles.md).
Use \(E(t)=\prod_{j\ge1}(1+t^j)\) over the binary field,
\(A=E^{-3}\), \(G=\sum_{i<k}t^{di}\), \(d=W^2/3\),
and \(s=(N_{\rm last}-13)/24\). Predict that a finite
geometric mask cannot annihilate any dyadic subsequence of
\(GA\), even after combining different subsequences with
rational weights. Bound the distinct sparse inverse lookups
after cancelling repeated arguments, counting both edges.
Charge the literal lookup method even if each queried bit
were free to compute.

* On heights 3 and 5 use the first, middle and final windows
  at every fitting dyadic width through 32. Use wheel 1 at
  height 3 and wheels 1, 7 and 35 at height 5. Compare the
  collapsed, masked and explicitly cancelled answers to direct
  positive-square parity. Check the inverse by multiplication
  and the ordinary-partition formula on its first 4,096 bits.
* Check the mod-two Hecke witnesses at moduli 8 and 16.
  On the first 131,072 coefficients compare ranks at dyadic
  cuts 1 through 8 for \(A\) and for \(GA\) with \(d=243\),
  \(k=16\). These finite ranks are separate from any proof
  about infinite series. One low-priority thread, toy powers
  only. Reject the arithmetic on any disagreement.

## What has to be read

Write \(P_a=a(3a-1)/2\) for \(a\in\mathbb Z\). By the
[Euler section](quadratic_line_radius_strip_other_forms.md)
and Frobenius, a window answer is
\[
 [t^s]G E^{13}
     =\sum_{16P_a\le s} [t^{s-16P_a}]\,G A .
\]
All requested inverse arguments have the same four low
bits before expanding the mask. For \(k=2^b\) the geometric
polynomial has the short product
\(\prod_{j<b}(1+t^{2^jd})\). A shift and XOR per factor
is cheap on a short packed prefix. It still operates on that
prefix. A scalar expansion gives \(k\) terms. There is also
an exact individual formula in terms of ordinary partition
parity \(p(n)\),
\[
 A(t)=E(t)/E(t^4),\qquad
 [t^u]A=\sum_{\substack{P_a\le u\\P_a\equiv u\bmod4}}
                   p((u-P_a)/4)\pmod2 .
\]
Combining all the outer terms first gives
\(E(t)E(t^4)^3\), since \(E^{16}/E(t^4)=E(t^4)^3\).
This cancellation returns the known two-variable count
\(24s+13=(6a-1)^2+12(2j+1)^2\), with the prescribed
shifts. Its cost is still the cost of evaluating that count.

### The finite sparse arguments

Each slot index \(s_i=s-di\) exceeds \(2^{332192804}\)
by the [population bounds](quadratic_line_radius_strip_square_budget.md).
All \(|a|\le2^{166096399}\) are admissible at **every**
slot, since \(16P_a\le32a^2\) for nonzero \(a\).
The pentagonal arguments are distinct within a slot.
For two slots, \(s_i-16P_a=s_j-16P_b\) requires \(16\mid j-i\)
because \(d\) is odd. Then
\[
       (a-b)(3(a+b)-1)=2d(j-i)/16.
\]
For fixed \(i<j\) there are at most
\(2\tau(2d(j-i)/16)\) solutions by choosing a signed
divisor and solving for \(a,b\). Here
\[
 d=3^{69863443}P_{24}^2,\qquad
 \tau(d)=69863444\cdot3^{1077869}<2^{1708450}.
\]
The other factor \(2(j-i)/16\) is below \(2^{13}\).
There are fewer than \(2^{32}\) slot pairs. An argument
with multiplicity \(v\) loses at most \(2\binom v2\)
terms on reduction modulo two. Fewer than \(2^{1710000}\)
terms therefore cancel over the entire expanded window,
leaving more than \(k\,2^{166096399}\) inverse reads.
This bounds repeated-argument cancellation before inspecting
the bit values.

## No dyadic zero sections, even after finite masking

Let \(G\in\mathbb F_2[t]\) be any nonzero polynomial and
\(B=GA=\sum b_n t^n\). For \(m=2^h\) put
\(B_r(t)=\sum_{j\ge0}b_{mj+r}t^j\), \(0\le r<m\).
Then **every nonzero rational combination of the \(B_r\)
is transcendental over \(\mathbb F_2(t)\)**. In particular,
the \(m\) series are linearly independent even over that
field. This concerns infinite subsequences. The argument
below does not assume any density conjecture for partitions.

### Nonempty classes of the reciprocal discriminant

Use \(q\) as a second variable and set
\[
   \Delta(q)=q E(q^8)^3=\sum_{u>0,\ u\ {\rm odd}}q^{u^2},
   \qquad C(q)=1/\Delta(q)=q^{-1}A(q^8).
\]
For \(M=8m=2^\nu\), let \(\Pi_j\) retain terms with
exponent \(j\bmod M\) without compressing the exponents.
Frobenius gives
\[
       C_j=\Pi_j C=\frac{\Pi_j(\Delta^{M-1})}{\Delta^M}.
\]
For every \(j=-1\bmod8\) the numerator is nonzero.
To see this, put
\(u=2^{\lfloor\nu/2\rfloor}-1,\quad
v=2^{\lfloor(\nu-1)/2\rfloor}-1\).
These are the two binary code coordinates of \(M-1\),
obtained by reading the odd and positive even bit positions.
Both are odd. The mod-two Hecke identity
\(T_3^u T_5^v\Delta^{M-1}=\Delta\) holds by
[Nicolas–Serre, Theorem 5.1](https://arxiv.org/pdf/1204.1036#page=5).
Each \(T_3\) may be replaced by \(T_p\) for a prime
\(p=3\bmod8\), and each \(T_5\) by \(T_p\) for \(p=5\bmod8\).
Indeed these operators are the corresponding generators
times units with constant term one. The units fix \(\Delta\),
annihilated by both generators. See
[Nicolas–Serre, §7, (5)–(9)](https://arxiv.org/pdf/1204.1039#page=5).

Choose all primes distinct. Their product is automatically
seven modulo eight. After fixing all but the last, choose
the last in the required unit class modulo \(M\) to make
the product equal \(j\bmod M\), using Dirichlet's theorem.
For a squarefree product, the coefficient at \(q^1\)
after applying the Hecke operators is the original
coefficient at that product. It is one. This supplies
nonzero terms of the projected numerator. Each resulting
\(C_j\) is nonconstant since its support excludes zero.

### Algebraicity relative to the discriminant

Each \(C_j\) is algebraic over \(K=\mathbb F_2(\Delta)\).
For clarity, lift the discriminant to the ordinary integral
weight-twelve modular form \(\Delta_{\mathbb Z}\). The
ratio
\[
 R_j=\Pi_j(\Delta_{\mathbb Z}^{M-1})/\Delta_{\mathbb Z}^{M-1}
\]
is a meromorphic modular function for a finite-index group.
Over the complex numbers the numerator is a finite Fourier
projection by translations \(z\mapsto z+b/M\) of a form of
the same weight. Their conjugated groups have a common
finite-index subgroup, for example \(\Gamma(M^2)\).
Consequently \(R_j\) and the modular invariant
\(J=E_4^3/\Delta_{\mathbb Z}\) are algebraically dependent
as meromorphic functions on a compact modular curve.
Their Laurent coefficients at infinity are integers.
The dependence of finitely many monomials is a homogeneous
linear system over the rationals. It has a rational solution
because its row space is finite-dimensional. Choose primitive
integer coefficients and reduce the relation modulo two.
The polynomial remains nonzero, and \(J\) reduces to
\(1/\Delta\). This is nonconstant, so the relation must
involve the reduction of \(R_j\), giving the claim after
one more division by \(\Delta\). The Fourier projection was
performed before reduction, avoiding division by \(M\)
in characteristic two.

Also, \(q\) is transcendental over \(K\). Otherwise
\(\Delta(q)\) would be algebraic over \(\mathbb F_2(q)\),
and by [Christol's theorem](https://www.numdam.org/item/BSMF_1980__108__401_0/)
the odd squares would be recognizable by a finite binary
automaton. In the accepted word for
\((2^a+1)^2=2^{2a}+2^{a+1}+1\) take \(a\) larger than
the number of states plus two. Repeating a loop twice
extra in the first run of zeros gives an accepted number
\(2^{2a+2b}+2^{a+1}+1\) with \(b>0\), strictly between
two successive squares. This is impossible. Transcendence
of \(q\) persists over the finite algebraic extension of
\(K\) generated by the \(C_j\).

### Combining the sections

Clear rational denominators and take polynomials \(H_r\),
at least one nonzero. Substitute \(t=q^{8m}\) into
\(\sum_r H_r(t)B_r(t)\). The result is the finite Laurent
sum
\[
          \sum_{\ell} L_\ell q^\ell C_{-\ell},\qquad
 \sum_{\ell}L_\ell q^\ell
       =qG(q^8)\sum_{r=0}^{m-1}q^{-8r}H_r(q^{8m}).
\]
Indeed a mask shift \(i\) and a term of degree \(j\) in
\(H_r\) give \(\ell=1+8(i+mj-r)\), so the needed class
in \(C\) is precisely \(-\ell\bmod M\), including the
carry. The displayed Laurent polynomial is nonzero since
the \(r\) terms have distinct residues modulo \(8m\)
before multiplication by \(G\). Each surviving \(C_{-\ell}\)
is therefore nonconstant and algebraic over \(K\).

View this sum as a Laurent polynomial in the transcendental
element \(q\) over the extension above. Its leading coefficient
is nonconstant and thus transcendental over \(\mathbb F_2\).
Any algebraic relation over \(\mathbb F_2(q)\), after clearing
denominators and taking the highest power of \(q\), would
give a nonzero polynomial over \(\mathbb F_2\) satisfied by
that leading coefficient. This contradiction proves the claim.

## Replay and limitations

The [toy replay](quadratic_line_radius_strip_inverse_euler.py)
checked \(E^3A=1\) and \(E^{16}A=E^{13}\) through all
199,290 bits. The inverse had 99,782 ones and cost 63.691
CPU ms to construct and check by multiplication. Ordinary
partitions independently confirmed 4,096 bits. The three
Hecke witnesses were 15 at modulus 8 and 3,135 and 8,151
at modulus 16. All sixteen finite ranks were maximal,
2 through 256. Direct Gaussian parity agreed across 425
label occurrences and 38 windows, 17 odd. There were
2,393 ones at 4,833 masked reads and no repeated-argument
cancellations among 35,606 expanded reads. These fractions
are descriptive only. Total M4 cost was 1.02 user and .16
system CPU seconds, 1.47 wall seconds and 60,751,872 bytes
peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_inverse_euler.py
~~~

Even granting an oracle for each masked bit, the literal
outer sum needs more than \(2^{166096400}\) reads. At one
bit each and 320 GB/s that exceeds \(2^{166096333}\)
years before preprocessing or proof. The
[square-step budget](quadratic_line_radius_strip_square_budget.md)
allows 113,550–120,642 seconds per interval after proof,
replay and the other planned costs. The dyadic result rules
out deleting entire infinite sections or identifying them
by a fixed linear recurrence across sections. It does not
bound the rank on the finite production prefix or the
number of actual ones on a single pentagonal slice. A
useful next test would require cancellation *between*
distinct inverse arguments over the finite slice, beyond
the known return to the two-variable norm.
