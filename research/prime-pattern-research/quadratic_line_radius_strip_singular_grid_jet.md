# A degree-three calculation for the first dyadic child

## Protocol · 2026-12-19

Use the [fixed 31-lift](quadratic_line_radius_strip_singular_grid_ray.md)
at \(A_j=8b\,31^{2j}\) with positive odd \(b=1\bmod3\)
coprime to 31. Split the raw row on \(w^2=9\bmod16\)
into \(9,25\bmod32\). Test a cubic binomial weight on the
pentagonal degree. Demand exact divisibility before taking
parity. Seek a height period that makes each raw child at
height \(j\) agree with itself at height \(j-1\), leaving
only the norm correction after deleting \(31\mid w\).

* Check integral Hecke vectors through the level-nine Sturm
  bounds at weights four, eight and ten. Test a simultaneous
  four-form table for every smaller index prime to three,
  and \(T_{31}\) separately. Predict divisibility by
  \(2^{12}\) after twelve distinct odd prime factors away
  from three occur to exponent one, for every height.
* Verify a universal period dividing 2,048. Test all powers
  of two up to that bound and certify any improvement by
  polynomial interpolation with the exact moment identities.
  Compare the certificate against actual coefficients at
  every \(b\le127\) as above. Seek counterexamples to
  smaller periods.
* Use divisor parity at every such \(b\) at heights zero
  and one, then at \(b=1,7,13\) at height two. Compare
  both raw parities, primitive parities and direct norm
  corrections on exactly the same inputs. Test the effect
  of taking the cubic numerator modulo one power of two
  too few. Reject any claimed identity on one failure.
  Use one low-priority local thread and miniature powers.

The initial interpolation treated the zeroth moment as
arbitrary and failed its own sufficient condition at the
period boundary. Use also that \((b-1)[q^b]\eta(3z)^8\)
is divisible by eight, which follows from the first
moment. After the even heights pass, compare the residual
multiplier at **all** odd heights with height one by
polynomial interpolation. Check whether a small number
of prime factors already kills the residual.

## The two children at every height

Write \(f(N)=\tau(N)/2\bmod2\) for positive \(N=7\bmod24\).
For \(r=9,25\), define
\[
 W_r(c)=\bigoplus_{\substack{0<w<\sqrt{8c},\ (w,6)=1\\
                              w^2=r\bmod32}} f(8c-w^2),
 \qquad P(c)=W_9(c)+W_{25}(c)\pmod2 .
\]
For every odd \(b=1\bmod3\) prime to 31 and \(j\ge1\),
\[
 \boxed{\displaystyle
 W_r(b\,31^{2j})+W_r(b\,31^{2j-2})=jP(b)\pmod2 .}
\]
In particular even \(j\) always works, and \(b=7,\ j=1\)
shows the need for the extra term. The difference has
period two. Each individual raw child has period dividing
four, since the adjacent differences alternate.

For **every** squarefree \(b\) having at least two prime
factors in the [ray construction](quadratic_line_radius_strip_singular_grid_ray.md),
\(P(b)=0\). Indeed for \(b=1,3\bmod8\) the
[diagonal involution](quadratic_line_radius_strip_singular_grid_telescope.md)
leaves only a possible square fixed point. In the other
two classes the answer is half of
\(\prod_{q\mid b}(1+\chi_{-3}(q))\), which is even.
Thus, at every height, imposing \(31\nmid w\) gives
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<w<\sqrt{8b\,31^{2j}},\ (w,186)=1\\
                        w^2=r\bmod32}}
              f(8b\,31^{2j}-w^2)
  = \#\{x,z>0:x^2+31z^2=8b,\ x^2=r\bmod32\}\pmod2 .}
\]
This follows by the same divisor correction as for the
parent, since \(31^2=1\bmod32\) preserves both classes.
The Riesel child \(N=-1\bmod32\) takes
\(r=8b+1\bmod32\). The ray tracking needs the odd
component of the principal generator only modulo 16,
up to sign. The crossing contributions in the raw swap
can therefore be handled without listing individual marks.

## Why three level-nine forms suffice

Let \(e=\eta(3z)\), \(\theta=q\,d/dq\) and put
\[
 F=e^8,\qquad G=F E_4(3z),\qquad H=F E_6(3z),
 \qquad J=F^2 .
\]
Use normalized Eisenstein series, and lower-case
\(f_c,g_c,h_c\) for the respective **integer** coefficients
of \(F,G,H\). In the signed pentagonal expansion of \(e\)
the term indexed by \(w>0,\ (w,6)=1\) has exponent
\(w^2/8\). Write \(x=w^2\) and \(d=(x-1)/24\).
Working with signed coefficients until division is complete,
define \(M_i=e^7(8\theta)^i e\), weighting the last factor
by \(x^i\). The [Euler marker](quadratic_line_radius_strip_singular_riesel_window.md)
on the other seven factors becomes the desired parity
after reducing modulo two.

The parent weight is \(d\bmod2\). The weight for class
nine modulo 32 is \(\binom d3\bmod2\), since this equals
one just for \(d=3\bmod4\). The other child is the XOR
with the parent. The logarithmic derivative of eta and
Ramanujan's identities give
\[
 \begin{aligned}
 M_0&=F,\qquad M_1=\theta F,\\
 5M_2&=12\theta^2F-7G,\\
 2M_3&=16\theta^3F-21\theta G+7H .
 \end{aligned}
\]
For example, with \(U=E_2(3z), V=E_4(3z), Z=E_6(3z)\)
one has \(8\theta e=Ue,\ 4\theta U=U^2-V,\ \theta V=UV-Z\).
This gives \(M_2=(3U^2-2V)F\) and
\(M_3=(15U^3-30UV+16Z)F\). Expanding
\((x-1)(x-25)(x-49)/(6\cdot24^3)\) now yields
\[
 \begin{aligned}
 P(c)&=\frac{(c-1)f_c}{24}\pmod2,\\
 W_9(c)&=\frac{L(c)f_c+K(c)g_c+7h_c}{2^{11}81}\pmod2,\\
 L(c)&=16c^3-360c^2+2598c-2450,\qquad K(c)=210-21c .
 \end{aligned}
\]
Both quotients are integers by the weight interpretation.
Thus modulus 4096 suffices for the cubic numerator.
There are two additional congruences
\[
 8\mid(c-1)f_c,\qquad
 7g_c=(12c^2-130c+125)f_c\bmod128 .
\]
The second follows because \((x-1)(x-25)=24^2d(d-1)\)
is divisible by 128 term by term in \(M_2-26M_1+25M_0\).

## Exact Hecke check

The eta quotient criterion puts \(F\) at weight four,
level nine with trivial character. Both weighted sums
of eta exponents are 24. The other three forms are also
cuspidal at level nine with trivial character. The index
is 12, so the Sturm bound at weight \(k\) is \(k\).
The [integer replay](quadratic_line_radius_strip_singular_grid_jet.py)
multiplies signed Euler factors and normalized Eisenstein
series up to index 310. For \(3\nmid m\) it checks
\[
        [q^r]T_m U=\sum_{d\mid(m,r)}d^{k-1}U_{mr/d^2}
\]
through the relevant bound. In the table the image is
the displayed multiple of the original form for
\(m=1\bmod3\). For \(m=2\bmod3\) the images of \(F,H\)
vanish and the images of \(G,J\) use the other form.

| Form | 1 | 2 | 4 | 5 | 7 | 8 | 10 | 31 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(F\) | 1 | 0 | −8 | 0 | 20 | 0 | 0 | 308 |
| \(G\) | 1 | 360 | 232 | −5,760 | 260 | 37,440 | −5,760 | 1,508 |
| \(H\) | 1 | 0 | −512 | 0 | −12,580 | 0 | 0 | 1,691,228 |
| \(J\) | 1 | 1 | 232 | −16 | 260 | 104 | −5,760 | 1,508 |

These identities also prove that twelve distinct primes
above three occurring to exponent one annihilate all four
coefficients modulo 4096. To see this, fix a prime \(l>3\).
For \(r\le k,\ 3\nmid r\), symmetry gives
\([q^r]T_l U=[q^l]T_r U\). Multiples of three have
zero coefficients by the supports. Applying the table
on the right and using Sturm again gives the following.

* At \(l=1\bmod3\), the eigenvalues on \(F,G,H,J\)
  are \(f_l,g_l,h_l,g_l\). At \(l=2\bmod3\) the
  images of \(F,H\) vanish, while
  \(T_l G=360J_l J,\ T_l J=J_l G\), where \(J_l\)
  denotes the integer coefficient of \(J\).
  For example, the scalar from \(G\) to \(J\) in a
  small table column \(r=2\bmod3\) is
  \([q^2]T_rG=[q^r]T_2G=360J_r\).
* Modulo two the first three forms are \(qE(q^{24})\),
  supported on squares, and \(J\) has even support.
  Thus each prime operator maps the integral span into
  twice itself. For a coefficient index divisible by
  twelve such primes exactly once each, take out their
  product with the Hecke formula and apply the operators
  in succession. This proves the claimed vanishing,
  even at odd heights.

## Certificate for arbitrary \(b\)

Use the three \(T_{31}\) eigenvalues in the last column.
For weight \(k\) and eigenvalue \(t\), put
\[
 \lambda_{-1}=0,\quad\lambda_0=1,\qquad
 \lambda_{d+1}=t\lambda_d-31^{k-1}\lambda_{d-1}.
\]
Then \(f_{b31^{2j}}=\lambda_{2j}f_b\) at weight four,
and analogously at weights eight and ten. Write
\(s_j=31^{2j}\), and \(a_j,d_j,e_j\) for the three
values of \(\lambda_{2j}\) in increasing weight order.
All four sequences modulo 4096 have period dividing
2,048. Indeed the transition matrix at each weight
squares to the identity modulo two since \(t\) is even.
Eleven more squarings give the identity modulo 4096.
This also handles the odd scalar 31. The replay checks
the initial state after this period for each recurrence.

For a height \(j\) take backward differences \(\Delta\)
between \(j\) and \(j-1\), including the wraparound.
Each \(e_j\) is odd. Subtract \((\Delta e_j)\) times
the cubic numerator at \(b\) from the difference of
the two numerators. This changes it by a multiple of
4096, since that base numerator is divisible by 2048.
It leaves \(A(b)f_b+B(b)g_b\), where
\[
 \begin{aligned}
 A(c)&=\Delta(a_j L(cs_j))-L(c)\Delta e_j,\\
 B(c)&=\Delta(d_j K(cs_j))-K(c)\Delta e_j .
 \end{aligned}
\]
For each of the 2,048 residues of \(j\), the replay
checks at \(c=1,3,\ldots,31\) that
\[
 \begin{aligned}
 B(c)&=0\bmod32,\\
 \frac{8}{\gcd(8,c-1)}
 \left(7A(c)+(12c^2-130c+125)B(c)-256j(c-1)\right)
 &=0\bmod4096 .
 \end{aligned}
\]
This is a finite polynomial certificate. On each odd
class modulo eight the prefactor is constant and the
polynomials have degree at most three in the quotient.
Four consecutive values force all further values by
fourth differences, with no inversion modulo a power
of two. Since \(8/\gcd(8,b-1)\mid f_b\), the two
moment congruences now give
\[
       7(A(b)f_b+B(b)g_b)=256j(b-1)f_b\bmod4096 .
\]
Dividing by 2048 and taking parity gives exactly \(jP(b)\).
The parent parity is independent of the height by the
diagonal argument, so the same difference holds for the
second child. This proves the first boxed identity.

## Replay and scope

All 32,768 interpolation points passed. On 45 miniature
rows the direct divisor calculation checked 5,685 positions.
At insufficient precision 20 odd cubic answers lose
their distinguishing bit. Applying the correction alone
without the \(jP(b)\) term would miss ten class-nine
answers in the unrestricted controls. Both held-out
height-two children agreed at all three bases. The
identity is deterministic. These checks compare two
implementations on the same labels, with no estimated
prime enrichment, fitting or extrapolated sample rate.

With Python 3.12, python-flint 0.9.0 and NumPy 2.5.5
on one nice-19 M4 thread, the first failed sufficient
condition and the three subsequent runs used .08, .10,
.12 and .12 CPU seconds, respectively. Total .42 CPU
seconds, .51 summed wall seconds, peak 30,375,936 bytes
RSS. The final run checks the actual residual formula
directly. No target powers, GPU or cloud.

This permits one exact additional binary split on the
factored center. The wheel construction, size constraint,
remaining \(117510940\) dyadic bits, localization,
deterministic proof and independent replay still need
to fit the full discovery budget. The [grid proof and
replay](quadratic_line_radius_strip_singular_cube_grid.md)
alone cost 84.69–108.65 modeled T4-days. No success
probability is inferred for this much larger row. The
next test is a higher binomial weight with a certified
valuation bound on its numerator at the actual factors.
