# Exact joint returns above the first dyadic break

For the [norm walk](proth_diffusion_fareyheat.md) the first
nonuniform joint correction across the entire prize pool requires
at most three scalar evaluations. Each new Fourier mode has
a closed form using one dyadic square root. There is also an
exact integer algorithm with \(O(\sqrt q\log q)\) arithmetic
operations instead of a sweep of length \(q\).
At the first prize-size break it still has \(2^{83\,048\,202}\)
outer iterations. [Replay and independent checks](proth_diffusion_fareybreak.py)

## The count and its cross term

Write \(S=2^u s\), \(s\) odd, \(L=S/4,\ \lambda=2L\),
\(K(a)=a(29a+1)/2\). Take \(q=2^e,\ e\ge4,\ P=2q,\ M=q/2\)
and \(B=b+\lambda\). Then
\[
 F=K(a)+b(b+S)=K(a)+B^2-\lambda^2.
\]
Let \(W_{p,l}(x)\) count ordered pairs in \([0,l)\) of difference
\(x\bmod p\), and \(\tau_{p,l}=W_{p,l}-l^2/p\).
For \(r=l\bmod p,\ z=x\bmod p\),
\[
 \tau_{p,l}(x)=(r-z)_++(r+z-p)_+-r^2/p .
\]
The weighted return \(R_q\) is the sum of
\(W_{P,L}(a) W_{M,\lambda}(B-\lambda)\) over
\(a\bmod P,\ B\bmod M,\ F=0\bmod q\). Its probability is
\(R_q/(L^2\lambda^2)\). The start contributes \(L\lambda\)
to \(R_q\). Define \(C_q\) by replacing both \(W\)'s with
\(\tau\)'s in the same sum. Each \(B\) has exactly two \(a\)'s
since \(K(2x)=x+58x^2\) permutes residues modulo \(q\) and
\(a\mapsto-29^{-1}-a\bmod P\) exchanges the two parities. Thus
\[
 C_q=R_q-\frac{\lambda^2}{M}\sum_{F=0\bmod q} W_{P,L}(a).
\]
The replay returns \(R_q\) and \(MC_q\). The [lower dyadic
regime](proth_diffusion_fareydyadic.md) has \(C_q=0\) whenever
\(e\le u\), since \(M\mid\lambda\).

## Folding the labels

Take \(e=u+v,\ 1\le v\le u-2\), so \(\lambda^2=0\bmod q\).
Pairing \(B\) and \(-B\) replaces the second centered weight by
\[
 \sigma(B)=\tfrac12\tau_{M,2\lambda}(B)-\tau_{M,\lambda}(B).
\]
This follows by splitting each interval of length \(2\lambda\)
in half. In particular the weight depends only on \(\pm s\bmod2^v\),
and the whole cross term depends only on \(\pm s\bmod2^{v+3}\).
The contribution of \(2^v\mid B\) is zero. Translation by \(2^{u-1}\)
preserves that subset and its square modulo \(q\), and the folded
second weight vanishes since \(2^{u-1}\mid\lambda\).

Define \(J_q=C_q-C_{q/2}/2\). Folding both periods to half size
gives \(C_{q/2}\) by replacing the congruence in \(C_q\) by
\(F=0\bmod(q/2)\). Since \(K(a+q)=K(a)+q/2\bmod q\), \(J_q\)
uses the same sum as \(C_q\) with the first weight replaced by
\((\tau_{P,L}(a)-\tau_{P,L}(a+q))/2\).
This retains exactly its odd Fourier frequencies.

For \(e_d(x)=\exp(2\pi\mathrm i x/d)\), the coefficient of
\(e_p(kx)\) in \(\tau_{p,l}(x)\) is zero at zero frequency
and otherwise
\[
 A_{p,l}(k)=\frac{\sin^2(\pi kl/p)}{p\sin^2(\pi k/p)}.
\]
Replacing \(s\) by \(2^{v+2}-s\) changes \(L\bmod P\)
to \(P/2-L\). The two numerators at odd \(k\) add to one.
Thus the sum of these two \(J_q\)'s depends only on
\(\pm s\bmod2^v\). At \(v=1\) only odd \(B\) contribute,
requiring \(K(a)=7\bmod8\) or \(a=1,10\bmod16\). There \(J_q=C_q\)
and the four classes \(s=\pm1,\pm3,\pm5,\pm7\bmod16\) obey
\[
                   C_q(1)+C_q(7)=C_q(3)+C_q(5).
\]

## Closed form for each joint Fourier mode

For every \(e\ge4\) let \(x(B)\) solve
\(x+58x^2=\lambda^2-B^2\bmod q\), and set \(\rho=29^{-1}\bmod P\).
Using the two \(a\) branches gives
\[
\begin{aligned}
 Z(i,h)&=\sum_{B\bmod M}e_q(i x(B)+2hB),\\
 J_q&=\sum_{\substack{i\bmod P\ {\rm odd}\\h\bmod M,\ h\ne0}}
 A_{P,L}(i)A_{M,\lambda}(h)e_M(-h\lambda)
       \left(Z(i,h)+e_P(-i\rho)Z(-i,h)\right).
\end{aligned}
\]
For odd \(i\) take \(r=h/i\bmod8q\). Compute
\[
 D^2=\frac{1+232\lambda^2}{1+232r^2}\bmod8q,\quad
 D=1\bmod4,\quad
 x_*=\frac{D-1}{4}\,29^{-1}\bmod q,\quad B_*=Dr\bmod M .
\]
The root \(D\) is unique modulo \(4q\). With
\(\Phi=i x_*+2h B_*\), the exact answer is
\[
 \boxed{Z(i,h)=\sqrt M\,e_q(\Phi)
 \begin{cases}
    (1+e_4(-i))/\sqrt2 & e\text{ even},\\
    e_8(-i/D) & e\text{ odd}.
 \end{cases}}
\]
The numerator \(1+232\lambda^2=1+58S^2\) reduces to one modulo
\(8q\) for all \(e\le2u-2\).

**Derivation.** Put \(T=2^{\lceil e/2\rceil},\ d=M/T\) and
\(D(B)=1+116x(B)\). Under \(B\mapsto B+Tj\) the change in
\(x\) is \(-2BTj/D(B)\bmod q\) since \(q\mid T^2\).
The sum over \(j\bmod d\) therefore vanishes unless
\(B/D(B)=h/i\bmod d\). The map \(B\mapsto B/D(B)\) permutes
residues modulo \(d\). Indeed \(x(B)-x(B')\) is divisible
by every power of two dividing \(B-B'\), by subtracting their
defining equations. Then \(D(B)-D(B')\) gains at least two
further bits, so the map preserves the valuation of differences.
The root above gives the required \(B_*\), since
\((1+116x)^2=1+232(x+58x^2)\).

The surviving residues modulo \(T\) are \(B_*+dz\) with
\(0\le z<T/d\). Write \(\delta=x(B_*+dz)-x_*\).
Then \(D\delta+58\delta^2=-2B_*dz-d^2z^2\bmod q\).
Since \(2d\mid\delta\), the quadratic term vanishes modulo \(q\).
The phase difference is \(-id^2 z^2/D\bmod q\).
For even \(e\), \(T/d=2,\ d^2/q=1/4\).
For odd \(e\), \(T/d=4,\ d^2/q=1/8\).
The two elementary sums give the formula.

**Precision.** The Fourier coefficients are nonnegative and sum
to \(\tau_{p,l}(0)\le p/4\). The exact magnitude \(|Z|=\sqrt M\)
therefore gives
\[
 |J_q|\le M^{5/2}/2,\qquad
 |C_q|\le\frac{M^{5/2}}{2(1-2^{-7/2})}.
\]
At the first break \(M=2^u\), the ratio of \(|C_q|\) to
\(L^2\lambda^2/q\) is at most \(64/(s^4\sqrt M)\),
below \(2^{-83\,048\,241}\) for every prize label.
More generally the ratio is at most
\(64M^{7/2}/((1-2^{-7/2})S^4)\), so it stays small even when
the modulus reaches the coordinate scale \(q\asymp S\).
For centered frequencies \(0<|k|\le p/2\) we have
\(A_{p,l}(k)\le p/(4k^2)\), so omitting \(|k|>K\) costs at
most \(p/(2K)\) in coefficient mass. Keeping \(|i|,|h|\le K\)
therefore approximates \(J_q/M^{5/2}\) to absolute error
at most \(2/K\) before numerical roundoff. This only needs
\(O(K^2)\) modes. Integer-accurate evaluation and a prediction
of primality require additional work.

## An exact integer count by splitting both coordinates

Take \(a=a_0+2Ti,\ B=B_0+Tj\), with
\(0\le a_0<2T,\ 0\le B_0<T,\ 0\le i<q/T,\ 0\le j<d\).
For each \(B_0\) lift the two \(a_0\)'s with \(F=0\bmod T\).
Since \(T^2=0\bmod q\) the remaining condition is affine
\[
 i=\left(\frac{\lambda^2-B_0^2-K(a_0)}{T}-2B_0j\right)
      (58a_0+1)^{-1}\bmod(q/T).
\]
The second triangle is affine in \(j\) on at most three intervals.
The first is a periodized triangle on an arithmetic progression.
If its high-index slope is \(v\) and \(g=\gcd(v,q/T)\),
the unweighted marginal visits each residue of \(i\) in one
class modulo \(g\) exactly \(g/2\) times. This folds the first
weight to period \(2Tg\).

For the weighted sum put \(G(x)=z(z-p)\), \(z=x\bmod p\).
Direct expansion gives
\[
 W_{p,l}(x)=\frac{l^2}{p}+
   \frac{2G(x)-G(x-l)-G(x+l)}{2p}.
\]
Taking \(x\) affine in \(j\) and multiplying by a linear weight
requires only the sums of \(f,jf,j^2f,f^2,jf^2,f^3\) for
\(f=\lfloor(Aj+B)/p\rfloor\). First remove the affine integer
parts of \(A/p,B/p\). For \(0\le A,B<p\), each threshold
\(f\ge k+1\) begins at
\(\lfloor(pk+p+A-1-B)/A\rfloor\). Summing powers of \(j\)
above these thresholds exchanges the roles of \(p,A\) and
keeps total degree at most three. The recursion terminates
along the Euclidean algorithm. The replay implements these
integer recurrences with an explicit stack.

## Checks and cost

At \(s=3073,\ u=e-1\), the following CPU seconds compare exact
returns including the start and the full cross correction.

| \(e\) | Split | Direct period sweep | \(C_q\) |
|---:|---:|---:|---:|
| 14 | 0.01019 | 0.01614 | −8,517,480 |
| 16 | 0.02122 | 0.07300 | 14,541,820 |
| 18 | 0.05594 | 0.37560 | 67,174,589,192 |

At \(e=18\) the normalized absolute errors at cutoffs 4, 8,
16 and 32 were 0.0029912, 0.0004198, 0.0008040 and 0.0000150.
These are floating-point controls on small moduli. The independent
mode test inverted the quadratic by a full permutation and compared
the phase histograms exactly modulo \(X^{q/2}+1\).
All 700 mode checks and 12 full Fourier reconstructions passed,
along with 256 floor-moment checks, 264 direct period comparisons,
12 literal displacement calculations, 248 period identities
and 248 complementary sums.

The low-priority single-thread M4 replay took 1.3933 internal
CPU seconds, 1.54 seconds elapsed and 32,669,696 peak resident
bytes. Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareybreak.py
~~~
