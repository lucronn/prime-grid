# A five-step certificate for the centered Proth family

A single untrusted residue proves primality of a member of the
[centered family](grid_parallel_pelldiskmidcenter.md) in **89,781,863
modular squarings**. That saves 76,314,543 squarings from the direct
order check at \(q-2\) and 3,036,733 against the
[earlier family certificate](grid_parallel_pelldiskmidnineproof.md).
The saving applies to verification after discovery. The
[replay](grid_parallel_pelldiskmidcenterproof.py) checks the full-size
parameter inequalities and tests the certificate at reduced sizes.
The [full-size arithmetic check](grid_parallel_pelldiskmidcenter.md#two-full-size-squarings)
covers two early squarings of the generator.

## Witness and verification

Set
\[
 q=166096408,\quad Q=2^q,\quad d=27+50j,\quad
 c=d^2-10,\quad 0\le j<2^{27},\qquad N=1+Q(Q+c)/25 .
\]
Use \(r=89781864,\ F=2^r\). Reconstruct N and accept a canonical
residue \(0\le w<N\) precisely when
\[
                     w^{2^{r-1}}\equiv -1\pmod N.               \tag{1}
\]
For each prime p dividing N this gives order exactly F modulo p.
Hence \(p=1\bmod F\). Every divisor is then one modulo F.
The descent below rules out a composite N with this property.
The verifier uses only the supplied residue and the public parameters.

For generation write \(B=25(N-1)/Q=2^q+c\). Start with 4 for the
leading exponent bits 10. Square once for each bit position from
\(q-2\) to zero, doubling the residue modulo N for each set bit of c.
This gives \(2^B\bmod N\). After another \(q-r-1\) squarings save
\[
             w=2^{25(N-1)/2^{r+1}}\bmod N .
\]
Continue for \(r-1\) squarings to reach \(2^{25(N-1)/4}\bmod N\).
A prime in this family has quartic character \(-1\) for base two,
so it supplies a witness. To see this directly, choose
\(T=\pm 2^{q/2}\) with \(T=16\bmod25\) and put
\[
 a=\frac{3(Q-5)-4Td}{25},\qquad b=\frac{4(Q-5)+3Td}{25}.
\]
The numerators are multiples of 25 and \(N=a^2+b^2\), with
\(b=4\bmod 8\). At a prime N let \(i=a/b\bmod N\), so that
\(i^2=-1\) and \(2=(1+i)^2/i\). Since \(N=1\bmod 16\), quadratic
reciprocity gives
\[
 2^{(N-1)/4}=\left(\frac{a+b}{N}\right)\left(\frac{b}{N}\right)
            =\left(\frac{2}{|a+b|}\right)=-1\bmod N.
\]
Indeed \(N=a^2\bmod b\) and \(N=2b^2\bmod(a+b)\), with \(a,b\)
coprime at a prime. Also \(a^2=1\bmod16\), so \(a=\pm1\bmod8\).
The multiplier 25 preserves the sign.

| Stage | Squarings | Cumulative |
|---|---:|---:|
| Form \(2^B\bmod N\) | 166,096,407 | 166,096,407 |
| Reach w | 76,314,543 | 242,410,950 |
| Finish the generator's check | 89,781,863 | 332,192,813 |
| Verify independently from w | 89,781,863 | 421,974,676 |

There are at most 66 modular doublings. The first survivor \(j=19\)
has \(c=954519\), requiring ten.

## Bounds used in the proof

Allow \(q=8\bmod20,\ q/2<r<q\) and retain the label range above.
Then \(Q=6\bmod25\), \(c=-6\bmod25\), and N is integral. Put
\[
 D=2^{2r-q},\quad A=2^{q-r},\quad L=2^{2q-3r},\quad C=c+10=d^2 .
\]
Thus \(A=DL,\ F=DA=D^2L,\ Q=AF\). Require
\[
 \begin{gathered}
  5q+2\ne0\bmod9,\qquad D^4\mid L, \\
  64C^{12}L^3<D^{14},\qquad 128C^{20}L^4<D^{22},\qquad
  2C^5 L<D^5 .                                               \tag{2}
 \end{gathered}
\]
Here L must be an integer. These conditions imply \(D>2C^5\)
and \(D^5\mid A\). At the target \(5q+2=4\bmod9\), and D and L
are powers of two with exponents 13,467,320 and 62,847,224.
All three left sides increase with j. The largest label gives

| Multiplier | Bit length | Available bits |
|---|---:|---:|
| \(64C^{12}\) | 790 | \(\log_2(D^{14}/L^3)=808\) |
| \(128C^{20}\) | 1,313 | \(\log_2(D^{22}/L^4)=44892144\) |
| \(2C^5\) | 328 | \(\log_2(D^5/L)=4489376\) |

Reducing r by one reduces the first budget by 37, violating (2)
there. This is the smallest uniform r for these inequalities.

## Consequences of a hypothetical split

Suppose \(N=(1+Fx)(1+Fy)\) for integers \(1\le x\le y\). Expanding
\(25(N-1)=Q(Q+c)\) gives
\[
  m=A^2-25xy,\qquad p=Dm+c,\qquad 25(x+y)=Ap .               \tag{3}
\]
Here p is a coefficient. Since \(D>c\), we have \(m\ge0\).
Since \(25\mid p\) and \(c=-6\bmod25\), m is positive.
Using \(x+y\le xy+1\) gives \(Fm+cA\le A^2-m+25\), hence \(m<L\).

As \(x\le2xy/(x+y)<2A/p\), the integer
\[
 n=px-A=(25x^2-m)/A
\]
is nonnegative, since \(m<A\). It cannot vanish because \(25\nmid m\).
Also \(n<25x^2/A<50x/p<cx\), so \(mDx=A+n-cx<A\). We obtain
\[
 x>\sqrt A/5,\qquad m<5\sqrt{L/D},\qquad
 \nu_2(m)=2\nu_2(x).                                        \tag{4}
\]
The valuation follows from \(25x^2=m\bmod A\) and \(0<m<A\).

## Five integral remainders

Put \(f(u)=A^2-Apu+25u^2\). By (3), \(f(x)=m\). Let X be the
smaller root of \(f(X)=0\), so \(0<X<2A/p\). Then
\[
 m=(X-x)(Ap-25(X+x)),\qquad 0<X-x<\frac{2}{AD} .
\]
Indeed \(Ap-25(X+x)>Ap/2\) and \(p>mD\).

Define polynomials by
\[
 P_0(z)=1,\qquad
 P_{i+1}(z)=zP_i(z)+25\,\frac{P_i(c)-P_i(z)}{c-z}.
\]
Each has nonnegative integer coefficients by the difference of powers
identity. For \(i=0,\ldots,5\) their values \(K_i=P_i(c)\) are
\[
 1,\quad c,\quad c^2+25,\quad c^3+75c,\quad
 c^4+150c^2+1250,\quad c^5+250c^3+6250c .
\]
Each is at most \((c+10)^i=C^i\) by expansion. Use the linear functions
\[
 T_0(u)=u,\qquad T_i(u)=K_{i-1}A/D^i-mT_{i-1}(u)
                         \qquad (1\le i\le5).
\]
Every \(T_i(x)\) is integral because \(D^5\mid A\).

Set \(z=c-25X/A\). Then \(0<z<c\) and the root equation gives
\(A/X=mD+z=25/(c-z)\). Substitution into the polynomial recurrence
shows by induction that \(T_i(X)=XP_i(z)/D^i\). Thus
\[
 T_i(x)=\frac{X P_i(z)}{D^i}+(-1)^{i+1}m^i(X-x),\qquad
 |T_i(x)|<\frac{C^i L}{mD^i}+\frac{2m^i}{D^2L}.             \tag{5}
\]
Here \(X=A/(mD+z)<A/(mD)\). At odd steps the two terms have the
same positive sign.

At step four assume \(T_4(x)=0\). Then
\[
 m^4x=(A/D^4)(m^3D^3-cm^2D^2+K_2mD-K_3).
\]
The bracket has valuation two since \(8\mid D\) and
\(K_3=c(c^2+75)=4\bmod8\). By (4) this would force
\[
 9\nu_2(x)=\log_2(A/D^4)+2=5q-9r+2,
\]
contrary to (2). Hence \(|T_i(x)|\ge1\) for \(i=3,4,5\).

## Closing the descent

Whenever the second term in (5) is below one half, the first must
exceed one half, giving \(m<2C^iL/D^i\). Apply this three times.

- At \(i=3\), (4) bounds the second term by
  \(250\sqrt{L/D^7}<1/2\), since \(2C^5L<D^5\) and \(C\ge729\).
- At \(i=4\), substitute \(m<2C^3L/D^3\). The second term is below
  \(32C^{12}L^3/D^{14}<1/2\).
- At \(i=5\), substitute \(m<2C^4L/D^4\). The second term is below
  \(64C^{20}L^4/D^{22}<1/2\).

We conclude \(0<m<2C^5L/D^5<1\), impossible. This proves (1)
suffices for any witness.

## Reduced checks

For \(j\in\{0,1,2,16,19\}\) the replay checks the bit budgets against
direct inequalities at every \(q/2<r\le6q/11\) and one step beyond.
It retains every supported length. An independent Proth test chooses
an odd base with Jacobi symbol \(-1\). A prime must pass by Euler's
criterion and a pass proves primality by Proth's theorem, since
\(0<(N-1)/Q<Q\) is odd. For each length the replay compares w and
the final residue to direct GMP powers, verifies w and rejects one.

| q | Supported labels | Checkpoints | Prime j | Independent base |
|---:|---:|---:|---:|---:|
| 708 | 1 | 1 | | |
| 1,008 | 1 | 1 | | |
| 1,408 | 5 | 12 | | |
| 1,708 | 5 | 17 | 2 | 3 |
| 1,808 | 5 | 22 | 16 | 3 |
| 2,168 | 5 | 27 | 0 | 7 |

All 80 decisions matched across 22 labels. The three reduced primes
accounted for 14 acceptances. Full-size checks cover the bounds and
schedule counts only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidcenterproof.py
~~~
