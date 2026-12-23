# Verifying a quadratic candidate from a saved residue

For every member of the [quadratic family](grid_parallel_pelldiskmidnine.md),
an untrusted residue w suffices to prove primality using
**92,818,596 modular squarings**. This saves 73,277,808 squarings from
the direct check starting with a residue of order \(2^{q-1}\).
The [verifier and reduced experiments](grid_parallel_pelldiskmidnineproof.py)
check the parameters of the entire family by integer bit lengths.

## The certificate

Use
\[
 q=166096406,\quad t=2^{q/2},\quad \ell=1+10j,\quad 0\le j<2^{27},
 \qquad N=1+\frac{t^2-4\ell t+5\ell^2-2}{5}\,t^2.
\]
Fix \(r=92818597,\ F=2^r\). Accept a canonical residue w if
\[
                         w^{2^{r-1}}=-1\bmod N.                     \tag{1}
\]
For every prime p dividing N, the order of w modulo p is exactly F.
Thus every divisor of N is one modulo F. The proof below excludes
any proper split of this kind.

## Generating and saving the residue

The signed schedule computes the leading exponent
\[
 B=5(N-1)/2^q=2^q-\ell\,2^{q/2+2}+d,\qquad d=5\ell^2-2 .
\]
Start with residue 4, representing the leading signed digits 10 of B.
Starting at bit \(q-2\), process the remaining positions down to bit
zero. Square the residue at every position. A set bit of \(\ell\)
at its shifted position calls for a modular halving, and a set bit of
d calls for a modular doubling. These operations update an exponent
prefix h to \(2h-1\) or \(2h+1\), respectively. For a canonical
residue v, halving uses \((v+(v\bmod2)N)/2\), since N is odd.
Doubling subtracts N once if needed. The schedule groups consecutive
squarings and stores only the two small signed blocks.

The bounds (2) below give \(r\le4q/7\),
\(\ell\,2^{q/2+2}<2^r\) and \(d<D\le2^{q/7}\).
Thus both blocks lie below the leading digits and are disjoint.
The low bit of d is set. The schedule reaches \(2^B\bmod N\) in
exactly \(q-1\) squarings with one adjustment per set bit of
\(\ell\) and d. At the target there are at most \(31+63=94\)
adjustments, including both halvings and doublings. The first
survivor \(j=3\) uses five halvings and six doublings.

After another \(q-r-1\) squarings save the canonical residue
\[
 w=2^{B\,2^{q-r-1}}\bmod N=2^{5(N-1)/2^{r+1}}\bmod N .
\]
The function `generate(q, j, r)` retains w in memory and squares a
working copy \(r-1\) more times to obtain \(Y=2^{5(N-1)/4}\bmod N\).
For a prime this equals \(N-1\) by the family's quartic character.
The function returns \((w,Y)\). Issue the certificate \((q,j,r,w)\)
only if \(Y=N-1\). The independent call `verify(q, j, r, w)` checks
the parameter bounds, reconstructs N, checks \(0\le w<N\), and
evaluates (1) from w.

| Stage | Squarings in this stage | Cumulative |
|---|---:|---:|
| Form \(2^B\bmod N\) | 166,096,405 | 166,096,405 |
| Reach the saved residue | 73,277,808 | 239,374,213 |
| Finish the generator's test | 92,818,596 | 332,192,809 |
| Verify independently from w | 92,818,596 | 425,011,405 |

## Bounds for the proof

Allow \(q=6\bmod8,\ q/2<r<q,\ j\ge0\). Define
\[
 U=2^{r-q/2},\quad D=U^2,\quad L=2^{2q-3r},\quad A=DL,\quad
 d=5\ell^2-2,\quad c=d^2+5,\quad e=4\ell U L.
\]
Then \(t=U^3L,\ F=D^2L,\ A=2^{q-r}\). We require
\[
 D^2\mid L,\qquad 4\ell<U,\qquad
 2d(d^2+15)L<D^3,\qquad 2(1+4\ell)Uc^2L^2<D^6.                 \tag{2}
\]
The first condition requires L to be a positive integer.
The second gives \(D>d\), \(D>10\) and \(e+L<A\).
Since \(t=3\bmod5\) and \(\ell=1\bmod5\), N is an integer.

At the target, the binary exponents of U, D and L are
9,770,394, 19,540,788 and 53,737,021. In particular \(D^2\mid L\).
For the last two inequalities
\[
 D^3/L=2^{4885343},\qquad D^6/(UL^2)=2^{292}.
\]
Here \(d<2^{63},\ c<2^{126},\ 1+4\ell<2^{33}\), so the two
remaining multipliers are below \(2^{190}\) and \(2^{286}\)
respectively. All the conditions depending on j are strongest at
\(j=2^{27}-1\). At \(r-1\) the last inequality fails there.

## Excluding a proper split

Assume \(N=(1+Fx)(1+Fy)\) with \(1\le x\le y\). Expanding the
formula for N gives
\[
 5(N-1)=F\big(F(FL-e)+dA\big).
\]
Consequently an integer m satisfies
\[
                5(x+y)=mF+dA,\qquad 5xy=FL-e-m.                  \tag{3}
\]
Since \(dA<F\), we have \(m\ge0\). Reducing the first equation
modulo five and cancelling A gives \(mD\equiv2\bmod5\), so \(m\ge1\).
Using \(x+y\le xy+1\) in (3) gives \(m<L\), while
\(x\le2xy/(x+y)<2L/m\).

Put \(h=L-mx\). Multiplying the first equation in (3) by x and
using the second gives
\[
                       hF=dAx+e+m-5x^2 .
\]
Here \(5x<10L<dA\), so \(h>0\) and \(mx<L\). Now
\[
                   n=dx-hD=\frac{5x^2-m-e}{A}
\]
is an integer. Since \(m+e<A\), it is nonnegative. If it vanished,
\(D(m+e)\) would be divisible by five, whereas
\(D(m+e)\equiv2+4\ell t\equiv4\bmod5\). We obtain
\[
                     0<h<dx/D,\qquad 0<n<5x^2/A.                 \tag{4}
\]

Form the positive integer
\[
                  z=dL/D-mh=(mn+dh)/D .
\]
The equality follows by substituting \(n=dx-hD\) and \(mx+h=L\).
By (4), \(mn<5x/D\), whence \(z<cx/D^2\) and \(m<cL/D^2\).

Finally \(v=cL/D^2-mz\) is integral by (2). Expanding \(D^2z\)
using the definitions of h and n gives
\[
 \begin{aligned}
 D^2z &= cx-dn-(5xh+m^2)/L-4\ell U m,\\
 D^2v &= ch+dmn+(5mxh+m^3)/L+4\ell U m^2.
 \end{aligned}
\]
Every term in the last expression is positive. Since \(mx<L\) and
\(m<L\), its value is below
\[
 (c+5)h + 5dx/D + (1+4\ell U)m^2
 <
 d(d^2+15)L/D+(1+4\ell)Uc^2L^2/D^4 < D^2 .
\]
Each of the last two summands is below \(D^2/2\) by (2). This forces
\(0<v<1\), the desired contradiction.

## Reduced checks

For \(q=70,126,\ldots,518\), the replay checks \(0\le j<64\)
and every integer \(q/2<r\le4q/7\). It compares the bit-length
conditions with direct inequalities and uses every admissible triple.
For each distinct label it rebuilds B from the signed schedule and
checks both full base-two congruences against FLINT primality.
For every admissible r it compares the generated w and Y with direct
Python integer powers using the exponents derived from N. It then
verifies the generated w by repeated squaring and checks that supplying
one fails.

| q | Distinct labels | Primes | Checkpoints |
|---:|---:|---:|---:|
| 70 | 1 | 0 | 1 |
| 126 | 1 | 0 | 1 |
| 182 | 1 | 0 | 2 |
| 238 | 2 | 0 | 4 |
| 294 | 5 | 0 | 9 |
| 350 | 13 | 0 | 19 |
| 406 | 32 | 0 | 46 |
| 462 | 64 | 0 | 96 |
| 518 | 64 | 1 | 139 |
| Total | 183 | 1 | 317 |

All 317 checkpoint values, final residues and decisions agreed.
The single prime passed at three different lengths. At prize size
the replay checks the bounds and schedule counts only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidnineproof.py
~~~
