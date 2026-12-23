# A one-doubling check before producing the elliptic witness

The check ruled out **198** of the 6,932,549 quartic candidates
surviving [trial division through \(2^{28}\)](grid_heritage_pairs.md).
Directly using all trial primes from the same calculation ruled out
**406**, leaving **6,932,143** with unresolved primality.
The prime fraction rises by a factor of 1.00005857 if any primes
are present. This saves little of the full testing budget.
[Replay and list of exclusions](grid_heritage_gate.py)

## Cheap exclusion

Write \(F=2^h(2^s-1)v,\ n=1+F^4\), with \(h=458270,\ s=82589933\)
and \(1\le v<2^{27}\) coprime to six. Use the same curve as the
[order witness](grid_heritage_witness.md). Take a rational seed
\(x=a/b,\ d=x^3-x,\ R=(x,1)\) on \(E_d:d y^2=x^3-x\), requiring
that b and d are units modulo n. The duplication formula gives
\[
  x([2]R)+x=\frac{5x^4-2x^2+1}{4x(x^2-1)}.
\]
If n is prime and the numerator vanishes, then
\([2]R=\pm[i]R\), since the automorphism i negates x and uses
\(F^2\) as a square root of minus one. Doubling again gives
\([4]R=-R\). Thus R has order five.

At a prime, the group order is \(n-1\) when d is square and
\(n+3\) otherwise, by the elliptic witness formula and the quadratic
twist point count. For \(5\mid F\), n is one modulo five, and only
the first order is divisible by five. Otherwise n is two modulo five
and only the second works. Consequently
\[
 \left(\frac d n\right)=-\left(\frac5n\right)
 \quad\Longrightarrow\quad
 \gcd\bigl(n,5a^4-2a^2b^2+b^4\bigr)=1
 \quad\text{at every prime label}.
\]
Compute the Jacobi symbol on the left using the odd part m of
\(|ab(a^2-b^2)|\). Since \(n=1\bmod8\), reciprocity reduces it to
\((n\bmod m\mid m)\). Both binary powers can be evaluated modulo m.

## What the seed box removes

Use all distinct coprime positive a and b through 512. Define
\[
 C=\frac{(a^2-b^2)^2+4a^4}{e},
 \qquad e=4\text{ if both are odd, and }1\text{ otherwise}.
\]
Every C is at most \(5\cdot512^4\), far below n. Thus a shared
divisor already proves compositeness even without the Jacobi test.
For each possible new prime \(q>2^{28}\) dividing C we have
\(C=kq,\ k<1280\). All prime divisors of n are one modulo eight
by the order of F. It suffices to enumerate \(k=C\bmod8\) in
that range and test each integral quotient for primality. Each C
can supply at most one such prime since \(C<2^{56}\).

At each q the ratio \(i=(a^2-b^2)/(2a^2)\) already squares to
minus one. Take one modular square root u of i. The only possible
values of F are \(\pm u,\pm iu\), giving the v values by a single
common inverse. A second calculation obtained the four roots by
raising a nonsquare to \((q-1)/8\) and enumerating its odd powers.
The two sets agreed at all 26,205 trial primes. Every hit also
passed direct substitution using \(2^{s+h}-2^h\) and an affine
elliptic doubling modulo q.

| Selection | Distinct v before earlier screen | Still live through \(2^{28}\) |
|---|---:|---:|
| Prime values of C alone | 796 | 117 |
| All q, with the Jacobi condition | 1,253 | 198 |
| All q, direct divisibility | 2,681 | 406 |

For example \(v=318769,\ a=477,\ b=505\) gives
\(C=145\cdot358334161\), and \(358334161\mid n_v\).
The replay reproduced the [earlier sieve](grid_heritage_supply.cpp)
with checksum 76915a6afb8317aa. Its experiment function returns
the 406 new pairs sorted by v. The SHA-256 of ASCII rows with v and
q separated by a comma, one LF per row and no header, is
33f037eb0070273fa1520362f8dfacf59263c229d2dbdafccb5bf59613d56efb.

## Why testing branch signs alone eliminates nothing

One might avoid selecting seeds by asking which branches of
\[
 5x^4-2x^2+1=(1-(1+2F^2)x^2)(1-(1-2F^2)x^2)\pmod n
\]
have square right sides \(z=(1\pm2F^2)^{-1}\). For
\(m=|1\pm2F^2|\), we have \(4n=5\bmod m\). Thus
\[
     (z\mid n)=(n\mid m)=(5\mid m)=(m\mid 5).
\]
No primality assumption enters this identity. Both signs are
positive for \(5\mid F\) and exactly one is positive otherwise.
The replay checked both predictions on 1,024 even F. At the 207
prime labels it checked the two roots for each positive branch,
492 in total, including the order-five and twist conditions.

## Coverage of a larger seed box

Keep the 6,932,549 survivors fixed. As in the
[shared-divisor model](grid_heritage_lattice.md), replace the
coefficient of v by a uniform nonzero residue modulo each new q.
Each trial prime then strikes a given v with probability \(4/(q-1)\).
A union bound for the 26,205 actual primes gives **below 0.005953%**
per position, or below 413 expected exclusions. The actual 406
are from the fixed Mersenne coefficient.

For the variant retaining only prime values of C, even **all**
positive coprime rational seeds give a union bound **below 0.0295%**
in this model. Write \(j=\max(a,b)\). At odd j there are at most
\(\lfloor j/2\rfloor\) seeds in each of three classes, with lower
bounds for C as follows.

* \(b=j,\ a\) even gives \(4j^4/5\) by completing the square.
* \(b=j,\ a\) odd gives \(j^4/5\) after division by four.
* \(a=j,\ b\) odd gives \(j^4\).

An even b and odd a would give \(C=5\bmod8\). At even j only
\(a=j,\ b\) odd remains, with \(C\ge4j^4\). For each class sum
\(4/\max(2^{28},\lfloor C_{\min}\rfloor-1)\) per possible seed
through \(J=65536\), rounding upwards in units of \(2^{-72}\).
For larger j use \(q-1\ge j^4/6\) and at most \(2j\) pairs, giving
tail at most \(24/J^2\) by integration. The resulting bound is
0.000294016. The infinite sum concerns prime values of C alone.
The finite-box replay includes large prime divisors of composite C.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_gate.py
~~~
