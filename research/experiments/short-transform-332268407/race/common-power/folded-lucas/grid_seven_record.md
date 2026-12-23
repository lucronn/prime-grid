# Two seven-grid labels tied to a known Mersenne prime

Set \(p=136279841,\ P=2^p-1,\ e=3p+6=408839529\).
Use the known prime \(P\) and the labels
\[
                  x=36\cdot2^p-39,\qquad x=42\cdot2^p-39 .
\]
Both \(N=2^e-7x^2\) have **123,072,962 decimal digits** and passed
trial division through 16,777,215. Their primality remains open.
For either candidate a single residue \(w\) is a complete proof if
\[
                  w\ne1\bmod N,\qquad w^{2^p}=w\bmod N,\qquad
                  \gcd(w,N)=1.
\]
Equivalently check \(w^P=1\bmod N\) with \(w\ne1\bmod N\).
The result uses primality of \(P\) as an input.
[GIMPS announcement](https://www.mersenne.org/primes/?press=M136279841) ·
[Replay](grid_seven_record.py) · [Shared generation and measured costs](grid_record_powers.md) · [Earlier seven-grid progression](grid_seven_triples.md)

## Why these labels

The small label \(x=-3\) gives \(1+7x^2=64\), so setting \(e=3p+6\)
makes \(P\) divide \(N-1\). Its value of \(N\) has factor 953,171.
Shift the label by multiples of \(6P\) and choose its sign for
\(x=1\bmod4\). For any integer \(j\) take
\[
 \begin{aligned}
 |x|&=3|1+2jP|,\\
 N_j&=64(P+1)^3-63(1+2jP)^2\\
    &=64P^3+A P^2+B P+1,\qquad A=192-252j^2,\quad B=192-252j .
 \end{aligned}
\]
The two surviving offsets among \(-19\le j\le19\) are \(-6,7\).
Both have \(2^{e-1}<N_j<2^e\), and all positive \(N_j\) are
\(17\bmod24\). Both \(8\) and \(P\) divide \(N_j-1\).

## No proper divisor is \(1\) or \(-1\) modulo \(P\)

This holds for **all** positive \(N_j\) when \(p\ge17\) and
\(p=17\bmod24\). The divisor exclusion itself needs only the size
and residue of \(p\). Suppose a nonunit proper divisor is
\(s=\pm1\bmod P\). The cofactor has the same residue, so write
\[
 N_j=(tP+s)(uP+s),\qquad 2\le t\le u,\quad t,u\text{ even}.
\]
Expanding gives an even integer \(k\) satisfying
\[
                 t+u=sB+kP,\qquad tu=64P+A-sk.
\]
Positivity implies
\[
 |j|<\frac{4\sqrt P}{\sqrt{63}}(1+P^{-1})^{3/2}+\frac1{2P}
      <\tfrac23\sqrt P.
\]
Thus \(|B|<192+168\sqrt P<P/2\), and \(k\ge0\).
At \(k=0\) the discriminant \((t-u)^2\) divided by 256 is
\(252j^2-378j+141-P\). Since \(P=3\bmod7\), this would be a
square congruent to five modulo seven.

At \(k>0\), \(u>P/4\). We have \(N_j<65P^3\), so
\(tu<65P/(1-1/(2P))^2<66P\) and \(t<264\).
Eliminating \(u\) and completing the square gives
\[
 63(2j-st)^2=(64-kt)2^p+(t-s)(64(t-2s)+k).                    \tag{1}
\]
If \(kt>64\), then \(kt\ge66\) and
\[
 \frac{(t-s)(64(t-2s)+k)}{kt-64}
 \le\frac{kt}{kt-64}\frac32(32t+65)<2^{17}.
\]
For \(t<64\) the first factor is at most 33, and for \(t\ge64\)
it is at most two. This would make (1) negative. Thus \(kt\le64\).

There are 50 positive even pairs \((t,k)\) with this bound.
For each modulus \(q=3,7,17\), require the right side of (1) to lie
among \(63z^2\bmod q\). The corresponding powers \(2^p\bmod q\)
are \(2,4,2\). Direct substitution gives the following counts.

| \(s\) | After 3 | Surviving pair after 7 | Required square modulo 17 |
|---:|---:|---:|---:|
| \(+1\) | 8 | \((4,4)\) | 7 |
| \(-1\) | 18 | \((2,20)\) | 5 |

Both required squares are impossible. This proves the exclusion.

## What the certificate saves

Now assume \(P\) prime. For a prime \(N_j\) a nontrivial \(P\)-th
root of unity exists by cyclicity. Conversely, if \(w^P=1\bmod N_j\)
and \(w\ne1\bmod N_j\), then some prime divisor \(q\) sees a
nontrivial root. Indeed if \(w=1\bmod q\), the second factor of
\[
 w^P-1=(w-1)(1+w+\cdots+w^{P-1})
\]
is \(P\bmod q\), a unit since \(P\nmid N_j\). Thus in this case
the entire \(q\)-power in \(N_j\) divides \(w-1\). A prime seeing
a nontrivial root has \(q=1\bmod P\), so the divisor exclusion
forces \(q=N_j\).

Verification uses \(p\) modular squarings and a gcd via
\(w^{2^p}=w\). To generate a witness one can try
\[
                     w=b^{(N_j-1)/P}\bmod N_j .
\]
For a prime, the fraction of nonzero bases giving the trivial root
is \(1/P\). For a composite, a failed Fermat congruence or a
nontrivial gcd rejects the input. A trivial root alone is inconclusive.

For the two sparse labels the generating exponent has about \(2p\)
bits. The direct method thus still has about \(3p\) squaring steps
including verification. Any exponent sending **all** units of a
prime input to \(P\)-th roots is a multiple of \((N_j-1)/P\) by
cyclicity, so a positive exponent in that method needs at least
\(\lfloor\log_2((N_j-1)/P)\rfloor\) sequential multiplication
levels in a powering chain.

A uniform polynomial identity has a separate obstruction. If
\(w(J)\in\mathbf Z[J]\) satisfies \(w(J)^P=1\bmod N_J\) as a
polynomial identity, then \(w(J)=1\bmod N_J\). Indeed the quotient
over \(\mathbf Q\) is the real quadratic field \(\mathbf Q(\sqrt{14})\)
since \(e\) is odd. Its only \(P\)-th root of unity is one. The
polynomial \(N_J\) is primitive, since its constant term is coprime
to \(252P\), so Gauss's lemma descends the divisibility to the integers.
This argument concerns a single identity in \(J\). Witnesses computed
at individual labels can use other operations.

## Combining the factors \(P\) and \(2^r\)

For \(3\le r\le p\),
\[
 2^r\mid N_j-1 \quad\Longleftrightarrow\quad
             1+63(1-2j)^2=0\bmod 2^r .
\]
The odd square on the right must equal \(-1/63=1\bmod8\).
Its four square roots modulo \(2^r\) reduce to two opposite roots
modulo \(2^{r-1}\). Mapping back to \(j\) gives two residues modulo
\(2^{r-2}\). For \(|j|\le2^b,\ b\ge0\) the positive integer
\(1+63(1-2j)^2\) is below \(2^{2b+10}\), bounding \(r\).

Taking \(r=(p-1)/2-25=68139895\) instead gives a wide family with
both factors. The condition \(2^{e-1}<N_j<2^e\) cuts out an
interval of length \(\sqrt{32/63}(P+1)^{3/2}/P\) in \(j\).
Dividing by \(2^{r-2}\) gives \(2^{27}\sqrt{64/63}(1+1/P)\), strictly
between 135,278,754 and 135,278,755. The two residues therefore give
at least 270,557,508 inputs. Splitting the direct exponent into
\((N_j-1)/(2^r P)\) followed by \(r\) squarings recovers the same
generation cost.

## Checks

For the smaller known Mersenne prime with \(p=17\), the replay
factored all 365 positive labels and checked 4,166 proper nonunit
divisors. Base three supplied certificates for all 23 primes.
For the large exponent it used small residues to screen 39 offsets
against all 1,077,871 primes below \(2^{24}\), stopping each
rejected offset at the first factor found. It checked each recorded
factor by a separate modular power. The full-size root tests are open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_record.py
~~~
