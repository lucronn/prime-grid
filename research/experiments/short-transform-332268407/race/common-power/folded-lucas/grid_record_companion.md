# A common square shift for all 316,736 screened labels

Use the [shifted midpoints](grid_record_neighbor.md) that passed
the [extended screen](grid_record_extension.md). Write
\[
 p=110564921,\quad s=111062969,\quad P=2^p-1,\quad
 M_a=2^s(aP)^2,\quad Z=1073676289 .
\]
For integers \(j\ge1,\ V\ge7860000,\ j+V\le166096405\),
there are at least
\[
                         \boxed{2^{V-1220002}}
\]
different \(1\le v<2^V\) such that **one common**
\(z=1+2^jv\) has all these properties simultaneously.

* For every one of the 316,736 labels, \(\gcd(z,aP)=1\)
  and \(M_a-z^2\) has no prime factor through \(Z\).
* All Jacobi seed signs for odd \(d\le43\) and the eleven aligned
  residue tests through 1,048,575 agree with those for \(M_a-1\).

In particular \(j=s,\ V=42000000\) gives at least \(2^{40779998}\)
choices. The same count applies at \(j=29\). Taking \(V=7860000\)
allows \(j=158236405\) with at least \(2^{6639998}\) choices.
Every shift satisfies \(1<z<2^{166096405}\), so these are genuine
additional positions. Since \(a>2^{22}\), all shifted numbers still
exceed \(10^{100000000}\). The proof counts possibilities without
locating an individual \(v\). [Integer bounds and replay](grid_record_companion.py)

The same lower count holds **for each prescribed odd residue**
\(1\le b<2^j\) with \(z=b+2^jv\). The choices of \(v\) may depend
on \(b\). In particular \(b=1+2^s,\ j=s+1\) gives \(v_2(z-1)=s\)
exactly. At resolution 158,236,405 every odd residue contains at
least \(2^{6639998}\) common screened positions.

## Conditions on a single integer

Call an odd prime split if it is \(1\) or \(7\bmod8\).
Set \(y=\lfloor2Z/1652\rfloor=1299850\). Require \(v=Wn\) with
\[
 W=\operatorname{lcm}_{1\le d\le43,\ d\ {\rm odd}}(d^2+4)
       \prod_{\substack{q\le y\\q\ {\rm split}}}q .
\]
The seed lcm has 145 bits. The sum of this length and the bit
lengths of the 49,940 primes is 961,592, so \(W<2^{962000}\).
Every prime of \(W\) is through \(Z\), where the unshifted
labels are already screened. All eleven aligned primes divide \(W\).
Since \(d^2+4=1\bmod4\), reciprocity reads its Jacobi symbol
from the residue modulo \(d^2+4\), which is preserved. The full
screen guarantees coprimality with \(d\).

For each odd \(q\le Z\) prime to \(W\), forbid \(z=0\bmod q\)
and every root \(z^2=M_a\bmod q\) over all labels. This gives
\(\rho_q\) forbidden residues in \(n\), since \(2^jW\) is a unit.
At nonsplit primes there is just the zero residue in \(z\), as \(s\)
is odd. At split primes there are at most \(K=2\cdot316736+1=633473\).
Thus \(\alpha_q=\rho_q/q\le1/2\), using \(y>2K\).
For every distinct prime \(q\mid P\) above \(Z\) add the single
forbidden residue for \(z=0\). These extra primes have
\[
 \mu_*=\sum_{\substack{q\mid P\\q>Z}}1/q
              <p/(29Z)<1/128 ,
\]
because each exceeds \(2^{29}\). This handles all of \(\gcd(z,aP)\)
since every \(a<Z\). The prime two is harmless because \(z\) and
\(M_a-z^2\) are both odd.

## Two numerical sums

Over just the primes through \(Z\) under consideration let
\(\ell_q=\lceil\log_2(q+1)\rceil\le30\). The replay proves
\[
             \mu=\sum_q\alpha_q<129000,\qquad
             \lambda=\sum_q\ell_q\alpha_q<3256000.
\]
For nonsplit primes each dyadic interval contributes at most one to
the first sum by counting all integers, so the allowances are 30
and 900. For \(i=2,\ldots,1651\), put \(x_i=\lfloor2Z/i\rfloor\).
Each split prime in \((x_{i+1},x_i]\) costs at most
\[
   2^{-40}\left\lceil\frac{2^{40}K}{x_{i+1}+1}\right\rceil
\]
in the first sum and at most this amount times the bit length of
\(x_i\) in the second. Summing these bounds gives ceilings 127,839
and 3,254,083 respectively.

For reproducibility the prime counts at each \(x_i\) use a quotient
sieve. Start at all \(x=\lfloor2Z/n\rfloor\) with counts of odd
integers from three to \(x\), separated by the sign of \((2/\cdot)\).
At each odd prime \(r\le\sqrt{2Z}\) subtract the still present
cofactors from \(r\) through \(\lfloor x/r\rfloor\) when \(r^2\le x\),
interchanging signs if \((2/r)=-1\). Updating in descending
order makes each subtraction read counts from before that step.
This deletes every composite once, at its least prime factor.

## A short polynomial below the indicator

Let \(I_q\) indicate the forbidden residues. First compute averages
over a full period in \(n\), where the Chinese remainder theorem
makes the indicators independent with means \(\alpha_q\). This is
an exact finite average. Unless marked by a star, sums and products
below use the primes through \(Z\). Define
\[
  \delta=\prod_q(1-\alpha_q)\ge 2^{-2\mu},\qquad
  Y=\sum_q\ell_q I_q,\qquad D=3315000 .
\]
The first inequality follows by concavity of \(\log_2(1-x)\)
on \(0\le x\le1/2\). Let \(\mathcal D\) consist of all subsets
of total weight \(\sum_{q\in S}\ell_q\le D\). Set
\[
 U=\sum_{S\in\mathcal D}\prod_{q\in S}\frac{\alpha_q-I_q}{1-\alpha_q},
 \qquad U_0=U\big|_{I=0},\qquad
 F=\left(1-\sum_q I_q-\sum_q^* I_q\right)(U/U_0)^2 .
\]
On a survivor \(F=1\), and at any violation \(F\le0\).

Orthogonality of products of independent mean-zero variables gives
\[
 E U^2=U_0=\sum_{S\in\mathcal D}\prod_{q\in S}
        \frac{\alpha_q}{1-\alpha_q}
        =\Pr(Y\le D)/\delta.
\]
Conditioning on \(I_r=1\) sets its centered factor to \(-1\).
The terms for \(S\) and \(S\cup\{r\}\) cancel whenever both occur.
Only sets omitting \(r\) with total weight above \(D-\ell_r\)
remain, giving by the same orthogonality
\[
 E(I_r U^2)\le\alpha_r\Pr(Y>D-30)/\delta .
\]
Indeed the sum of their product weights times \(\delta\) is the
probability of the corresponding exact bad sets, all omitting \(r\).

For \(u>0\), convexity on \([0,30]\) gives
\(E e^{uY}\le\exp(\lambda(e^{30u}-1)/30)\).
Optimizing at \(30u=\log(T/\lambda)\), \(T=D-30\), yields
\[
 \epsilon=\Pr(Y>T)\le
 \exp\left(-\frac{T\log(T/\lambda)-T+\lambda}{30}\right)
 \le\exp\left(-\frac{(T-\lambda)^2}{60T}\right)<e^{-17}<2^{-24}.
\]
The middle inequality follows by integrating
\(\log(T/x)\ge1-x/T\) from \(\lambda\) to \(T\).
The extra primes are independent of \(U\), so
\[
       E F\ge\delta\big((1-\mu_*)(1-\epsilon)-\mu\epsilon\big)
                      >\delta/2 .
\]

## Passing to the short interval

Reduce every polynomial by \(I_q^2=I_q\). Give each monomial
\(\prod_{q\in S}I_q\) cost \(\prod_{q\in S}\rho_q\), with
\(\rho_q=1\) at extra primes. The absolute coefficient sum with
these costs is submultiplicative because \(\rho_q\ge1\).
It bounds the discrepancy between the sum on any interval and
its length times the full-period average. Each monomial counts
exactly that many residue classes modulo its product of primes,
and each class has discrepancy less than one.

A factor \((\alpha_q-I_q)/(1-\alpha_q)\) costs
\((q+1)\alpha_q/(1-\alpha_q)\). Thus \(U\) costs at most
\(2^D U_0\) by the weight restriction, and \(F\) costs below
\((1+KZ+p)2^{2D}<2^{6630050}\).
The interval \(1\le n\le\lfloor(2^V-1)/W\rfloor\) has length at
least \(2^{V-962000}\). The number of survivors therefore exceeds
\[
                2^{V-962000-258000-1}-2^{6630050}
                         \ \ge\ 2^{V-1220002}.
\]
The same \(n\) avoids all forbidden residues over all labels.

For the stated extension choose \(v=v_0+Wn\) with
\(v_0=(1-b)2^{-j}\bmod W\). The modulus \(W\) is odd.
Then \(z=1\bmod W\), and the slope \(2^jW\) at every other
prime is unchanged. The allowed \(n\) form an interval of length
at least \(\lfloor(2^V-1)/W\rfloor\), so the same estimates apply.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_companion.py
~~~
