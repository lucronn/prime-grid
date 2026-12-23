# Multiplying the 23 Proth records by one small prime

The [deeper sieve through 67,108,864](grid_record_gfn_sieve.md) left 8,855,345 unresolved candidates. The [updated model and grid checks](grid_record_gfn_density.md) use that population. The counts below describe the original cutoff of 16,381.

For the [23 listed primes](grid_record_gfn.md) with product R, take every odd prime \(w<2^{30}\) and set
\[
                 N=1+(2Rw)^4.
\]
There are **54,400,027** distinct candidates. Trial division through 16,381 leaves **16,389,920** with 100,000,009 to 100,000,043 decimal digits. Their primality remains open. An extra order-w witness costs at most 58 modular products and one gcd to check. Generating all the witnesses still requires the expensive computation. [Replay](grid_record_gfn_supply.py)

## One unrestricted prime power

The fourth-root certificate applies more generally to
\(F=2Rw^h,\ N=1+F^4\), where h is positive, w is any odd prime coprime to R and \(\log_2 F<2^{28}\). Assume the factors of R are distinct primes congruent to 1 modulo \(2^{31}\). These assumptions use the primality of the listed inputs.

For each \(p^b\parallel Rw^h\) supply a residue y and check
\[
  z=y^{p^{b-1}}\bmod N,\qquad z^p=1\bmod N,\qquad \gcd(z-1,N)=1.
\]
Every prime divisor of N then has \(p^b\) dividing its predecessor by the order of y. Thus every divisor is 1 modulo \(Rw^h\). We show that no proper divisor greater than one can satisfy this.

As in the [original descent](grid_record_gfn.md#divisor-argument), each prime divisor is 1 modulo 8 by the order of F. A proposed split and its complement would have the form
\[
 N=(1+aF)(1+bF),\quad 4\mid a,b,\quad 4\le a\le b.
\]
Then \(a+b=tF,\ ab+t=F^2,\ t=4\bmod16,\ 0<t<F\), the last inequality following from \(at<2F\). Starting at \(F,r\) with \(r=at-F=(a^2-t)/F\), the same descent with \(L=t^2-2\) ends at \(x,-y\) with \(x>0,\ y\ge0\) and
\[
  (x-y)^2+t^2xy=t^3,\qquad F=xU_j(L)+yU_{j-1}(L),
\]
where \(U_0(B)=0,\ U_1(B)=1,\ U_{i+1}(B)=B U_i(B)-U_{i-1}(B)\).

If \(y=0\), write \(x=d^3,\ t=d^2\). Then d is even and \(8\mid x\mid F\), impossible. Otherwise \(t\mid x-y,\ xy\le t\) imply \(x=y\), and \(t=x^2\). Thus \(F=xW_j\) with \(W_j=U_j(L)+U_{j-1}(L)\). The case \(j=1\) would give \(t=F^2\).

For \(j\ge2\) put \(M=x^2=t\), so \(L=M^2-2\), and write \(U_i=U_i(M)\). The double-index identities give
\[
 W_j=U_{2j-1}=(U_j-U_{j-1})(U_j+U_{j-1}).
\]
For the first equality, both sequences in j satisfy the recurrence with parameter L and start at \(1,L+1\). The second follows from the addition formula for U. These two factors \(A_-,A_+\) are odd, greater than one and coprime, because consecutive U terms have opposite parity and gcd one. At least one factor must divide R, since at most one contains w. That factor would be 1 modulo \(2^{31}\).

To exclude this, put \(V_0=2,\ V_1=M,\ V_{i+1}=M V_i-V_{i-1}\). As \(M=4\bmod16\), even V terms are 2 modulo 4 and odd ones are 4 modulo 8. From \(U_{2i}=U_i V_i\) one obtains \(\nu_2(U_i)=0\) for odd i and \(1+\nu_2(i)\) for even positive i. The addition formulas give, for \(u=\lfloor j/2\rfloor\),
\[
 \begin{array}{ll}
 j=2u+1:& A_\pm-1=U_u(V_{u+1}\pm V_u),\\
 j=2u:& A_+-1=(U_u+U_{u-1})V_u,\qquad
          A_--1=U_u(V_u-V_{u-1}).
 \end{array}
\]
Every sum or difference of consecutive V terms has valuation one. Consequently both \(\nu_2(A_\pm-1)\le2+\nu_2(u)\). Since \(L\ge14\), the increasing recurrence gives \(2^{j-1}<W_j\le F\), so \(u\le2^{27}\). Both valuations are at most 29. This is the required contradiction.

## Enumeration and checks

For the actual supply use \(h=1\). In each block the replay sieves odd \(w=2i+1\) for primality by striking from each odd prime's square. Separately, only primes \(q=1\bmod8\) can divide N. For these q, choose a nonsquare g modulo q and set \(s=g^{(q-1)/8}\). The four forbidden w residues are \(s^j/(2R)\) for \(j=1,3,5,7\). Each \(P_i=k_i2^{e_i}+1\) in R is evaluated modulo q.

* The 464 eligible trial primes through 16,381 gave 1,856 forbidden classes. All were checked by substitution and the classes through 521 were independently enumerated. Three positions in each of 512 blocks were checked with FLINT and a gcd using the product of eligible primes. The first and last surviving multipliers are 5 and 1,073,741,789. Interval logarithms give the stated size bounds.
* The recurrence factorization and valuation bound passed 2,048 scaled cases. For the scaled labels, the fixed prime is 1 modulo \(2^{10}\) and \(\log_2 F<2^7\), so \(u\le64\) and the analogous valuations are at most eight. Across 552 labels with multiplier exponents one, two and three, the certificate agreed with FLINT on 38 primes and 514 composites. Three primes required another seed. Replacing the last witness by one always invalidated the certificate.
* One replay used 2.636 low-priority CPU seconds. The mask has one byte per odd w in ascending order starting at one, with one for a surviving prime multiplier. Its SHA-256 is `caeb4eb09b71de6b1c5d257a06b91f0a90848082ba6ea91d52c94fbe7b8d1ae2`.

The witness checks together cost at most 83,048,401 modular products plus 24 gcds. The base-three Fermat schedule still uses up to 332,193,608 products before the separate witness powers. Using the [same rough-number model](grid_reuse_construct.md#arithmetic-and-cost) at a representative 332,192,900 bits gives \(7.51\cdot10^{-8}\) per survivor, 9,225,781 independent trials for 50% and a 70.81% chance across the supply. The prime frequencies and independence assumptions are unverified. The checks at full size used only tiny moduli and logarithms.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_gfn_supply.py
~~~
