# A deterministic certificate from the last quarter of a chain

Let \(s=\lceil p/4\rceil\). The verifier can ignore how its starting value was obtained.

* For \(N=2^p-1\), \(p\ge13\) coprime to 6, a residue \(x\) that reaches zero after at least \(s-2\) updates \(x\mapsto x^2-2\bmod N\) proves \(N\) prime.
* For \(N=2^p+1\), \(p\ge16\) a power of two, a residue that reaches \(-1\) after \(s-1\) modular squarings proves \(N\) prime.

For the first statement take any prime divisor \(q\) of \(N\). The roots \(z,z^{-1}\) of \(Z^2-xZ+1\) lie in a field of degree at most two over \(\mathbf F_q\). After \(j\) updates the trace is \(z^{2^j}+z^{-2^j}\). A zero forces \(z^{2^{j+1}}=-1\), hence order exactly \(2^{j+2}\) since \(q\) is odd. Frobenius fixes \(z\) or inverts it, so \(q\equiv\pm1\bmod 2^s\). In the second statement the witness itself has order \(2^s\) in \(\mathbf F_q^\times\), so \(q\equiv1\bmod 2^s\). The divisor classification below excludes every such proper divisor.

The ordinary Lucas–Lehmer test and Pépin test supply these witnesses on prime inputs by saving one intermediate state. At \(p=337223773\) the last allowed LL checkpoint is after update 252,917,829. Verification takes 84,305,942 further updates versus 337,223,771 from seed 4. This counts recurrence steps with the same arithmetic at each step. The reference LL implementation cross-checks two reductions per update. A failed certificate says nothing about primality unless the starting state has separate provenance. Producing the witness by standard powering still incurs the prefix cost.

## Divisor classification

For \(p\ge11\), consider \(2^p+\delta\) with \(\delta=\pm1\), requiring odd \(p\) for \(\delta=-1\). Put \(B=2^s\). The entire list of unordered proper factor pairs where a factor is \(1\) or \(-1\bmod B\) is as follows.

* If \(3\mid p\), the pair \(u+\delta,\ u^2-\delta u+1\), where \(u=2^{p/3}\).
* For \(\delta=-1,p=11\), the pair \(23,89\).
* For \(\delta=1,p\equiv2\bmod4\), the pair \(2^{p/2}+1\pm2^{(p+2)/4}\).

Multiplication verifies each pair, including the residues. To prove exhaustiveness, both factors must be at least \(B-1\) because their residues are signs. Since \(B\ge8\) and \((B-1)^2>B^2/2+1\), necessarily \(p\ge2s\). In the following forms set \(g=2^{4s-p}\), \(y=B\).

We use the sequence \(U_0=0,\ U_1=1,\ U_{n+2}=T U_{n+1}-U_n\). For even \(T\ge4\) the terms grow strictly and \(U_n\equiv n\bmod2\). Also \(U_d\mid U_n\) whenever \(d\mid n\), since the \(d\)-th power of the companion matrix is \(U_d\) times the matrix minus \(U_{d-1}\) times the identity. Thus a power of two \(U_n\) requires \(n\) a power of two, and for even \(n\) also \(T=U_2\) a power of two.

### Minus sign

Write the factors \(Bx+\epsilon,Bv-\epsilon\) with \(\epsilon=\pm1\) and \(x\le v\). Equality would make \(2^p\) a square. Expansion gives \(v=x+kB\) for a positive integer \(k\), and
\[
 Q=gx^2+gkxy-y^2=-\epsilon gk.
\]
Here \(g\) is even. At every positive solution \(g\mid y^2\), hence \(y\ge2\). If \(0<y<gkx\), then \(Q\ge g+gkx-1>gk\). Set \(y'=y-gkx\ge0\). Then \(Q=gx^2-gkxy'-y'^2\). If \(0<x<ky'\), then \(y'\ge2\) by divisibility and \(-Q\ge g(ky'-1)+y'^2>gk\). Consequently \(x'=x-ky'\ge0\). Substituting restores the original form at \(x',y'\). The sum decreases, ending on an axis.

The inverse step \(x=x'+ky',\ y=y'+gkx\) has determinant one and trace \(T=2+gk^2\). Its coordinates obey the displayed recurrence by Cayley–Hamilton.

* Starting at \(x_0=0,\ y_0^2=gk\), the first two ratios \(y_n/y_0\) are \(1,1+gk^2\). All are odd and strictly exceed one after the initial point. They cannot yield \(y=B\).
* Starting at \(y_0=0,\ x_0^2=k\), one has \(y_n=gkx_0 U_n(T)\). Thus \(x_0,k\) are powers of two. For even \(n\), \(2+gk^2\) is a power of two only at \(g=2,k=1\). Then \(U_4(4)=56\) excludes multiples of four. The case \(n=2\) gives \(x=3,y=8,p=11\), the listed exception. Otherwise \(n=1\) gives \(B=gx_0^3\), so \(2^p=B^4/g=(Bx_0)^3\) and \(\epsilon=-1\), the cube split.

### Plus sign

Write the factors \(Bx+\epsilon,Bv+\epsilon\). Expansion gives \(x+v=kB\), \(k\ge1\) and
\[
 Q=gx^2-gkxy+y^2=\epsilon gk,\qquad 0<x<ky.
\]
The two reflections \(x\leftarrow ky-x,\ y\leftarrow gkx-y\) preserve \(Q\). At a positive point neither can produce a negative coordinate, since \(x>ky\) gives \(gx(x-ky)+y^2>gk\) and \(y>gkx\) gives \(gx^2+y(y-gkx)>gk\).

Write \(z=gk^2\). For \(z\le4\) there are four cases. When \((g,k)=(1,1)\), the form is at least \(3B^2/4\). For \((2,1)\), \(x^2+(x-B)^2\ge B^2/2\). For \((1,2)\), \((x-B)^2=\pm2\) is impossible. For \((4,1)\) we obtain \((2x-B)^2=4\), hence \(p=4s-2,\ \epsilon=1\) and precisely the third pair in the list.

For \(z>4\) reflect any coordinate that decreases until reaching an axis or \(2x\le ky,\ 2y\le gkx\). At a positive reduced point the two ratios \(x/(ky),y/(gkx)\) are at most \(1/2\), with product \(1/z\). Their sum is at most \(1/2+2/z<1\) by maximizing on this interval. The sign is negative and
\[
 xy\left(1-\frac{x}{ky}-\frac{y}{gkx}\right)=1,\qquad
 k(xy-1)=x^2+y^2/g.
\]

If \(g\ge2\), then \(z\ge8\), \(xy\le4\) and \(g\mid y^2\), forcing even \(y\). If \(g=1\), then \(z\ge9\) and \(xy\le3\). Substituting these few choices into the second equality and checking both reduction inequalities gives the following full table. Each last column is obtained by closing the coordinate pair under both reflections modulo the indicated integer, then projecting onto the second coordinate. [Finite enumeration](quarter.py) · [Recorded residues](quarter.json)

| \(g,k,x,y\) | Modulus | Possible \(y\) residues |
| --- | ---: | --- |
| 2,3,1,2 | 16 | 2,4,12,14 |
| 4,2,1,2 | 8 | 2,6 |
| 2,2,2,2 | 8 | 2,6 |
| 8,1,1,4 | 8 | 4 |
| 1,5,1,2 | 8 | 2,3 |
| 1,5,2,1 | 8 | 1,6 |

None gives \(B\ge8\). From the axes, inverse reflections must alternate since each is an involution. For \(g\ge2\) consecutive pairs of reflections have determinant one and trace \(T=gk^2-2\ge6\). Track each changed value of \(y\).

* From \(x_0=0,\ y_0^2=gk\), ratios \(y_n/y_0\) start with \(1,gk^2-1\), then grow and stay odd. The initial positions have \(x=0\) or \(x=ky\), both excluded.
* From \(y_0=0,\ x_0^2=k\), one has \(y_n=gkx_0U_n(T)\). Again \(x_0,k\) are powers of two. Now \(T\ge6\) is a power of two minus two, so it has an odd factor. Only \(n=1\) works, giving \(B=gx_0^3\) and the cube split with \(\epsilon=1\), up to exchanging factors.

For \(g=1\) the axes give \(t^2=k\) and the two coordinates in either order are consecutive terms \(tU_n(k),tU_{n+1}(k)\). Thus \(t\) is a power of two and \(k\ge4\). Since \(U_4(k)=k(k^2-2)\) has an odd factor, only \(tU_1\) or \(tU_2\) can give \(B\). The former requires \(x=0\) or \(x=kB\). The latter gives \(B=t^3\), again the cube split. This finishes the classification.

## Consequences for archived calculations

The [earlier transfer argument](proof.md) uses a bound on the largest power of two in the orders of available group elements. For the 3,532 archived Mersenne exponents the new bound on \(v_2(q-1)\) for any prime divisor is \(S=250000001\), using the largest exponent 1,000,000,007. If the entire Mersenne number is prime, its own \(v_2(q-1)=1\). For \(q+1\) we need a proper divisor. This extra assumption for matrix or LL states follows if the archived outcomes are accurate. For 3,527 exponents at least one visible residue digit contradicts a prime outcome. Explicit factors cover the rest. The two [factored Fermat numbers](../../fermat/audit.json) \(F_{29},F_{30}\) increase the joint bound to \(S=268435455\).

For any tuple of invertible matrices of dimensions at most \(d\) over the archived rings, its order has 2-adic valuation at most \(S+\lfloor\log_2 d\rfloor\). Indeed reduction from \(q^a\) to \(q\) has a kernel of odd order, as do unipotent parts. Each eigenvalue has order dividing \(q^i-1\) for some \(i\le d\). Odd \(i\) give \(v_2(q-1)\). Even \(i\) give \(v_2(q-1)+v_2(q+1)+v_2(i)-1\), with one of the first two terms equal to one. Taking least common multiples preserves the upper bound.

For each prime in the [saved Proth family](../../../common-power/pool.json) \(N=1+2^m k,\ m=332192752,\ k=5^{24}(6j+1)\), we have \(N\equiv5\bmod12\). Euler's criterion forces the order of 3 to have 2-adic valuation \(m\). A group homomorphism cannot increase element order. Even granting full archived states, an image equal to \(3^H\) for odd \(H\) would therefore require \(d\ge2^{63757297}\) with both Fermat numbers included. The scalar gap using only Mersennes is 82,192,751 bits. This also excludes step-specific homomorphisms from source elements all raised to \(2^t\) to \(3^{H2^t}\) at any \(t<m\), because the two order valuations fall by the same amount until zero. For unrestricted but time-independent functions of scalar states the earlier periodicity proof now covers lags through 63,757,296 even with the Fermat inputs. These bounds concern the stated maps. They leave other uses of archived calculations open.

## Reproduction

[Verifier](<../../../../../../eff-prime-search/verify_prime_suffix.py>) · [LL checkpoint format](<../../../../../../eff-prime-search/ll_prefix.py>) · [Controls](certificate.py) · [Results](certificate.json)

Run these commands in this directory with Python 3.12 and the indicated packages.

    uv run --no-project --python 3.12 --with python-flint python -B quarter.py
    uv run --no-project --python 3.12 --with python-flint --with gmpy2 python -B certificate.py

The divisor checks cover 10,870 proper divisors from 165 complete factorizations and recover 83 exceptional pairs. The replay also checks 1,408 extension-field order bounds, source hashes, the 8,697,880 retained bits and seven new factor reports through 18:40 UTC on December 16. None of the new reports matches an archived exponent.

The certificate controls use CPython modular arithmetic to generate LL states, then check them with GMP. All 15 known Mersenne primes and 31 composites agree, including checkpoints with the sign reversed. The Pépin controls accept \(65537\) and reject three composites. Boundary checks matter. Modulo \(2047=23\cdot89\), seed 64 reaches zero after one update. Modulo \(8388607=47\cdot178481\), seed 2339992 reaches zero in two updates, below the required four. Modulo \(4294967297=641\cdot6700417\), seed 4227438831 reaches \(-1\) in six squarings, one too early. All three are rejected by the verifier.
