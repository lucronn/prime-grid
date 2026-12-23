# How small can an integer elimination modulus be?

For the [one-base order selector](proth_divisor_order.md), the ordinary
resultant has enormous repeated factors. Removing every avoidable
factor by an integer polynomial Bézout identity still leaves a
modulus of at least **2.580 PB** in dense binary form. Even retaining
only the blocks surviving the [order sieve](proth_divisor_recurrence.md)
requires at least **0.7767 PB**.
Using the actual seed polynomial \(12x^2\) preserves the full bound.

There is a choice of seed multiplier that reduces the least
elimination modulus to the exact prime product. It uses a common
factorial. That factorial also gives a single rounding formula for
the count and, for up to two hits, the labels. The factorial and
the required real rounding remain too costly to evaluate directly.
[Proof checks and small computations](proth_divisor_eliminate.py)

## The least positive constant

Use the order study's parameters \(m=332192816,\ B=2^m\), with
\(w\) the squarefree product of 26 specified primes. Put
\[
 n_h=1+Bh\quad(h\mid w),\qquad
 \Lambda=\operatorname{lcm}_{h\mid w}n_h,\qquad
 F(Y)=Y^w+1 .
\]
For each prime \(p\mid w\) let \(C_p(Y)=F(Y)/(Y^{w/p}+1)\).
These are integer polynomials. Define
\[
 G(Y)=\prod_{p\mid w,\ p\ {\rm prime}}[p^2-(p-1)C_p(Y)],
 \qquad L(Y)=w+B G(Y).
\]
Evaluating at \(Y=a^{B/2}\) gives the two gcd arguments in the
order study. Over the integers \(F=\prod_{h\mid w}\Phi_{2h}\).
For every primitive \(2h\)-th root \(\zeta\),
\(C_p(\zeta)=0\) if \(p\mid h\), and \(C_p(\zeta)=p\) otherwise,
by the alternating geometric sum. Hence \(G(\zeta)=wh\) and
\(L(\zeta)=w n_h\). In particular
\[
  \operatorname{Res}(F,L)=\prod_{h\mid w}(w n_h)^{\varphi(h)}.
\]

Consider all integers \(C=U F+V L\) with \(U,V\in\mathbf Z[Y]\).
The least positive such integer is
\[
                         M_*=w^2\Lambda .                       \tag{1}
\]
To prove divisibility, at any such \(\zeta\) the value
\(V(\zeta)=C/(w n_h)\) is a rational algebraic integer, hence an
integer. Thus \(C=w\Lambda c\) with \(c\in\mathbf Z\).

For each prime \(p\mid w\), choose \(h\mid w/p\) attaining the
maximum \(v_p(n_h)=v_p(\Lambda)\). Such an \(h\) exists because
\(n_{ph}\equiv1\bmod p\), also allowing the maximum to be zero.
At the two blocks \(h,ph\), the integer polynomial \(V\) is
congruent to the constants \(c\Lambda/n_h,c\Lambda/n_{ph}\)
modulo \(\Phi_{2h},\Phi_{2ph}\), respectively. This follows by
monic polynomial division and the minimal polynomial of the root.
Since \(p\nmid2h\),
\[
 \Phi_{2ph}(Y)\Phi_{2h}(Y)=\Phi_{2h}(Y^p),\qquad
 \Phi_{2ph}(Y)\equiv \Phi_{2h}(Y)^{p-1}\pmod p .
\]
Reducing both polynomial congruences modulo \(p\) and then modulo
the nonconstant monic \(\Phi_{2h}\) makes the constants equal.
But
\[
 \frac{\Lambda}{n_h}-\frac{\Lambda}{n_{ph}}
 =\frac{\Lambda}{n_h}\frac{Bh(p-1)}{n_{ph}}
\]
is a \(p\)-adic unit. Consequently \(p\mid c\), and squarefreeness
gives \(w\mid c\).

For attainment, let \(E_h(Y)\) be the projector that is 1 at the
primitive \(2h\)-th roots and 0 at every other root of \(F\).
A geometric sum over the \(w\)-th roots gives
\[
  wE_h(Y)=\sum_{i=0}^{w-1}(-Y)^i
                 \sum_{\operatorname{ord}(\xi)=h}\xi^{-i}.
\]
Indeed \(-\zeta\) has order \(h\), and the inner geometric evaluation
only retains \(\xi=-\zeta\). The Ramanujan sum in the coefficient is
an integer, here the product over primes \(p\mid h\) of \(p-1\) if
\(p\mid i\) and \(-1\) otherwise. Therefore
\[
 V(Y)=\sum_{h\mid w}(\Lambda/n_h)\,w E_h(Y)
\]
has integer coefficients and \(V L=M_*\) at every root of \(F\).
The monicity of \(F\) makes \((M_*-VL)/F\) integral, proving (1).

## Substituting the actual seed

Let \(T(X)\) have positive degree \(d\) and leading coefficient
coprime to \(M_*\). The least integer for \(F(T),L(T)\) stays
\(M_*\). To see this, reduce an integer Bézout identity modulo
\(M_*\). Over \(R=\mathbf Z/M_*\mathbf Z\), every polynomial in \(X\)
has a unique representation
\[
                     \sum_{i=0}^{d-1}X^i U_i(T(X)).
\]
The leading coefficients of \(X^i T(X)^j\) are units and the degrees
\(i+dj\) are all distinct, proving this by triangular elimination.
Comparing the \(i=0\) component gives the same constant as a
combination of \(F(Y),L(Y)\) over \(R\). Lifting to integer
coefficients adds only multiples of \(M_*\), which are already in
the ideal by (1). The reverse divisibility follows by substitution.

For \(T(X)=(12X^2)^{B/2}\) the condition holds because \(w\) and
all \(n_h\) are coprime to 6. It also holds for the seed change
\(X\mapsto c+q^3 X\), where \(q=134217773\) is the readout prime,
since \(q\nmid w\Lambda\). The same argument works for a retained
subproduct of the cyclotomic blocks using its own least constant,
which divides \(M_*\).

More generally substitute \(T(X)=(12J^2X^2)^{B/2}\) for any positive
integer \(J\). The least constant is exactly the largest divisor
of \(M_*\) coprime to \(J\). For each prime power \(p^e\Vert M_*\)
with \(p\nmid J\), use the same triangular comparison modulo \(p^e\).
The original ideal is proper modulo every \(p\mid M_*\), and its
constant part modulo \(p^e\) is zero. Indeed if a lifted constant
\(C\) lies in \((F,L)+p^e\mathbf Z[Y]\), multiply by \(M_*/p^e\).
Equation (1) then forces \(p^e\mid C\). Conversely if \(p\mid J\),
\(F(T)\equiv1\bmod p\) and a finite geometric series in \(1-F(T)\)
inverts it modulo \(p^e\). Thus the \(p\)-part disappears. The
Chinese remainder theorem combines these identities modulo \(M_*\)
and (1) lifts them to the integers.

These are universal polynomial identities. Specializing to a single
integer seed can give a much smaller gcd.

## Size after removing redundant factors

For any retained set \(S\) of labels, let \(P_S=\prod_{h\in S}n_h\)
and \(\Lambda_S=\operatorname{lcm}_{h\in S}n_h\). Even if one replaces
\(F\) by the product of only those blocks, evaluating at their roots
still forces \(w\Lambda_S\) into every constant. Apply the
[overlap argument](proth_denominator.md) to these larger multipliers.
For any prime power \(l^e\) shared by two or more inputs, choose
the smallest corresponding \(h_0\). The other matching labels give
distinct reduced ratios \(h/h_0=a/b>1\), and \(l^e\mid a-b\)
because \(B h_0\) is a unit modulo \(l\). This counts each excess
valuation of \(P_S/\Lambda_S\). Each factor of \(w\) is 1 modulo
\(2310q\), and every input is coprime to \(2310q\). Thus
\[
 \frac{P_S}{\Lambda_S}\ \Big|\!
 \prod_{\substack{a,b\mid w,\ (a,b)=1\\a>b}}
                   \frac{a-b}{2310q}.
\]
There are \(3^{26}\) ordered coprime pairs. In the uniform
distribution assigning each factor to \(a,b\) or neither, write
\(X=\log_2 a,\ Y=\log_2 b\). Then
\(\mathbb E(X+Y)<2150\) and
\(\mathbb E[(X-Y)^2]<(2/3)125\cdot3225<519^2\).
Use \(\log_2|a-b|\le\max(X,Y)\), Cauchy–Schwarz for \(|X-Y|\),
and \(2310q>2^{38}\). Only \((1,1)\) is an equal pair, so
\[
 \log_2(P_S/\Lambda_S)
  < \frac{3^{26}}4(2150+519)-\frac{3^{26}-1}{2}\,38
  <649\cdot3^{26}.
\]
In particular \(\log_2\Lambda_S>m|S|-649\cdot3^{26}\).
For an implementation that reads and writes a dense residue at each
of \(m-1\) squarings, the order study allows 27,022,998 seconds.

| Inputs | Minimum combined bytes | Conditional transfer rate, rounded down |
|---:|---:|---:|
| 67,108,864 | 2,580,426,448,516,938 | 63.44 PB/s |
| 23,816,454 | 782,747,999,851,118 | 19.24 PB/s |
| 23,671,234 | 776,717,869,758,678 | 19.09 PB/s |

A split into separate elimination moduli has the same aggregate
width bound since their product is divisible by the overall lcm.
These bounds concern integer elimination and dense transmission.
They leave open direct evaluation of the projected gcd.

## A multiplier that removes the composite part

Write \(N=Bw,\ k_h=w/h\), so \(N=k_h(n_h-1)\). Let
\[
 Q_*=\prod_{h\mid w}n_h^{k_h},\qquad
 D_*=\prod_{n_h\ {\rm prime}}n_h .
\]
The reduced denominator of \(N!/Q_*\) is exactly \(D_*\).

For a prime input \(p=n_h\), we have \(k_h<p\), \(p^2>N\), and
\(\lfloor N/p\rfloor=k_h-1\). No other input is divisible by \(p\)
since \(p>w\) and the distinct \(h\) are at most \(w\).
Thus the net denominator contains \(p\) once.

No composite input is a prime power. An even power cannot be
2 modulo 3. For an odd power \(v^e\) with \(e>1\), the quotient
\((v^e-1)/(v-1)\) is odd, forcing \(v\equiv1\bmod B\), whereas
\(n_h<B^2\).

Now take any prime power \(r\) dividing a composite input, and
let \(h_0\) be the smallest matching label. We have
\(2r\le 1+Bh_0\le(B+1)h_0\). All other matching labels lie in
the same residue class modulo \(r\). Summing their reciprocals gives
\[
 \sum_{r\mid n_h} k_h
 \le\frac w{h_0}+\frac wr(1+\ln w)
 \le\frac wr\left(\frac{B+1}2+1+\ln w\right)
 <\frac{N}{r}.
\]
The last inequality uses \(16\le B\) and \(w<B\).
The left side is an integer, so it is at most \(\lfloor N/r\rfloor\).
Summing over powers of each prime gives enough valuation in the
factorial for the entire composite part by Legendre's formula.

It follows that the integer
\[
             J=w\,\frac{N!}{\prod_h n_h^{k_h-1}}
\]
is divisible by \(w\) and every composite input, and coprime to
every prime input. In particular \(J\) shrinks the seed-substituted
least constant to **exactly \(D_*\)**. The cost is prohibitive.
Already \(\log_2 Q_*>mw>2^{3252}\), and
\(\log_2 Q_*<2^{26}w(m+3225)<2^{3280}\).
The last \(N/2\) factors in \(N!\) alone give
\(\log_2 J>2^{332196040}\). This construction shows how a
nonunit multiplier can change the answer to the elimination problem.

## Reading positions with one common factorial

For each prime input \(p=n_h\), group the units in \(N!\) into
\(k_h-1\) complete blocks and the final \(p-k_h\) residues. After
removing the \(k_h-1\) factors of \(p\), Wilson's theorem gives
\[
  N!/p^{k_h-1}
    \equiv (k_h-1)!(-1)^{k_h-1}(p-k_h)!
    \equiv -1\pmod p .
\]
The composite terms are integers by the preceding proof. For any
integer weights \(c_h\) one therefore has
\[
 T=N!\sum_{h\mid w}\frac{c_h}{n_h^{k_h}},\qquad
       T+\sum_{n_h\ {\rm prime}}\frac{c_h}{n_h}\in\mathbf Z .       \tag{2}
\]
This uses a shared factorial in place of the
[individual Wilson factorials](proth_wilson_signal.md).

For the order study's labels \(0\le j<2^{26}\), put \(R=2^{27}\)
and \(K=R^2 q\) of bit length 82. Use the least nonnegative residues
\[
       c_{h_j}=n_{h_j}(1+Rj+R^2j^2)\bmod K.
\]
The reading is especially simple since all \(n_{h_j}\) have the
same unit residue modulo \(K\). The correction in (2) lies between
zero and \(2^{26}K/B<1/2\). Every denominator in \(T\) is a unit
modulo \(K\), and \(K\mid N!\). Thus
\[
       \operatorname{round}(T)\bmod K
       =\sum_{n_{h_j}\ {\rm prime}}(1+Rj+R^2 j^2)\bmod K .
\]
The bottom radix digit gives the count. With at most two hits,
the second digit gives their sum \(s<R\) and the remaining part
gives their sum of squares \(v\bmod q\). For two labels the squared
difference is \(2v-s^2\bmod q\). Take either square root and use
\((s\pm\sqrt{2v-s^2})/2\) in the prime field. The two residues are
the actual labels since each is less than \(q\). A selected input
still needs the ordinary proof and independent verification.

## Checks

* Fifteen small parameter choices gave the ordinary resultant,
  the minimum denominator of the reduced rational inverse, and the
  explicit Ramanujan-sum Bézout identity. They include \(m=6,w=13\),
  where \(13\mid\Lambda\), and \(m=6,w=31\), where the two inputs
  share 5.
* Eighteen seed substitutions agreed with (1) after removing the
  multiplier's prime support. The check compressed \(X^B\) to one
  variable by the monic substitution rule, then reversed the
  polynomials. The reversed first polynomial is monic. Inverting
  the reversed variable removes precisely the primes dividing the
  scaling coefficient since the reversed relation has the form
  \(Z^w+c^w=0\). This gives the corresponding nonmonic eliminant.
* The same fifteen families gave the exact factorial denominator
  and integer correction. Eleven small coding masks had correction
  below one half and passed an actual rounding check. The full
  82-bit decoding passed 224 planted sets. The full-size factorial
  and rounding remain unevaluated.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_eliminate.py
