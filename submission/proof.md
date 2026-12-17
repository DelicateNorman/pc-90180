# Finite undistillability far from PPT with positive key

**Physics Commons PC-90180 / Partial result / 17 December 2026**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Does one fixed NPT state have zero two-way distillable entanglement and positive distillable key [1]? We prove a uniform separation for arbitrarily long **finite** tests. The quantifiers matter: our states can depend on the horizon. We do not establish zero asymptotic distillable entanglement for any of our positive-key NPT examples.

## Results

Use half trace distance, base-two entropies, partial transpose $\Gamma$ on Bob, and Schmidt rank (SR) across all of Alice versus all of Bob. Call a state $N$-undistillable if $(\rho^\Gamma)^{\otimes n}$ is nonnegative on all SR at most two vectors for $1\le n\le N$. This is the finite distillability criterion [2,3]: a negative vector specifies local two-dimensional supports (conjugated on Bob) giving a two-qubit NPT projection. Conversely an NPT two-qubit output after a separable filter would pull its negative vector back along at least one product Kraus term to a negative SR at most two vector. The two-qubit output is distillable, and the asymptotic zero-entanglement criterion requires every $N$.

**Theorem 1.** For every pair of positive integers $N,q$ there is an $N$-undistillable state with one-way key rate greater than $1/2$ bit per copy and distance to the **entire PPT set** at least
$$
 \max\left\{\frac1{362},\ 1-2\exp\left(-\frac{q}{8\cdot181^2}\right)\right\}.          \tag{1}
$$
Its local dimension is
$$
 2\cdot 8^q D,\qquad D=\left\lceil 60 N(13/10)^{qN}\right\rceil^2.
$$
In particular a single fixed NPT factor works for arbitrarily long horizons. Distance can be made arbitrarily close to one by first choosing $q$; it is the **PPT key factor** that changes with $N$.

**Theorem 2.** At fixed local dimension four we also improve the finite horizon for the full-rank family $\xi_p$ of Das, Bäuml and Horodecki [2, S7]. For $g=1/180000$, take
$$
 p_N=\frac{29g}{2N}(4g)^{N-1}.                                     \tag{2}
$$
Then $\xi_{p_N}$ has one negative partial-transpose eigenvalue $-p_N/29$, one-way key greater than $1/100$, and is $N$-undistillable. This gives a singly exponential scale in place of the doubly exponential sufficient recursion in [2, Thms S12–S13]. Neither scale is asserted optimal.

The issue [1] emphasizes the fixed-state requirement. In [2], the fixed $32\times32$ candidate $\Omega$ has a one-copy proof; a different family $\xi_p$ supplies every finite horizon with vanishing NPT strength. Theorem 1 is a different construction using the same Werner factor as $\Omega$ for $q=1$. It buys a distance guarantee by allowing dimension growth, and does not test $\Omega$ itself.

## A fixed amount of negative partial transpose

Let $F_d$ be swap, $\Phi_d$ the normalized maximally entangled projector and $Q_d=I-\Phi_d$. We use two elementary separability facts. The normalized projector $Q_d/(d^2-1)$ is the $U\otimes\bar U$ Haar twirl of $|01\rangle\langle01|$: the commutant is spanned by $I,\Phi_d$ by the two-copy swap commutant and partial transpose. The overlap with $\Phi_d$ is zero. Thus $Q_d$ is separable. Also, tensoring a two-block-positive operator (nonnegative on SR at most two) with any separable positive operator preserves two-block positivity. Expand the latter into product projectors and contract each local vector; SR cannot increase.

Use the normalized Werner state
$$
 W=(23I-3F_8)/1448,\qquad W^\Gamma=(23/1448)A,\qquad
 A=Q_8-\Phi_8/23 .
$$
Its swap expectation is $-1/181$. A second seed, the state proportional to $I-F_8/6$, has negative swap expectation of magnitude $2/47<496/9313$. **We invoke Faisal [3, v2, Thm 1 and Table I]** for this latter value. Consequently
$$
 A'=Q_8-\Phi_8/3
$$
is two-block positive at every tensor power, as it is proportional to that seed's partial transpose. Put $B=|A|=Q_8+\Phi_8/23$, separable since it is a positive combination of $Q_8$ and $I$. Then
$$
 A=c B+(1-c) A',\qquad c=10/13 .
$$
Hence for all $m$ and all separable $T\ge0$ on extra registers,
$$
 \langle A^{\otimes m}\otimes T\rangle
 \ \ge\ c^m \langle B^{\otimes m}\otimes T\rangle                    \tag{3}
$$
in every SR at most two vector on the combined spaces. Expand the tensor power: each omitted term consists of a power of $A'$ with separable factors. This is a relative estimate **on the specified vectors**, not a semidefinite order between $A$ and $B$.

Suppose $R\ge0$ on the extra registers satisfies $(1-\mu)T\le R\le(1+\mu)T$ for $0\le\mu<1$. For $n$ extra copies define $\Delta=R^{\otimes n}-T^{\otimes n}$ and $\kappa=(1+\mu)^n-1$. Tensor order and $1-(1-\mu)^n\le\kappa$ give
$$
 -\kappa T^{\otimes n}\le\Delta\le\kappa T^{\otimes n}.
$$
Diagonalize $A^{\otimes m}$ on its own registers. In each eigenblock the error is the eigenvalue times $\Delta$, so in **ordinary operator order**
$$
 A^{\otimes m}\otimes\Delta\ge -\kappa B^{\otimes m}\otimes T^{\otimes n}.
$$
Combining with (3) for $T^{\otimes n}$ proves two-block positivity of $A^{\otimes m}\otimes R^{\otimes n}$ whenever $\kappa\le c^m$. This works for singular $T$ and does not demand tensor stability for arbitrary two-positive maps.

## A PPT key state with small relative error after transposition

Modify the noise weight in Bäuml et al. [4, Prop 14, (83)–(88)]. Let $U$ be the unitary Fourier matrix of order $D$, $P=\sum_i|ii\rangle\langle ii|$ on two $D$-dimensional shields and
$$
 V=\sqrt D\sum_{ij} U_{ij}|ij\rangle\langle ji|,\qquad
 H=\sum_{ij} U_{ij}|ii\rangle\langle jj|.
$$
Thus $V$ is unitary and $H$ is unitary on $P$ and zero off it. For $s=1/16$ put $a=(1-s)/(2D^2)$ and $b=s/(2D)$. In key order $00,01,10,11$ set
$$
 \tau=\begin{pmatrix}
 aI&0&0&aV\\
 0&bP&0&0\\
 0&0&bP&0\\
 aV^\dagger&0&0&aI
 \end{pmatrix},\qquad
 T={\rm diag}(aI,bP,bP,aI).
$$
The matched block is positive by unitarity, and the trace is $2aD^2+2bD=1$. The diagonal $T$ is separable. Partial transpose on Bob's key and shield moves the off-diagonal into the mismatch block with entry $a\sqrt D H$. The diagonal is unchanged. Thus $R=\tau^\Gamma$ satisfies the required order bounds with
$$
 \mu=a\sqrt D/b=15/\sqrt D.
$$
In contrast to using only trace-norm proximity, this bounds expectation errors even on vectors almost in the kernel.

Measure the two key qubits to obtain $X,Y$, keeping the shields private. For a purification held by Eve, $H(X|E)=S(\Delta_A\tau)-S(\tau)$, with $\Delta_A$ dephasing Alice's key: conditioned on her outcome the remaining honest systems and Eve are jointly pure. Here $\Delta_A\tau=T$. The matched block has $D^2$ eigenvalues $2a$ and the rest zero, becoming $2D^2$ eigenvalues $a$ on dephasing. Therefore $H(X|E)=1-s$, whereas $H(X|Y)=h_2(s)$ by the symmetric binary error law. The Devetak–Winter theorem [5, Thm 1] gives a one-way key rate at least
$$
 1-s-h_2(s)>1/2.
$$
For example $h_2(1/16)\le1/4+1/(16\ln 2)<3/8$. This is the usual private-shield model [6]; no shared secret is consumed.

Take the state $\omega=W^{\otimes q}\otimes\tau$ and $D$ as in Theorem 1. Ignoring the Werner registers retains the key rate. For $n\le N$ use $m=qn$. We have $\mu\le c^{qN}/(4N)$, so
$$
 \kappa\le\exp(n\mu)-1\le 2n\mu\le c^{qN}/2\le c^{qn}/2 .
$$
Here $\exp(x)-1\le 2x$ on $[0,1/4]$. This proves $N$-undistillability after regrouping $\omega^{\otimes n}$. It also gives $\mu<1$, verifying PPT of $\tau$.

## Distance against correlated PPT alternatives

The Werner marginal is NPT, so $\omega$ is NPT. A PPT alternative has PPT marginal on all $q$ Werner pairs. The swap on one pair has operator norm one and nonnegative expectation on PPT states because $F_8^\Gamma=8\Phi_8$. This gives the $1/362$ bound by trace duality.

Write $h=1/181$ and consider the commuting swaps $F_i$. Accept the event $\sum_i F_i\le -qh/2$. This is a global test for trace distance, not an LOCC distillation step. On $W^{\otimes q}$ the swap measurements are independent signs of mean $-h$, so Hoeffding gives acceptance at least $1-\exp(-qh^2/8)$.

For an arbitrary PPT marginal $\zeta$, let $t=h/2$. Then
$$
 {\rm Tr}\,\zeta\exp(-t\sum_i F_i)
 =(\cosh t)^q\,{\rm Tr}\,\zeta^\Gamma
         (I-8\tanh(t)\Phi_8)^{\otimes q}
 \le \exp(qt^2/2).
$$
Indeed $\zeta^\Gamma$ is a state, the single-pair factor is a positive contraction since $8\tanh t<1$, and $\log_e\cosh t\le t^2/2$. Markov bounds the event probability by $\exp(-tqh/2+qt^2/2)=\exp(-qh^2/8)$. Subtracting proves (1) without assuming independence on the alternative side.

## A separate fixed-dimensional estimate

We first give an elementary lower bound on the margin in [2, (S49)]. For any vector of SR at most two, the expectation of $\Phi_d$ is at most $2/d$ times the squared norm (Cauchy–Schwarz on two Schmidt terms). Since $Q_d$ is separable, the same argument after contracting other $Q_d$ factors gives
$$
 \langle Q_d^{\otimes k}\rangle\ge (1-2/d)^k\langle I\rangle.         \tag{4}
$$
Indeed one can remove each factor with this penalty, as all other factors, including identities, are separable. In dimension four, abbreviate $Q=Q_4,\ \Phi=\Phi_4$. For $1\le k\le n$, on the same vectors,
$$
 \langle\Phi^{\otimes k}\otimes Q^{\otimes(n-k)}\rangle
 \le\frac{2}{4^k}\langle I^{\otimes k}\otimes Q^{\otimes(n-k)}\rangle
 \le 2^{1-k}\langle Q^{\otimes n}\rangle .                          \tag{5}
$$
Here after contracting the other factors the first projector is maximally entangled in dimension $4^k$. The last inequality uses (4) on the same contractions. This applies to any placement of the $k$ factors. It is not an operator inequality.

Use exactly the state in [2, (S43)–(S47)]:
$$
 a_0=1/12000,\quad
 \xi_p=(1-a_0-p)\sigma+a_0(4I-F_4)/60+p(8I-3F_4)/116 .
$$
Here $\sigma$ is the rotated Hadamard key state of [2, S7.1], with the specified real rotation on Bob's shield. We use their identities $\sigma^\Gamma=\sigma$, $\sigma\Phi=0$, $\|\sigma\|_\infty=(\sqrt2-1)/2$, and the key measurement entropies for the unrotated state. Their Lemma S8 gives full rank and
$$
 \xi_p^\Gamma=R-\lambda\Phi,\quad
 R=(1-a_0-p)\sigma+(g+2p/29)Q,\qquad \lambda=p/29 .
$$
For $0<p\le a_0$ we have $gQ\le R\le rQ$ with $r=(\sqrt2-1)/2+g+2p/29$ and $r+\lambda<1/4$. Thus the stated negative eigenvalue is simple.

Expand $(R-\lambda\Phi)^{\otimes n}$. Keep the term with no $\Phi$, discard the positive nonconstant even terms, and bound all negative terms in magnitude using $R\le rQ$ and (5). Enlarging the error sum to all $k\ge1$ gives
$$
 \langle(\xi_p^\Gamma)^{\otimes n}\rangle
 \ge \left[g^n-\sum_{k=1}^n {n\choose k}\lambda^k r^{n-k}\right]
             \langle Q^{\otimes n}\rangle
 \ge [g^n-n\lambda(1/4)^{n-1}]\langle Q^{\otimes n}\rangle .
$$
Here we bounded $(r+\lambda)^n-r^n$ by $n\lambda(r+\lambda)^{n-1}$ **before** using $r+\lambda<1/4$. For (2), $p_N\le p_1=29/360000<a_0$ and
$n\lambda(1/4)^{n-1}/g^n=\frac{n}{2N}(4g)^{N-n}\le1/2$ when $n\le N$. In particular unit vectors of SR at most two have expectation at least $(g/2)^n/2$. For comparison [2, Thm S13] uses $g^N m_N/(4N)$ with a certified margin obtained by squaring the preceding value and dividing by nine from the third step on. Even replacing that margin by one gives a smaller sufficient parameter than (2).

For clarity, the positive key estimate here is the state version of the entropy calculation of [2, Prop S9]. Undo the rotation. For the unperturbed Hadamard state their (S44) gives $H(X|E)=1$ and $H(X|Y)=h_2(2-\sqrt2)<1-1/50$. Mixing with weight $\epsilon=a_0+p\le1/6000$ reduces the former lower bound to $1-\epsilon-h_2(\epsilon)$ by concavity of the dephased entropy, the entropy-of-mixing upper bound on the state entropy and nonnegative entropy gain of dephasing. The latter is at most $(1-\epsilon)h_2(2-\sqrt2)+\epsilon+h_2(\epsilon)$ by adjoining the mixture flag for the bound. Hence the one-way rate by [5] exceeds
$$
 (1-\epsilon)/50-\epsilon-2h_2(\epsilon)>1/100 ,
$$
using $h_2(\epsilon)\le\epsilon\log_2(e/\epsilon)\le14/6000$. The state is fixed when taking the key rate. In the family (2) its NPT strength goes to zero as $N$ grows. No exchange of the finite-horizon and asymptotic quantifiers is justified by these results.

## References

1. Physics Commons [PC-90180, proposal 1985](https://github.com/OpenRSI-Foundation/physics-commons/issues/1985), *Can NPT bound-entangled states have positive distillable secret key?*
2. S. Das, S. Bäuml and K. Horodecki, [The composition of any two PPT channels is key breaking](https://arxiv.org/abs/2612.02372v1), (S2), S7–S8 and Open Problem S2.
3. I. Faisal, [Bound entanglement with negative partial transpose exists in every local dimension at least three](https://arxiv.org/abs/2611.34921v2), Theorem 1 and Table I. We rely on the **v2** certified interval, not only the original point.
4. S. Bäuml, M. Christandl, K. Horodecki and A. Winter, [Limitations on quantum key repeaters](https://arxiv.org/abs/1402.5927v2), Proposition 14.
5. I. Devetak and A. Winter, [Distillation of secret key and entanglement from quantum states](https://arxiv.org/abs/quant-ph/0306078v1), Theorem 1.
6. K. Horodecki, M. Horodecki, P. Horodecki and J. Oppenheim, [Secure key from bound entanglement](https://arxiv.org/abs/quant-ph/0309110v2).
