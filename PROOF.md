# Gravitational real-mode exclusion on an open Kerr–de Sitter region

## 1. Statement and geometry

Use $e^{-i\omega t+im\phi}$, reflect the azimuth to take $a>0$, and measure lengths in units of the event radius. Choose $0<p<1<c$ and put

$$T=p+1+c,\qquad D_0=p^2+1+c^2+p+pc+c,\qquad W=3/\Lambda=D_0+a^2,$$
$$a^2W=pcT,\qquad 2MW=T(p+pc+c)-pc,\qquad \alpha=a^2/W,\quad X=1+\alpha.$$

The positive solution for $a^2$ is unique. Expansion gives

$$D_r:=W\Delta=(r+T)(r-p)(r-1)(c-r),\qquad
\Delta=(r^2+a^2)(1-r^2/W)-2Mr.$$

Thus the negative, Cauchy, event and cosmological roots are distinct and $\Delta>0$ on $(1,c)$. Define

$$N=(c+T)(1-p),\quad Z=\frac{(1+T)(c-p)}N,\quad
\mathcal D=4(1+p)^2+\frac{2c^2+2cp+2c+p^2+1}{4},$$
$$\beta_- =\frac{2a}{W+a^2-(p+1)^2},\qquad
\beta_+ =\frac{2a}{W+a^2-(p+c)^2},\qquad \epsilon=a\beta_+.$$

**Theorem (relative to CT, Proposition 3.8).** On the open region

$$Z<3/2,\qquad X<207/200,\qquad \epsilon<23/200,\qquad
\mathcal D-W/2>5NZ/4,$$

the physical separated problem below has no mode for either $s=\pm2$, any $m\in\mathbb Z$, any $\ell\ge\max(2,|m|)$, and any real frequency in the entire remaining strict band

$$m\ne0,\qquad \beta_-<\omega/m<\beta_+.$$

The band is empty for $m=0$. CT Theorem 3.10 supplies the complementary nonzero-real restriction under CT Definitions 3.3–3.4, including the axisymmetric case. Only with that additional input and those boundary conventions does one obtain the combined nonzero-real statement. The proof here does not identify alternative regularity prescriptions at resonant horizons.

**Interior example.** Take $p=1/5,c=6/5$. Then $D_0=103/25$, $pcT=72/125$, $2MW=462/125$, $N=72/25$, $Z=85/72$, and $\mathcal D=373/50$. The increasing function $t(D_0+t)$ brackets $pcT$ at $t=135/1000,136/1000$. Substituting the upper endpoint in numerators and the lower in positive denominators bounds $X<1.035$, $\epsilon<0.115$ and $M<0.435$, hence $a/M>0.84$; $\mathcal D-W/2-5NZ/4>1$. The roots are exactly $(-2.4,0.2,1,1.2)$ and $a/M\simeq0.847183256742$. Simple roots vary continuously. This finite-spin neighborhood is not a claim about every smaller rotation ratio.

## 2. Physical problem and angular conventions

Primes mean derivatives in the displayed independent variable. Set $x=\cos\theta$, $\nu=a\omega$, $D_\theta=1+\alpha x^2$, $D=(1-x^2)D_\theta$, and $w=X[m-\nu(1-x^2)]-sD'/2$. The physical angular amplitude $Y$ satisfies

$$\mathcal A Y=-(DY')'+\left[\frac{w^2}{D}+4sX\nu x+2\alpha(1+2s^2)x^2\right]Y=K Y.$$

Take $(1-x)^{|m+s|/2}(1+x)^{|m-s|/2}$ times a regular function, without logarithms. Label successive regular eigenvalues starting at $\ell=\max(2,|m|)$; normalize $\int_{-1}^1|Y|^2dx=1$. With $q=X[(r^2+a^2)\omega-am]$, the unweighted radial amplitude $R$ obeys

$$\Delta R''+(1+s)\Delta'R'+\left[\frac{q^2-isq\Delta'}{\Delta}+2isq'
-2(1+s)(1+2s)r^2/W+s(1-\alpha)-K\right]R=0.$$

Write $\eta_h=-iq(h)/\Delta'(h)$ and $(A,B,C,F)=(\eta_1,\eta_c,\eta_p,\eta_{-T})$. Their sum vanishes by partial fractions of $q/\Delta$. A mode requires a nonzero radial solution with powers $(r-1)^{A-s}$ and $(c-r)^{-B}$ times regular functions at the respective ends. These are the future branches in the strict band.

These equations follow directly from Hollands–Ishibashi–Zahn (11)–(17): $W_r=q$, $W_\theta=X[\nu(1-x^2)-m]$, $W_\theta+sD'/2=-w$, $-2sW_\theta'=4sX\nu x$, and $K=\bar\lambda$ in their notation. Use coefficient comparison, not a conversion inferred from a footnote.

**Cross-term check.** Put $w_0=Xm+sx(1-\alpha+2\alpha x^2)$ and $B_\theta=X^2m\nu/D_\theta$. In the $\lambda$ convention the potential in CT v2 (3.6), with $\mu=1$, reads

$$\frac{w_0^2}{D}+2\alpha x^2(1+2s^2+B_\theta)
+\frac{-X^3\nu^2x^2+2\nu sxX^2}{D_\theta}.$$

Subtract $2X^2m\nu-X^2\nu^2$ from both potential and eigenvalue. The mixed term becomes $2\alpha x^2B_\theta-2X^2m\nu=-2B_\theta$, exactly as in the expansion of $w^2/D$. Thus with the **full outer factor** the formula gives $K=\lambda-2X^2m\nu+X^2\nu^2$. A single-cross-term reading in the shifted equation, retaining only $-B_\theta$, defines a different operator $\widehat{\mathcal A}=\mathcal A+B_\theta$ with eigenvalue $\widehat K$, not a constant shift. This discrepancy is favorable: $m\nu\ge0$ in the band. The same lower bound applies to both forms; no equality of $K$ and $\widehat K$ is used. The radial argument takes arbitrary real $K$ satisfying the bound.

## 3. Uniform angular estimate

Let $n=|m|$, so $|\nu|\le\epsilon n$. The form boundary term vanishes by the pole factors. So does $[w|Y|^2]_{-1}^1$: at a zero pole exponent $w$ itself vanishes. Expand and integrate

$$0\le\int_{-1}^1\left|\sqrt D Y'+\operatorname{sgn}(s)wY/\sqrt D\right|^2dx.$$

The derivative and square terms in the form therefore dominate the expectation of $\operatorname{sgn}(s)w'=2\operatorname{sgn}(s)X\nu x+2(1-\alpha+6\alpha x^2)$. Adding the remaining potential gives $K\ge2(2-X)-10X\epsilon n\ge-0.4505$ for $n\le2$.

For $n\ge3$, $|D'|/2\le X|x|$ and $D\le X(1-x^2)$. With $t=n(1-\epsilon)>2$ we have $|w|\ge X(t-2|x|)$, hence

$$\frac{w^2}{D}\ge\frac{(t-2|x|)^2}{1-x^2}=t^2-4+\frac{(t|x|-2)^2}{1-x^2}.$$

Thus $K\ge n^2(1-\epsilon)^2-4-8X\epsilon n$. At the upper bounds for $X,\epsilon$ this polynomial starts at $0.192425$ for $n=3$ and has positive increasing derivative there and beyond. In particular **$K\ge-1/2$ at every angular level**.

## 4. Direct radial bridge

In CT (3.8) the unweighted amplitude $\alpha_{\mathrm{CT}}$ is our $R$, not the normal variable. Define $v_s=\Delta^{s/2}R$. Using $\Delta''=2(1-\alpha)-12r^2/W$ gives

$$(\Delta v_s')'+\left[\frac{(q-is\Delta'/2)^2}{\Delta}+2isq'-2(1+2s^2)r^2/W-K\right]v_s=0.$$

Removing the first derivative by $\sqrt\Delta\,v_s$ adds $\Delta'^2/(4\Delta)-\Delta''/2$ inside the bracket. In particular the spin-independent geometric term is $\Delta'^2/(4\Delta)-\Delta''/2-2r^2/W$, not $(M^2-(1-\alpha)a^2)/\Delta$ as in CT (3.9); its pole numerator is horizon dependent. The mixed separation term uses $2am\omega X^2$, not $2am\omega X$. We bypass (3.9).

Set

$$z=\frac{(1+T)(r-p)}{(1-p)(r+T)},\quad P=(z-1)(Z-z),\quad
y=\frac{\sqrt\Delta\,v_s}{r+T},\quad h=-iWq.$$

The endpoints map to $1,Z$ with $Z-1=(p+T)(c-1)/N>0$. Since $(r+T)z''+2z'=0$, the equation is $-zP y_{zz}+\mathcal G y=0$ with

$$\mathcal G=-\frac{zP}{(z')^2}\mathcal B,\qquad
\mathcal B=\frac{D_r'^2/4-(h-sD_r'/2)^2}{D_r^2}
+\frac{-2sh'-2(1+2s^2)r^2-WK-D_r''/2}{D_r}.$$

Here is an explicit match to CT (3.11). Define

$$ (m_1,m_2,m_3,m_4)=(s-A-C,C-A,-s-A-C,C+A+2B),$$
$$H=\frac{WK+[(p+c)^2+(1+c)^2]s^2/2-c+Tp}{N},$$
$$\mathcal E=\tfrac12+Z(A+C)^2-A^2-AC-AB+BC+H
=\frac{(4E-1)Z+1}{4}.$$

The required identity is

$$\begin{aligned}
\mathcal G={}&\mathcal E+\frac{z(z-1)((m_3+m_4)^2-1)}{4(Z-z)}+m_3m_4(z-1/2)\\
&-\frac{m_1m_2(z/2-Z)}z+\frac{(Z-z)((m_1+m_2)^2-1)}{4z(z-1)}.
\end{aligned}$$

To verify it, the $r^{-2},r^{-3}$ terms of $\mathcal B$ cancel at radial infinity, so its image is ordinary. At each finite radial root the double-pole coefficient of $\mathcal B$ is $1/4-(\eta_h-s/2)^2$ (here the subscript denotes that root). The normal exponents are $1/2\pm(\eta_h-s/2)$ before the Möbius factor. At $-T$, division by $r+T$ sends exponent $\rho$ to growth $z^{1-\rho}$. Thus the three simple-pole residues of $\mathcal G$ and its linear coefficient at infinity agree by

$$m_1-m_2=s-2C,\quad m_1+m_2=s-2A,\quad m_3+m_4=2B-s,\quad m_3-m_4=2F-s.$$

Only a constant remains. With $d_p=D_r'(p)$, $e_p=D_r''(p)$ the Laurent coefficients of $\mathcal B$ at $p$ are

$$d_{-2}=1/4-(C-s/2)^2,$$
$$d_p d_{-1}=-2(C-s/2)(h'(p)-Ce_p/2-se_p/4)-e_p/4-2sh'(p)-2(1+2s^2)p^2-WK.$$

Expanding $-zP\mathcal B/(z')^2$ at zero gives the constant identity

$$\frac{Z}{z'(p)}\left(d_{-1}+\frac{2d_{-2}}{p+T}\right)-(Z+1)d_{-2}
=\mathcal E-\frac{m_3m_4+m_1m_2}{2}+\frac{1-Z}{4}((m_1+m_2)^2-1).$$

For direct algebraic verification substitute $h=t_2r^2+t_0$, $\eta_j=h(j)/D_r'(j)$ and $z'(p)=(1+T)/[(1-p)(p+T)]$. On clearing denominators the difference has only a constant, a linear $WK$ term and a homogeneous quadratic in $(s,t_2,t_0)$. Its values vanish at the origin, the four unit vectors and the three pair sums among the first three vectors in $(s,t_2,t_0,WK)$, with $p,c$ symbolic. These determine all eight coefficients. This check precedes any permutation.

## 5. Boundary spectrum and flipped square

Write $\Omega_j=a/(j^2+a^2)$. Then $\Omega_c<\beta_-<\beta_+<\Omega_1$: the denominators of $\beta_\pm$ are $cT-p+2a^2$ and $T-pc+2a^2$, and $2c^2-cT+p=(c-1)(c-p)$, $T-pc-2=(c-1)(1-p)$. In particular $A,B$ are nonzero. Direct substitution gives

$$A+C=-i d_-(\omega-m\beta_-),\qquad B+C=i d_+(\omega-m\beta_+),$$

where $d_-=X[(1+a^2)/\Delta'(1)+(p^2+a^2)/\Delta'(p)]$ and $d_+=-X[(c^2+a^2)/\Delta'(c)+(p^2+a^2)/\Delta'(p)]$. The latter is positive by the derivative signs; the former is $XW$ times the divided difference of $(r^2+a^2)/[(r+T)(c-r)]$ at $p,1$, positive since its numerator increases and denominator decreases. The two sums have the same nonzero imaginary sign for either sign of $m$.

The powers of $y$ are $(1-m_1-m_2)/2=A+(1-s)/2$ and $(1-m_3-m_4)/2=-B+(1+s)/2$. **Import CT Proposition 3.8** at fixed $E,Z$: the boundary spectrum is invariant under admissible permutation. Swap entries 2 and 3. The pair sums change from $(s-2A,2B-s)$ to $(-2(A+C),2(B+C))$. None is real, so the tests requiring a real pair sum to be less than one are vacuous; the total $2(B-A)$ is imaginary, not an integer at least two. This is equivalence of existence, not a pointwise inverse or a multiplicity assertion.

Denote the new normal solution by $\widetilde y=\sqrt P\,v$. The powers of $v$ are $A+C,-B-C$ at $1,Z$. They select unique regular branches up to scale: the recursion factors $j(j+2\rho)$ at an imaginary power $\rho$ never vanish for $j\ge1$. Substitution gives the coefficient $\widetilde{\mathcal G}/z+1+P'^2/(4P)$ in $(Pv')'$. Collecting terms gives

$$ik_+=(A+C)(Z-z)+(B+C)(z-1),\quad
V_+=1/4-4AB+L_1/z-L_2/z^2,$$
$$L_1=H+s^2/2+(Z+1)/4,\qquad L_2=(s^2-1/4)Z.$$

Flip the first sign: $ik=-(A+C)(Z-z)+(B+C)(z-1)$. Since $((ik_+)^2-(ik)^2)/P=4(A+C)(B+C)=4(AB-CF)$, the identical equation is

$$(Pv')'=(V-k^2/P)v,\qquad V=V_0+L_1/z-L_2/z^2,\quad V_0=1/4-4CF.$$

The signs of $q(p),q(-T)$ are opposite by $\Omega_{-T}<\Omega_c<\omega/m<\Omega_1<\Omega_p$, as are the derivative signs. Thus $CF\le0$. For gravitational spin $L_2=15Z/4$ and expansion gives $N(L_1-L_2)=WK+\mathcal D\ge5NZ/4$, so $3L_1\ge4L_2$. Hence

$$V\ge1/4+L_2/(3Z^2)\ge1/4+5/6,\quad (zV)'=V_0+L_2/z^2>0,$$
$$-z^5(V/z^2)'=2V_0z^2+3L_1z-4L_2>0.$$

This positivity concerns $V$, not the full singular coefficient $V-k^2/P$, which tends to $-\infty$ at both ends.

## 6. Two-sided current

The sign information gives $k=\gamma Q$, $Q=z-b$, $\gamma$ real nonzero and $1<b<Z$. Take $k_*=-k$ to the left and $k_*=k$ to the right. Set

$$U=v\exp\left(-i\int_b^z k_*/P\,dz\right),\qquad
f=\begin{cases}z&z<b,\\(b/z)^2&z>b.\end{cases}$$

The exponents removed are $ik_*(1)/(Z-1)=A+C$ and $-ik_*(Z)/(Z-1)=-B-C$. Thus $U,U'$ remain bounded at the ends and agree across $b$ since $k(b)=0$. On either side $(PU')'=VU-i(2k_*U'+k_*'U)$. Define the raw current

$$J=-PfQ|U'|^2-Pf\Re(U'\bar U)+Q(fV-1/6)|U|^2.$$

Differentiation cancels the imaginary terms by $Qk_*'=k_*$. With $G=2P-QP'$, $G_f=fG+Pf'Q$, $B_f=Pf'+Q/3$, we obtain

$$-J'=G_f\left|U'+\frac{B_f U}{2G_f}\right|^2+
\left[1/6-Q(fV)'-\frac{B_f^2}{4G_f}\right]|U|^2.$$

Indeed $Q(fV)'\le0$ on both sides. Write $\delta=Z-1<1/2$. Then

$$G=P+Q^2+(b-1)(Z-b),\quad G-\delta Q=2(Z-z)(b-1),\quad G+\delta Q=2(z-1)(Z-b).$$

Consequently $P\le\delta^2/4\le1/16$, $G\ge\max(P,Q^2,\delta|Q|)$ and $P|Q|/G\le\delta/4$. On the left $G_f\ge(1-\delta/4)G$ and $P,Q/3$ have opposite signs. Therefore

$$B_f^2/(4G_f)\le\max(1/16,1/9)/(4\cdot7/8)=2/63.$$

On the right $4/9\le f\le1$, $G_f\ge f(1-\delta/2)G$, and $-2fP/z,Q/3$ have opposite signs. Thus

$$B_f^2/(4G_f)\le\frac{\max(fP/z^2,1/(36f))}{1-\delta/2}\le1/12.$$

The kinetic coefficient is positive and the Schur complement at least $1/12$. At the ends $fV\ge(4/9)(1/4+5/6)>1/6$, so the raw values satisfy $J(1)\le0\le J(Z)$. Since $J(b^-)=bJ(b^+)$, the **oriented** contributions give

$$\int_1^b(-J')\,dz+b\int_b^Z(-J')\,dz=J(1)-bJ(Z)\le0.$$

The left side is strictly positive for a nonzero solution. This contradiction proves the theorem.

## 7. Independent algebra and limits

For the ancillary radial Teukolsky–Starobinsky check take $s=-j$, $j=1,2$, $R=e^{i\int q/\Delta\,dr}\mathcal Y$, $t=iX\omega$, $t_0=iX(a^2\omega-am)$. The gauged operator is

$$\mathcal L_j=\Delta\partial_r^2+[(1-j)\Delta'+2(tr^2+t_0)]\partial_r
+2(1-2j)tr-j(1-\alpha)-2(1-j)(1-2j)r^2/W-K.$$

Leibniz expansion gives $\partial_r^{2j}\mathcal L_j=\mathcal L_{-j}\partial_r^{2j}$. On polynomials of degree below $2j$ the determinants are $(K+1-\alpha)^2+4tt_0$ for $j=1$ and the formal mass-zero determinant minus $144M^2t^2$ for $j=2$. The latter mass contribution is positive for nonzero real frequency. This does not prove determinant nonvanishing; no division by it enters the argument.

For PC-3934 one still needs full subextremal coverage, control of growing and stationary or generalized modes, a treatment of physical resonances, and reconstruction and kernel control for linearized Einstein perturbations modulo gauge and parameter variations. This is not unconditional nonlinear stability.

## References and scope of comparison

- M. Casals and R. Teixeira da Costa, *Hidden spectral symmetries and mode stability of subextremal Kerr(-dS) black holes*, arXiv:2105.13329v2, §§3.2–3.4. Proposition 3.8 is the spectral input; Theorem 3.10 restricts the real interval.
- S. Hollands, A. Ishibashi and J. Zahn, *Hidden Symmetry of Kerr-deSitter from Manifest Symmetry of Painlevé VI*, arXiv:2608.02259, (11)–(17), Proposition 2, (86), §4.3. Their real restriction recovers CT's interval, not exclusion of its interior.
- R. Teixeira da Costa, *Mode stability for the Teukolsky equation on extremal and subextremal Kerr spacetimes*, arXiv:1910.02854. This is asymptotically flat Kerr. The sometimes supplied identifier arXiv:1912.06105 denotes an unrelated quantum-computing paper.
- P. Hintz, *Mode stability and shallow quasinormal modes of Kerr-de Sitter black holes away from extremality*, arXiv:2112.14431, treats small black holes; *Mode stability for the Klein-Gordon equation on subextremal Kerr-de Sitter spacetimes*, arXiv:2608.25868, Theorems 1.1–1.2 and §7, treats scalar waves across the subextremal range and motivates the two-sided strategy.
- G. Mavrogiannis, *Boundedness and Morawetz estimates on subextremal Kerr de Sitter*, arXiv:2503.22077, and *Relatively non-degenerate integrated decay estimates on subextremal Kerr de Sitter*, arXiv:2503.22090. These rotating Klein–Gordon estimates use real-frequency hypotheses, not a gravitational exclusion.
- O. Petersen and A. Vasy, *Wave equations in the Kerr-de Sitter spacetime: the full subextremal range*, arXiv:2112.01355. Spectral expansions do not imply absence of poles.
- A. Fang, *Linear stability of the slowly-rotating Kerr-de Sitter family*, arXiv:2207.07902. This concerns slow rotation.
- P. Hintz, O. Petersen and A. Vasy, *Conditional non-linear stability of Kerr-de Sitter spacetimes in the full subextremal range*, arXiv:2508.06620. Assumption 1.2 concerns the linearized Einstein system, not just separated extreme components.
- J. S. Padhi, *Gravitational mode stability and the nonlinear stability of Kerr–de Sitter black holes in the full subextremal range* (Zenodo, `doi:10.5281/zenodo.24146363`, version `doi:10.5281/zenodo.24146364`, 11 November 2026). That preprint announces spin-$\pm 2$ Teukolsky mode stability for all $\operatorname{Im}\sigma \ge 0$ across the full subextremal Kerr–de Sitter range via an Euler transform and a two-current argument, with part of the proof computer-assisted (and explicitly noted as not yet human-refereed). Relative to it, the present note supplies a short, fully elementary, non-computer-assisted two-sided current proof excluding the entire residual strict real superradiant band $\beta_- < \omega/m < \beta_+$ (relative to CT Proposition 3.8) on an explicit nonperturbative finite-spin open region (containing $a/M \simeq 0.847183256742$), together with a direct physical-to-Heun Möbius bridge reconciling printed angular/radial conventions against Hollands–Ishibashi–Zahn (11)–(17).

These comparisons do not establish priority.
