# The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$: two velocities, a blockwise parity theorem and a rational observer constant

[Author]

Draft, 26 December 2026

**Abstract.** The conservative scattering angle of two black holes at fifth post-Minkowskian and second self-force order (5PM-2SF), computed in arXiv:2601.16256, contains iterated integrals over the period of a K3 surface whose Picard–Fuchs operator is Apéry's $\zeta(3)$ operator, and a spurious singularity at $\gamma=3$ that cancels between the potential and memory regions. This note places that sector on the modular curve $X_0(6)$ and records the following, each statement with a status label and a runnable check. (i) Pulled back along $z=(k-8)/(k(k+1))$, the K3 operator is the symmetric square of the Picard–Fuchs operator of the elliptic pencil $(1+x)(1+y)(x+y)=kxy$; every K3 word of the angle is modular data at the CM point $\tau_1=(2+\sqrt{-2})/6$ of the static limit, and the memory word is an Eichler integral of the Eisenstein series $E^*=E_4+4E_4(2\tau)-9E_4(3\tau)-36E_4(6\tau)$. (ii) The function field of $X_0(6)$ is $\mathbb{Q}(\gamma^2,v,w)$ with the two velocities $v=\sqrt{1-1/\gamma^2}$, $w=\sqrt{1-9/\gamma^2}$; $X_0(6)$ is the conic $w^2=9v^2-8$, and $W_2$, $W_6$, $W_3$ change the sign of $v$, of $w$, and of both. (iii) The $W_6$-odd part of the angle, which is its branch at $\gamma=3$, vanishes identically and blockwise, the potential region against the memory region; the first block cancels because the $W_6$ period of the memory source based at $\tau_1$ is $\lambda(1+6\tau^2)$ with $\lambda=a_0(E_4+4E_4(2\tau))=5$, rational because $3$ splits in $\mathbb{Q}(\sqrt{-2})$ and $\tau_1$ is one parabolic step from the elliptic point $i/\sqrt2$. (iv) The CM datum $k(f,e)$ of a weight-4 Eisenstein Eichler integral at a CM point satisfies $\sqrt{|D|}\,k(f,e)=\partial_y\bigl(y\,\mathcal{E}_f\bigr)(e)$ with $\mathcal{E}_f$ the matching non-holomorphic Eisenstein series at $s=2$: a Kronecker value $L(\chi_D,2)$ at points fixed by an even symmetry, a weight-3 CM value $L(\theta,3)$ at odd ones; in thirteen cases, at levels 5 to 39, a $p$-stabilization has rational periods by the same exceptional-zero mechanism; the cusp-form analogue carries $L(f,3)$. (v) At first and second self-force order the static logarithm of the conservative angle is $-64$ times the potential-region pole, which is the velocity-odd part of the 4PM radiated energy. Four real constants of the time-odd sector remain unnamed; they are listed with their exact lattice structure and the bases already excluded.

## 1 Introduction

The 5PM-2SF conservative angle of [1] is $$\theta^{(5,2)}_\mathrm{cons}(\gamma)=\sum_{k=1}^{36}c_k(\gamma)\,f_k(\gamma), \tag{1}$$ with $c_k$ polynomials in $\gamma$ and $\sqrt{\gamma^2-1}$ (and powers of $9-\gamma^2$), and $f_k$ linear combinations of iterated integrals $\mathcal{I}[\varphi_1,\dots,\varphi_n;x]=\int_1^x\varphi_1\,\mathcal{I}[\varphi_2,\dots;x']\,dx'$, based at the static point $x=1$, in the variable $x=\gamma-\sqrt{\gamma^2-1}$. Two of the kernels involve the K3 period $\varpi=\varpi_\mathrm{K3}(x)$ and the square root $r(x)=\sqrt{-1+34x^2-x^4}$: $$\rho=\frac{1}{x\,r\,\varpi},\qquad \omega=\frac{(1+x^2)\varpi}{x}, \tag{2}$$ and $\varpi$ is normalized by $(1+x^2)\varpi=1+\tfrac{15}{32}v^2+\tfrac{351}{1024}v^4+O(v^6)$ [1]. The K3 sector has a singular point at $x_c=3-2\sqrt2$ ($\gamma=3$, $v=\sqrt8/3$) inside the physical region; the potential and memory regions are separately singular there and the singularity cancels in the sum under the "$\gamma$-3" prescription of [1].

This note reads that sector as arithmetic on $X_0(6)$. Its content is five statements:

1.  the K3 operator is $\mathrm{Sym}^2$ of the honeycomb pencil, and the K3 words are modular data at the static point (§2);

2.  the hub $X_0(6)$ is the curve of the two velocities, with the Atkin–Lehner group as their signs (§3);

3.  the $W_6$-odd part of $\theta^{(5,2)}_\mathrm{cons}$ vanishes blockwise, region against region, by one rational constant $\lambda=5$ (§4);

4.  the CM datum of an Eisenstein (or cuspidal) Eichler integral is a derivative of a non-holomorphic Eisenstein series, and the rational constant $\lambda$ of item 3 is an exceptional zero of that datum (§5);

5.  the static logarithm of the angle is fixed by the 4PM radiated energy (§6).

§7 lists what is open, with the constants that remain unnamed. Appendix A maps every computed claim to its check and lists the data files with their hashes.

The audience assumed here is a reader who reruns the checks. Constants are given exactly or to the digits that were computed; every computed claim names the entry of the companion script `CHECKS.py` that reproduces it.

**Relation to the literature.**

The K3 operator, its relation to Apéry's operator, the 36 basis functions, the coefficient tables, the region tags and the $\gamma$-3 prescription are those of [1, 6] **\[CITED\]**; Beukers' modular parametrization of Apéry's $A$ and the $\mathrm{Sym}^2$ shape of the operator are classical [16, 17]. Not found in the sources read: the map (3) onto the pencil, the reading of the K3 words as modular data at $\tau_1$, the two-velocity description of the Atkin–Lehner group, the blockwise structure of the cancellation and its reduction to $\lambda=a_0(f_2)$, and the datum law of §5. The individual identities are elementary once stated; their use here is to make the cancellation of [1] a statement about one rational constant.

### 1.1 Conventions

**Status labels.**

Exactly one per result. **\[PROVED\]**: a proof is given here or in the cited source, possibly computer-assisted by exact algebra. **\[COMPUTED\]**: verified numerically or by exact computation on finite data, to the stated precision, without a general proof. **\[CITED\]**: taken from the cited source and not re-derived. **\[OPEN\]**: a question, conjecture or expectation; no percentages are used.

**Checks.**

`name` refers to the entry `CHECKS[’name’]` of `CHECKS.py`; it runs as `python3 CHECKS.py name` (with arguments as `name:arg1,arg2`). Each entry prints `PASS`/`FAIL` lines or the values with their expected values. Software: PARI/GP 2.15, cypari2, mpmath, sympy.

**Modular notation.**

$\tau\in\mathbb{H}$, $q=e^{2\pi i\tau}$, $y=\mathop{\mathrm{Im}}\tau$, $E_4=1+240\sum\sigma_3(n)q^n$. On $\Gamma_0(6)$: $W_2,W_3,W_6$ the Atkin–Lehner involutions, $W_6\tau=-1/(6\tau)$. Weight-4 Eisenstein eigenforms of level 6: $$E(s_2,s_3)=E_4+4s_2E_4(2\tau)+9s_3E_4(3\tau)+36s_2s_3E_4(6\tau),\qquad s_2,s_3\in\{\pm1\},$$ with $E^*=E(+,-)$, $F_-=E(-,+)$; $f_2=E_4+4E_4(2\tau)$ (constant term $a_0(f_2)=5$), $f_3=E_4+9E_4(3\tau)$. Weight $-2$ action on polynomials: $(P|M)(\tau)=(c\tau+d)^2P(M\tau)$ for $M=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$, normalized by $\det M$ where needed. The three special points of $X_0(6)$ used throughout: $$\tau_1=\tfrac{2+\sqrt{-2}}{6}\ (\text{static},\ D=-8),\quad \tau_6=\tfrac{i}{\sqrt6}\ (\text{conifold},\ D=-24),\quad \tau_3\ (\text{crossing},\ D=-3,-12).$$ $\ell_D=L'(\chi_D,-1)=|D|^{3/2}L(\chi_D,2)/(4\pi)$.

## 2 The K3 sector as the symmetric square of the pencil

### 2.1 The pencil and the map

Let $P_k(x,y)=(1+x)(1+y)(x+y)-kxy$. Its fibers $C_k$ form a family over $X_0(6)=X_1(6)$ with Hauptmodul $k(\tau)=8\eta(2\tau)^9\eta(3\tau)^3/(\eta(\tau)^9\eta(6\tau)^3)$, singular fibers $I_6,I_3,I_2,I_1$ at $k=\infty,0,-1,8$ [18]. The involutions act as $$W_2:k\mapsto -8/k,\qquad W_3:k\mapsto\frac{8-k}{k+1},\qquad W_6:k\mapsto\frac{8(k+1)}{k-8}.$$

The K3 operator of [1] is, in $\theta=x\,d/dx$, $$\mathcal L_\mathrm{K3}=(1-34x^2+x^4)\theta^3-6x^2(17-x^2)\theta^2-12(9-x^2)x^2\theta-8(5-x^2)x^2,$$ and $\gamma=(x+x^{-1})/2$.

**Proposition 2.1**. **\[PROVED\]** In $z=x^2$, $\mathcal L_\mathrm{K3}=8\,L_\mathrm{Ap}$ with Apéry's operator $L_\mathrm{Ap}=\theta_z^3-z(2\theta_z+1)(17\theta_z^2+17\theta_z+5)+z^2(\theta_z+1)^3$, whose holomorphic solution is $A(z)=\sum_n\sum_j\binom nj^2\binom{n+j}j^2z^n$ [15, 17].

The identity of operators is a two-line computation (verified in `apery_sym2`; the relation to Apéry's operator is stated in [1, 6]).

**Theorem 2.2** ($\mathrm{Sym}^2$). **\[PROVED\]** (i) On $X_0(6)$, $$\begin{gathered}
z\,k^2+(z-1)k+8=0,\qquad z=\frac{k-8}{k(k+1)}=\left(\frac{\eta(\tau)\eta(6\tau)}{\eta(2\tau)\eta(3\tau)}\right)^{12},\\
k+1=\frac{9\,\eta(2\tau)^4\eta(3\tau)^8}{\eta(\tau)^8\eta(6\tau)^4}.
\end{gathered} \tag{3}$$ (ii) Pulled back along $z=t(1-8t)/(1+t)$, $t=1/k$, and gauged by $y=(1+t)W$, Apéry's operator equals the symmetric square of the Picard–Fuchs operator $\theta_t^2-t(7\theta_t^2+7\theta_t+2)-8t^2(\theta_t+1)^2$ of the pencil (the Franel operator). Hence every solution of $L_\mathrm{Ap}$ along the pencil is $(1+1/k)$ times a quadratic form in the periods of $C_k$; at the point of maximal unipotent monodromy $A\bigl(t(1-8t)/(1+t)\bigr)=(1+t)F(t)^2$ with $F(t)=\sum_n\sum_j\binom nj^3t^n$ [19]. (iii) The pullback is singular only at $k=\infty,-1,8$; the conifold points $z=(\sqrt2\mp1)^4$ ($\gamma=3$) are smooth fibers $k=8\pm6\sqrt2$, the fixed points of $W_6$, and branch points of $k\mapsto z$.

*Proof.* (i) Both sides are eta quotients on $\Gamma_0(6)$ (Newman's conditions); a non-zero function with the poles of the left side has order at most $2$ at $\infty$, and the $q$-expansions agree to order $201$ (valence formula). (ii) Exact identity of differential operators with rational coefficients; the Franel operator annihilates the torus period $\sum_n\mathrm{CT}(P^n)t^n$ of $P=(1+x)(1+y)(x+y)/(xy)$, $\mathrm{CT}(P^n)=\sum_j\binom nj^3$. (iii) From the factorization of the pulled-back discriminant. Check: `sym2_proof`. ∎

**Corollary 2.3**. **\[PROVED\]** On the pencil, $$\gamma^2=\frac{(k-2)^2(k+4)^2}{4k(k+1)(k-8)},\quad \gamma^2-1=\frac{(k^2+8)^2}{4k(k+1)(k-8)},\quad \gamma^2-9=\frac{(k^2-16k-8)^2}{4k(k+1)(k-8)},$$ and $r_k:=i(k^2-16k-8)/(k(k+1))$ satisfies $r_k^2=-1+34x^2-x^4$; the kernel root $r(x)$ of (2), normalized by $r(1)=4\sqrt2$, is $-r_k$ on the branch through $\tau_1$ ($k(\tau_1)=2\sqrt{-2}$, $r_k(\tau_1)=-4\sqrt2$); the letter curve $r^2=-1+34x^2-x^4$ is the elliptic curve 48a3, the twist by $-1$ of $Y^2=k(k+1)(k-8)$ (24a2), and $x=Y/(k(k+1))$. The physical region $\gamma>1$ is $k\in(-1,0)\cup(8,\infty)$; the static point $\gamma=1$ is $k^2=-8$ (CM by $\mathbb{Z}[\sqrt{-2}]$). Checks: `apery_gravity`, `conifold_2b`, `k3_words_exact` (the branch of $r$).

With $A(\tau):=(\eta(2\tau)\eta(3\tau))^7/(\eta(\tau)\eta(6\tau))^5$ one has $A(z(\tau))=A(\tau)$ (Beukers' parametrization [16], checked to $q^{200}$ in `sym2_proof`), and the Frobenius basis of $L_\mathrm{Ap}$ is $$y_j=A(\tau)\,\frac{(2\pi i\tau)^j}{j!},\qquad j=0,1,2,\qquad y_1^2=2y_0y_2 . \tag{4}$$ On the branch through $k=8$, $A(z(k))=\frac{k(k+1)}6\bigl(\Omega_\mathrm{re}(C_k)/2\pi\bigr)^2$ **\[COMPUTED\]** (114 digits at $k=7,9,10$; `apery_gravity`).

### 2.2 The K3 words as modular data at the static point

**Proposition 2.4**. **\[PROVED\]** (given the normalization of $\varpi$ in [1]) The static point $x=1$ is $\tau_1=(2+\sqrt{-2})/6$ (CM $-8$, $j=8000$), and, with $\bar\tau_1$ the conjugate, $$\begin{aligned}
\varpi&=\tfrac12\,\frac{A(\tau)}{A(\tau_1)}\left(\frac{\tau-\bar\tau_1}{\tau_1-\bar\tau_1}\right)^2, &
\mathcal{I}[\rho]&=\frac{2\sqrt2\pi i}{3}A(\tau_1)\,\frac{\tau-\tau_1}{\tau-\bar\tau_1},\qquad\text{(5)}\\
\frac{d\mathcal{I}[\omega]}{d\tau}&=\frac{9\pi i}{160}\,\frac{E^*(\tau)(\tau-\bar\tau_1)^2}{A(\tau_1)}, &
\varpi\cdot\mathcal{I}[\rho,\rho,\omega]&=\frac{(2\pi i)^3}{640}\,A(\tau)\int_{\tau_1}^{\tau}(\tau-s)^2E^*(s)\,ds,\qquad\text{(6)}
\end{aligned}$$ with $A(\tau_1)=(1+\sqrt{-2})\,\Gamma(\tfrac18)^2\Gamma(\tfrac38)^2/(32\pi^3)$ (Chowla–Selberg [20]). These agree with the series file of [1] to 29 digits at $1-x=0.05,\,0.1$ **\[COMPUTED\]**, and $\varpi,\varpi\mathcal{I}[\rho],\varpi\mathcal{I}[\rho]^2$ span the solutions of $\mathcal L_\mathrm{K3}$, while $L_\mathrm{Ap}(\varpi\,\mathcal{I}[\rho,\rho,\omega])=-(1+x^2)/8$ for $L_\mathrm{Ap}=\mathcal L_\mathrm{K3}/8$ written in $x$ **\[PROVED\]** (variation of parameters; Abel's Wronskian $8/(x^3(x^4-34x^2+1)^{3/2})\propto(\rho\varpi)^3$). Checks: `k3_words_exact`, `k3_basis:file,PATH` with `PATH` the file `iiexpansions.txt` of [2].

*Proof.* Two identities of meromorphic modular forms on $\Gamma_0(6)$, with $r_k$ as in Corollary 2.3: $$\frac{dz}{d\tau}=-2\pi zA\,r_k,\qquad E^*=-40i\,(1+z)A^2r_k ;$$ cleared of denominators they read $q\,dz/dq\cdot k(k+1)=-zA(k^2-16k-8)$ and $E^*k^2(k+1)^2=40(k+4)(k-2)(k^2-16k-8)A^2$, and they hold as integer $q$-series to $q^{200}$, far beyond the valence bound. ($\varpi$) Since $(\varpi\mathcal I[\rho])^2=\varpi\cdot\varpi\mathcal I[\rho]^2$, the polynomial of $\varpi=A\,P_0$ is a square, $\varpi=\kappa A(\tau-c)^2$; $\varpi(\tau_1)=\frac12$ excludes $c=\tau_1$, and the vanishing $v$-coefficient of $(1+x^2)\varpi$ gives $F'/F(\tau_1)=2/(c-\tau_1)$ for $F=(1+z)A$. $F$ has weight 2 and $F|_2W_2=-F$ ($A|_2W_2=-zA$, $z\circ W_2=1/z$), and $W_2$ fixes $\tau_1$ with derivative $-1$ there, so the Shimura–Maass derivative of $F$ vanishes at $\tau_1$: $F'/F(\tau_1)=2/(\bar\tau_1-\tau_1)$, hence $c=\bar\tau_1$. ($\mathcal I[\rho]$) $\mathcal I[\rho]=\varpi\mathcal I[\rho]/\varpi$ is a Möbius function of $\tau$ with denominator $\tau-\bar\tau_1$ vanishing at $\tau_1$; its constant follows from $d\mathcal I[\rho]/dx|_{x=1}=1/(r(1)\varpi(1))=1/(2\sqrt2)$ and $dx/d\tau=-\pi xA\,r_k$, $r_k(\tau_1)=-4\sqrt2$. ($\mathcal I[\omega]$) $d\mathcal I[\omega]/d\tau=\omega\,dx/d\tau=-\pi(1+z)A\,r_k\,\varpi$, and the second identity. ($\varpi\mathcal I[\rho,\rho,\omega]$) For $Y=A\int_{\tau_1}^\tau(\tau-s)^2G(s)\,ds$ one has $L_\mathrm{Ap}Y=2p_3A\,(d\tau/dx)^3G$ with $p_3=x^3(1-34x^2+x^4)/8$ the leading coefficient in $d/dx$ (Bol); $G=-\frac{\pi^3}2(1+x^2)A^2r_k=\frac{(2\pi i)^3}{640}E^*$ solves $L_\mathrm{Ap}Y=-(1+x^2)/8$, and both $Y$ and $\varpi\mathcal I[\rho,\rho,\omega]$ vanish to order 3 at the regular point $x=1$, so they are equal. The inputs from [1] are the exact coefficients $1$, $0$ of $(1+x^2)\varpi$ at $v=0$ and the isotropy behind the span statement; the 29-digit agreement is a cross-check. ∎

The weight-4 source is the Eisenstein series of level 6 with $W_2=+1$, $W_6=-1$, and it is tied to Apéry's second solution $B$: with $h=B/A$, $$\theta_q^3 h=\tfrac1{40}\bigl(E_4-28E_4(2\tau)+63E_4(3\tau)-36E_4(6\tau)\bigr)=-\tfrac3{40}E^*+\tfrac1{10}F_-, \tag{7}$$ so $E^*$ is the time-even half and $F_-$ the time-odd half of Apéry's source **\[COMPUTED\]**, `s23_apery_time_reversal`. Apéry's $B$ itself does not enter the observable: $\zeta(3)$ is absent from the 36 basis functions **\[CITED\]** [1].

**Proposition 2.5** (the wall rule). **\[PROVED\]** (given Theorem 4.7) $A|_2W_6=-A$, $E^*|_4W_6=-E^*$, and $$\int_{\tau_1}^{W_6\tau_1}(\tau-s)^2E^*(s)\,ds=30\tau^2+5=5\,(1+6\tau^2)$$ (exact by Theorem 4.7; 30 digits by quadrature). Consequently $(1+x^2)\varpi\bigl(\alpha+\beta\mathcal{I}[\rho]+\gamma'\mathcal{I}[\rho]^2+\delta\mathcal{I}[\rho,\rho,\omega]\bigr)$ is regular at $\gamma=3$ if and only if $48\sqrt2\pi^3\alpha/G^2-3\sqrt2\pi\beta+\sqrt2G^2\gamma'/(8\pi)=3\pi^3\delta/8$, $G=\Gamma(\tfrac18)\Gamma(\tfrac38)$; for $\alpha=\gamma'=0$, $\delta=-16$ this gives $\beta=\sqrt2\pi^2$, the constant of the basis function $f^{(O)}_{20}=\sqrt2\pi^2(1+x^2)\mathcal{I}[\rho]\varpi-16(1+x^2)\mathcal{I}[\rho,\rho,\omega]\varpi$ of [1]. Checks: `k3_basis`, `sqrt2pi2`.

## 3 The hub as the curve of two velocities

**Proposition 3.1**. **\[PROVED\]** Put $v=\sqrt{1-1/\gamma^2}$ and $w=\sqrt{1-9/\gamma^2}$. Both are rational on $X_0(6)$: $$v=\frac{z-1}{z+1},\qquad w=\frac{r_k/i}{1+z},\qquad \gamma^2=\frac{z+2+z^{-1}}4,$$ (these fix the signs of $v$, $w$ as functions on the curve) so $\mathbb{Q}(X_0(6))=\mathbb{Q}(\gamma^2,v,w)$ and $X_0(6)$ is birational to the conic $w^2=9v^2-8$. The Atkin–Lehner involutions act as $$W_2:(v,w)\mapsto(-v,w),\qquad W_6:(v,w)\mapsto(v,-w),\qquad W_3:(v,w)\mapsto(-v,-w),$$ and fix: the static point $v=0$ ($\gamma=1$, $k=\pm2\sqrt{-2}$, $D=-8$); the conifold $w=0$ ($\gamma=3$, $v=\sqrt8/3$, $k=8\pm6\sqrt2$, $D=-24$); the crossing-symmetric point $\gamma=0$ at infinity of the conic ($k=2,-4$, $D=-3,-12$). Adjoining $\gamma$ itself gives the letter curve, $x=\gamma(1+v)$, $r_k=2i\gamma^2(1+v)w$. Moreover $A|_2W_2=-zA$, $A|_2W_3=+zA$, $A|_2W_6=-A$. Checks: `s1_foundations`; the symbolic identities are elementary.

Thus $W_2$ is time reversal $v\mapsto-v$, $W_6$ is the sheet of $\sqrt{9-\gamma^2}$, and $W_3$ is both. Crossing $\gamma\mapsto-\gamma$ is the deck move of the letter curve and not an Atkin–Lehner involution.

**Proposition 3.2** (Lorentzian period space). **\[PROVED\]** On solutions $A(\tau)P(\tau)$, $P=a+b\tau+c\tau^2$, the discriminant $b^2-4ac$ is an invariant quadratic form of signature $(2,1)$; the period vector is null by (4). The $W_6$-even plane spanned by $\tau$ and $1-6\tau^2$ (discriminants $1$, $24$) is space-like; the $W_6$-odd line $$O=\tfrac{\pi^2}3y_0-y_2=\tfrac{\pi^2}3A(\tau)(1+6\tau^2) \tag{8}$$ (discriminant $-24$) is time-like, vanishes at $\tau_6$, and $W_6$ acts on the solution space as the Picard–Lefschetz reflection in $O$. Check: `s1_foundations`, `observer_conifold:algebra`.

**Proposition 3.3** (the two routes). **\[PROVED\]** $y_0(W_6\tau)=\frac3{\pi^2}y_2(\tau)$, $y_1(W_6\tau)=y_1(\tau)$, $y_2(W_6\tau)=\frac{\pi^2}3y_0(\tau)$. The solutions regular at $\gamma=3$ are exactly the $W_6$-even ones; the discontinuities of $(y_0,y_1,y_2)$ across the conifold are in the ratio $1:0:-\pi^2/3$. The normalized period of [1], continued from $x=1$ past $\gamma=3$ above or below the cut, is $$\varpi_\pm=u\left[\tfrac{\pi^2}3(1\pm i\sqrt2)y_0-\sqrt2\pi y_1+(1\mp i\sqrt2)y_2\right],\qquad u=\frac{12\pi}{(\Gamma(\frac18)\Gamma(\frac38))^2},$$ so $\varpi_+(W_6\tau)=\varpi_-(\tau)$, the route average $u[\tfrac{\pi^2}3y_0+y_2-\sqrt2\pi y_1]$ is $W_6$-even, and $\varpi_+-\varpi_-=2i\sqrt2\,u\,O$ (40 digits). Checks: `observer_conifold:routes`, `conifold_2b`.

**Remark 3.4** (the grading by $r$). **\[COMPUTED\]** Give each kernel $\rho$ degree $-1$ in $r$ and the constant $r(1)=4\sqrt2$ degree $+1$. Every K3 basis function of (1) is homogeneous, and every coefficient of a word with an odd number of $\rho$ lies in $\sqrt2\mathbb{Q}$, with an even number in $\mathbb{Q}$ (in the series file: $\mathcal{I}[\rho]$ 541 of 541 coefficients in $\sqrt2\mathbb{Q}$, $\mathcal{I}[\rho,\omega]$ 540 of 540; $\mathcal{I}[\rho,\rho,\omega]$ 0 of 539 and $\mathcal{I}[\omega]$ 0 of 541, i.e. all rational); the degree is $1$ on $f^{(E)}_{10}$, $f^{(E)}_{13}$ and $0$ on $f^{(O)}_{20}$, $f^{(O)}_{22}$, $f^{(O)}_{23}$. Check: `k3_grading:file,PATH`.

**Remark 3.5** (which geometry reaches the conservative angle). **\[COMPUTED\]**, **\[CITED\]** The 2SF K3 is singular at the cusp and the conifold only. The 2SF Calabi–Yau threefold of [6] (whose singular Baikov representation is that of [7]) satisfies $1-2^{10}z'=\gamma^2$ for its parameter $z'$; it is maximal unipotent at the static point, has an orbifold point at the crossing point and is ordinary at the conifold. The two 2SF geometries thus meet only at the cusp. In the published 5PM results [8, 1, 3, 4, 6] the period geometries that occur in the conservative angle are exactly those whose singular set avoids the static point (the 2SF K3; the 1SF threefold and the 1SF K3, both singular there, occur only in dissipative observables); this is an observation on four calculations, not a statement at 4PM, and no mechanism is claimed. Checks: `s5_horizons`, `b33_anharmonic`.

## 4 The $W_6$-odd sector: a blockwise parity theorem

### 4.1 Where an odd part can sit

**Lemma 4.1** (analyticity). **\[PROVED\]** The $W_6$-odd part of $\theta^{(5,2)}_\mathrm{cons}$ vanishes if and only if $\theta^{(5,2)}_\mathrm{cons}$ contains no half-integer power of $9-\gamma^2$, i.e. is single-valued near $v=\sqrt8/3$.

*Proof.* Near $\tau_6$ every K3 word is holomorphic in $\tau$ by (5)–(6). The coefficients are polynomials in $\gamma$, $\sqrt{\gamma^2-1}$ and powers of $9-\gamma^2$; since $9-\gamma^2=-(z^2-34z+1)/(4z)$ has a double zero in the local coordinate $u=(\tau-\tau_6)/(\tau-\bar\tau_6)$ and $\sqrt{9-\gamma^2}=i\gamma w$ is holomorphic in $u$, all are meromorphic in $\tau$ near $\tau_6$. $W_6$ acts as $u\mapsto-u$, so $\theta=\theta_\mathrm{e}(u^2)+u\,\theta_\mathrm{o}(u^2)$, with $u^2\propto\gamma-3$ to first order; the second term is $(9-\gamma^2)^{1/2}$ times a function meromorphic in $\gamma$. ∎

**Proposition 4.2**. **\[PROVED\]** (computer-assisted: an exact reading of all 36 coefficients and of Table I of [1]) The 30 basis functions without K3 kernels have kernels singular only at $0,\pm1,\pm i$ and the roots of $x^2\pm x+1$, hence are analytic at $x_c$. Among the 36 coefficients only $c^{(E)}_{10}$ and $c^{(E)}_{13}$ carry half-integer powers ($(9-\gamma^2)^{15/2}$, $(9-\gamma^2)^{13/2}$); the remaining poles at $\gamma^2=9$ are integer powers. The memory boundary constant $c_M$ occurs only in $c^{(E)}_1,c^{(E)}_3,c^{(O)}_1$, which multiply $1$, $\mathcal{I}[1/x,1/x]$, $\mathcal{I}[1/x]$. So the $W_6$-odd part lives in the six K3 terms $E10,E13,O8,O20,O22,O23$ and does not involve $c_M$. Checks: `memory_cm:file,PATH` (the source `2SF-conservative.tex` of [1]), `prop42_exact:file,PATH` (every coefficient header, including the four written without an alignment mark), `parity_rigidity`.

### 4.2 The theorem

**Theorem 4.3** (blockwise parity). **\[PROVED\]** The $W_6$-odd part of $\theta^{(5,2)}_\mathrm{cons}$ vanishes identically, and it does so separately in the three blocks $$\{O20\},\qquad\{E10,\,O22\},\qquad\{E13,\,O8,\,O23\},$$ with no dependence on the memory boundary constant $c_M$. In each block the $W_6$-odd part of the memory contribution is minus that of the potential(+tail) contribution, and it is non-zero on all three blocks.

The vanishing is proved by Proposition 4.2 (where an odd part can sit), Proposition 4.5 (the second and third blocks reduce to the first), Lemma 4.6 and Theorem 4.7 (the value $\lambda=5$ closes the first block), on the modular formulas of Proposition 2.4; the region attribution is Proposition 4.4. Non-vanishing of the odd parts: on $\{O20\}$ by Lemma 4.6; on the other two blocks, put $\Omega_\mathrm{pot}=\sqrt2\pi^2\varpi\mathcal I[\rho]=\kappa A(6\tau^2-4\tau+1)$ (Proposition 2.4) into the representation of Proposition 4.5 ($f_8$ is memory only). Cleared of denominators, the $W_6$-odd part of the potential contribution is a polynomial in $\tau$ whose coefficients are rational in $x$, $r$, $A'/A$ and $d\tau/dx$, all invariant under a translation $\tau\mapsto\tau+m$; such a polynomial vanishes identically only if every coefficient does. Its top coefficient is $24i(2\sqrt2+i)\,c^{(E)}_{10}\,r\,x\,D$ on $\{E10,O22\}$ (degree 5) and $-48i(4\sqrt2-7i)\,c^{(E)}_{13}\,r\,(1+x^2)\,D^2$ on $\{E13,O8,O23\}$ (degree 8), with $D=((x^2-1)A)'/A$, which is non-zero because $(x^2-1)A$ has weight 2 and so is not constant (`blocks_nonvanishing`, exact symbolic algebra; a $W_6$-even $\Omega$ gives $0$, the control). The memory odd parts are the negatives. The conclusion of Theorem 4.3 without the region attribution was first observed numerically on the arc $|\tau|^2=1/6$ between $\tau_1$ and $\tau_6$, where $W_6\tau=-\bar\tau$ with $x$ fixed: the relative odd part of the K3 sum is $4\cdot10^{-20}$, $4\cdot10^{-20}$, $2\cdot10^{-31}$, $3\cdot10^{-19}$ at arc angles $\varphi=0.8,1.05,1.25,1.45$ ($\gamma=1.21996$, $1.92052$, $2.52587$, $2.92735$), against terms of size up to $8\cdot10^{10}$; the functions are not related by complex conjugation, so the identity is not a reality statement **\[COMPUTED\]** (`parity_rigidity`, core mode one point, `:arc` all four).

**Proposition 4.4** (region split). **\[PROVED\]** (exact reading of the region tags), **\[COMPUTED\]** (values) In the file `ancillary.m` of [2], $\theta^{(5,2)}=\mathtt{tailpot}\cdot\theta[\mathtt{tailpot}]+\mathtt{mem}\cdot\theta[\mathtt{mem}]$, every K3 term of $\theta[\mathtt{tailpot}]$ involves only $\varpi$, $\varpi'$ and $\varpi\mathcal{I}[\rho]$, and every K3 term of $\theta[\mathtt{mem}]$ carries a word with the kernel $\omega$. So the potential side carries the $\pi^2$-constants on $\varpi,\varpi\mathcal{I}[\rho],\varpi\mathcal{I}[\rho]^2$ (on $f^{(E)}_{10}$ the potential part is the constant $\sqrt2\pi^2$, on $f^{(O)}_8$ it is $0$), its $W_6$-odd part is explicit by Proposition 2.4, and by Theorem 4.3 the memory side, which carries the Eichler integrals of $E^*$, has the opposite odd part in each block. On $\{O20\}$ that odd part is $c^{(O)}_{20}(1+x^2)\cdot\bigl(-\tfrac{\pi^3i}2\bigr)A(1+6\tau^2)\neq0$ (Lemma 4.6), and on the other two blocks it is non-zero by the top-coefficient argument in the proof of Theorem 4.3. Numerically, at $\varphi=0.8,1.05,1.25,1.45$ (at $\varphi=1.05$: $-16527.6$, $-3618.36$, $688.160$ for the three blocks) the memory part cancels it to a relative residual $\le1.5\cdot10^{-16}$; within a block single functions do not cancel (at $\varphi=1.05$: $E10$ $-9708$ against $+12337$; $O22$ $+6090$ against $-8718$). Check: `s4_region_split`.

**Proposition 4.5** (the second and third blocks). **\[PROVED\]** (exact algebra on the published coefficients) Every potential–memory pair of the K3 sector has the form $\sqrt2\pi^2(\cdots)-16(\cdots)$ ($O8$ is memory only). With the coefficients $c_k$ of (1), and numerators reduced modulo $r^2=-1+34x^2-x^4$, $$\begin{aligned}
c^{(O)}_{22}\,(1+x^2)^2(x^2-1)&=4x^2r\,c^{(E)}_{10},\\
c^{(O)}_{8}\,x^2r&=-4(x^2-1)(x^2+1)^2\,c^{(E)}_{13},\\
c^{(O)}_{23}\,(x^2-1)(x^2+1)^2&=2x^2r\,c^{(E)}_{13}.
\end{aligned}$$ Given that $\Omega=\varpi\,(\sqrt2\pi^2\mathcal{I}[\rho]-16\mathcal{I}[\rho,\rho,\omega])$ is $W_6$-even (the block $\{O20\}$), these relations make the blocks $\{E10,O22\}$ and $\{E13,O8,O23\}$ $W_6$-even; the identity of the third block holds for every isotropic period $A\,(\tau-c)^2$, not only for $\varpi$ (a non-isotropic quadratic fails).

*Proof.* Write $c_k$ for $c^{(E)}_k$ or $c^{(O)}_k$. With $\ell=\varpi'/\varpi$ and the iterated-integral rules one has $f_{10}=x\,r\,(\Omega'-\ell\Omega)$ and $f_{22}=(1+x^2)^2(2x+(x^2-1)\ell)\Omega/(4x)$; the odd part of $c_{10}f_{10}+c_{22}f_{22}$ is $\Omega\,\ell_\mathrm{odd}\bigl[-c_{10}xr+c_{22}(1+x^2)^2(x^2-1)/(4x)\bigr]$, which vanishes by the first relation, and the block sum $c_{10}xr\,\Omega'+c_{22}(1+x^2)^2\Omega/2$ is manifestly even ($c_{10}$ and $r$ are both odd). For the third block, write $f_{13}=Hf_{10}$, $f_{23}=(1+x^2)H^2\Omega$, $f_8=-xr\,f_{10}'/(16(1+x^2))$, use that every solution is $A\cdot P(\tau)$ with $W_6$ mapping $AP$ to $A\hat P$, $\hat P=-P|_{-2}W_6$, and Abel's formula $\kappa'/\kappa=-(3x^4-68x^2+1)/(x(x^4-34x^2+1))$ for $\kappa=A\,d\tau/dx$. The odd part of $c_{13}f_{13}+c_8f_8+c_{23}f_{23}$ then vanishes identically in the independent quantities if and only if the second and third relations hold. Checks: `s10_block_E10_O22`, `s11_block_E13_O8_O23` (both need `ancillary.m`). ∎

### 4.3 The first block and $\lambda=5$

**Lemma 4.6** (symmetry). **\[PROVED\]** Let $\Phi(\tau)=\int_{\tau_1}^{\tau}(\tau-u)^2E^*(u)\,du$. Then $\Phi|_{-2}W_6=-\Phi+P_6$ with $P_6|_{-2}W_6=P_6$, which forces $P_6\in\mathbb{C}\cdot(1+6\tau^2)$: the $W_6$-odd part of the memory word lies on the line $O$ of (8) by symmetry alone. Likewise the $W_3$ period lies on $12\tau^2+6\tau+1$, and the $W_2$ period vanishes at the $W_2$-fixed base point. The potential word is $\varpi\mathcal{I}[\rho]=C\,A(\tau)(6\tau^2-4\tau+1)/6$ with $C=-3\sqrt2\pi i/2$, the form of the static point. If $P_6=\lambda(1+6\tau^2)$, the $W_6$-odd parts of $\sqrt2\pi^2\varpi\mathcal{I}[\rho]$ and $-16\varpi\mathcal{I}[\rho,\rho,\omega]$ are $-\tfrac{\pi^3i}2A(1+6\tau^2)$ and $+\tfrac{\lambda}{10}\pi^3iA(1+6\tau^2)$, so $\{O20\}$ cancels if and only if $\lambda=5$. Checks: `s7_memory_constant`, `s24_memory_odd_on_O`.

**Theorem 4.7** (the observer constant). **\[PROVED\]** $$\int_{\tau_1}^{W_6\tau_1}(\tau-u)^2E^*(u)\,du=\lambda\,(1+6\tau^2),\qquad \lambda=a_0(f_2)=5,$$ and the $W_3$ period is $\frac{19}3a_0(f_2)(12\tau^2+6\tau+1)=\frac{95}3(12\tau^2+6\tau+1)$.

*Proof.* Three facts. (i) $E^*=f_2(\tau)-9f_2(3\tau)$, and the static point and its triple are one level-2 point: $\tau_1=g(e_2)$ with $g=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)\in\Gamma_0(2)$ and $3\tau_1=e_2+1$, where $e_2=i/\sqrt2$ is the elliptic point of the level-2 Fricke group (discriminant $-8$ at both levels). So the Eichler integral of $E^*$ based at $\tau_1$ is $\Phi=\mathfrak E|g^{-1}-\mathfrak E|T^{-1}M$ ($M:\tau\mapsto3\tau$ in weight $-2$) for any Eichler integral $\mathfrak E$ of $f_2$ with zero Fricke cocycle. (ii) $\mathfrak E$ is fixed only up to $c\cdot Q$, $Q=2\tau^2+1$ the form of $e_2$, with $c$ free; its transcendental part is the CM datum $k(f_2,e_2)=\tfrac52\ell_{-8}/\pi=1.5256553797\ldots$ of Corollary 5.2. In $\Phi$ it enters as $c\,(Q|g^{-1}-Q|T^{-1}M)$, and $Q|g^{-1}=Q|T^{-1}M=6\tau^2-4\tau+1$: the datum cancels. This is where $3=(1+\sqrt{-2})(1-\sqrt{-2})$ enters: the prime 3 splits in $\mathbb{Q}(\sqrt{-2})$ and returns the CM point to itself. (iii) The cocycle of $\mathfrak E$ on $\Gamma_0(2)^+=\langle W,T\rangle$ is fixed by $\psi_W=0$, by the cusp (the $\tau^2$-coefficient of $\psi_T$ is $a_0$) and by $(WT)^4=1$, which gives $\psi_T=a_0\tau^2+(a_0+2\beta)\tau+\beta$ with $\beta$ free (again the CM direction). The level-6 involutions meet only level-2 elements ($g^{-1}W_6M^{-1}T=WT^2$, $T^{-1}MW_6g=T^{-2}W$), and exact algebra gives $\Phi|W_6+\Phi=a_0(1+6\tau^2)$ and $\Phi|W_3+\Phi=\frac{19}3a_0(12\tau^2+6\tau+1)$ for every $\beta$. Check: `s14_observer_constant`. ∎

**Proposition 4.8** (one parabolic matrix). **\[PROVED\]** Let $N_0\in\{1,2,3\}$, $W=\left(\begin{smallmatrix}0&-1\\N_0&0\end{smallmatrix}\right)$, $e=i/\sqrt{N_0}$, $f$ the $W$-even weight-4 Eisenstein series of level $N_0$ with constant term $a_0$, $p\mid N_0a^2+1$, base point $t'=(e+a)/p=g(e)$, $F=f-p^2f(p\tau)$, and $\psi$ the cocycle of $f$ based at $e$. Then the $W_{N_0p}$ period of the Eichler integral of $F$ based at $t'$ is $c\,(1+N_0p\tau^2)$ with $$c=\frac{P_0}{p}+\frac{P_2}{N_0},\qquad P=\psi(g^{-1})|W-\psi(T^{-a})=P_0+P_1\tau+P_2\tau^2 .$$ In the family $p=N_0a^2+1$, $g=WT^{-a}W^{-1}$, this gives $p\,c=a_0\,a(8a^2+1)/3$. At $a=1$, $c=3a_0/(N_0+1)$, so $c=a_0$ happens exactly once, at $N_0=2$, $p=3$: $\lambda=a_0(f_2)$ because $\tau_1$ is reached from $i/\sqrt2$ by $g=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)=WT^{-1}W^{-1}$, the parabolic generator of the cusp $0$, whose cocycle is $\psi_T$ itself. The formula was checked against the two-word period for every admissible $(p,a)$ with $p<400$ (75, 70, 74 cases at $N_0=1,2,3$). Check: `b25_observer_formula`.

**Remark 4.9** ($\zeta(3)$ cancels twice). **\[COMPUTED\]** With $h=B/A$ and $G=h+h|_{-2}W_2$: $\lambda=-\frac{40}3(2\pi i)^{-3}\bigl[\nu+\tfrac{i}{\sqrt2}G'(\tau_1)\bigr]$ with $\nu=6\zeta(3)+4\pi^3i$ and $G'(\tau_1)/\sqrt2=6i\zeta(3)-\pi^3$ (45 digits): Apéry's $\zeta(3)$ enters twice and cancels. Check: `s12_lambda_reduction`.

**Remark 4.10** (why $E^*$). **\[PROVED\]** given **\[CITED\]** parities. The conservative angle is even under $v\mapsto-v$ ($W_2$) and the memory must carry a $W_6$-odd part to cancel the potential's branch at $\gamma=3$; among the four eigenforms $E(s_2,s_3)$ these two signs select $E(+,-)=E^*$. The mirror choice (time-odd, sheet-odd) is $F_-=E(-,+)=f_3-4f_3(2\tau)$, where the relevant prime $2$ is inert in $\mathbb{Q}(\sqrt{-3})$: no cancellation of the CM datum, and its constant is not rational (§7).

**Remark 4.11** (the routing sign). **\[CITED\]**, **\[COMPUTED\]** With $e_M=+1$ for the $\gamma$-3 prescription and $e_M=-1$ for the alternative routing analyzed in [9], which gives the memory-like region with the opposite sign (at $G^5\nu^2$, 5PN, the memory part is $\mp\frac{4864}{135}$ in the half-angle), the conservative $W_6$-odd part is $(1-e_M)\cdot\mathrm{odd}(P)$, $P$ the potential(+tail) part: zero under $\gamma$-3, twice the potential odd part under the alternative routing, which then has to be carried by the dissipative sector (§7). On $\{O20\}$, $\mathrm{odd}(\varpi\mathcal{I}[\rho,\rho,\omega])=-\frac{3\pi i}{32}\,O$ at $\lambda=5$ (20 digits; `s24_memory_odd_on_O`). The memory constant $c_M$ of [1] is not $\lambda$: it multiplies only $W_6$-even elementary functions (Proposition 4.2).

## 5 The CM datum of an Eichler integral

### 5.1 The law

Let $f$ be a weight-4 Eisenstein series for a group $\Gamma$ and $e$ a CM point of discriminant $D$ with form $Q_e=\frac{\sqrt{|D|}}{2y_e}(\tau-e)(\tau-\bar e)$. Based at $e$, every cocycle value of the Eichler integral of $f$ is a rational polynomial plus a multiple $k(f,e)$ of the coboundary of $Q_e$; $k(f,e)$ is the *CM datum*.

**Theorem 5.1** (datum law). **\[PROVED\]** (i) With $S_1(\tau)=\sum_{n\ge1}a_nq^n/n$, $$k(f,e)=\frac{y_e}{\sqrt{|D|}}\left(2a_0y_e-\frac{\mathop{\mathrm{Re}}S_1(e)}{\pi}\right).$$ (ii) For $f=\sum_{d\mid N}\varepsilon(d)\,d^2E_4(d\tau)$ (any $N$, any signs) put $$\mathcal{E}_f(\tau)=\sum_{d\mid N}\varepsilon(d)\frac{E(d\tau,2)}{3\zeta(4)},\qquad E(\tau,2)=\sum_{(m,n)\ne(0,0)}\frac{y^2}{|m\tau+n|^4}.$$ Then $y\bigl(2a_0y-\mathop{\mathrm{Re}}S_1(\tau)/\pi\bigr)=\partial_y\bigl[y\,\mathcal{E}_f(\tau)\bigr]$ on all of $\mathbb{H}$, hence $$\sqrt{|D|}\,k(f,e)=\partial_y\bigl[y\,\mathcal{E}_f\bigr](e)=\mathcal{E}_f(e)+y_e\,\partial_y\mathcal{E}_f(e).$$ (iii) If $e$ is fixed by an element of finite order of the normalizer of $\Gamma_0(N)$ under which $f$ is even, then $\nabla\mathcal{E}_f(e)=0$ and $\sqrt{|D|}\,k(f,e)=\sum_d\varepsilon(d)E(de,2)/(3\zeta(4))$, a Kronecker (Epstein) value, i.e. a combination of $L(\chi_D,2)$ and genus products. If $f$ is odd under an involution fixing $e$, then $\mathcal{E}_f(e)=0$ and the datum is $y_e\partial_y\mathcal{E}_f(e)$, a weight-2 Eisenstein–Kronecker value.

*Proof.* (i) Term-by-term integration of the Fourier series along $e\to e+1$. (ii) Compare Fourier terms: the $y^2$ terms agree, $\partial_y(y\,\cdot)$ kills the $\zeta(3)/y$ term of $E(\tau,2)$, and each non-constant term $(y+1/(2\pi m))q^m$ goes to $-2\pi my\,q^m$. (iii) $\mathcal{E}_f$ is invariant under a rotation about $e$, so its gradient vanishes there; under an odd involution its value does. Checks: `s33_datum_identity` (identity at 8 generic points to $10^{-45}$, $\nabla\mathcal{E}=0$ to $10^{-36}$), `s32_eisenstein_law` (25 earlier points and 34 fresh $W$-even cases at levels 6, 10, 14, 15, to $10^{-25}$). ∎

**Corollary 5.2** (values). **\[COMPUTED\]** At even points, in terms of $\ell_D$: $k(E_4,i)=5\ell_{-4}/\pi$, $k(E_4,\rho)=10\ell_{-3}/\pi$, $k(f_2,i/\sqrt2)=\tfrac52\ell_{-8}/\pi$, $k(f_2,\frac{1+i}2)=10\ell_{-4}/\pi$, $k(f_3,i/\sqrt3)=15\ell_{-3}/\pi$, $k(E(+,+),\tau_6)=\tfrac56\ell_{-24}/\pi$, $k(E(-,-),\tau_6)=10\ell_{-3}/\pi$ (the sign is settled in Remark 5.5), $k(f_7,\frac{7+\sqrt{-7}}{14})=\tfrac{20}7\ell_{-7}/\pi$ (32 digits), with $\ell_{-8}=1.917195093120954061798823754$, $\ell_{-24}=9.897221191738061668136011997$, $\ell_{-3}=m(1+x+y)$ [21]. At odd involutions: $\mathfrak c_{-7}=-105\,L(7.3.b.a,3)/\pi^4$ (level 14, $W_7$), $\mathfrak c_{-8}=-320\,L(8.3.d.a,3)/\pi^4$ (level 6, $W_2$ at $\tau_1$), $\mathfrak c_{-3}=360\,L(12.3.c.a,3)/\pi^4$ (level 6, $W_3$), with (LMFDB labels [22]) $$\begin{aligned}
L(7.3.b.a,3)&=0.68756365610253064250389958421564257888,\\
L(8.3.d.a,3)&=0.74170599488715172901335675819499308412,\\
L(12.3.c.a,3)&=0.89989255413137329636842487455574529474.
\end{aligned}$$ In Lambert form, with $L(q)=-\sum d^2\log(1-q^d)$: $k(E_4,i)=1-120L(e^{-2\pi})/\pi=10G/\pi^2$ ($G$ Catalan's constant), i.e. $L(e^{-2\pi})=(\pi-10G/\pi)/120$; and $\kappa_2:=2k(f_2,i/\sqrt2)=5/\sqrt2-(120/\pi)(L(q)+2L(q^2))|_{q=e^{-\sqrt2\pi}}=(20\sqrt2/\pi^2)L(\chi_{-8},2)=3.0513107594172642263\ldots$ (70 digits), which is also $k(E(+,+),\tau_1)$, the partner datum $2k(f_2,e_2)$ of $E^*$ at $\tau_1$ (Lemma 5.4). Checks: `s25_cm_data_closed_form`, `s28_euler_factor`, `s33_datum_identity`, `b_cm_datum_classical`.

**Remark 5.3** (even against odd). **\[PROVED\]** (linear algebra) For an involution $W$ fixing $e$, the Taylor polynomial at $e$ of the cusp-based Eichler integral splits along $(X-e)^2$, $(X-e)(X-\bar e)$, $(X-\bar e)^2$ with $W$-eigenvalues $-1,+1,-1$. $f$ even fixes the outer components $\alpha,\gamma$ and leaves the middle free (read by $E(e,2)$); $f$ odd fixes the middle and leaves $\alpha,\gamma$ free. So even data are Dirichlet values $L(\chi_D,2)$ (the field of two-variable Mahler measures) and odd data are weight-3 CM values $L(\theta,3)$. At $i$, $\alpha+\gamma=i(2/3-15\zeta(3)/\pi^3)$, $\alpha-\gamma=i/12$ ($10^{-45}$). The combination $\alpha+\bar\gamma$ is read by no Eisenstein–Kronecker value of weight $0$ or $2$; it is the component carried by the open constants of §7.

### 5.2 The exceptional zero: thirteen rational constants

**Lemma 5.4** (mechanism). **\[PROVED\]** Let $e$ be an elliptic point of order 2 of $\Gamma$ with form $Q_e$, $f$ a weight-4 Eisenstein series invariant under $\Gamma$, and $t'=g(e)$, $pt'=h(e)$ with $g,h\in\Gamma$. Then $Q_e|g^{-1}$ and $Q_e|h^{-1}M_p$ are both the form of $t'$ with the discriminant of $e$, so they agree up to a sign $\sigma$. The Eichler integral of $f\mp p^2f(p\tau)$ based at $t'$ is $\mathfrak E_e|g^{-1}\mp\mathfrak E_e|h^{-1}M_p$, and it carries the datum $(1\mp\sigma)\,k(f,e)$: exactly one of $f\mp p^2f(p\tau)$ has periods free of the datum, the other carries $\pm2k(f,e)$. The free one has rational periods wherever the cusp term and the group relations are rational (all cases below).

*Proof.* The det-normalized weight $-2$ action preserves the discriminant, and a CM point has one form of given discriminant up to sign; the rest is the cocycle relation. Exact form at level 1 ($e=i$, $Q=\tau^2+1$, $\psi_S=0$, $\psi_T=a_0\tau^2+(2a_0+2\beta)\tau+\beta$ from $(ST)^3=1$): the level-5 Fricke period of $E_4-25E_4(5\tau)$ based at $(2+i)/5$ is $\frac{22}5(1+5\tau^2)$ and the level-13 one of $E_4-169E_4(13\tau)$ based at $(5+i)/13$ is $\frac{135}{13}(1+13\tau^2)$, for every $\beta$. Checks: `s22_general_mechanism_exact`, `s28_euler_factor`. ∎

| elliptic point $e$ | level | rational $W$ period                              | partner datum            | status         |
|:-------------------|:------|:-------------------------------------------------|:-------------------------|:---------------|
| $i$                | 5     | $\frac{22}5(1+5\tau^2)$                          | $\pm2k(E_4,i)$           | **\[PROVED\]** |
| $i$                | 13    | $\frac{135}{13}(1+13\tau^2)$                     | $\pm2k(E_4,i)$           | **\[PROVED\]** |
| $\rho$             | 7     | $\frac{40}7(1+7\tau^2)$                          | $\pm2k(E_4,\rho)$        | **\[PROVED\]** |
| $\rho$             | 13    | $\frac{112}{13}(1+13\tau^2)$                     | $\pm2k(E_4,\rho)$        | **\[PROVED\]** |
| $i/\sqrt2$         | 6     | $5(1+6\tau^2)$ (this is $\lambda$)               | $\pm2k(f_2,i/\sqrt2)$    | **\[PROVED\]** |
| $i/\sqrt2$         | 22    | $\frac{230}{11}(1+22\tau^2)$                     | $\pm2k(f_2,i/\sqrt2)$    | **\[PROVED\]** |
| $i/\sqrt2$         | 34    | $\frac{500}{17}(1+34\tau^2)$                     | $\pm2k(f_2,i/\sqrt2)$    | **\[PROVED\]** |
| $(1+i)/2$          | 10    | $8(1+10\tau^2)$                                  | $\pm2k(f_2,\frac{1+i}2)$ | **\[PROVED\]** |
| $i/\sqrt3$         | 21    | $\frac{190}7(1+21\tau^2)$                        | $\pm2k(f_3,i/\sqrt3)$    | **\[PROVED\]** |
| $i/\sqrt3$         | 39    | $\frac{220}{13}(1+39\tau^2)$                     | $\pm2k(f_3,i/\sqrt3)$    | **\[PROVED\]** |
| $i/\sqrt6$         | 30    | $46(1+30\tau^2)$, $E(+,+)$                       | $\pm2k(E(+,+),\tau_6)$   | **\[PROVED\]** |
| $i/\sqrt6$         | 6     | $-\frac{24}5+192\tau+144\tau^2$, $E(-,-)$, $F_+$ | $-2k(E(-,-),\tau_6)$     | **\[PROVED\]** |
| $(7+\sqrt{-7})/14$ | 14    | $\frac{50}7(1+14\tau^2)$                         | $\pm2k(f_7,e)$           | **\[PROVED\]** |

**Table 1.** The thirteen rational observer constants. The value belongs to the base point, not to the level: the two Heegner lifts $a,-a$ of one elliptic point carry different constants (level 5: $\frac{22}5$ and $\frac{27}5$; level 6: $5$ and $10=2a_0$). Exactness by the one-matrix formula and the divisor decomposition $\psi_f(A)=\sum_d\chi_d\,\psi_1(B_d)|M_{\sigma(d)}$ of the level-1 cocycle of $E_4$; the partner datum $|\mathrm{ratio}|=2$ in all 13 cases (32 digits), with sign $-$ only for $E(-,-)$ from the conifold point. Checks: `s20_mechanism_census`, `s28_euler_factor`, `b25_observer_formula`, `b30_non_hecke_constants`.

**Remark 5.5** (the census and its signs). **\[COMPUTED\]**, **\[PROVED\]** (the sign). The non-zero CM data of the level-6 family at the three scriber points are $r\,\ell_D/\pi$ with $r\in\{5,25,5,10,5/6\}$; the zero at $(E^*,\tau_1)$ is the factor $(1+s_3)$ in front of $\ell_{-8}$: the datum of $E(+,s_3)$ at the static point is $\frac5{2\pi}(1+s_3)\ell_{-8}$. Of the seven pairs (eigenform, scriber point where it is even) only $(E^*,\tau_1)$ has datum zero. At level 42 the conifold and crossing points lift by 7, the static point does not (7 is inert in $\mathbb{Q}(\sqrt{-2})$); at $66=6\cdot11$ it does ($11$ splits). Checks: `s15_cm_census`, `s21_roof_levels`, `s25_cm_data_closed_form`. The signs are those of the datum law (Theorem 5.1), positive at the chosen base points: $k(F_-,\tau_3)=5\ell_{-3}/\pi$ and $k(E(-,-),\tau_6)=10\ell_{-3}/\pi$. For a period measured between two points one needs the identity $\int_b^{Wb}(\tau-u)^2f(u)\,du=-\chi(W)\bigl(\mathfrak E|W-\chi(W)\,\mathfrak E\bigr)$, with $\mathfrak E=\int_b^\tau$ and $f|_4W=\chi(W)f$. So a shift $\mathfrak E\mapsto\mathfrak E+kQ_b$ moves the $W$ period by $-\chi(W)\,k\,(Q_b|W-\chi(W)Q_b)$. Reading $k$ against $Q_b|W-\chi(W)Q_b$ without the factor $\chi(W)$ flips its sign exactly at the pairs where both other scribers act by $-1$, namely $(F_-,\tau_3)$ and $(E(-,-),\tau_6)$. Checks: `cm_sign` (the identity at five (form, involution) pairs to $10^{-24}$; the three data by the Lambert formula of Theorem 5.1 to $10^{-25}$).

The sign belongs to the base point, not to the form. **\[PROVED\]** For $N$ squarefree and $f=\sum_{d\mid N}\varepsilon(d)d^2E_4(d\tau)$, the function $\mathcal E_f=\sum_{d\mid N}\varepsilon(d)E(d\tau,2)/(3\zeta(4))$ satisfies $\mathcal E_f\circ W_Q=\varepsilon(Q)\,\mathcal E_f$ for every $Q\parallel N$: $d\cdot W_Q\tau$ is $\mathrm{SL}_2(\mathbb Z)$-equivalent to $d'\tau$ with $d'=dQ/(d,Q)^2$, and $\varepsilon(d')=\varepsilon(d)\varepsilon(Q)$. If $e$ is an even fixed point, so is $W_pe$, and Theorem 5.1(iii) gives $\sqrt{|D_{W_pe}|}\,k(f,W_pe)=\varepsilon(p)\sqrt{|D_e|}\,k(f,e)$. A non-zero datum therefore changes sign between $e$ and $W_pe$ exactly when $\varepsilon(p)=-1$: $\sqrt{|D|}\,k(F_-,\cdot)=\pm1.78115591828894622447$ at $\tau_3$ and at $(3+\sqrt{-3})/6$, and $\sqrt{|D|}\,k(E(-,-),\cdot)=\pm5.03786971269066407920$ at $i/\sqrt6$ and at $(12+i\sqrt6)/30$. When every $\varepsilon(p)=+1$, $\mathcal E_f$ is a sum of positive Epstein values and every datum at an even fixed point is positive. **\[COMPUTED\]** At 4041 non-zero data (squarefree $N<79$, all sign patterns, fixed points of $W_Q$ with $\varepsilon(Q)=+1$ and elliptic points) the sign equals the sign of $\sum\varepsilon(d)$ over the $d$ for which the reduced point of $d\,e$ has the largest imaginary part, with no exception and no tie; this rule is not proved. Check: `datum_sign`.

### 5.3 The cusp-form side

**Proposition 5.6** (cusp-form datum). **\[PROVED\]** (lemma), **\[COMPUTED\]** (values). Let $f$ be a weight-4 newform on $\Gamma_0(N)$ with $f|_4W_Q=\varepsilon_Qf$, and $$\mathcal{E}_f(\tau)=\frac1{2\pi^2}\mathop{\mathrm{Re}}\sum_{n\ge1}\frac{a_n}{n^2}\left(1+\frac1{2\pi ny}\right)q^n .$$ Then $\partial_y(y\mathcal{E}_f)=-y\mathop{\mathrm{Re}}S_1/\pi$ (the datum of Theorem 5.1 with $a_0=0$), and $$\mathcal{E}_f\circ W_Q=\varepsilon_Q\mathcal{E}_f+\frac{\varepsilon_Q}{y}\mathop{\mathrm{Im}}\int_{W_Q^{-1}\infty}^{i\infty}f(z)(z-\tau)(z-\bar\tau)\,dz .$$ At a fixed point $e$ of $W_Q$, $\varepsilon_Q=+1$ determines the gradient of $\mathcal{E}_f$ (the value is free) and $\varepsilon_Q=-1$ determines the value (the gradient is free); in both cases the determined quantity is $r\sqrt{|D|}\,L(f,3)/\pi^3$ with $r\in\mathbb{Q}$, using $L(f,1)=\frac N{2\pi^2}L(f,3)$; $L(f,2)$ does not enter. Verified at 18 points with $\varepsilon=+1$ (6.4.a.a at $W_2,W_3,W_6$; 14.4.a.a at $W_{14}$; 14.4.a.b at $W_7,W_{14}$) and 4 points with $\varepsilon=-1$ (14.4.a.a at $W_7$), 75 digits; the free half has no relation of height $\le1000$ at 40 digits except at five $\varepsilon=+1$ points where it is again a period multiple (6.4.a.a at its three $W_3$ points, $D=-3,-12$; 14.4.a.a at two of its three $W_{14}$ points, $D=-56$). Check: `p4_cusp_datum`.

*Proof.* Put $G(\tau)=\frac1y\int_\tau^{i\infty}f(z)(z-\tau)(z-\bar\tau)\,dz$; termwise $G=-\frac i{2\pi^2}\sum a_nn^{-2}(1+\frac1{2\pi ny})q^n$, so $\mathcal{E}_f=-\mathop{\mathrm{Im}}G$, and $\partial_y[(y+\frac1{2\pi n})e^{-2\pi ny}]=-2\pi ny\,e^{-2\pi ny}$. For $M=W_Q$, $f(Mz)\,d(Mz)=\varepsilon_QQ^{-1}(cz+d)^2f(z)\,dz$, and the substitution $w=Mz$ gives the transformation law with the period term over the cusp $c_0=M^{-1}\infty$. At the fixed point, $M$ acts on the tangent space as $-1$: from $\mathcal{E}\circ M=\varepsilon\mathcal{E}+P$ one gets $\mathcal{E}(e)(1-\varepsilon)=P(e)$ and $-\nabla\mathcal{E}(e)=\varepsilon\nabla\mathcal{E}(e)+\nabla P(e)$. At $c_0=0$ only the moments $k=0,2$ enter, i.e. $L(f,1)$ and $L(f,3)$; the reduction of the moments at the other cusps to these is **\[COMPUTED\]** (22 points, 75 digits). ∎

| form     | $W_Q$ ($\varepsilon$) |   $D$ | value $/(\sqrt{\lvert D\rvert}L(f,3)/\pi^3)$ | gradient $/(\sqrt{\lvert D\rvert}L(f,3)/\pi^3)$ |
|:---------|:----------------------|------:|:----------------------------------|:-------------------------------------|
| 6.4.a.a  | $W_2$ ($+$)           |  $-8$ | free                              | $1/4$, $-11/12$                      |
| 6.4.a.a  | $W_3$ ($+$)           |  $-3$ | $-1/3$, $8/3$                     | $3/4$, $-93/28$                      |
| 6.4.a.a  | $W_3$ ($+$)           | $-12$ | $1/12$                            | $-3/16$                              |
| 6.4.a.a  | $W_6$ ($+$)           | $-24$ | free                              | $-1/8$, $7/8$, $-7/8$                |
| 14.4.a.a | $W_7$ ($-$)           |  $-7$ | $-1/4$, $-1/8$, $-11/8$           | free                                 |
| 14.4.a.a | $W_7$ ($-$)           | $-28$ | $5/8$                             | free                                 |
| 14.4.a.a | $W_{14}$ ($+$)        | $-56$ | free, $-3/16$, $1/16$             | $-1/8$, $1/4$, $-1/40$               |
| 14.4.a.b | $W_7$ ($+$)           |  $-7$ | free                              | $3/4$, $-3/8$, $23/16$               |
| 14.4.a.b | $W_7$ ($+$)           | $-28$ | free                              | $-17/32$                             |
| 14.4.a.b | $W_{14}$ ($+$)        | $-56$ | free                              | $-1/8$, $1/24$, $-1/8$               |

**Table 2.** The cusp-form datum at Atkin–Lehner fixed points (several fixed points per discriminant, listed in the order of `p4_cusp_datum`). "Free" entries have no rational relation of height $\le1000$ with $\sqrt{|D|}L(f,3)/\pi^3$ at 40 digits.

## 6 The static logarithm and the 4PM radiated energy

Let $P_1$, $P_2$ be the pole series of the potential-region angle of [3] at first and second self-force order (with $\widetilde I_\mathrm{rad}[5,n]=G^5\pi q^2(q^2/\mu^2)^{-4\epsilon}(\mathrm{div}_n/\epsilon^2+\mathrm{fin}_n/\epsilon)$ the published radial action, $P_1=\mathrm{div}_1/(\sigma^2-1)$, $P_2=(\mathrm{div}_2-2\mathrm{div}_1)/(\sigma^2-1)$, $\sigma=\gamma$). Let $A$, $B$ be the coefficients of $m_1^4m_2^2$ ($=m_1^2m_2^4$) and $m_1^3m_2^3$ in $E\cdot E_\mathrm{rad}^{(4)}$ of [4, 5], so that $E\,E_\mathrm{rad}^{(4)}=M^6\nu^2[A+\nu(B-2A)]/b^4$, and write $f_\mathrm{odd}(x)=\tfrac12(f(x)-f(1/x))$ for the $v$-odd part.

**Proposition 6.1** (the static logarithm). **\[COMPUTED\]** (exact rational coefficients, or 26–29 digits by a discrete Cauchy formula in $D=1-x$)

1.  $8\sqrt{\sigma^2-1}\,P_1=A_\mathrm{odd}$ and $8\sqrt{\sigma^2-1}\,P_2=(B-2A)_\mathrm{odd}$ at every order $D^{-1},\dots,D^{29}$: the potential poles are the $v$-odd 4PM radiated energy at both self-force orders (the relation is stated in [3]; here it is checked on the published files).

2.  In the potential+tail part of $\theta^{(5,2)}$ of [2] the coefficients of $\log v$ and of $\log2$ are both $-64P_2$ at every order $v^{-6},\dots,v^{42}$: the static logarithm enters as $-64P_2\log(2v)$.

3.  At 1SF the coefficient of $\log(\gamma-1)$ in $\theta^{(5,1)}$ of [5] is $-32P_1$ at every order $D^{-12},\dots,D^{30}$.

So at both orders the conservative 5PM angle carries the static logarithm $$-\frac8{\sqrt{\sigma^2-1}}\,\frac{b^4E}{M^6\nu^2}\,E_\mathrm{rad}^{(4)}\Big|_\mathrm{odd}\log v$$ at leading order in $\log v$, as expected from the cancellation of the $\epsilon$ pole between the potential and tail regions (the link between potential and tail terms at 4PM is [11, 12]; the radiation-reaction contribution to the angle at 3PM is [13, 14]); the statement is that this holds order by order on the published data. Checks: `static_log_laws`, `p15_tail_split`.

**Proposition 6.2** (the two calculations agree on $\pi^2$). **\[COMPUTED\]** (exact) The potential-region 2SF series of [3] and the potential+tail part of [2] agree in the rational coefficients at $v^{-6},v^{-4},v^{-2}$ and in the $\pi^2$ coefficient at every order to $v^{42}$, so the tail region carries no $\pi^2$ through 26PN and the $\pi^2$ side of the pairs $\sqrt2\pi^2(\cdots)-16(\cdots)$ lies in the potential region proper; at $v^0$ the tail adds the rational $\frac{93536}{4725}$. The remaining rational tail part is not a rational function of $x$ times $A$, $B$ or $B-2A$ (Padé $[m/n]$, $m+n\le14$), nor such a multiple of one logarithmic kernel ($\log\gamma$, $\log\frac{1+\gamma}2$, $\mathrm{arccosh}\,\gamma/\sqrt{\gamma^2-1}$; total size $\le19$). Checks: `p15_tail_split`, `static_log_laws`, `p25_logkernel`.

## 7 What is open

### 7.1 The time-odd constants

Based at the three scriber points, the weight-4 eigenforms that are odd there have periods generated, up to rational shifts, by two real constants per point **\[COMPUTED\]** (structure exact to $10^{-24}$, `s26_odd_pairs`):

-   $\tau_1$: $F_-$ has $W_6$ period $\lambda_-(1+6\tau^2)$ and $W_3$ constant $5(1-\lambda_-)$ with imaginary parts $0,\mu_-,3\mu_-$; $E(-,-)$ has $W_6$ period $(6-\lambda_-)(1-6\tau^2)+2i\mu_-\tau$.

-   $\tau_3$: $E^*$ has $W_6$ period $-(a_3+ib_3)(1+6\tau^2)$; $E(-,-)$ has $W_2$ period $(5(4-a_3)-6ib_3)(6\tau^2-4\tau+1)$.

-   $\tau_6$: $F_-$ has $W_2$ period $\nu_6(6\tau^2-4\tau+1)$; $E^*$ has $W_2$ period $-A_6(6\tau^2-6\tau+1)-iB_6(1-6\tau^2)$.

To 60 digits (320 computed; `p27_graded`): $$\begin{aligned}
\lambda_-&=2.13329553535693316770617175923261164879326158695098\ldots\\
a_3&=3.83604662807308994604210677524798366805807025830924\ldots\\
\nu_6&=4.09630220250338770931919978009559920168678835515754\ldots\\
A_6&=11.5701994637948677015928941717443100714454017974488\ldots
\end{aligned}$$ The imaginary partners are named **\[COMPUTED\]** (to $10^{-95}$; `p3_odd_constants`, `g24_label`): $$\mu_-=\frac{960\sqrt2\,L(8.3.d.a,3)}{\pi^4},\qquad b_3=\frac{240\sqrt3\,L(12.3.c.a,3)}{\pi^4},\qquad B_6=\frac{240\sqrt6\,L(24.3.h.b,3)}{\pi^4},$$ with $L(24.3.h.b,3)=1.1535689404796045525209370464144460576$; so $\mu_-=-3\sqrt2\,\mathfrak c_{-8}$ and $b_3=\frac23\sqrt3\,\mathfrak c_{-3}$, the odd data of Corollary 5.2.

**Proposition 7.1** (a reduction of $\lambda_-$). **\[PROVED\]** (reduction), **\[COMPUTED\]** (value) With $h=B/A$, $$\lambda_-=\frac{25}6-\frac{5\sqrt2}2\frac{\zeta(3)}{\pi^3}+\frac1{\pi^3}\mathop{\mathrm{Re}}\left[\frac{5\sqrt2}2\,h(\tau_1)-\frac{5i}6\,\tau_1h''(\tau_1)\right],$$ and the imaginary part of the bracket is $\frac{5\sqrt2}{12}\pi^3$. Apéry's ratio at the static point cancels in the time-even combination ($\lambda=5$) and survives in the time-odd one. Check: `s27_apery_static`.

**Proposition 7.2** (lattice structure). **\[COMPUTED\]** (50–60 digits) The $W_6$ period polynomial of $F_-$ from $b$ to $W_6b$ is $c(b)\,(1+6t^2)$ at $b=t_1+n$ ($t_1=\tau_1$) and at $t_1/(6t_1+1)$, with $$c(t_1+n)=(3n^2+3n+1)\lambda_-+10n^3+\tfrac i2n^2\mu_-\qquad(n=-2,\dots,3),$$ and $c(t_1/(6t_1+1))=\overline{c(t_1+1)}$: a change of base point acts on $(\lambda_-,\mu_-/2,1)$ by an integer matrix, so $\lambda_-$ is an invariant of the CM orbit, not of a choice of base point. For the two $W_6$-odd sign choices $F(s_2,s_3)$, $s_2s_3=-1$, the law is $c(t_1+n)=(3n^2+3n+1)c_0+Ln-a_0(F)n^3/3+\tfrac i2n^2\iota$ with $a_0(F)=(1+4s_2)(1+9s_3)$ ($F_-$: $c_0=\lambda_-$, $L=0$, $\iota=\mu_-$; $F(1,-1)$: $c_0=5$, $L=\frac53$, $\iota=0$); the real constant of $E(-,-)$ at $t_1$ is $6-\lambda_-$. **\[PROVED\]** The law is exact: for any weight-4 form $F$ on $\Gamma_0(6)$ with $F|W_6=\varepsilon F$, constant term $a_0$ and periodic primitives $G_k=\sum_m a_mq^m/(2\pi im)^k$ of $F-a_0$, the $t^0$ coefficient obeys $$c(b+n)=c(b)-\tfrac{a_0}3\bigl((b+n)^3-b^3\bigr)-G_1(b)(2bn+n^2)+2G_2(b)\,n+\tfrac{\varepsilon a_0}6\,n,$$ so $L$ is a value of the first two Eichler primitives at $t_1$, $L=\tfrac5{18}a_0+\tfrac16\varepsilon a_0+\mathrm{Re}\bigl[(1-2t_1)G_1(t_1)+2G_2(t_1)\bigr]$ at $\varepsilon=-1$ (proof: split the path at $b$ and $W_6b$; the piece at $W_6b$ becomes $\frac\varepsilon6\int_b^{b+n}F$ under $u=W_6v$, the piece at $b$ is integrated with the periodic $G_k$). **\[COMPUTED\]** (45 digits) On the $W_6$-even forms the real part reads $(1-3n^2)c_0+\ell n-a_0n^3/3$ ($\ell=\frac{35}3$ for $E(+,+)$, $4$ for $E(-,-)$), and the cusp form 6.4.a.a obeys the same quadratic law with $c_0=L(f,2)/(4\pi^2)$ and $\ell=-c_0$. So $L$ is not a combination of constant terms at cusps: within one eigenspace the constant terms at $1/2$ and $1/3$ are proportional (ratio $-\frac43$, $-\frac{12}{25}$) while $L$ is $0$ and $\frac53$. Checks: `p28_base_change`, `p32_base_cubic`, `p30_rational_step`, `p33_cocycle`, `p35_linear_term`.

**Open question 7.3** (names for $\lambda_-,a_3,\nu_6,A_6$). **\[OPEN\]** The four real constants are not in any of the following spans (each search returned planted or known controls such as $b_3$, $B_6$, $\mu_-$ at the stated height): (a) $\{1,\sqrt2\zeta(3)/\pi^3,L(8.3.d.a,3)/\pi^4,L(\chi_{-8},2)/\pi^2,\Omega_{-8}^4/\pi^j\ (j\le4)\}\cdot\{1,\sqrt2\}$, height $\le10^4$ at 100 digits, $\Omega_{-8}^4=(\Gamma(\frac18)\Gamma(\frac38))^4/\pi^6$, and the analogous $\mathbb{Q}(\sqrt{-3})$, $\mathbb{Q}(\sqrt{-6})$ fields (`p3_odd_constants`); (b) the genus-split span $\{1,\zeta(3)/\pi^3,L(\chi_d,2)/\pi^2\ (d=-3,-4,-8,-24)\}\cdot\{1,\sqrt2,\sqrt3,\sqrt6\}$ with Chowla–Selberg periods and $L(\theta_K,3)/\pi^4$; logarithms of $2$, $3$ and of the units $1+\sqrt2$, $2+\sqrt3$, $5+2\sqrt6$ over $\pi^j$, $j\le3$, height $\le10^4$ (`p21_real_constants`); (c) $\{1,\zeta(3),L(\chi_d,2),L(\theta_K,3),\Omega_K^4\}\cdot\pi^{-j}\ (j\le4)\cdot\{1,\sqrt{|D_K|}\}$, height $\le10^3$ at 320 digits by lattice reduction, a span containing every CM invariant of the Maass derivatives of the weight-0 Eisenstein lift (`p27_graded`); (d) (c) with the $L(g,3)\pi^{-j}$ of the eleven weight-3 CM newforms with rational coefficients of level $|D_K|m$, $m\mid36$ (elliptic trilogarithms at torsion points of order dividing 6), 300 digits (`p34_trilog`). The constants therefore carry a transcendental outside the CM, genus and unit-logarithm spans searched; whether they are, e.g., values attached to a level-6 form with irrational coefficients, is undecided.

### 7.2 Other open points

**Open question 7.4** (the dissipative sector). **\[OPEN\]** Expected: under the $\gamma$-3 prescription the conifold's dissipative face is absent, and under the alternative routing of [9] it equals $-2\,\mathrm{odd}(P)$, on $\{O20\}$ a rational function of $\gamma$ times $O$. Conjecture: the dissipative 5PM-2SF K3 sector is sourced by $F_-$, with constant $\lambda_-$ (base at $\tau_1$) or $-5(1+3i\ell_{-3}/\pi)$ (base at the crossing point), and its boundary constants are not rational. Kill condition: a published dissipative 5PM-2SF angle whose $W_6$-odd part differs, or a sector with $F_-$ and rational constants. As of the thesis [10] the dissipative 2SF sector is not published. Also expected: the 2SF threefold of Remark 3.5 enters the dissipative 5PM-2SF observables.

**Open question 7.5** (the exceptional zero as a $p$-adic statement). **\[OPEN\]** Whether the factor $(1\mp\sigma)$ of Lemma 5.4 is the trivial-zero factor of a Katz $p$-adic $L$-function of the CM field is undecided.

**Open question 7.6**. **\[OPEN\]** (a) Whether 6PM or third self-force order puts a prescription-dependent number in front of an $r$-kernel or a K3 function. (b) A closed form of the observer constant $c$ along a general matrix $g$ (Dedekind–Rademacher type). (c) The free cusp values at 14.4.a.a, $D=-56$: at a $W_Q$ fixed point a prime $p\mid Q$ ramified in $K$ acts on the CM cycle as the class of $\mathfrak p$, so only components with $\chi(\mathfrak p)=w_p(f)$ survive; at $D=-56$ ($w_2=w_7=-1$) this removes the trivial and genus components and leaves the order-4 ones (root number $-1$, $L'(2)=4.0197218557979425\ldots$; `p36_ramified_cycles`), and the two period values sit at the two points of the order-4 class: why the order-4 part of the cycle vanishes there ($y_{\chi_4}=y_{\bar\chi_4}$) is open.

## Appendix A. Reproduction

### A.1 Data

| file                           | source                                     | sha256 (first 16 hex digits) |
|:-------------------------------|:-------------------------------------------|:-----------------------------|
| `ancillary.m`                  | Zenodo 10.5281/zenodo.19680912 [2]    | `5abc742c3722fd78`           |
| `thetaPN.txt`                  | same record                                | `bded573ac3fec544`           |
| `iiexpansions.txt`             | same record                                | `91a69192e7a59594`           |
| `observables.m`                | Zenodo 10.5281/zenodo.14604438 [5]    | `99eee2b39ba9c615`           |
| `impulseVExpansion.m`          | same record                                | `545ec97b334b67da`           |
| `GR_potential_radial_action.m` | arXiv:2512.23654v3, ancillary [3] | `01c87106384ee8b8`           |
| `2SF-conservative.tex`         | arXiv:2601.16256 source [1]       | `34bb728d9e6712d7`           |

Data paths: the checks read the files of the table above under one data root, the environment variable `CHECKS_DATA` (default `/home/user`), in the subfolders `ext/zenodo/` (record 19680912), `ext/zenodo14604438/`, `ext/arxiv2512/`, `ext/fexp/`, `iidata/` and `sm/x/`; for example `CHECKS_DATA=$PWD/data python3 CHECKS.py prop42_exact` reads `data/sm/x/2SF-conservative.tex`. Each check also takes an explicit path as an argument; the sha256 column of the table identifies every file. The machine needs PARI/GP with `elldata` and `galdata`, and Python with mpmath, sympy, cypari2. Two entries print one `FAIL` line each by design: `s28_euler_factor` (a kill condition frozen before the run, on the sign of the $E(-,-)$ partner, which died; the magnitude $2$ holds in all 13 cases) and `s32_eisenstein_law` (a frozen kill on $k\neq0$ at all W-odd points, which died at two doubly fixed points $(3+i)/10$ of level 10). Older entries (`sym2_proof`, `apery_gravity`, `conifold_2b`, `sqrt2pi2`, `k3_basis`) print values beside their expected values instead of `PASS` lines. Every entry listed below was rerun on 26 December 2026 on the data files of the table above before this draft was compiled.

### A.2 Claims and checks

| claim                                                           | status   | check                                                                                                | time            |
|:----------------------------------------------------------------|:---------|:-----------------------------------------------------------------------------------------------------|:----------------|
| Prop. 2.1, Thm. 2.2, Cor. 2.3 | proved   | `sym2_proof`, `apery_gravity`, `apery_sym2`                                                          | 2 s, 1 s, 1 min |
| Prop. 2.4, 2.5                         | proved   | `k3_words_exact`, `k3_basis:file,PATH`, `sqrt2pi2`, `s14_observer_constant`                          | 5 s, 1 min, 2 s |
| Prop. 3.1, 3.2                        | proved   | `s1_foundations`, `observer_conifold:algebra`                                                        | 1 s             |
| Prop. 3.3                                         | proved   | `observer_conifold:routes`, `conifold_2b`                                                            | 10 s            |
| Rem. 3.4                                          | computed | `k3_grading:file,PATH`                                                                               | 20 s            |
| Rem. 3.5                                       | computed | `s5_horizons`, `b33_anharmonic`                                                                      | 2 s             |
| Prop. 4.2                                        | proved   | `memory_cm:file,PATH`, `prop42_exact:file,PATH`, `parity_rigidity`                                   | 1 s, 5 min      |
| Prop. 4.4                                       | both     | `s4_region_split`                                                                                    | 5 min           |
| Thm. 4.3                                         | proved   | `blocks_nonvanishing`, `parity_rigidity`, `s4_region_split`                                                          | 2 min           |
| Prop. 4.5                                        | proved   | `s10_block_E10_O22`, `s11_block_E13_O8_O23`                                                          |                 |
| Lem. 4.6                                        | proved   | `s7_memory_constant`, `s24_memory_odd_on_O`                                                          | 50 s            |
| Thm. 4.7                                          | proved   | `s14_observer_constant`                                                                              | 40 s            |
| Prop. 4.8                                     | proved   | `b25_observer_formula`                                                                               |                 |
| Rem. 4.9, 4.10                          | computed | `s12_lambda_reduction`, `s23_apery_time_reversal`                                                    | 1 s             |
| Thm. 5.1, Cor. 5.2                   | both     | `s33_datum_identity`, `s32_eisenstein_law`, `s25_cm_data_closed_form`, `b_cm_datum_classical`, `cm_sign` | seconds         |
| Lem. 5.4, Table 1               | proved   | `s22_general_mechanism_exact`, `s20_mechanism_census`, `s28_euler_factor`, `b30_non_hecke_constants` | 2 min           |
| Rem. 5.5                        | both     | `s15_cm_census`, `s21_roof_levels`, `cm_sign`, `datum_sign`                                          | 3 s             |
| Prop. 5.6, Table 2                    | both     | `p4_cusp_datum`                                                                                      | 5 s             |
| Prop. 6.1, 6.2                    | computed | `static_log_laws`, `p15_tail_split`                                                                  | 3 min           |
| §7 constants                                       | computed | `s26_odd_pairs`, `s27_apery_static`, `p3_odd_constants`, `p27_graded`                                |                 |
| Prop. 7.2                                       | computed | `p28_base_change`, `p32_base_cubic`, `p33_cocycle`, `p35_linear_term`                                | 6 min           |

## References

[1] M. Driesse, G. U. Jakobsen, G. Mogull, C. Nega, J. Plefka, B. Sauer, J. Usovitsch, *Conservative black hole scattering at fifth post-Minkowskian and second self-force order*, arXiv:2601.16256.

[2] M. Driesse, G. U. Jakobsen, G. Mogull, C. Nega, J. Plefka, B. Sauer, J. Usovitsch, ancillary data of arXiv:2601.16256, Zenodo, [10.5281/zenodo.19680912](https://doi.org/10.5281/zenodo.19680912) (concept record 10.5281/zenodo.18340333), files `ancillary.m`, `thetaPN.txt`, `iiexpansions.txt`.

[3] Z. Bern, E. Herrmann, R. Roiban, M. S. Ruf, A. V. Smirnov, S. Smith, M. Zeng, *Scattering amplitudes and conservative binary dynamics at $O(G^5)$ without self-force truncation*, arXiv:2512.23654 (v3, ancillary file `GR_potential_radial_action.m`).

[4] M. Driesse, G. U. Jakobsen, A. Klemm, G. Mogull, C. Nega, J. Plefka, B. Sauer, J. Usovitsch, *Emergence of Calabi–Yau manifolds in high-precision black hole scattering*, Nature (2025), [10.1038/s41586-025-08984-2](https://doi.org/10.1038/s41586-025-08984-2), arXiv:2411.11846.

[5] M. Driesse, G. Uhre Jakobsen, A. Klemm, G. Mogull, C. Nega, J. Plefka, B. Sauer, J. Usovitsch, *High-precision black hole scattering with Calabi–Yau manifolds*, Zenodo, [10.5281/zenodo.14604438](https://doi.org/10.5281/zenodo.14604438), files `observables.m`, `impulseVExpansion.m`, `functionExpansions.txt`.

[6] A. Klemm, C. Nega, B. Sauer, J. Plefka, *Calabi–Yau periods for black hole scattering in classical general relativity*, arXiv:2401.07899.

[7] H. Frellesvig, R. Morales, M. Wilhelm, *Calabi–Yau meets gravity: a Calabi–Yau three-fold at fifth post-Minkowskian order*, Phys. Rev. Lett. 132 (2024) 201602, arXiv:2312.11371.

[8] M. Driesse, G. U. Jakobsen, G. Mogull, J. Plefka, B. Sauer, J. Usovitsch, *Conservative black hole scattering at fifth post-Minkowskian and first self-force order*, arXiv:2403.07781.

[9] R. A. Porto, M. M. Riva, *Black hole dynamics at fifth post-Newtonian order*, arXiv:2604.09545.

[10] B. Sauer, *High precision black hole scattering*, thesis, [10.18452/39114](https://doi.org/10.18452/39114), arXiv:2610.31238.

[11] C. Dlapa, G. Kälin, Z. Liu, R. A. Porto, *Dynamics of binary systems to fourth post-Minkowskian order from the effective field theory approach*, Phys. Lett. B (2022), arXiv:2106.08276.

[12] Z. Bern, J. Parra-Martinez, R. Roiban, M. S. Ruf, C.-H. Shen, M. P. Solon, M. Zeng, *Scattering amplitudes, the tail effect, and conservative binary dynamics at $O(G^4)$*, Phys. Rev. Lett. 128 (2022) 161103, arXiv:2112.10750.

[13] T. Damour, *Radiative contribution to classical gravitational scattering at the third order in $G$*, Phys. Rev. D 102 (2020) 124008, arXiv:2010.01641.

[14] P. Di Vecchia, C. Heissenberg, R. Russo, G. Veneziano, *The eikonal approach to gravitational scattering and radiation at $O(G^3)$*, JHEP 07 (2021) 169, arXiv:2104.03256.

[15] R. Apéry, *Irrationalité de $\zeta(2)$ et $\zeta(3)$*, Astérisque 61 (1979) 11–13.

[16] F. Beukers, *Irrationality proofs using modular forms*, Astérisque 147–148 (1987) 271–283.

[17] F. Beukers, C. A. M. Peters, *A family of K3 surfaces and $\zeta(3)$*, J. reine angew. Math. 351 (1984) 42–54.

[18] A. Beauville, *Les familles stables de courbes elliptiques sur $\mathbb P^1$ admettant quatre fibres singulières*, C. R. Acad. Sci. Paris Sér. I 294 (1982) 657–660.

[19] J. Franel, L'Intermédiaire des Mathématiciens 1 (1894) 45–47.

[20] S. Chowla, A. Selberg, *On Epstein's zeta-function*, J. reine angew. Math. 227 (1967) 86–110.

[21] C. J. Smyth, *On measures of polynomials in several variables*, Bull. Austral. Math. Soc. 23 (1981) 49–63.

[22] The LMFDB Collaboration, *The L-functions and modular forms database*, <https://www.lmfdb.org>.
