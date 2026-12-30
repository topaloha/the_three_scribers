# One free number per odd Fricke point: the period of $\tau E_4\,d\tau$ at CM points

[Author]

Draft, 28 December 2026

**Abstract.** At a CM point $iy$ fixed by an Atkin–Lehner involution of odd sign, the Eichler data of the Eisenstein series $E_4$ are rational except for one real number, the period $J(y)=\int_i^{iy}\tau E_4(\tau)\,d\tau$. This note proves the identity $\Lambda(y)=2y^2-\tfrac53+4J(y)$ between $J$ and the incomplete Mellin transform $\Lambda$ of $E_4$ at the centre of $L(E_4,s)$, with the reflection $J(1/y)=-J(y)$, and writes the four odd Fricke constants $\lambda_-,a_3,\nu_6,A_6$ of the 5PM-2SF scattering angle [GC] as rational affine functions of $J(\sqrt2)$, $J(\sqrt3)$, $J(\sqrt6)$, $J(\sqrt{3/2})$, given to thirty digits. The free datum at $i\sqrt2$ and at $i\sqrt3$ is determined by its values at the Hecke images of the point (one relation for each of three primes), and $J(\sqrt2)$ lies in none of the regulator spans available at $i\sqrt2$. The count of one free number is the Eisenstein instance of the local fold theorem of the companion note [FL].

## 1 Introduction

In [GC] every constant of the conservative 5PM-2SF scattering angle was named except four odd Fricke values. The fold law [FL] bounds how many coordinates of an Eichler polynomial at a special point are not named by critical $L$-values; for $E_4$ at an odd Fricke point the bound is one. This note identifies that one coordinate (§2) and lists what is open (§3).

### 1.1 Conventions

**Status labels.** Exactly one per result. **[PROVED]**: a proof is given here (or in `PROOFS.txt`, block named), possibly by exact computation. **[COMPUTED]**: verified numerically or by exact computation on finitely many cases. **[CITED]**: taken from the literature. **[OPEN]**: not settled; strength words are *conjecture*, *expected*, *undecided*, *question*.

**Checks.** `name` is the entry `CHECKS['name']` of `CHECKS.py`, run as `python3 CHECKS.py name` or `name:mode,arg`. Each entry prints `PASS`/`FAIL` lines and the values it compares.

**Notation.** The data, the named span and the free count are as in [FL] §1.1; for $E_{2k}$ the named span is spanned by $1$ and $\zeta(2k-1)/\pi^{2k-1}$.

## 2 The period $J$

For $E_4$ at $iy$ write $\Lambda(y)=S_2/\pi^2+2yS_1/\pi$, $S_k=\sum_n240\sigma_3(n)e^{-2\pi ny}/n^k$, and $J(y)=\int_i^{iy}\tau E_4(\tau)\,d\tau$.

**Theorem 2.1.** **[PROVED]** (PR.A57.14) $\Lambda(y)=4\int_y^\infty t(E_4(it)-1)\,dt=\pi^{-2}\sum_na_nn^{-2}\Gamma(2,2\pi ny)$, the incomplete Mellin transform of $E_4$ at the centre $s=2$ of $L(E_4,s)=240\zeta(s)\zeta(s-3)$; $\Lambda(1)=1/3$; $$\Lambda(y)=2y^2-\tfrac53+4J(y),\qquad J(1/y)=-J(y),\qquad \Lambda(y)+\Lambda(1/y)=2y^2+2y^{-2}-\tfrac{10}3.$$

On the even Atkin–Lehner signs the reflection law leaves only rationals; on the odd signs one $J$-value per pair $d\leftrightarrow N/d$ survives. This is the Eisenstein instance of Theorem 2.1 of [FL]: an odd fold gives one equation fewer, and the missing equation is the coordinate $J$.

**Corollary 2.2.** **[PROVED]** (PR.A57.14 (5)) The four odd Fricke constants of [GC] are $$\lambda_-=\tfrac{11}3+\tfrac83J(\sqrt2),\quad a_3=6+2J(\sqrt3),\quad \nu_6=-5+4\big[J(\sqrt{3/2})-J(\sqrt6)\big],\quad A_6=-4\big[J(\sqrt6)+J(\sqrt{3/2})\big],$$ with $$\begin{aligned}J(\sqrt2)&=-0.575014174241150062110185590288\ldots, & J(\sqrt3)&=-1.08197668596345502697894661238\ldots,\\ J(\sqrt6)&=-2.58331270828728192636401174398\ldots, & J(\sqrt{3/2})&=-0.309237157661434999034211798956\ldots,\end{aligned}$$ $\lambda_-=2.13329553535693316770617175923\ldots$, $a_3=3.83604662807308994604210677525\ldots$, $\nu_6=4.09630220250338770931919978008\ldots$, $A_6=11.5701994637948677015928941717\ldots$.

**Proposition 2.3** (the Hecke tree of $J$). **[COMPUTED]** (800 digits) The free datum of $E_4$ at $i\sqrt2$ is a named combination of its data at the Hecke images of $T_2$ (ramified), $T_3$ (split) and $T_5$ (inert, all six images), and at $i\sqrt3$ of $T_2$ (2 divides the conductor of $-12$), $T_5$ (inert) and $T_7$ (split): one relation each; across conductors, at $D=-8$ (conductors $1,2,4$) and $D=-3$ (conductors $1,3,9$), the data at the classes of the top conductor determine those of every lower conductor (joint free counts 5 and 4, equal to those of the top conductor alone); at $i$ none (the datum is named). Images in classes with real $q$ carry one free number, images in classes with complex $q$ three.

**Remark 2.4.** **[COMPUTED]** (620 digits; `lambda_incomplete:spans`) $J(\sqrt2)$ is in none of the regulator spans available at the class-number-one point $i\sqrt2$: logarithms of $1+\sqrt2,2,3,7$ over $\pi^j$, quadratic and log-derivative spans, $\Omega^{\pm2}$, $\Omega^{\pm4}$ (Chowla–Selberg), with only noise-height relations. The higher Green logarithms of the pair $(i,i\sqrt2)$ [GZ] have primes $2,7$, inside the first span. Nor is $J(\sqrt2)$ a central derivative: it is in no span of the named data of $i\sqrt2$ with $L'(g,2)/\pi^k$ ($k\le4$, $\sqrt2$ multiples) for the weight-4 newforms $g$ of level dividing 256 with root number $-1$ (CM by $\mathbb{Q}(\sqrt{-2})$ or $\mathbb{Q}(i)$ among them), nor with $L'(\chi_{-8},2)$, $L'(\chi_{-8},-1)$, $L(\chi_8,3)$, $L'(\chi_8,-2)$, $\log(1+\sqrt2)$ (800 digits; `r5_epl:cd`). Nor is it in the span of the critical values and the central derivative of the Rankin–Selberg motive $g\otimes h$ that CY3′ carries at its second fixed point $\gamma^2=2$ (`r5_epl:p75`), nor in the span of that motive's regulator, $L'(g\otimes h,2)$ over the periods of $g$, $h$ and $\langle g,g\rangle$ (`r5_epl:reg`). It is not tied to the survivor $g_1$ of that fixed point either: no span of $g_1$ with $J(\sqrt2)$ times $\pi^k$, the periods of $g\otimes h$ and the named data of $i\sqrt2$, and no product or quotient of the two, holds a relation (800 digits; `r5_epl:aj`); the point $\gamma^2=2$ is not a CM point of $X_0(6)$, so no Hecke correspondence links it to $i\sqrt2$. Nor is $J(\sqrt2)$ in the Rankin–Selberg data of the weight-4 newform 8.4.a.a with the weight-3 CM forms 8.3.d.a (that of $i\sqrt2$), its $\chi_{-4}$ twist, 16.3.c.a and 12.3.c.a: the central values, which are $\pi^4\langle f,f\rangle$ times algebraic numbers, the values at $s=4,5$, and the period products (400 digits; `r5_epl:rs`). Nor is it in the span of $1$, $\zeta(3)/\pi^3$, $L(\chi_{-8},2)/\pi^2$, $L(\chi_{-4},2)/\pi^2$ and $\pi^a\Omega^bL(8.3.\text{d.a},3)$, $\pi^a\Omega^bL(16.3.\text{c.a},3)$ ($|a|\le4$, $|b|\le2$, $\Omega$ either of the Chowla–Selberg periods of $\mathbb{Q}(\sqrt{-2})$ and $\mathbb{Q}(i)$), which by Beilinson's conjecture holds the regulators of the classes of $\mathrm{Ext}^1(\mathbb{Q}(-3),\mathrm{Sym}^2H^1(E))$ for the two CM fibres $E=32\text{a}2$, $256\text{a}1$ of the path $i\to i\sqrt2$ (369 bases, 320 to 600 digits; `r6b:aa1`): the extension that $J$ measures does not split along the two fibres.

**Remark 2.5** (the elliptic-polylogarithm span). **[COMPUTED]** (640 digits; `r5_epl`; kill condition hashed before the run) $J(\sqrt2)$ is not a $\mathbb{Q}(\zeta_8)$-linear combination of single-valued elliptic polylogarithms of weights 2, 3, 4, $K_{a,b}(\tau;\xi)=(\operatorname{Im}\tau)^{a+b-1}\pi^{-1}\sum'_w e(\langle\xi,w\rangle)w^{-a}\bar w^{-b}$ with $a+b\in\{3,4,5\}$, summed over the divisors on $n$-torsion that are rational over the CM field, $n\le24$, on the curves of the two ends of the path, $\tau=i$ (32a2) and $\tau=i\sqrt2$ (256a1), with $\pi^k$, $\sqrt2\pi^k$ ($k\le4$) and the targets $\pi^jJ$ ($-3\le j\le4$); nor of the single torsion values at $n=2,4,8$, nor of the three weights together for $n\le8$. The same blocks return $L(32\text{a}2,s)$, $L(256\text{a}1,s)$ ($s=2,3$), $L(16.3.\text{c.a},3)$ and $L(8.3.\text{d.a},3)$ as $\pi^{-1}L$ with heights at most 64. Excluded heights are about $10^{10}$ in the largest blocks and $10^5$ for the single values at $n=8$. The span over these divisors depends only on $\min(v_2(n),3)$, so the grid exhausts it.

**Remark 2.6** (Apéry's recurrence). **[PROVED]** (PR.A62) The rational solutions of Apéry's recurrence form the $\mathbb{Q}$-span of $a_n,b_n$, so ratios of solutions tend to Möbius images of $\zeta(3)$ over $\mathbb{Q}$; **[COMPUTED]** (420 digits) $\pi^jJ(\sqrt2)$, $|j|\le2$, is no such image below height $10^{84}$. An irrationality proof for $J$ along Apéry's lines needs a recurrence attached to $i\sqrt2$.

**Remark 2.7** (closed geodesics). **[COMPUTED]** (`r5_epl:shintani`) For the 14 discriminants $5\le D\le44$ tested, the cycle integral $\int_{C_Q}E_4(\tau)\,Q(\tau,1)\,d\tau$ over the closed geodesic of an indefinite form $Q$ of discriminant $D$ is an integer for every narrow class. The sum over narrow classes is $10\,L(\chi_D,-1)$, a multiple of the Fourier coefficient at $D$ of Cohen's Eisenstein series of weight $5/2$. On the half-integral-weight side of the Shimura–Shintani correspondence, $E_4$ therefore carries no free number. The free coordinate $J$ is an integral along the geodesic $\operatorname{Re}\tau=0$ between two CM points, a path no closed-geodesic cycle integral reaches.

## 3 What is open

**Question 3.1.** **[OPEN]** A name for $J$ at CM points. No archimedean theorem on CM values of Eichler integrals of Eisenstein series was found (Gun–Murty–Rath [GMR] treat transcendence, not CM evaluation; the generalized-Heegner congruences of [BCK] are $p$-adic).

## Appendix A. Reproduction

| claim | status | check | time |
|:--|:--|:--|:--|
| Thm. 2.1, Cor. 2.2 | proved | `lambda_incomplete` | 20 s |
| Prop. 2.3 | computed | `fold_weight_level:jrec` | 12 min |
| Rem. 2.4 | computed | `lambda_incomplete:spans`, `r6b:aa1` | 6 min, 15 min |
| Rem. 2.5 | computed | `r5_epl` (`:grid` for every block) | 2 min (40 min) |
| Rem. 2.6 | proved, computed | `r5_epl:apery` | 1 s |
| Rem. 2.7 | computed | `r5_epl:shintani` | 1 min |

## References

[FL] The fold law: how many numbers an Eichler integral carries at a special point of $X_0(N)$, companion note (`preprint/fold_law.md`), Draft, 28 December 2026.

[GC] The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$, companion preprint (`preprint/gravity_core.md`), Draft, 26 December 2026.

[GZ] arXiv:1912.12084 (the Gross–Zagier conjecture on CM values of higher Green functions; Corollary 1.4 for class number one).

[GMR] S. Gun, M. R. Murty, P. Rath, Bull. London Math. Soc. (2011), on the transcendence of Eichler-type integrals at algebraic points (read in abstract).

[BCK] arXiv:1512.05032 (congruences of Katz values for generalized Heegner cycles at Eisenstein primes).

[PARI] The PARI Group, PARI/GP (`mfinit`, `lfunmf`, `qflll`).
