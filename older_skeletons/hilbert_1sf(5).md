# The first-self-force Calabi–Yau fibre at rapidity $\cosh^{-1}\!\sqrt2$ is a Hilbert modular form of weight $[2,4]$ over $\mathbb{Q}(\sqrt2)$

[Author]

Draft, 1 January 2027

**Abstract.** The Calabi–Yau threefold that carries the 5PM first-self-force radiation, the hypergeometric family $[\tfrac12,\tfrac12,\tfrac12,\tfrac12;1,1,1,1]$ (the Hadamard square of the Legendre family) in the parameter $w=x^4$, $\gamma=(x+x^{-1})/2$, has at $\gamma^2=2$ a four-dimensional $H^3$ over $\mathbb{Q}$ whose split Euler factors break over $\mathbb{Q}(\sqrt2)$ with the slope pattern of a non-parallel weight. This note identifies it: $H^3$ is the induction to $\mathbb{Q}$ of a Hilbert eigenform of $F=\mathbb{Q}(\sqrt2)$ of weight $[2,4]$, level $\mathfrak p^3$ ($\mathfrak p=(\sqrt2)$, norm 8), Hecke field $F$, found as a quaternion form on the definite algebra $(-1,-1)_F$ by the Jacquet–Langlands correspondence. The eigenvalues agree with the Euler factors at both primes above every split $p\le199$ (40 of 40) and predicted the traces at six inert primes before they were computed (6 of 6, signs included). The $L$-function of the induced motive has conductor 512, root number $+1$ and central value $L(M,2)=0.6856025927923213252\ldots$. Induction from a quadratic field occurs on the $\gamma^2$-line exactly at the fixed points $\tfrac12,2,-1$ of the anharmonic involutions, not at a generic rational $\gamma^2$.

## 1 Introduction

The 5PM first-self-force (1SF) dissipative observables carry a one-parameter family of Calabi–Yau threefolds, the hypergeometric motive with parameters $(\tfrac12,\tfrac12,\tfrac12,\tfrac12;1,1,1,1)$ and Picard–Fuchs operator $(\theta-1)^4-x^4(\theta+1)^4$ in the variable $x$ with $\gamma=(x+x^{-1})/2$ [1SF], [GC]. Over the static point $\gamma=1$ the fibre is the rational weight-4 form $8.4.a.a$ [AJ]. Over $\gamma^2=2$, the fixed point of the duality of the second-self-force threefold, its split Euler factors at $p\equiv\pm1\pmod 8$ are irreducible over $\mathbb{Q}$ and split over $\mathbb{Q}(\sqrt2)$ as $(1-aT+p^3T^2)(1-a'T+p^3T^2)$, $a,a'=u\pm v\sqrt2$, with one of $a,a'$ a $p$-adic unit and the other divisible by $p$ [AJ]. That is the shape of a Hilbert form of non-parallel weight $[2,4]$, for which no public table exists. §2 finds the form; §3 records its $L$-function; §4 the place of such fibres on the $\gamma^2$-line; §5 what is open.

### 1.1 Conventions

**Status labels.** Exactly one per result. **[PROVED]**: a proof is given here or in `PROOFS.txt`. **[COMPUTED]**: verified by exact computation on finitely many cases. **[CITED]**: taken from the literature. **[OPEN]**: not settled; strength words *conjecture*, *expected*, *undecided*, *question*.

**Checks.** `name` is the entry `CHECKS['name']` of `CHECKS.py`, run as `python3 CHECKS.py name` or `name:mode`. Each entry prints `PASS`/`FAIL` lines and the values it compares.

**Euler factors.** For the fibre at $\gamma^2=2$, $x=\sqrt2-1$ and $w=x^4=17-12\sqrt2$; at a split prime the Euler factor is that of the hypergeometric motive at $w\bmod p$ [PARI]; at an inert prime $p$ the trace of $\mathrm{Frob}_{p^2}$ is $-\phi(w)\sum_{s\in\mathbb{F}_{p^2}^\times}a(s)a(w/s)$, $a(u)=\sum_{x\in\mathbb{F}_{p^2}}\phi(x(x-1)(x-u))$, $\phi$ the quadratic character (the formula reproduces the PARI traces over $\mathbb{F}_p$ at 24 of 24 calibration values).

## 2 The quaternion form

Let $B=(-1,-1)_F$. It is ramified at the two real places and split at $\mathfrak p$ (the local degree of $F_{\mathfrak p}/\mathbb{Q}_2$ is 2), so by Jacquet–Langlands [JL] its automorphic forms of weight $k$ and level $\mathfrak n$ correspond to Hilbert cusp forms of weight $k$ and level $\mathfrak n$ (with the constants in parallel weight 2).

**Lemma 2.1.** **[COMPUTED]** The $\mathbb{Z}[\sqrt2]$-span $\mathcal O$ of the binary octahedral group $2O$ (48 units of reduced norm 1, among them $(1+i)/\sqrt2$ and $(1+i+j+k)/2$) is a maximal order: the $\mathbb Z$-discriminant of $\operatorname{Tr}_{F/\mathbb Q}\circ\operatorname{trd}$ on $\mathcal O$ is $8^4$. Its mass is $|\zeta_F(-1)|/2=1/24=1/|2O/\pm1|$, so $B$ has class number 1. $\mathcal O$ has 144 elements of reduced norm $2+\sqrt2$ (three left ideals over $\mathfrak p$).

**Construction.** Points of $\mathbb P^1(O_F/\mathfrak p^k)$ are the cyclic left ideals $\mathcal O\beta$ of norm $\mathfrak p^k$ ($1,3,6,12,24,48,96$ for $k=0,\dots,6$). Forms of weight $[2,4]$ are functions $f$ on them with values in the pure quaternions $V$, with $f(\mathcal O\beta g^{-1})=\rho(g)f(\mathcal O\beta)$ for $g\in2O$, $\rho(g)v=\overline{\operatorname{nrd}g}\cdot g\,v\,\bar g$ (the bar on $\operatorname{nrd}$ is the Galois conjugation of $F$): this is $\operatorname{Sym}^2$ at one real place and $\det$ at the other, and the centre acts trivially on units. For a prime $\mathfrak q\nmid\mathfrak p$ with totally positive generator $\pi_{\mathfrak q}$, $T_{\mathfrak q}f(\mathcal O\beta)=\sum_g\rho(g)f(\mathcal O\beta g+\mathcal O\pi_{\mathfrak p}^k)$ over the $N\mathfrak q+1$ right classes of $g\in\mathcal O$ with $\operatorname{nrd}g=\pi_{\mathfrak q}$.

**Proposition 2.2.** **[COMPUTED]** The space of weight-$[2,4]$ forms has dimension $0,0,0,1,3$ over $F$ at the levels $\mathfrak p^0,\dots,\mathfrak p^4$. At $\mathfrak p^3$ the one eigenform $f$ has eigenvalues in $F$; $T_{3+\sqrt2}$ has characteristic polynomial (over $\mathbb Q$) $x^2+16x-448$, with roots $-8\pm16\sqrt2$.

**Theorem 2.3.** **[COMPUTED]** For every split $p\le199$ and both primes $\mathfrak q,\mathfrak q'$ above $p$, the characteristic polynomial of $T_{\mathfrak q}$ on the space at $\mathfrak p^3$ is $(x-a)(x-a')$ with $\{a,a'\}=u\pm v\sqrt2$ the pair of the 1SF Euler factor at $p$ (40 of 40; the operators preserve the space at all 40):

| $p$ | $(u,v)$ | $p$ | $(u,v)$ | $p$ | $(u,v)$ | $p$ | $(u,v)$ |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 7 | $(-8,16)$ | 47 | $(80,96)$ | 97 | $(-1086,352)$ | 151 | $(-1048,1264)$ |
| 17 | $(-46,32)$ | 71 | $(-328,304)$ | 103 | $(-104,496)$ | 167 | $(1112,1456)$ |
| 23 | $(104,16)$ | 73 | $(442,64)$ | 113 | $(722,896)$ | 191 | $(3648,64)$ |
| 31 | $(-32,128)$ | 79 | $(-976,32)$ | 127 | $(1152,1088)$ | 193 | $(-286,1056)$ |
| 41 | $(186,64)$ | 89 | $(-22,704)$ | 137 | $(346,1664)$ | 199 | $(-1224,496)$ |

**Theorem 2.4** (inert test). **[COMPUTED]** The eigenvalues of $f$ at the inert primes, $a(3),a(5),a(11),a(13),a(19),a(29)=-6,10,330,442,8474,-37990$; the trace of $\mathrm{Frob}_{p^2}$ on the fibre equals $2a(p)$ at all six, signs included. Further values from the traces: $a(37)=-23606$, $a(43)=28810$, $a(53)=-91478$, $a(59)=-205910$, $a(61)=411994$, $a(67)=-205958$.

**Corollary 2.5.** **[COMPUTED]** $H^3$ of the 1SF fibre at $\gamma^2=2$ is $\operatorname{Ind}_F^{\mathbb Q}\rho_f$, with $\rho_f$ the Galois representation of the Hilbert eigenform $f$ of weight $[2,4]$ (for one ordering of the real places), level $\mathfrak p^3$ and Hecke field $F$. The two pieces carry the Hodge types $(3,0)+(0,3)$ and $(2,1)+(1,2)$ (Hodge numbers $1,1,1,1$). A proof of the identity for all primes (a Faltings–Serre or Livné argument over $F$) is not given here.

## 3 The $L$-function

**Proposition 3.1.** **[COMPUTED]** $L(M,s)=L(\operatorname{Ind}\rho_f,s)$ has degree 4, conductor $512=d_F^2\cdot N\mathfrak p^3$, gamma factor $\Gamma_{\mathbb C}(s)\Gamma_{\mathbb C}(s-1)$ and Euler factor 1 at 2; the functional equation $s\mapsto4-s$ holds to 20 digits (1600 coefficients) with root number $+1$. The only critical value is the central one:
$$L(M,2)=0.6856025927923213252\ldots,\qquad L(M,3)=0.9452527043774211310\ldots,\qquad L(M,1)=0.$$

**Remark 3.2.** **[COMPUTED]** At 19 digits, $L(M,2)/\pi^k$ and $L(M,3)/\pi^k$ ($k=0,\dots,4$, coefficients in $F$) satisfy no relation with the free number $g_1=-0.21829428604669833419\ldots$ of the second-self-force threefold at the same point, with its named partner $g_0$, or with $J(\sqrt2)$ [EP]; the least height found is 928 with residual $5\cdot10^{-13}$, inside the range of random controls (1500 to 6000). The second-self-force fibre at $\gamma^2=2$ is a different motive ($g\otimes h$, conductor 4096 [AJ]).

## 4 Where the induced fibres sit

**Proposition 4.1.** **[COMPUTED]** On the $\gamma^2$-line the anharmonic group generated by $\gamma^2\mapsto1-\gamma^2$ (the involution $x\mapsto ix$ of the 1SF family) and $\gamma^2\mapsto\gamma^2/(\gamma^2-1)$ (the duality of the second-self-force threefold) has the order-two fixed points $\tfrac12,2,-1$ besides $0,1,\infty$. The 1SF fibre is induced from a quadratic field at each of them: at $2$ and $-1$ (the same $w$) from $\mathbb Q(\sqrt2)$ (§2); at $\tfrac12$ ($w=-1$) from $\mathbb Q(i)$, the trace vanishing at all 40 primes $p\equiv3\pmod4$ below 400 and the Euler factor splitting over $\mathbb Q(i)$ at all 37 primes $p\equiv1\pmod4$. In both cases the field is $\mathbb Q(z)$, $z=x^2$. At $\gamma^2=3$ ($\mathbb Q(z)=\mathbb Q(\sqrt6)$) and $\gamma^2=5$ ($\mathbb Q(\sqrt5)$) the split Euler factors break over $\mathbb Q(z)$ at only 1 of 26 and 2 of 28 primes: induction is a property of the fixed points, not of the field of $z$.

**Remark 4.1a.** **[COMPUTED]** In the doubled rapidity $\sigma_2=2\gamma^2-1$ the points of Proposition 4.1 lie over the special points of $X_0(6)^+$: $\gamma^2=1,0$ (the conifold) over the $W_2$ point $\sigma_2^2=1$, $\gamma^2=\tfrac12$ over the $W_3$ point $\sigma_2^2=0$, and $\gamma^2=2,-1$ over the $W_6$ point $\sigma_2^2=9$, since $w=x^4$ is the coordinate $x^2$ of the conservative second-self-force map at $\sigma_2$ ([X6] Remark I.2.13; `pm5_full:onesf`).

**Remark 4.2.** At $\gamma^2=\tfrac12$ the two-dimensional piece over $\mathbb Q(i)$ has Hodge–Tate weights $\{0,3\}$ and $\{1,2\}$ at the two embeddings; cuspidal cohomology of $\mathrm{GL}_2$ over an imaginary quadratic field with such non-parallel weights is expected to vanish outside base change, so this fibre is not expected to come from a Bianchi form.

**Remark 4.3** (the fold at $w=-1$). The fibres $w=1$ and $w=-1$ are the fixed points of the involution $w\mapsto1/w$ of the family, whose period is the Hadamard square ${}_4F_3(\tfrac12,\tfrac12,\tfrac12,\tfrac12;1,1,1;w)$ of the Legendre family. Two of the four Frobenius periods survive the fold at each point [FL, Remark 7.6]. At $w=1$ both are critical values of $8.4.\text{a.a}$. At $w=-1$ neither is named by a weight-4 newform of level dividing 256 [FL], nor by the fibre itself: **[COMPUTED]** (`r5_epl:cy3m`, 180 digits) with $g_j$ the coefficient of $\varepsilon^j$ in $\sum_n\bigl((\tfrac12+\varepsilon)_n/(1+\varepsilon)_n\bigr)^4(-1)^n$, the values $L(M,2)$, $L(M,3)$, $L(M,4)$, $L'(M,2)$ of the fibre $M$ (conductor 512, root number $+1$, $s=2$ the only critical point) lie in no $\mathbb Q$-span of $g_0,g_1,g_0\log2,g_1\log2$ times $\pi^{-1},\dots,\pi^3$, nor of $g_0^2,g_0g_1,g_1^2$ times $\pi^{-3},\dots,\pi^3$, below height $10^8$. **[COMPUTED]** (`r5_epl:cy3q`) The two-dimensional piece over $\mathbb Q(i)$ has no complex multiplication: its trace is nonzero at all 59 primes $p\equiv1\pmod4$ below 700, where a piece induced from a quadratic extension of $\mathbb Q(i)$ would vanish at about half; and $g_0$, $g_1$ lie in no $\mathbb Q(\sqrt2)$-span of the products $\Gamma(\tfrac18)^a\Gamma(\tfrac14)^{2c}\pi^m$ ($a+2c=2,4,6$, $-4\le m\le-1$; 720 digits, height $10^8$) and satisfy no multiplicative relation with $\pi$, $2$, $3$, $1+\sqrt2$, $\Gamma(\tfrac18)$, $\Gamma(\tfrac14)$. So the survivors at $w=-1$ are free of every span tried, the critical value of the fibre included.

## 5 What is open

**Question 5.1.** **[OPEN]** A proof of Corollary 2.5 at all primes.

**Question 5.2.** **[OPEN]** The reason for Proposition 4.1: whether the lift of the anharmonic involution to the fibre at its fixed point is the extra symmetry that induces the motive.

**Question 5.3.** **[OPEN]** $L(M,2)$ against the periods of the fibre and against $g_1$, $J(\sqrt2)$ at a precision beyond 19 digits (about $10^5$ Euler factors).

**Question 5.4.** **[OPEN]** Whether the boundary constants of the first-self-force dissipative observables of the complete 5PM impulse (arXiv:2612.21281, which contains this threefold), lie at its special points in the span of $1$ and $L(8.4.\text{a.a},j)/\pi^j$, $j=1,2,3$, as the two survivors at the conifold do ([FL] Remark 7.6); the published data make this a computation.

**Question 5.5.** **[OPEN]** A version of the free-number rule of [FN] for fibres that are not modular: whether a single-valued period map names a half of the two survivors at $w=-1$ (Remark 4.3).

## Appendix A. Reproduction

| claim | status | check | time |
|:--|:--|:--|:--|
| Lemma 2.1, Prop. 2.2, Thm. 2.3 (primes over 7, 17, 23), Thm. 2.4 (3, 5, 11, 13) | computed | `r6` | 2 min |
| Thm. 2.3 (all 40), inert eigenvalues to 29 | computed | `r6:brandt` | 9 min |
| Thm. 2.4 (inert $p<75$) | computed | `r6:inert` | 1 min |
| Prop. 4.1 | computed | `r6:s3` | 1 min |
| Rem. 4.3 | computed | `r5_epl:cy3`, `r5_epl:cy3m`, `r5_epl:cy3q` | 3 min, 1 min, 3 min |
| Prop. 3.1 | computed | `r6:lfun` | 3 min |
| Rem. 3.2 | computed | VAULT V150 part 3 | — |

## References

[1SF] arXiv:2312.11371 (the 5PM first-self-force threefold and its Picard–Fuchs operator).

[GC] The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$, companion preprint (`preprint/gravity_core.md`), Draft, 26 December 2026.

[EP] One free number per odd Fricke point: the period of $\tau E_4\,d\tau$ at CM points, companion note (`preprint/eisenstein_period.md`), Draft, 28 December 2026.

[AJ] SKELETON block A62 (σ2.10z–σ2.11e) and VAULT V145, V147, V148 of the corpus: the second-self-force fibre at $\gamma^2=2$ as $g\otimes h$, the 1SF fibre over the static point as $8.4.a.a$, the split Euler factors at $\gamma^2=2$.

[FN] Which Eichler data at a CM point are free: the Atkin–Lehner fold and the single-valued side, companion note (`preprint/free_numbers.md`), Draft, 1 January 2027.

[FL] The fold law: how many numbers an Eichler integral carries at a special point of $X_0(N)$, companion note (`preprint/fold_law.md`).

[JL] H. Jacquet, R. P. Langlands, *Automorphic forms on GL(2)*, Lecture Notes in Math. 114, Springer (1970).

[CS] C. Consani, J. Scholten, *Arithmetic on a quintic threefold*, Internat. J. Math. 12 (2001): a Calabi–Yau threefold over $\mathbb Q$ whose $H^3$ is induced from a Hilbert form of weight $[2,4]$ over $\mathbb Q(\sqrt5)$ (as recalled).

[DV] L. Dembélé, J. Voight, *Explicit methods for Hilbert modular forms*, in *Elliptic curves, Hilbert modular forms and Galois deformations*, Birkhäuser (2013): Hilbert forms through definite quaternion algebras (as recalled).

[PARI] The PARI Group, PARI/GP (`hgminit`, `hgmeulerfactor`, `qfminim`, `lfuncreate`).

[X6] *One elliptic pencil over $X_0(6)$*, companion note (`preprint/x06_pencil.md`).
