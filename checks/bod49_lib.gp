\\ optimal curves from the period lattices of rational newforms (no database)
Phi(an, tau) =
{
  my(q = exp(2*Pi*I*tau), s = 0., qn = 1.);
  for (n = 1, #an, qn *= q; s += an[n]/n*qn);
  s;
}

pervals(an, N, cs) =
{
  my(V = List());
  foreach(cs, c,
    for (d = 1, c - 1,
      if (gcd(c, d) == 1,
        my(a = lift(Mod(d, c)^-1), b = (a*d - 1)/c);
        listput(V, Phi(an, (a + I)/c) - Phi(an, (-d + I)/c)))));
  Vec(V);
}

latbasis(V) =
{
  my(W, w1, w2, M, co, den, R, Hm);
  W = select(v -> abs(v) > 1e-20, V);
  W = vecsort(W, x -> abs(x));
  w1 = W[1]; w2 = 0;
  for (j = 2, #W, if (abs(imag(W[j]/w1)) > 1e-8, w2 = W[j]; break));
  if (w2 == 0, error("degenerate lattice"));
  M = [real(w1), real(w2); imag(w1), imag(w2)];
  co = vector(#W, j, my(st = matsolve(M, [real(W[j]), imag(W[j])]~)); [bestappr(st[1], 10^4), bestappr(st[2], 10^4)]);
  for (j = 1, #W, if (abs(co[j][1]*w1 + co[j][2]*w2 - W[j]) > 1e-15, error("value not in the lattice")));
  den = lcm(concat(vector(#W, j, denominator(co[j][1])), vector(#W, j, denominator(co[j][2]))));
  R = matrix(2, #W, i, j, co[j][i]*den);
  Hm = mathnf(R);
  [(Hm[1,1]*w1 + Hm[2,1]*w2)/den, (Hm[1,2]*w1 + Hm[2,2]*w2)/den];
}

curvefromlat(L) =
{
  my(w1 = L[1], w2 = L[2], g2, g3, c4, c6);
  if (imag(w1/w2) < 0, my(tt = w1); w1 = w2; w2 = tt);
  g2 = elleisnum([w1, w2], 4, 1); g3 = elleisnum([w1, w2], 6, 1);
  c4 = bestappr(real(12*g2), 10^8); c6 = bestappr(real(216*g3), 10^8);
  ellinit(ellminimalmodel(ellinit([0, 0, 0, -c4/48, -c6/864])));
}

mdeg(E) = my(m = ellmoddegree(E)); if (type(m) == "t_VEC", m[1], m);

\\ all rational newforms of level N -> list of [optimal curve, a_n vector]
ratcurves(N) =
{
  my(mf = mfinit([N, 2], 0), B, Fl, out = List(), M = 12*N + 500);
  if (mfdim(mf) == 0, return([]));
  B = mfeigenbasis(mf); Fl = mffields(mf);
  for (j = 1, #B,
    if (poldegree(Fl[j]) == 1,
      my(an = mfcoefs(B[j], M)[2..M+1], E0, cl, degs, j0, Eo, ok);
      an = apply(v -> if (type(v) == "t_POLMOD", lift(v), v), an);
      an = apply(v -> if (type(v) == "t_POL", polcoef(v, 0), v), an);
      E0 = curvefromlat(latbasis(pervals(an, N, [N])));
      my(wc = ellweilcurve(E0), vE = wc[1], vS = wc[2], j0 = 0);
      for (k = 1, #vS, if (vS[k] == [1, 1], j0 = k));
      if (j0 == 0, error("no strong Weil curve found"));
      Eo = ellinit(vE[j0]); degs = vS;
      ok = (ellglobalred(Eo)[1] == N) && (vector(40, k, ellap(Eo, prime(k)) - an[prime(k)]) == vector(40, k, 0));
      listput(out, [Eo, an, ok, degs])));
  Vec(out);
}

\\ channel L-functions of E over K twisted by class-group characters (BOD.31, BOD.47)
cls(K, id) = bnfisprincipal(K, id, 0)[1];
chiv(K, k, id) = exp(2*Pi*I*k*cls(K, id)/4);
locpol(E, K, D, k, p) =
{
  my(kr = kronecker(D, p), a = ellap(E, p), bad = (ellglobalred(E)[1] % p == 0), d, c, cb);
  if (kr == 1,
    d = idealprimedec(K, p); c = chiv(K, k, d[1]); cb = chiv(K, k, d[2]);
    if (bad, return ((1 - a*c*'X)*(1 - a*cb*'X)), return ((1 - a*c*'X + p*c^2*'X^2)*(1 - a*cb*'X + p*cb^2*'X^2))));
  if (kr == -1, if (bad, return (1 - a^2*'X^2), return ((1 - a*'X + p*'X^2)*(1 + a*'X + p*'X^2))));
  c = chiv(K, k, idealprimedec(K, p)[1]);
  if (bad, return (1 - a*c*'X), return (1 - a*c*'X + p*c^2*'X^2));
}
mkL(E, K, D, k, cond) =
{
  my(nb = lfuncost(lfuncreate([n -> 0, 0, [0,0,1,1], 2, cond, 1]), [1, 0, 0])[1] + 10, an, best = [0, 1e9], L, fe);
  an = real(direuler(p = 2, nb, 1/subst(locpol(E, K, D, k, p), 'X, X)));
  foreach([1, -1], rn, L = lfuncreate([an, 0, [0,0,1,1], 2, cond, rn]); fe = lfuncheckfeq(L); if (fe < best[2], best = [rn, fe]));
  [lfun(lfuncreate([an, 0, [0,0,1,1], 2, cond, best[1]]), 1), best, nb];
}

\\ 2-isogeny descent over a number field nf (class number 1) for E: y^2 = x(x^2 + a x + b), E': Y^2 = X(X^2 - 2a X + (a^2 - 4b))
islsq(nf, pr, t) = if (t == 0, 0, my(c = nfalgtobasis(nf, t), dd = denominator(c)); nfislocalpower(nf, pr, c*dd^2, 2));
inspan(nf, pr, Bs, g) =
{
  my(n = #Bs);
  forvec(e = vector(n, i, [0, 1]), my(t = g * prod(i = 1, n, Bs[i]^e[i])); if (islsq(nf, pr, t), return(1)));
  0;
}
\\ local image of the connecting map for the curve Y^2 = X(X^2 + A X + B) at pr: classes of X over local points
locimage(nf, pr, A, B, tors, cands, cap) =
{
  my(Bs = List());
  foreach(tors, X, if (X != 0 && !inspan(nf, pr, Vec(Bs), X), listput(Bs, X)));
  foreach(cands, X,
    if (2^#Bs >= cap, break);
    my(val = X*(X^2 + A*X + B));
    if (val != 0 && islsq(nf, pr, val) && !inspan(nf, pr, Vec(Bs), X), listput(Bs, X)));
  Vec(Bs);
}
\\ F(S,2) generators for class number 1: torsion unit, fundamental units, S-units
fs2gens(bnf, S) = concat(concat([bnf.tu[2]], bnf.fu), bnfsunit(bnf, S)[1]);
\\ Selmer group: elements of F(S,2) lying in every local image
selmer(bnf, S, gens, imgs) =
{
  my(n = #gens, out = List());
  forvec(e = vector(n, i, [0, 1]),
    my(d = prod(i = 1, n, gens[i]^e[i]), ok = 1);
    for (j = 1, #S, if (!inspan(bnf, S[j], imgs[j], d), ok = 0; break));
    if (ok, listput(out, e)));
  Vec(out);
}

\\ helpers for the census
inlat(E, z) = my(l = E.omega, M = matsolve([real(l[1]), real(l[2]); imag(l[1]), imag(l[2])], [real(z), imag(z)]~)); vecmax(abs(M - round(M)));
ordz(E, z) = my(o = 0); for (k = 1, 96, if (inlat(E, k*z) < 1e-30, o = k; break)); o;
tam(EL) = my(nf = EL.nf, N = ellglobalred(EL)[1], fa = idealfactor(nf, N)); prod(j = 1, #fa~, elllocalred(EL, fa[j, 1])[4]);
pd(EL) = ellbsd(EL) * elltors(EL)[1]^2 / tam(EL);
