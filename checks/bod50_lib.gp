Dd = [1, 2, 3, 6, 7, 14, 21, 42];
etav(tau) = vector(8, j, log(abs(eta(Dd[j]*tau, 1))));
rels(X, dig) =
{
  my(n = #X, C = 10^dig, M = matrix(n + 1, n), B, out = List());
  for (i = 1, n, M[i, i] = 1; M[n + 1, i] = round(C*X[i]));
  B = M * qflll(M);
  for (j = 1, n, if (abs(B[n + 1, j]) < 100, my(v = B[1..n, j]); if (abs(X*v) < 10^(-dig + 3), listput(out, v))));
  if (#out, Mat(Vec(out)), matrix(n, 0));
}
aquant(Rel, row, zrows) =
{
  my(Z, K, R2, Ru, Y, S, cs, den, c0, smp = 0);
  if (#Rel == 0, return([0, 0, 0]));
  Z = matrix(#zrows, #Rel, i, j, Rel[zrows[i], j]);
  K = matkerint(Z);
  if (#K == 0, return([0, 0, 0]));
  R2 = Rel * K; Ru = R2[1..7, ];
  if (matrank(Ru) == 0, return([0, 0, 0]));
  Y = matkerint(Ru~);
  S = if (#Y == 0, matid(7), matkerint(Y~));
  cs = vector(#S, j, my(lam = matinverseimage(Ru, S[, j])); -(R2[row, ] * lam));
  if (#select(c -> c != 0, cs) == 0, return([#S, 0, 0]));
  den = lcm(apply(denominator, cs)); c0 = gcd(apply(c -> c*den, cs)) / den;
  for (j = 1, #S, if (cs[j] != 0, smp = [S[, j]~, cs[j]]; break));
  [#S, c0, smp];
}

\\ 3-isogeny descent helpers (curve C with a rational 3-torsion point T)
Fx(C, Q) = C.a1*Q[2] - (3*Q[1]^2 + 2*C.a2*Q[1] + C.a4);
Fy(C, Q) = 2*Q[2] + C.a1*Q[1] + C.a3;
onnode(C, Q, p) = (Fx(C, Q) % p == 0) && (Fy(C, Q) % p == 0);
tamat(EL, p) = my(nf = EL.nf, d = idealprimedec(nf, p)); vector(#d, j, elllocalred(EL, d[j])[4]);
islcube(bnf, pr, u) = my(c = nfalgtobasis(bnf, u), dd = denominator(c)); nfislocalpower(bnf, pr, c*dd^3, 3);

\\ Bloch group of an imaginary quadratic field from the S-unit equation z + (1 - z) = 1 (BOD.50)
BWc(x) = imag(polylog(2, x)) + arg(1 - x)*log(abs(x));
blochS(Kp, plist, B) =
{ my(K = bnfinit(Kp, 1), S = concat(apply(p -> idealprimedec(K, p), plist)), n, aut, sig, U, g, ng, seen = Map(), reps = List(), dK = nfdisc(Kp), V, sq, res = List());
  n = #S; aut = select(a -> a != variable(Kp), nfgaloisconj(K))[1];
  sig = vector(n, i, my(Pc = nfgaloisapply(K, aut, S[i]), h = idealhnf(K, Pc)); select(j -> idealhnf(K, S[j]) == h, [1..n])[1]);
  U = bnfunits(K, S); g = apply(x -> Mod(nfbasistoalg(K, nffactorback(K, x)), Kp), U[1]); ng = #g - 1;
  sq = Mod(variable(Kp), Kp); \\ the generator
  my(cj = (z -> Mod(subst(lift(z), variable(Kp), -variable(Kp) - polcoef(Kp, 1)), Kp)));
  my(orb = (z -> my(o = [z, 1 - z, 1/z, 1/(1 - z), z/(z - 1), (z - 1)/z]); concat(o, apply(cj, o))));
  my(smooth = (q -> my(a = abs(numerator(q)), b = denominator(q)); foreach(plist, p, a /= p^valuation(a, p); b /= p^valuation(b, p)); a == 1 && b == 1));
  forvec(e = vector(ng, i, [-B, B]), my(z0 = prod(i = 1, ng, g[i]^e[i]));
    for (sgn = 0, 1, my(z = (-1)^sgn * z0);
      if (z != 1 && z != 0 && smooth(norm(1 - z)),
        my(o = orb(z), ks = apply(x -> Str(lift(x)), o), k = vecsort(ks)[1]);
        if (!mapisdefined(seen, k), mapput(seen, k, 1); listput(reps, o[select(x -> x == k, ks, 1)[1]])))));
  reps = Vec(reps);
  my(rt = polroots(Kp), r0 = if (imag(rt[1]) > 0, rt[1], rt[2]));
  my(emb = (z -> subst(lift(z), variable(Kp), r0)));
  my(val = (z -> vector(n, i, nfeltval(K, z, S[i]))));
  my(wedge = (z -> my(a = val(z), b = val(1 - z), W = matrix(n, n, i, j, a[i]*b[j] - a[j]*b[i]), O); O = W - matrix(n, n, i, j, W[sig[i], sig[j]]); concat(vector(n - 1, i, vector(n - i, j, O[i, i + j])))~));
  my(N = #reps, Wm = matrix(n*(n - 1)/2, N, i, j, wedge(reps[j])[i]), Dv = vector(N, j, 2*BWc(emb(reps[j]))), Ker = matkerint(Wm));
  V = abs(dK)^(3/2) * zeta(2) * lfun(lfuncreate(dK), 2) / (4*Pi^2);
  my(nonreal = #select(z -> imag(emb(z)) != 0, reps));
  for (k = 1, #Ker, my(s = sum(j = 1, N, Ker[j, k]*Dv[j])); if (abs(s) > 10^-80, my(r = bestappr(s/V, 10^12)); listput(res, [r, abs(s - r*V) < 10^-80, #select(x -> x, Ker[, k]~)])));
  [N, nonreal, matrank(Wm), #Ker, Vec(res), V];
}
