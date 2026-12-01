\\ BOD.51 helpers: Kronecker limit formula for genus characters (the Weber table of the walls)
redforms(D) = { my(L = List()); for (a = 1, sqrtint(abs(D)\3), for (b = -a + 1, a, my(n = b^2 - D); if (n % (4*a) == 0, my(c = n/(4*a)); if (c >= a && gcd([a, b, c]) == 1 && !(a == c && b < 0), listput(L, [a, b, c]))))); Vec(L); }
wD(d) = if (d == -3, 6, d == -4, 4, 2);
chiform(d1, f) = { my(a = f[1], b = f[2], c = f[3]); foreach([a, c, a + b + c, a - b + c, 4*a + 2*b + c, 4*a - 2*b + c, a + 2*b + 4*c], m, if (gcd(m, d1) == 1, return(kronecker(d1, m)))); error("no m"); }
Sp(D, d1) = { my(F = redforms(D)); sum(j = 1, #F, my(f = F[j], tau = (-f[2] + sqrt(D))/(2*f[1]), y = imag(tau)); chiform(d1, f) * log(y^(1/4) * abs(eta(tau, 1)))); }
epslog(d1) = log(abs(quadunit(d1)*1.));
