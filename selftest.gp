\\ Self-test for range.gp: planted solutions, then a brute-force cross-check
\\ over |x| <= 10 for every constant k in [-40, 40].
read("range.gp");

bad = 0;
want(name, ok) = if (!ok, print("FAIL ", name); bad++, print("ok   ", name));

want("e1 k=3 finds [-3,1,5]",   setsearch(Set(e1(-3,3)),   [-3,1,5]));
want("e2 k=32 finds [-4,2,3]",  setsearch(Set(e2(-4,32)),  [-4,2,3]));
want("e3 k=216 finds [-5,2,7]", setsearch(Set(e3(-5,216)), [-5,2,7]));

b1(x,k) =
{
  my(n = abs(x^3+k), L = List());
  for (y = 1, sqrtint(n), for (z = 0, sqrtint(n+1) + 1,
    if (ev1(x,y,z,k) == 0, listput(L,[x,y,z]))));
  Vec(Set(L));
}
b2(x,k) =
{
  my(R = x^2 - 4*x^3 - 4*k, s, L = List());
  if (R < 0, return([]));
  s = sqrtint(R);
  for (y = -s - abs(x), s + abs(x), if (y, for (z = 0, s,
    if (ev2(x,y,z,k) == 0, listput(L,[x,y,z])))));
  Vec(Set(L));
}
b3(x,k) =
{
  my(n = abs(x^3+k), L = List());
  for (y = 0, sqrtint(2*n) + 1, for (z = -n, n,
    if (ev3(x,y,z,k) == 0, listput(L,[x,y,z]))));
  Vec(Set(L));
}

nsol = 0;
{
for (k = -40, 40, for (x = -10, 10,
  if (x^3 + k == 0, next);                 \\ degenerate for all three equations
  my(A, B);
  A = Set(e1(x,k)); B = Set(b1(x,k)); nsol += #B;
  if (A != B, print("FAIL Eq1 k=",k," x=",x," fast=",A," brute=",B); bad++);
  A = Set(e2(x,k)); B = Set(b2(x,k)); nsol += #B;
  if (A != B, print("FAIL Eq2 k=",k," x=",x," fast=",A," brute=",B); bad++);
  if (x, A = Set(e3(x,k)); B = Set(b3(x,k)); nsol += #B;
    if (A != B, print("FAIL Eq3 k=",k," x=",x," fast=",A," brute=",B); bad++))));
}
print("brute-force cross-check compared ", nsol, " solutions");

\\ r13 must agree with r1 + r3 on a range.
want("r13 == r1 + r3 on [-300,300], k=3", r13(-300,300,3) == r1(-300,300,3) + r3(-300,300,3));

print(if (bad, "SELFTEST FAILED: ", "SELFTEST OK: "), bad, " failures");
