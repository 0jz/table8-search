\\ Self-test for t8.gp: each family must find a planted solution after the
\\ constant term is changed, and a rank-0 curve must give all its torsion points.
read("t8.gp");

bad = 0;
has(fam, c, k, s) =
{
  my(res = curve(fam, c, 8, k), ok = setsearch(Set(res[3]), s));
  print(if (ok, "ok   ", "FAIL "), "fam ", fam, " c=", c, " k=", k, " wants ", s,
        "  rank ", res[1], "-", res[2], " found ", res[3]);
  if (!ok, bad++);
}

has(1,  1, 3,   [-3,1,5]);
has(11, 5, 3,   [-3,1,5]);
has(2,  3, 32,  [-4,2,3]);
has(3,  2, 216, [-5,2,7]);

\\ fam 3, c=0, k=-1: Z^2 = X^3 + 1 has rank 0 and torsion Z/6.
{
  my(res = curve(3, 0, 8, -1), want = Set([[1,0,0],[0,0,1],[0,0,-1],[-2,0,3],[-2,0,-3]]));
  if (Set(res[3]) == want, print("ok   rank-0 torsion points ", want),
    print("FAIL rank-0 torsion: got ", res[3]); bad++);
}

\\ Exercise the analytic-rank fallback on curves ellrank leaves at rank 0-2.
run(3, 11, 13, 8, 6, 2);
run(2, 48, 48, 8, 2, 1);

print(if (bad, "T8TEST FAILED: ", "T8TEST OK: "), bad, " failures");
