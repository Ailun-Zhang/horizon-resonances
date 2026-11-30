Print[Module[{t, c, h, f, w, assume, eq, der, ar, br, r, checks},
 h = c (c + 1);
 f = pp[t];
 w = t pp'[t];
 assume = t > 1 && 0 < c < 1/2 && Element[{t, c}, Reals];
 eq = pp''[t] -> (h pp[t] - 2 t pp'[t])/(t^2 - 1);
 der = FullSimplify[
   (D[(t^2 - 1) (f D[w,t] - D[f,t] w) + 2 f D[f,t], t] - 2 D[f,t]^2) /.
     {pp'''[t] -> ((h - 2) pp'[t] - 4 t pp''[t])/(t^2 - 1), eq} //. eq,
   assume];
 ar = Gamma[2 c + 1]/(2^c Gamma[c + 1]^2);
 br = Gamma[-c - 1/2]/(2^(c + 1) Sqrt[Pi] Gamma[-c]);
 r = Gamma[-c - 1/2] Gamma[c + 1]/(2^(2 c + 1) Gamma[-c] Gamma[c + 1/2]);
 checks = Table[
   With[{tt = N[10^20, 90], cc = cc0},
    With[{aa = N[ar /. c -> cc, 90], bb = N[br /. c -> cc, 90]},
       N[{cc, aa, bb/aa, ((LegendreP[cc, 0, 3, tt] - aa tt^cc) tt^(cc + 1))/bb - 1,
          bb/aa/(r /. c -> cc) - 1}, 20]]],
   {cc0, {187046454819/10^12, 236765214295/10^12, 1/8}}];
 {der, checks}
]]

Print[Module[{u, k, d, l, p, g, v, constraint, ode, s, t, eta},
 d = u^2-k^2;
 constraint = d (l'[u]^2 + g[p[u]] p'[u]^2) - 2 u l'[u] + 1 - v[p[u]] Exp[-2 l[u]];
 ode = {l''[u] -> (1 - v[p[u]] Exp[-2 l[u]] - 2 u l'[u])/d,
   p''[u] -> (Exp[-2 l[u]] v'[p[u]]/(2 g[p[u]]) - 2 u p'[u])/d
     - g'[p[u]] p'[u]^2/(2 g[p[u]])};
 eta = Sqrt[1-k^2];
 {FullSimplify[D[d constraint, u] /. ode, Element[{k, u}, Reals] && 0 < k < u < 1 && g[p[u]] > 0],
  FullSimplify[(1/eta-eta(s+t))-(1-s)-(k^2(1/eta+s)/(1+eta)-eta t), 0 < k < 1/2],
  $Version}
]]
