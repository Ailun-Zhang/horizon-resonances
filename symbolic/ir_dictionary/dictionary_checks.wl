(* Exact Wolfram Language checks. *)
Clear[bb, norm, trip, gn, nn, q, a, y, t, z];
bb[d_] := Gamma[d]/(Sqrt[Pi] Gamma[d - 1/2]);
norm[d_] := (2 d - 1) bb[d];
trip[a_, b_, c_] := FullSimplify[
  bb[a] bb[b] bb[c] Sqrt[Pi]/2 Gamma[(a+b+c-1)/2]
   Gamma[(a+b-c)/2] Gamma[(a+c-b)/2] Gamma[(b+c-a)/2]/
   (Gamma[a] Gamma[b] Gamma[c])];
normalizations = {bb[2], bb[3], norm[2], norm[3], trip[2, 2, 3],
 FullSimplify[-10 nn gn trip[2,2,3]/(nn norm[3])],
 FullSimplify[-10 nn gn trip[2,2,3]/((nn norm[2]) Sqrt[nn norm[3]]),
  Assumptions -> nn > 0]};
tIntegral = Integrate[1/(t^2+a)^4, {t,-Infinity,Infinity}, Assumptions->a>0];
yIntegral = Integrate[y^5/(y^2+a)^(7/2), {y,0,Infinity}, Assumptions->a>0];
feynmanIntegral = FullSimplify[6*(5 Pi/16)*(8/15)*
 Integrate[Sqrt[q(1-q)], {q,0,1}]];
lres = FullSimplify[D[z^2 D[z^2 Log[z],z],z]-6 z^2 Log[z], Assumptions->z>0];
{normalizations, tIntegral, yIntegral, feynmanIntegral,
 FullSimplify[bb[2]^2 bb[3] feynmanIntegral], lres}
