(* Executed with a local Wolfram Language kernel. *)
Clear[u,k,ell,s,th,c1,c2,ff,qq];
scoord=Log[(u+k)/(2 k)]/ell;
lhs=D[(u^2-k^2) D[ff[scoord],u],u];
rhs=((u-k)/(u+k) ff''[scoord]+ell ff'[scoord])/ell^2;
coord=FullSimplify[lhs-rhs,Assumptions->0<k<u<1 && ell>0];
ent=FullSimplify[-2 Pi D[th^5(c1 Log[th]+c2 Log[th]^2),th],Assumptions->th>0];
entres=FullSimplify[ent+2 Pi th^4((5c1+2c2)Log[th]+5c2 Log[th]^2+c1),Assumptions->th>0];
c1recovery=FullSimplify[-(-2 Pi (5c1+2c2))/(10 Pi)-(2/5)c2-c1];
delayed=-16(3/5)^2(1/5)^2;
{coord,ent,entres,c1recovery,delayed,N[delayed,12]}
{$Version,$VersionNumber,$ReleaseNumber}
