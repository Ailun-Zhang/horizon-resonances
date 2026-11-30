(* Wolfram Language inputs of the main calculation. *)
ClearAll["Global`*"];
$Assumptions=Element[{b,r,z},Reals];
vol=r^3-r z^2+b z^3;
vars={r,z};
met=Table[D[-Log[8 vol],vars[[i]],vars[[j]]]/4,{i,2},{j,2}];
{met/.{r->1,z->0},Table[D[vol,vars[[i]],vars[[j]],vars[[k]]]/8,{i,2},{j,2},{k,2}]}
(* Output: g=diag(3/4,1/2), C111=3/4, C112=0, C122=-1/4, C222=3b/4. *)
pt={r->1,z->0}; gp=met/.pt; gip=Inverse[gp];
kp=Table[I D[vol,vars[[i]]]/(2 vol),{i,2}]/.pt;
dten=Table[D[vol,vars[[i]],vars[[j]],vars[[k]]],{i,2},{j,2},{k,2}]; cp=dten/8;
gam=Table[Sum[gip[[a,l]](-I/2 D[met[[j,l]],vars[[i]]]/.pt),{l,2}],{a,2},{i,2},{j,2}];
dc=Table[2 kp[[i]]cp[[j,k,l]]-Sum[gam[[m,i,j]]cp[[m,k,l]]+gam[[m,i,k]]cp[[j,m,l]]+gam[[m,i,l]]cp[[j,k,m]],{m,2}],{i,2},{j,2},{k,2},{l,2}];
{gam,FullSimplify[dc]}
(* Output: only dc[[2,2,2,2]]=I(4-27b^2)/8 is nonzero. *)
Clear[t,kk,aa,bb,h]; ff={t,1}; ww=gip.ff; kk=(4t^2-3)/(3t); brule=b->(8t^2-3)/(9t);
nn=Table[2gp[[i,j]]kk^2/4+2ff[[i]]ff[[j]]+2Sum[cp[[i,k,l]]cp[[j,m,n]]gip[[k,m]]ww[[l]]ww[[n]],{k,2},{l,2},{m,2},{n,2}],{i,2},{j,2}]/.brule//Simplify;
mm0=Table[2kk Sum[cp[[i,j,k]]ww[[k]],{k,2}],{i,2},{j,2}]/.brule//Simplify;
delta=Factor[(4-27b^2)/2/.brule]; vv=Factor[kk^2/4+ff.ww];
{nn,mm0,delta,vv}
Clear[aa,cc,ss,hh];
matA=2+16aa(1+aa)/3; dd=2(3+2aa+14aa^2)/3; ee=4aa(1+7aa)/3; beta=-12aa(1+2aa);
off=-8Sqrt[2]aa Sqrt[(1+aa)(1-2aa)]/3;
tt={{matA,off,0},{off,dd+ee+beta cc,-beta ss},{0,-beta ss,dd-ee-beta cc}};
reduceCircle[expr_]:=Factor[PolynomialRemainder[Expand[expr],ss^2+cc^2-1,ss]];
poly=reduceCircle[Det[hh IdentityMatrix[3]-tt]];
{Collect[poly,hh,Factor],Factor[poly/.hh->2],Factor[-poly/.{hh->0,cc->1}],Factor[-poly/.{hh->0,cc->-1}],Reduce[-1<aa<1/2&&3+10aa+22aa^2+48aa^3+48aa^4<=0,aa,Reals]}
(* Outputs: P(2)=768 aa^3(1+aa)(1+2aa)(1+2aa(1-cc)); determinant endpoints in report; Reduce=False. *)
{Factor[Det[met]],FullSimplify[Factor[Det[met]]==(3r^2-9b r z+z^2)/(8 vol^2)],FullSimplify[{r,z}.met.{r,z}]}
(* Output: determinant identity True, radial norm 3/4. *)
