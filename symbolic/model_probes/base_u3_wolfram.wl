(* Independent Wolfram special-geometry Hessian and cubic check. *)
BeginPackage["BaseU3Validation`"];
ClearAll[x1,x2,x3,y1,y2,y3,al,beta];
xx={x1,x2,x3}; yy={y1,y2,y3};zz=Join[xx,yy];tt=xx+I yy;
dd=y1 y2 y3+al y3^3;
gg=Table[Cancel[-D[Log[dd],yy[[j]],yy[[k]]]/4],{j,3},{k,3}];
gInv=Simplify[Inverse[gg]];GG=ArrayFlatten[{{gg,ConstantArray[0,{3,3}]},{ConstantArray[0,{3,3}],gg}}];
kk=1/(8(1+al)^2);bb=beta;
q0=-bb kk(1+al);qq=kk {1,-(1+2al),al-1};p0=kk;pp=bb kk {1+2al,-1,-1};
ww=q0+qq.tt-p0(tt[[1]]tt[[2]]tt[[3]]+al tt[[3]]^3)+pp.{tt[[2]]tt[[3]],tt[[1]]tt[[3]],tt[[1]]tt[[2]]+3al tt[[3]]^2};
dw=Table[D[ww,xx[[j]]]+I D[dd,yy[[j]]]ww/(2dd),{j,3}];
vv=Factor[Together[ComplexExpand[ww Conjugate[ww]+Sum[gInv[[j,k]]dw[[j]]Conjugate[dw[[k]]],{j,3},{k,3}]]/(8dd)]];
pt=Thread[zz->{0,0,0,1,1,1}];v0=Factor[vv/.pt];g0=Simplify[GG/.pt];
grad=Table[Factor[D[vv,zz[[i]]]/.pt],{i,6}];
hh=Table[Factor[D[vv,zz[[i]],zz[[j]]]/.pt],{i,6},{j,6}];
hop=Simplify[Inverse[g0].hh/(2v0)];
char=Factor[CharacteristicPolynomial[hop,h]];
target=(h-2)^4(h-2(1+al)/(1-3al))(h-2(1+al)(1+5al)/(1-3al)^2);
generalResult=<|"V"->v0,"gradient"->grad,"characteristic"->char,"claimed_spectrum_residual"->Factor[char-target],"metric_determinant"->Factor[Det[gg]/.pt]|>;
detFull=Factor[Det[gg]];
ric=Table[Cancel[-D[Log[detFull],yy[[j]],yy[[k]]]/4],{j,3},{k,3}];
scalarAt=Factor[Sum[gInv[[j,k]]ric[[j,k]],{j,3},{k,3}]/.pt];
generalResult=Join[generalResult,<|"Kahler_scalar_curvature_at_unit_y"->scalarAt,"curvature_derivative_wrt_rho"->Factor[D[scalarAt,al]]|>];
Print[generalResult];
checkCubic[aa_]:=Module[{vfix,gfix,ginvfix,hfix,hp,vp,christ,cub,cov,slow,fast,con,ord,nn=6},
vfix=vv/.al->aa;gfix=GG/.al->aa;ginvfix=Inverse[gfix];hfix=hh/.al->aa;hp=hop/.al->aa;vp=v0/.al->aa;
christ=Table[Factor[Sum[ginvfix[[l,r]](D[gfix[[r,j]],zz[[k]]]+D[gfix[[r,k]],zz[[j]]]-D[gfix[[j,k]],zz[[r]]])/2,{r,nn}]/.pt],{l,nn},{j,nn},{k,nn}];
cub=Table[Factor[D[vfix,zz[[i]],zz[[j]],zz[[k]]]/.pt],{i,nn},{j,nn},{k,nn}];
cov=Table[cub[[i,j,k]]-Sum[christ[[l,j,k]]hfix[[i,l]]+christ[[l,i,j]]hfix[[l,k]]+christ[[l,i,k]]hfix[[j,l]],{l,nn}],{i,nn},{j,nn},{k,nn}];
slow=NullSpace[hp-2IdentityMatrix[nn]];fast=NullSpace[hp-6IdentityMatrix[nn]];
con=Table[Factor[Sum[w[[i]]u[[j]]v[[k]]cov[[i,j,k]],{i,nn},{j,nn},{k,nn}]/(20vp)],{w,fast},{u,slow},{v,slow}];
ord=Table[Factor[Sum[w[[i]]u[[j]]v[[k]]cub[[i,j,k]],{i,nn},{j,nn},{k,nn}]/(20vp)],{w,fast},{u,slow},{v,slow}];
<|"alpha"->aa,"h"->Eigenvalues[hp],"E1dim"->Length[slow],"E2dim"->Length[fast],"covariant_projection"->con,"ordinary_projection"->ord|>];
cubicResults=checkCubic/@{1/11,1/5};Print[cubicResults];
(* Stronger identity: every complementary-mode / two slow-mode contraction,
   for arbitrary real alpha and arbitrary real phase beta, vanishes. *)
slowG={{1,0,0,0,0,0},{0,1,1,0,0,0},{0,0,0,1,0,0},{0,0,0,0,1,1}};
normalG={{3al,1,-1,0,0,0},{0,0,0,3al,1,-1}};
metricOrthogonal=Simplify[normalG.g0.Transpose[slowG]];
christG=Table[Factor[Sum[Inverse[GG][[l,r]](D[GG[[r,j]],zz[[k]]]+D[GG[[r,k]],zz[[j]]]-D[GG[[j,k]],zz[[r]]])/2,{r,6}]/.pt],{l,6},{j,6},{k,6}];
cubG=Table[Factor[D[vv,zz[[i]],zz[[j]],zz[[k]]]/.pt],{i,6},{j,6},{k,6}];
covG=Table[cubG[[i,j,k]]-Sum[christG[[l,j,k]]hh[[i,l]]+christG[[l,i,j]]hh[[l,k]]+christG[[l,i,k]]hh[[j,l]],{l,6}],{i,6},{j,6},{k,6}];
conG=Table[Factor[Sum[w[[i]]u[[j]]v[[k]]covG[[i,j,k]],{i,6},{j,6},{k,6}]/(20v0)],{w,normalG},{u,slowG},{v,slowG}];
ordG=Table[Factor[Sum[w[[i]]u[[j]]v[[k]]cubG[[i,j,k]],{i,6},{j,6},{k,6}]/(20v0)],{w,normalG},{u,slowG},{v,slowG}];
generalCubic=<|"metric_orthogonality"->metricOrthogonal,"slow_eigenvector_residual"->Simplify[(hop-2IdentityMatrix[6]).Transpose[slowG]],"ordinary_projection"->ordG,"covariant_projection"->conG|>;
Print[generalCubic];
Export[FileNameJoin[{DirectoryName[$InputFileName],"base_u3_wolfram.log"}],ToString[<|"general"->generalResult,"cubic"->cubicResults,"general_cubic"->generalCubic|>,InputForm],"Text"];
EndPackage[];
