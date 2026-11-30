(* Exact computations in the manuscript sign convention. Evaluate with Get. *)
ClearAll["ZeroCentralChargeCheck`*"];
Begin["ZeroCentralChargeCheck`"];
sax = {s, ell, uu, vv, b, m};
ax = {xs, xl, xu, xv, xb, xm};
vars = Join[ax, sax];
vol = s (ell^2-uu^2-vv^2)-ell (b^2+m^2)+uu (la b^2+mu m^2)+eta b m^2;
volumeGrad = D[vol, {sax}]; Bmat = D[vol, {sax, 2}];
metric = (Outer[Times,volumeGrad,volumeGrad]/vol^2 - Bmat/vol)/4;
leaf = Join[Thread[ax -> 0], Thread[sax -> {1,l,0,0,0,0}]];
gbase = Simplify[metric /. leaf];
(* For arbitrary direction expand the dressed-charge form. Linear solves
   against B(y), including all inverse derivatives, keep the algebra small. *)
dx = Array[xx, 6]; dy = Array[yy, 6]; ray = Thread[vars -> Join[t dx,{1,l,0,0,0,0}+t dy]];
B0 = Bmat /. leaf; B1 = Coefficient[Bmat /. ray,t];
qd = {2 xv,0,2,2 xs,0,0}; qd0=2 xu+2 xs xv;
qr = qd /. ray;
inverseRay = FoldList[Function[{last,k}, Simplify[LinearSolve[B0,
    Coefficient[qr,t,k]-B1.last]]],LinearSolve[B0,qr /. t->0],Range[3]];
pot = (qd0^2/2+(qd.sax)^2/4+(2 s vv)^2/2)/vol+s;
coeff[k_] := Together[SeriesCoefficient[pot /. ray,{t,0,k}]
     -Sum[Coefficient[qr,t,j].inverseRay[[k-j+1]],{j,0,k}]/2];
expected = xx[1]^2+yy[1]^2+2 (xx[3]^2+xx[4]^2+yy[3]^2+yy[4]^2)/l^2+
   (la^2 yy[5]^2+mu^2 yy[6]^2)/l;
quadratic = Simplify[{coeff[0]-2,coeff[1],coeff[2]-expected}];
(* Restrict the full cubic Taylor polynomial to the seven slow directions
   and the fast saxion b. Subtract the Levi-Civita tensor before normalizing. *)
onlyNormal = {xx[2]->0,xx[5]->0,xx[6]->0,yy[2]->0};
ordinary = Expand[Coefficient[Expand[coeff[3] /. onlyNormal],yy[5],1]];
(* This coefficient equals (1/2) partial_bij V delta_i delta_j. *)
slow = {1,3,4,7,9,10,12}; fast = 11;
realG = ArrayFlatten[{{metric,0},{0,metric}}];
dg[i_,j_,k_] := dg[i,j,k] = Together[D[realG[[i,j]],vars[[k]]] /. leaf];
conn[i_,j_,k_] := (dg[i,j,k]+dg[i,k,j]-dg[j,k,i])/2;
h = {2,0,2,2,0,0,2,0,2,2,la^2,mu^2};
direction = Join[dx,dy];
correction = Sum[2 (h[[i]] conn[i,j,fast]+h[[j]] conn[j,i,fast]+
       h[[fast]] conn[fast,i,j]) direction[[i]] direction[[j]],{i,slow},{j,slow}];
covariant = Factor[2 (ordinary-correction) /. {la->Sqrt[6],mu->Sqrt[2]}];
unitGamma = FullSimplify[Coefficient[covariant,yy[6],2] (2 l)^(3/2)/40,l>0];
remaining = Factor[covariant-Coefficient[covariant,yy[6],2] yy[6]^2];
realPair = FullSimplify[{
    2 ((-1/Sqrt[3]+Sqrt[2] z)/Sqrt[3])^2+(2/3)(2/3-Sqrt[2/3] z-2z^2),
    2 ((-1/Sqrt[3]+Sqrt[2] z)/Sqrt[3])^2-(2/3)(2/3-Sqrt[2/3] z-2z^2)
    } /. z->(2/3-k)/Sqrt[8/3], Element[k,Reals]];
aa=q0+qt t+ps t^2; bb=qs+2 pt t-p0 t^2;
binary = Expand[D[aa,t] bb-aa D[bb,t]-
  ((2 ps pt+p0 qt)t^2+2(ps qs+p0 q0)t+qt qs-2pt q0)];
rn = Simplify[D[z^2 D[z^2 Log[z],z],z]-6z^2 Log[z]-5z^2,z>0];
disc[a_,b_,c_,d_]:=b^2 c^2-4a c^3-4b^3 d-27a^2 d^2+18a b c d;
answer = <|"Metric"->Diagonal[gbase],"QuadraticResiduals"->quadratic,
    "Ordinary_bmm"->Factor[2 Coefficient[ordinary,yy[6],2]],
    "Covariant_bSlowSlow"->covariant,"OtherChannelsResidual"->remaining,
    "UnitGamma"->unitGamma,"RealPair"->realPair,"BinaryResidual"->binary,
    "BinaryDiscriminants"->{disc[0,3/2,3/2,0],disc[3/2,3/2,1/2,0],disc[1,0,-1,beta]},
    "RNResidual"->rn|>;
If[!TrueQ[quadratic=={0,0,0} && remaining===0 && binary===0 && rn===0 &&
    Simplify[unitGamma-eta Sqrt[2](7+4Sqrt[3])/(10 Sqrt[l]),l>0]===0],
   Print["Verification failed: ",answer]; Abort[]];
End[];
ZeroCentralChargeCheck`answer
