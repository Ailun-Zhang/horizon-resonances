ClearAll["Global`*"];
(* All coordinates and charges below are real.  At the base point D=1,
   g=diag(3/4,1/2,1/2); no branch choice is needed. *)
yy={r,z,w};xx={a,b,c};coords=Join[xx,yy];
vol=r^3-r(z^2+w^2)+(5/9)z^3-5z w^2;
dy=Table[D[vol,yy[[i]]],{i,3}];
by=Table[D[vol,yy[[i]],yy[[j]]],{i,3},{j,3}];
vx=vol/.Thread[yy->xx];
dx=dy/.Thread[yy->xx];bx=by/.Thread[yy->xx];
q0=0;q={-15,24,0};p0=11;p={0,0,0};
pd=p-p0 xx;qd=q+bx.p-p0 dx;qd0=q0+q.xx+p.dx-p0 vx;
potential=(qd0^2/2+(qd.yy)^2/4+(pd.dy)^2/2)/vol-qd.Inverse[by].qd/2-pd.by.pd/2+vol p0^2/2;
base=Thread[coords->{0,0,0,1,0,0}];
metric=(Outer[Times,dy,dy]/(4 vol^2)-by/(4 vol))/.base;
vb=potential/.base;
grad=Simplify[Table[D[potential,coords[[i]]],{i,6}]/.base];
hess=Simplify[Table[D[potential,coords[[i]],coords[[j]]],{i,6},{j,6}]/.base];
gg=ArrayFlatten[{{metric,ConstantArray[0,{3,3}]},{ConstantArray[0,{3,3}],metric}}];
hh=Simplify[Inverse[gg].hess/(2 vb)];
out=<|"Volume"->(vol/.base),"Metric"->metric,"V"->vb,"Gradient"->grad,"Hessian"->hess,"NormalizedHessian"->hh,"CharacteristicPolynomial"->Factor[CharacteristicPolynomial[hh,h]],"Eigenvalues"->Eigenvalues[hh],"EigenvaluesN"->N[Sort[Eigenvalues[hh]],40]|>;
out
