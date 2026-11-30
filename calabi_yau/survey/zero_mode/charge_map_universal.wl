(* Evaluate phase_universal.wl first in same session. *)
ClearAll[amp];bv=amp vv;ev=amp(1+3vv^2)/(1-vv^2);cv=amp vv(3+vv^2)/(1-vv^2);
pmap=amp yy+cv xx;qmap=bv da-amp dm.xx-cv dax;q0map=ev dn-bv da.xx+amp xx.dm.xx/2+cv dnx;
cm={q0map,qmap[[1]],qmap[[2]],cv,pmap[[1]],pmap[[2]]};
jac=Table[D[cm[[i]],{xx1,xx2,yy1,yy2,amp,vv}[[j]]],{i,6},{j,6}]/.Join[pt,{amp->1}];
{Factor[Det[jac]],Factor[Det[jac]/.bb->0]}
