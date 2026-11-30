(* Evaluate phase_universal.wl first in same session. *)
ClearAll[q6,p6]; pd6=-p6 xx;qd6=-p6 dax;qd06=q6-p6 dnx;
v6=(qd06^2/2+(qd6.yy)^2/4+(pd6.da)^2/2)/dn-(qd6.Inverse[dm].qd6+pd6.dm.pd6)/2+dn p6^2/2;
v6ax=Factor[v6/.{xx1->0,xx2->0}];
{v6ax,Factor[v6ax-(q6^2/(2dn)+dn p6^2/2)],Factor/@(D[v6,#]&/@xx/.{xx1->0,xx2->0}),Eigenvalues[Inverse[g0].Table[D[v6,cc[[i]],cc[[j]]],{i,4},{j,4}]/.Join[pt,{q6->1,p6->1}]]/2}
