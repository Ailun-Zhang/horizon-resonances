(* Evaluate phase_universal.wl first in same session. *)
ClearAll[ep];sn=2dn-ep;
gin=-2sn Inverse[dm]+sn/(dn+ep)Outer[Times,yy,yy];
wr=qd0-pd.da;wi=qd.yy+pz(dn-2ep);
dr=qd+da(pz(dn+ep)-qd.yy)/sn;di=dm.pd+da wr/sn;
vep=(wr^2+wi^2+dr.gin.dr+di.gin.di)/(4sn);
vep1=Factor[D[vep,ep]/.ep->0];
rad={1,3};gr1=Table[Factor[D[vep1,cc[[i]]]/.pt],{i,rad}];
delta=Factor/@(-Inverse[h[[rad,rad]]].gr1);
h1=Table[Factor[(D[vep1,cc[[i]],cc[[j]]]/.pt)+Sum[delta[[k]](D[vp,cc[[i]],cc[[j]],cc[[rad[[k]]]]]/.pt),{k,2}]],{i,4},{j,4}];
lift=Factor[u.h1.u/(2vstar)];
{delta,lift,Factor[lift+3/2*(1-vv^2)/(1+vv^2)]}
