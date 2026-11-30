(* Direct local-coordinate check with arbitrary binary transverse cubic. *)
ClearAll[rr,zz,ww,bb,cc1,dd,ee,yy,ddvol,gg,pt,gg0,ginv,kap,ccc,gamma,dc,frame,ct,dct,expected];
yy={rr,zz,ww}; ddvol=rr^3-rr(zz^2+ww^2)+bb zz^3+cc1 zz^2 ww+dd zz ww^2+ee ww^3;
pt={rr->1,zz->0,ww->0};
gg=Table[D[-Log[8ddvol],yy[[i]],yy[[j]]]/4,{i,3},{j,3}]; gg0=gg/.pt; ginv=Inverse[gg0];
kap=Table[I D[ddvol,yy[[i]]]/(2ddvol),{i,3}];
ccc=Table[D[ddvol,yy[[i]],yy[[j]],yy[[k]]]/(8ddvol),{i,3},{j,3},{k,3}];
gamma=Table[Sum[ginv[[k,l]](-I/2)(D[gg[[j,l]],yy[[i]]]/.pt),{l,3}],{k,3},{i,3},{j,3}];
dc=Table[Simplify[(2kap[[i]]ccc[[j,k,l]]/.pt)-Sum[gamma[[m,i,j]](ccc[[m,k,l]]/.pt)+gamma[[m,i,k]](ccc[[j,m,l]]/.pt)+gamma[[m,i,l]](ccc[[j,k,m]]/.pt),{m,3}]],{i,3},{j,3},{k,3},{l,3}];
frame={2/Sqrt[3],Sqrt[2],Sqrt[2]};
ct=Table[Simplify[frame[[i]]frame[[j]]frame[[k]](ccc[[i,j,k]]/.pt)],{i,3},{j,3},{k,3}];
dct=Table[Simplify[frame[[i]]frame[[j]]frame[[k]]frame[[l]]dc[[i,j,k,l]]],{i,3},{j,3},{k,3},{l,3}];
expected=Table[(2I/3)(KroneckerDelta[i,j]KroneckerDelta[k,l]+KroneckerDelta[i,k]KroneckerDelta[j,l]+KroneckerDelta[i,l]KroneckerDelta[j,k])-I Sum[ct[[i,j,m]]ct[[m,k,l]]+ct[[i,k,m]]ct[[m,j,l]]+ct[[i,l,m]]ct[[m,j,k]],{m,2,3}],{i,2,3},{j,2,3},{k,2,3},{l,2,3}];
Print["metric=",gg0];
Print["radial covariant derivative maximum=",Union[Flatten[dct[[1,All,All,All]]]]];
Print["DC permutation symmetry=",And@@Flatten[Table[Simplify[dct[[i,j,k,l]]==dct[[j,i,k,l]]],{i,3},{j,3},{k,3},{l,3}]]];
Print["pure transverse DC residual=",Union[Flatten[Simplify[dct[[2;;3,2;;3,2;;3,2;;3]]-expected]]]];
Print["active DC1111=",dct[[2,2,2,2]]];
Print["spectator-free active DC residual=",Simplify[(dct[[2,2,2,2]]-I(2-3ct[[2,2,2]]^2))/.cc1->0]];
