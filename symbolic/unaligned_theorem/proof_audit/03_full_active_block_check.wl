(* Run after 01 and 02. Arbitrary spectator-sector coefficients dd,ee remain. *)
ClearAll[ct3,dct3,ff3,n3,m03,dc3,n2check,m2check];
ct3=ct/.{cc1->0,bb->Sqrt[2](4-ss)/(3 Sqrt[3 ss])};
dct3=dct/.{cc1->0,bb->Sqrt[2](4-ss)/(3 Sqrt[3 ss])};
ff3={1,Sqrt[ss],0};
n3=FullSimplify[Table[2KroneckerDelta[i,j]zz2+2ff3[[i]]ff3[[j]]+2Sum[ct3[[i,k,l]]ct3[[j,k,m]]ff3[[l]]ff3[[m]],{k,3},{l,3},{m,3}],{i,3},{j,3}]];
m03=FullSimplify[Table[2(2-ss)/Sqrt[3]Sum[ct3[[i,j,k]]ff3[[k]],{k,3}],{i,3},{j,3}]];
dc3=FullSimplify[Table[-I Sum[dct3[[i,j,k,l]]ff3[[k]]ff3[[l]],{k,3},{l,3}],{i,3},{j,3}]];
Print["N active block residual=",FullSimplify[n3[[1;;2,1;;2]]-nn]];
Print["M0 active block residual=",FullSimplify[m03[[1;;2,1;;2]]-mm0]];
Print["DC active block residual=",FullSimplify[dc3[[1;;2,1;;2]]-{{0,0},{0,dc11}}]];
Print["active-spectator mixing N,M0,DC=",FullSimplify[{n3[[1;;2,3]],m03[[1;;2,3]],dc3[[1;;2,3]]}]];
