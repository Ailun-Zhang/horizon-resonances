(* Two-U(1) axion-dilaton truncation, fixed charges Q=(3,1), P=(1,2).
   G=dphi^2+Exp[4phi] da^2/4. Potential convention matches -2 G kinetic. *)
ClearAll[phi,ax,V,GG,HH];
V=Exp[2phi]((3-ax)^2+(1-2ax)^2)+5 Exp[-2phi];
GG=DiagonalMatrix[{1,Exp[4phi]/4}];
HH=Table[D[V,u,v],{u,{phi,ax}},{v,{phi,ax}}];
result=<|"point"->{phi->0,ax->1},"V"->(V/.{phi->0,ax->1}),"gradient"->(D[V,{{phi,ax}}]/.{phi->0,ax->1}),"H"->Simplify[Inverse[GG].HH/(2V)/.{phi->0,ax->1}],"E2dimension"->0|>;
Print[InputForm[result]];
result
