(* Independent reference shooting. All parameters enter exactly; no machine constants. *)
ClearAll[auditV, auditVx, auditVy, auditH, auditThermal, auditDecimal];
auditV[x_, y_] := (Exp[2 Sqrt[3] y] Cosh[2 Sqrt[2] x] + Exp[-2 Sqrt[3] y])/2;
auditVx[x_, y_] = D[auditV[x, y], x];
auditVy[x_, y_] = D[auditV[x, y], y];
auditH[x_, y_] = D[auditV[x,y], {{x,y},2}];
auditDecimal[x_] := ToString[InputForm[x]];
Options[auditThermal] = {WorkingPrecision -> 80, AccuracyGoal -> 50,
  PrecisionGoal -> 50, "OffsetExponent" -> 25, "InitialHorizon" -> Automatic};
auditThermal[k0_, source_, OptionsPattern[]] := Module[
 {wp=OptionValue[WorkingPrecision], ag=OptionValue[AccuracyGoal],
 pg=OptionValue[PrecisionGoal], off=OptionValue["OffsetExponent"],
 kk, xi, delta, from, residual, xx, yy, gg, u, aa, bb, cc, guess,
   yc, roots, h, sol, q, ff, ss, theta, cres, outer, seconds, solves=0, mesh, endpointConstraint},
 kk=N[k0,wp]; xi=N[source,wp]; delta=kk 10^-off;
 from[xh_?NumericQ,yh_?NumericQ,gh_?NumericQ] := Module[
  {grad,p1,g1,p2,g2,ini},
  solves++;
  grad={auditVx[xh,yh],auditVy[xh,yh]};
  p1=grad/(4 kk gh^2); g1=(gh^2-auditV[xh,yh])/(2 kk gh);
  p2=(auditH[xh,yh].p1/(2gh^2)-grad g1/gh^3-2p1)/(4kk);
  g2=-gh p1.p1;
  ini={xh,yh}+delta p1+delta^2 p2/2;
  NDSolveValue[{
    xx''[u]==(auditVx[xx[u],yy[u]]/(2gg[u]^2)-2u xx'[u])/(u^2-kk^2),
    yy''[u]==(auditVy[xx[u],yy[u]]/(2gg[u]^2)-2u yy'[u])/(u^2-kk^2),
    gg''[u]==-gg[u](xx'[u]^2+yy'[u]^2),
    xx[kk+delta]==ini[[1]], yy[kk+delta]==ini[[2]],
    gg[kk+delta]==gh+delta g1+delta^2 g2/2,
    xx'[kk+delta]==p1[[1]]+delta p2[[1]],
    yy'[kk+delta]==p1[[2]]+delta p2[[2]], gg'[kk+delta]==g1+delta g2},
    {xx,yy,gg},{u,kk+delta,1},WorkingPrecision->wp,
    AccuracyGoal->ag,PrecisionGoal->pg,MaxSteps->Infinity,
    Method->{"TimeIntegration"->"Extrapolation"}]
 ];
 residual[xh_?NumericQ,yh_?NumericQ,gh_?NumericQ] := With[
   {s=from[xh,yh,gh]}, Through[s[1]]-{xi[[1]],xi[[2]],1}];
 yc=2/15 (3kk^2-kk^2) Log[(kk+kk)/(1+kk)]-
   kk (kk-1)(6kk^2+kk^2+kk+18kk)/(15(kk^2-3));
 guess=OptionValue["InitialHorizon"];
 If[guess===Automatic,guess={xi[[1]] kk,
   xi[[2]](2kk^2)/(3-kk^2)+Sqrt[3]xi[[1]]^2 yc,
   1+xi[[1]]^2(1-kk)(kk+kk^2)/2}];
 seconds=First@AbsoluteTiming[
  roots=FindRoot[residual[aa,bb,cc],{{aa,guess[[1]]},{bb,guess[[2]]},
    {cc,guess[[3]]}},WorkingPrecision->wp,AccuracyGoal->ag-5,
    PrecisionGoal->pg-5,MaxIterations->25];
  h={aa,bb,cc}/.roots; sol=from@@h;
 ];
 q=sol[[3]]'[1]; ff=(1-kk/2)/Sqrt[1-kk^2]-Sqrt[1-kk^2]q;
 ss=Pi(1+kk)/(1-kk)h[[3]]^2;
 theta=kk Sqrt[1-kk^2]/((1+kk)^2 h[[3]]^2);
 outer=Through[sol[1]]-{xi[[1]],xi[[2]],1};
 mesh=Flatten[sol[[3]]["Grid"]];
 mesh=mesh[[DeleteDuplicates[Round[Subdivide[1,Length[mesh],20]]]]];
 cres=Table[With[{z=mesh[[j]]},
   auditV[sol[[1]][z],sol[[2]][z]]-sol[[3]][z]^2+
   2z sol[[3]][z]sol[[3]]'[z]-(z^2-kk^2)(sol[[3]]'[z]^2+
   sol[[3]][z]^2(sol[[1]]'[z]^2+sol[[2]]'[z]^2))],{j,Length[mesh]}];
 endpointConstraint=Last[cres];
 <|"model"->"exponential","k"->auditDecimal[kk],
   "source"->(auditDecimal/@xi),"working_precision"->wp,
   "accuracy_goal"->ag,"precision_goal"->pg,"offset_exponent"->off,
   "horizon"->(auditDecimal/@h),"F"->auditDecimal[ff],
   "S"->auditDecimal[ss],"theta"->auditDecimal[theta],
   "outer_residual_max"->auditDecimal[Max[Abs[outer]]],
   "constraint_at_mesh_max"->auditDecimal[Max[Abs[cres]]],
   "constraint_at_endpoint"->auditDecimal[endpointConstraint],
   "seconds"->seconds,"odes_solved"->solves|>
];
auditAppend[result_, path_] := Module[{stream=OpenAppend[path,CharacterEncoding->"UTF8"]},
  WriteString[stream,ExportString[result,"RawJSON","Compact"->True]<>"\n"];Close[stream];result];

(* Resume-aware reproduction of the eight independent reference settings.
   Example: auditRunReferenceSuite["/path/to/finite_source/production"]. *)
auditRunReferenceSuite[directory_String] := Module[
 {file=FileNameJoin[{directory,"validation_wolfram.jsonl"}], records,
  specs={{1/20,65,38,20},{1/20,80,50,25},{1/1000,70,42,22},
   {1/1000,85,52,26},{1/20,80,50,12},{1/20,80,50,18},
   {1/20,80,40,25},{1/20,95,50,25}}, found, seed, result, out={}},
 records=If[FileExistsQ[file],ImportString[#,"RawJSON"]& /@
   Select[StringSplit[Import[file,"Text"],"\n"],StringLength[#]>0&],{}];
 Do[
  found=SelectFirst[records,
   ToExpression[#["k"]]==spec[[1]] && #["working_precision"]==spec[[2]] &&
   #["accuracy_goal"]==spec[[3]] && #["offset_exponent"]==spec[[4]]&,
   Missing["NotComputed"]];
  If[AssociationQ[found],AppendTo[out,found];Continue[]];
  seed=Select[records,ToExpression[#["k"]]==spec[[1]]&];
  seed=If[Length[seed]>0,SetPrecision[ToExpression/@Last[seed]["horizon"],
    spec[[2]]],Automatic];
  result=auditThermal[spec[[1]],{1/10,0},WorkingPrecision->spec[[2]],
    AccuracyGoal->spec[[3]],PrecisionGoal->spec[[3]],
    "OffsetExponent"->spec[[4]],"InitialHorizon"->seed];
  auditAppend[result,file];AppendTo[records,result];AppendTo[out,result],
 {spec,specs}];out
];
