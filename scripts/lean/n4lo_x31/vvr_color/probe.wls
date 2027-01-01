(* Compare the assembled results for each Kira master with direct substitution
   in the original scalar targets at independent rational points. *)
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
check[$VersionNumber>=15,"Wolfram version"];
SetDirectory[Environment["X31VVR"]];
base=Environment["BASE"];
dirs=Join[{base<>"/fixed",base<>"/close1",base<>"/basis"},StringSplit[Environment["TABLES"]]];
rows=Select[Import[Environment["SRC"]<>"/fixed.json","RawJSON"],!StringContainsQ[#["id"],"W:"]&];
tables=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["results/*",dirs]])];
colors=StringSplit[Environment["COLORS"]];
targets=Union@@(Keys[#["num"]]&/@rows);
exact=AssociationThread[colors,Get[#<>"/kira.wl"]&/@colors];
expected=Keys[exact[First[colors]]];
results=(ToExpression/@targets)//.tables;
check[Union[results/.Dispatch@Thread[expected->0]]=={0},"incomplete direct substitution"];
$HistoryLength=0;
Do[
 {dim,f,g}=point;
 rules={d->dim,u->1-f-g,v->f,w->g,y->f,z->g};
 values=Block[{d=dim,u=1-f-g,v=f,w=g},Map[Function[row,With[{den=ToExpression[row["den"]]},Map[ToExpression[#]/den&,row["num"]]]],rows]];
 raw=results/.rules;
 Do[
  weights=Merge[MapThread[Lookup[#1["colors"],col,0] #2/8&,{rows,values}],Total];
  res=Lookup[weights,targets,0].raw;
  reference=Lookup[exact[col],expected]/.rules;
  check[VectorQ[reference,NumberQ]&&reference==Table[Coefficient[res,i],{i,expected}],{col,point}];
  Print[col," verified ",Length[expected]," coefficients at ",point],
  {col,colors}],
 {point,{{29/7,5/23,7/23},{33/8,4/19,9/19}}}];
