(* Convert the three direct and three auxiliary families into published 1->3 rows. *)
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label]; Exit[1]];
check[$VersionNumber >= 15,"Wolfram version"];
SetDirectory[Environment["X31VVR"]];
table[dir_,f_]:=Get[dir<>"/results/"<>f<>"/kira_"<>f<>".txt.m"];
mlist[dir_,f_]:=ToExpression@First@StringSplit[#]& /@ Import[dir<>"/results/"<>f<>"/masters.final","Lines"];
extra=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["close*/results/*"]])];
direct={"pa","na","nb"};
aux={"pc","pd","pe"};
map=Import["mapping.json","RawJSON"];
terms[f_] := Module[{ms=mlist["fixed",f],rest,val},
 rest=Get[f<>"_rest.wl"];
 val=Total[KeyValueMap[Times,rest]]//.extra;
 check[Together[val/.Dispatch[Thread[ms->0]]]===0,{"unreduced target",f}];
 AssociationThread[ms,Get[f<>"_kira.wl"]+Table[Coefficient[val,i],{i,ms}]]];
unassigned=Merge[terms/@aux,Total];
peBox={pe[1,0,0,1,1,1,0,0,0],pe[1,1,1,1,1,1,0,0,0]};
check[ContainsAll[Keys[unassigned],peBox],"factorized masters"];
Put[Factor/@Lookup[unassigned,peBox],"pe_extra.wl"];
unassigned=KeyDrop[unassigned,peBox];
Do[
 expected=mlist["basis",fam];
 check[Sort[expected]===Sort[mlist["fixed",fam]],"basis mismatch"];
 published=ToExpression/@Import["basis/"<>fam<>".txt","Lines"];
 lift=(published/.table["basis",fam])//.extra;
 check[Length[lift]==Length[expected],"master count"];
 mat=Table[Coefficient[i,j],{i,lift},{j,expected}];
 check[Union[Expand[mat.expected-lift]]=={0},"incomplete conversion"];
 res=Lookup[Merge[{terms[fam],unassigned},Total],expected,0];
 unassigned=KeyDrop[unassigned,expected];
 answer=Factor/@(res.Inverse[mat]);
 check[And@@Thread[(Together/@(answer.mat-res))==0],"basis inversion"];
 out[fam]=answer;
 Print[TimeUsed[]," transformed ",fam],
 {fam,direct}];
inv={{0,1-y-z,y},{1-y-z,0,z},{y,z,0}};
KeyValueMap[Function[{id,co},
    key=StringDelete[ToString[id,InputForm]," "];
    check[KeyExistsQ[map,key],{"unmapped scalar",key}];
    {f,n,perm}=map[key];
    {a,b,c}=perm+1;
    out[f]=MapAt[Factor[# + (co /. {y->inv[[a,c]],z->inv[[b,c]]})]&,out[f],n]
],unassigned];
Do[Put[out[f],f<>"_total.wl"],{f,direct}];
