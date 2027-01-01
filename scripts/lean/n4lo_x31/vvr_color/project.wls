(* Project complete detector rows, retaining arbitrary d and physical color labels. *)
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
check[$VersionNumber>=15,"Wolfram version"];
SetDirectory[Environment["X31VVR"]];
base=Environment["BASE"];
src=Environment["SRC"];
dirs=Join[{base<>"/fixed",base<>"/close1",base<>"/basis"},StringSplit[Environment["TABLES"]]];
rows=Import[src<>"/fixed.json","RawJSON"];
direct={"pa","na","nb"};
aux={"pc","pd","pe"};
all=Join[direct,aux];
mlist[dir_,f_]:=ToExpression@First@StringSplit[#]& /@ Import[base<>"/"<>dir<>"/results/"<>f<>"/masters.final","Lines"];
masters=Union@@(mlist["fixed",#]&/@all);
toZero=Dispatch@Thread[masters->0];
map=Import[base<>"/mapping.json","RawJSON"];
tables=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["results/*",dirs]])];
read[row_] := Module[{den=ToExpression[row["den"]]},
 <|"id"->row["id"],"color"->row["colors"],"ward"->StringContainsQ[row["id"],"W:"],
   "co"->Map[ToExpression[#]/den&,row["num"]]|>];
rows=read/@rows;
Print[TimeUsed[]," loaded ",Length[rows]," rows"];
(* Group denominators by common primitive factors. *)
clearNumer[expr_] := Module[{parts,dens,tops,uni,fl,common,one,all,scale,numerator,denom},
  parts=DeleteCases[expr,0];
  If[Length[parts]<20, Return[Together[Total[parts]]]];
  tops=Numerator/@parts;
  dens=Denominator/@parts;
  uni=Merge[MapThread[<|#1->#2|>&,{dens,tops}],Total];
  fl=FactorList/@Keys[uni];
  one=fl[[All,1,1]];
  all=AssociationThread[#[[All,1]],#[[All,2]]]&/@(Rest/@fl);
  common=Merge[all,Max];
  denom=Times@@KeyValueMap[Power,common];
  scale[sub_]:=Times@@KeyValueMap[(#1^(#2-Lookup[sub,#1,0]))&,common];
  numerator=Total[MapThread[Expand[#1 scale[#2]/#3]&,{Values[uni],all,one}]];
  Factor[Expand[numerator]/denom]];

compute[color_,ward_]:=Module[{dest,selected,input,targets,results,coeffs,candidates,co,rem,peBox,rules,expected,res,answer,out,inv},
 dest=color<>If[ward,"W",""];
 If[!DirectoryQ[dest],CreateDirectory[dest]];
 selected=Select[rows,#["ward"]===ward&&KeyExistsQ[#["color"],color]&];
 check[Length[selected]>0,dest];
 input=Merge[(#["color"][color]/8 #["co"])&/@selected,Total];
 coeffs=Map[Together,Values[input]/.{u->1-y-z,v->y,w->z}];
 targets=ToExpression/@Keys[input];
 results=targets/.tables;
 Print[TimeUsed[]," ",dest," reducing ",Length[targets]," targets"];
 candidates=Union[Cases[results,_pa|_na|_nb|_pc|_pd|_pe,Infinity]];
 check[Union[results/.Dispatch@Thread[candidates->0]]=={0},"invalid rule"];
 co=If[Length[targets]>1500,
   Table[clearNumer[coeffs Coefficient[results,i]],{i,candidates}],
   Table[Together[coeffs.Coefficient[results,i]],{i,candidates}]];
 rem=co.candidates;
 rem=rem//.tables;
 check[Together[rem/.toZero]===0,{"incomplete reduction",dest}];
 co=AssociationThread[masters,Table[Together@Coefficient[rem,i],{i,masters}]];
 Put[co,dest<>"/kira.wl"];
 peBox={pe[1,0,0,1,1,1,0,0,0],pe[1,1,1,1,1,1,0,0,0]};
 Put[Factor/@Lookup[co,peBox],dest<>"/pe_extra.wl"];
 co=KeyDrop[co,peBox];
 Do[
    expected=mlist["basis",fam];
    res=Lookup[co,expected,0];
    co=KeyDrop[co,expected];
    If[Union[res]=={0},
        answer=res,
        If[!ListQ[mat[fam]],
          rules=(ToExpression/@Import[base<>"/basis/"<>fam<>".txt","Lines"])//.tables;
          mat[fam]=Table[Coefficient[i,j],{i,rules},{j,expected}];
          check[Union[Expand[mat[fam].expected-rules]]=={0},"missing published master"];
          inverse[fam]=Inverse[mat[fam]]];
        answer=Factor/@(res.inverse[fam]);
        check[And@@Thread[(Together/@(answer.mat[fam]-res))==0],"basis inversion"]];
    out[fam]=answer;
    Print[TimeUsed[]," transformed ",fam],
    {fam,direct}];
 inv={{0,1-y-z,y},{1-y-z,0,z},{y,z,0}};
 KeyValueMap[Function[{id,c0},Module[{key,f,n,perm,a,b,c},
   key=StringDelete[ToString[id,InputForm]," "];
   check[KeyExistsQ[map,key],{"unmapped scalar",key}];
   {f,n,perm}=map[key];
   {a,b,c}=perm+1;
   out[f]=MapAt[Factor[# + (c0/.{y->inv[[a,c]],z->inv[[b,c]]})]&,out[f],n]]],co];
 Do[Put[out[f],dest<>"/"<>f<>"_total.wl"],{f,direct}];
 Print[TimeUsed[]," wrote ",dest," ",Count[out[#],Except[0]]&/@direct]];
Do[compute[color,ward],{ward,{False,True}},{color,StringSplit@Environment["COLORS"]}];
