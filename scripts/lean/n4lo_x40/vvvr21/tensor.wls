(* Preserve the momentum permutation on each projected two-loop scalar. *)
If[$VersionNumber<15,Exit[1]];
check[t_,label_]:=If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
SetDirectory[Environment["X31VVR"]];
base=Environment["BASE"];
dirs=Join[{base<>"/fixed",base<>"/close1",base<>"/basis"},StringSplit[Environment["TABLES"]]];
rows=Import["tensor/fixed.json","RawJSON"];
direct={"pa","na","nb"};
aux={"pc","pd","pe"};
mlist[dir_,f_]:=ToExpression@First@StringSplit[#]& /@ Import[base<>"/"<>dir<>"/results/"<>f<>"/masters.final","Lines"];
masters=Union@@(mlist["fixed",#]&/@Join[direct,aux]);
toZero=Dispatch@Thread[masters->0];
map=Import[base<>"/mapping.json","RawJSON"];
tables=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["results/*",dirs]])];
perm=Permutations[Range[3]];
pid[p_]:=First@FirstPosition[perm,p];
read[row_]:=With[{den=ToExpression[row["den"]],p=Flatten[Position[#,1]&/@Take[row["basis"],3]]},
 {pid[p],If[KeyExistsQ[row["colors"],"T11"],1,2],Map[ToExpression[#]/den&,row["num"]]}];
data=GroupBy[read/@rows,Most->Last,Merge[#,Total]&];
check[Length[data]==12,"projection coverage"];
box={pe[1,0,0,1,1,1,0,0,0],pe[1,1,1,1,1,1,0,0,0]};
total=ConstantArray[0,{6,2,71}];
offset=0;
Do[
 exp[f]=mlist["basis",f];
 lift=(ToExpression/@Import[base<>"/basis/"<>f<>".txt","Lines"])//.tables;
 mat[f]=Table[Coefficient[i,j],{i,lift},{j,exp[f]}];
 check[Union[Expand[mat[f].exp[f]-lift]]==={0},"missing master"];
 inverse[f]=Inverse[mat[f]];
 off[f]=offset;
 offset+=Length[exp[f]],{f,direct}];
check[offset==69,"basis size"];
inv={{0,1-y-z,y},{1-y-z,0,z},{y,z,0}};
Print[TimeUsed[]," loaded and prepared"];
Do[
 input=data[{pi,h}];
 coeffs=Map[Together,Values[input]/.{u->1-y-z,v->y,w->z}];
 targets=ToExpression/@Keys[input];
 results=targets/.tables;
 candidates=Union[Cases[results,_pa|_na|_nb|_pc|_pd|_pe,Infinity]];
 check[Union[results/.Dispatch@Thread[candidates->0]]=={0},"invalid rule"];
 co=Table[Together[coeffs.Coefficient[results,i]],{i,candidates}];
 rem=co.candidates//.tables;
 check[Together[rem/.toZero]===0,"missing reduction"];
 co=AssociationThread[masters,Table[Together@Coefficient[rem,i],{i,masters}]];
 total[[pi,h,70;;71]]+=Factor/@Lookup[co,box];
 co=KeyDrop[co,box];
 Do[
    ms=exp[f];res=Lookup[co,ms,0];
    co=KeyDrop[co,ms];
    If[Union[res]=!={0},
       answer=Factor/@(res.inverse[f]);
       check[Union[Together/@(answer.mat[f]-res)]==={0},"basis inversion"];
       total[[pi,h,off[f]+Range[Length[ms]]]]+=answer],
    {f,direct}];
 KeyValueMap[Function[{id,c0},Module[{key,f,n,t,a,b,c},
   key=StringDelete[ToString[id,InputForm]," "];
   check[KeyExistsQ[map,key],{"unmapped scalar",key}];
   {f,n,t}=map[key];{a,b,c}=t+1;
   total[[pid[(t+1)[[perm[[pi]]]]],h,off[f]+n]]+=c0/.{y->inv[[a,c]],z->inv[[b,c]]}]],co];
 Print[TimeUsed[]," ",pi," ",h," reduced ",Length[targets]," targets"],
 {pi,6},{h,2}];
total=Map[Factor,total,{3}];
Put[total,"two.wl"];
Print["nonzero terms ",Count[Flatten[total],Except[0]]];
