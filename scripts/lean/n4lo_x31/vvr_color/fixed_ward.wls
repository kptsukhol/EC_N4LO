(* Unsymmetrized fixed external labels. The inverse permutation of each
   reduction is restored before any sums over physical diagrams. *)
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
check[$VersionNumber>=15,"Wolfram version"];
srcDir=DirectoryName[$InputFileName];
SetDirectory[Environment["X31VVR"]];
base=Environment["BASE"];
dirs=Join[{base<>"/fixed",base<>"/close1",base<>"/basis"},StringSplit[Environment["TABLES"]]];
rows=Select[Flatten[Import[#<>"/fixed.json","RawJSON"]&/@StringSplit[Environment["SRC"]]],StringContainsQ[#["id"],"W:"]&];
direct={"pa","na","nb"};
mlist[dir_,f_]:=ToExpression@First@StringSplit[#]& /@ Import[base<>"/"<>dir<>"/results/"<>f<>"/masters.final","Lines"];
masters=Union@@(mlist["fixed",#]&/@Join[direct,{"pc","pd","pe"}]);
toZero=Dispatch@Thread[masters->0];
map=Import[base<>"/mapping.json","RawJSON"];
tables=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["results/*",dirs]])];
ids=Import["ward.json","RawJSON"];
Get[srcDir<>"/swap.wls"];
labels=Permutations[Range[3]];
id[p_]:=ids[[First@FirstPosition[labels,p]]];
pExt[row_]:=Ordering[Flatten[Position[#,1]&/@Take[row["basis"],3]]];
kin={{0,2,3},{2,0,6},{3,6,0}}/11;
point[p_]:=With[{m=kin[[p,p]]},{d->37/8,u->m[[1,2]],v->m[[1,3]],w->m[[2,3]],y->m[[1,3]],z->m[[2,3]]}];
colors=StringSplit[Environment["COLORS"]];
Do[co[c]=ConstantArray[0,Max[ids]],{c,colors}];
KeyValueMap[Function[{p,group},Module[{rules,read,data,targets,rels,byFamily,ht,aux,keep,boxes,offset,vec},
 rules=point[p];
 read[row_]:=Map[(ToExpression[#]/ToExpression[row["den"]])/.rules&,row["num"]];
 data=read/@group;
 targets=Union@@(Keys/@data);
 rels=((ToExpression/@targets)//.tables)/.rules;
 check[Union[rels/.toZero]=={0},"missing reductions"];
 boxes={pe[1,0,0,1,1,1,0,0,0],pe[1,1,1,1,1,1,0,0,0]};
 aux=masters;
 offset=0;
 Do[
   byFamily[f]=mlist["basis",f];
   keep[f]=Intersection[aux,byFamily[f]];
   aux=Complement[aux,byFamily[f]];
   ht[f]=((ToExpression/@Import[base<>"/basis/"<>f<>".txt","Lines"])//.tables)/.rules;
   ht[f]=Inverse[Table[Coefficient[i,j],{i,ht[f]},{j,byFamily[f]}]];
   off[f]=offset;offset+=Length[byFamily[f]],{f,direct}];
 aux=Complement[aux,boxes];
 Do[
    weights=Merge[MapThread[Lookup[#1["colors"],c,0] #2/8&,{group,data}],Total];
    total=Lookup[weights,targets,0].rels;
    vrow=Join[Flatten[Table[Table[If[MemberQ[keep[f],i],Coefficient[total,i],0],{i,byFamily[f]}].ht[f],{f,direct}]],Table[Coefficient[total,i],{i,boxes}]];
    vec=co[c];
    Do[vec[[id[p][[j]]]]+=vrow[[j]],{j,Length[vrow]}];
    Do[
      {fam,slot,perm}=map[StringDelete[ToString[i,InputForm]," "]];
      vec[[id[p[[Ordering[perm]]]][[off[fam]+slot]]]]+=Coefficient[total,i],{i,aux}];
    If[vec=!=co[c],active[c]=True]; co[c]=vec,
    {c,colors}];
 Print[TimeUsed[]," restored external labels ",p];
]],GroupBy[rows,pExt]];
Do[co[c]=restoreDots[co[c],point];check[TrueQ[active[c]],"no nonzero terms for "<>c];Print[c," residual ",Count[co[c],Except[0]]," of ",Length[co[c]]," at d=37/8, (x,y,z)=(2,3,6)/11"];
  If[Union[co[c]]=!={0},Print[Position[Unitize[co[c]],1]]],{c,colors}];
check[Union[Flatten[co/@colors]]==={0},"unsymmetrized Ward test"];
