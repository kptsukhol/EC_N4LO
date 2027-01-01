Get["prefix.wls"];
raw=Import["source.json","RawJSON"];
If[!ValueQ[arity],arity=3];
set=If[arity==3,Import["plan.json","RawJSON"]["root"],Keys[raw]];
(* The slot 1 tracks n = p1/X at each tagged merge. *)
tagmerge[p_,q_,a_,b_,ids_]:=Module[{u=m[a]/m[q],v=m[b]/m[q],z=zq[q],beta,rule,cov,tr},
 If[a==1,
   rule=Join[{s[1,b]->m[q]-m[b]},Flatten[Table[{s[1,i]->(1-v)s[1,i],s[b,i]->s[q,i]-(1-v)s[1,i]},{i,ids}]]];
   Return[Factor[(p/.rule)/(1-v)]]];
 beta=1+u-v-2z;
 tr=m[a]-m[q]z(z+beta);
 rule=Join[{s[a,b]->m[q]-m[a]-m[b],s[1,b]->u/z (1-z)m[q]},Flatten[Table[
  {s[1,i]->u/z s[1,i],s[a,i]->z s[q,i]+beta s[1,i]+t[i],s[b,i]->(1-z)s[q,i]-beta s[1,i]-t[i]},{i,ids}]]];
 cov[i_,j_]:=2tr(s[i,j]-(s[q,i]s[1,j]+s[q,j]s[1,i])/m[q]+2s[1,i]s[1,j]/m[q]);
 Factor[z/u angular[p/.rule,ids,d-2,cov]]
];
one[key_]:=Module[{masks,tree={},ids={1,2,4,8,16,32},p,path,off,q,a,b,l,r,vars,terms,eval,out},
 masks=Counts[(Total[2^(ToExpression/@Characters[StringDrop[#,1]]-1)]&) /@ Rest[StringSplit[key,","]]];
 Do[{a,b}=SortBy[Select[ids,BitAnd[mask,#]==#&],{EvenQ,Identity}];AppendTo[tree,{mask,a,b,DigitCount[a,2,1],DigitCount[b,2,1]}];
 ids=Append[Complement[ids,{a,b}],mask],{mask,Sort[Keys[Select[masks,#==2&]]]}];
 path=Select[tree,OddQ[First[#]]&];off=Complement[tree,path];ids={1,2,4,8,16,32};
 p=Factor[ToExpression[raw[key]]]/.rules;
 Do[{q,a,b}=Take[node,3];ids=Complement[ids,{a,b}];
 p=Factor[merge[p,node,ids]];AppendTo[ids,q],{node,off}];
 Do[{q,a,b}=Take[node,3];ids=Complement[ids,{a,b}];
 p=tagmerge[p,q,a,b,ids];AppendTo[ids,q],{node,path}];
 check[Length[ids]==arity && Total[ids]==63 && Length[tree]==6-arity,ids];
 p=Factor[p/Product[m[node[[1]]]^2,{node,tree}]];
 vars=Join[m/@Complement[tree[[All,1]],ids],If[path=={}, {}, zq/@Rest[path[[All,1]]]]];
 eval[term_]:=Module[{ex=Exponent[term,#]& /@ vars,c,idx,i,j,k},
   c=Cancel[term/(Times@@(vars^ex))];idx=AssociationThread[vars,ex];
   Do[{q,a,b,l,r}=node;{i,j,k}=Lookup[idx,{m[a],m[b],zq[q]},0];
    c*=moment[l,r,i,j,k,0];
    If[MemberQ[ids,q],c*=m[q]^(i+j),idx[m[q]]+=i+j],{node,tree}];
   c];
 terms=Expand[p];
 out=Factor[Total[eval/@If[Head[terms]===Plus,List@@terms,{terms}]]/.h->d/2-1];
 check[FreeQ[out,_zq|_t|Indeterminate|ComplexInfinity] && AllTrue[Cases[out,m[i_]:>i,Infinity],MemberQ[ids,#]&],out];
 ToString[out,InputForm]];
Export["central.json",AssociationMap[one,DeleteCases[set,"x1,s123,s1456,s23,s23,s45,s45,s456,s456"]],"RawJSON"];
