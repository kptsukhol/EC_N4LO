If[$VersionNumber<15,Quit[1]];
check[cond_]:=If[!TrueQ[cond],Print["Failed: ",HoldForm[cond]]; Quit[1]];
data=Import["relations.json","RawJSON"];
single[n_]:=Append[ConstantArray[0,n-1],1];
sh[{},b_]:={b};
sh[a_,{}]:={a};
sh[a_,b_]:=Join[Prepend[#,First[a]]&/@sh[Rest[a],b],Prepend[#,First[b]]&/@sh[a,Rest[b]]];
rules={};
Do[
 {ww,eqs}=data[[n-1]];
 vars=H@@@ww;
 nz=Table[Zeta[i]Zeta[n-i],{i,2,Floor[n/2]}];
 vals=Prepend[nz,Zeta[n]];
 r=Prepend[Table[Counts[sh[single[i],single[n-i]]],{i,2,Floor[n/2]}],<|single[n]->-1|>];
 co=Table[Table[If[KeyExistsQ[t,w],t[w],0],{w,ww}],{t,r}];
 m=Normal[SparseArray[Flatten[MapIndexed[Function[{row,i},({First[i],First[#]}->Last[#])&/@row],eqs]],{Length[eqs],Length[ww]}]];
 sys=Join[Join[m,ConstantArray[0,{Length[m],Length[vals]}],2],Join[co,-IdentityMatrix[Length[vals]],2]];
 rr=DeleteCases[RowReduce[sys],{0..}];
 Print[n," ",Length[ww]," ",Length[rr]," ",SessionTime[]];
 Do[
   i=First[FirstPosition[a,Except[0],Missing[],{1},Heads->False]];
   eq=a.Join[vars,vals];
   If[i<=Length[vars],AppendTo[rules,vars[[i]]->Expand[vars[[i]]-eq]],check[Expand[eq]===0]];
 ,{a,rr}];
,{n,2,Length[data]+1}];
mix=raw/.G[w__]:>(-1)^Length[{w}]H@@Reverse[1-{w}];
mix=Expand[mix/. {HoldPattern[Pi^n_ H[w__]]:>-Pi^n/Zeta[n] Total[H@@@sh[single[n],{w}]],
 HoldPattern[Zeta[n_] H[w__]]:>-Total[H@@@sh[single[n],{w}]]}];
red=Expand[mix/.rules];
(* Direct numerical check of the full alternating-sum reduction by splitting the path at 1/2. *)
nmax=200;
coeff[{}]=UnitVector[nmax+1,1];
coeff[w_]:=coeff[w]=With[{a=First[w],v=coeff[Rest[w]]},
 Prepend[If[a==0,Rest[v],Rest[FoldList[(#1-#2)/a&,0,Most[v]]]]/Range[nmax],0]];
half[w_]:=half[w]=N[coeff[w].(2^-Range[0,nmax]),65];
val[w__]:=val[w]=Sum[(-1)^k half[1-Reverse[Take[{w},k]]]half[Drop[{w},k]],{k,0,Length[{w}]}];
nr=N[red/.H->val,50];
check[Max[Abs[Flatten[nr-N[raw/.G->val,50]]]]<10^-43];
