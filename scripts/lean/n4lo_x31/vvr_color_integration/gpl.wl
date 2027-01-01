If[$VersionNumber<15,Quit[1]];
SetAttributes[check,HoldFirst];
check[t_]:=If[!TrueQ[t],Print["Failed ",HoldForm[t]];Quit[1]];
points=Permutations[{9,10,11}/30];
(* Split 0 .. t into a pair of disks through t/2. All nonzero
   letters have |t/(2a)| <= 11/18 in each translated disk. *)
prec=65; len=270;
pow[{}]=UnitVector[len+1,1];
pow[w_]:=pow[w]=With[{a=First[w],v=pow[Rest[w]]},
 Prepend[If[a==0,Rest[v],
   With[{r=N[a,prec]},Rest[FoldList[(#1-#2)r&,0,Most[v]]]]]/Range[len],0]];
path[{},t_]=1;
path[w_,t_]:=path[w,t]=Which[
 Union[w]==={0},N[Log[t]^Length[w]/Length[w]!,prec],
 Last[w]===0,With[{u=Most[w]},With[{s=Table[Insert[u,0,j],{j,Length[w]}]},
  (N[Log[t],prec]path[u,t]-Total[path[#,t]&/@DeleteCases[s,w]])/Count[s,w]]],
 True,With[{a=If[#===0,0,t/#]&/@w},check[Max[Abs[a]]<=11/18];Total[pow[a]]]];
gpl[w_,t_]:=gpl[w,t]=Sum[(-1)^k path[Reverse[Take[w,k]]-t,-t/2]path[Drop[w,k],t/2],{k,0,Length[w]}];
