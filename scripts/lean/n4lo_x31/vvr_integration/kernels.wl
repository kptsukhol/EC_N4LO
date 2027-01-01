(* Shuffle-regularize both ends. *)
g[{}]=1;
g[w_]:=g[w]=Which[
 First[w]==1,With[{s=Table[Insert[Rest[w],1,j],{j,Length[w]}]},-Total[g/@DeleteCases[s,w]]/Count[s,w]],
 Last[w]==0,With[{s=Table[Insert[Most[w],0,j],{j,Length[w]}]},-Total[g/@DeleteCases[s,w]]/Count[s,w]],
 True,G@@w];
invert[a_]:=Module[{m=Normal[a],n=Length[a],l,r,p},
 l=NullSpace[Transpose[m.m]];
 If[l==={},Return[Inverse[m]]];
 r=Transpose[NullSpace[m.m]];
 p=r.Inverse[l.r].l;
 check[m.m.p===ConstantArray[0,{n,n}]];
 Inverse[m+p].(IdentityMatrix[n]-p)
];
