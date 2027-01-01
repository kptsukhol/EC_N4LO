dir=DirectoryName[$InputFileName];
Get[dir<>"/system.wl"];Get[dir<>"/kernels.wl"];
{lo,bc,low}=Get[f<>".bc"];
nmax=200;
coeff[{}]=UnitVector[nmax+1,1];
coeff[w_]:=coeff[w]=With[{a=First[w],v=coeff[Rest[w]]},
 Prepend[If[a==0,Rest[v],Rest[FoldList[(#1-#2)/a&,0,Most[v]]]]/Range[nmax],0]];
half[w_]:=half[w]=N[coeff[w].(2^-Range[0,nmax]),65];
halfval[w_]:=halfval[w]=If[w=={}||Last[w]!=0,half[w],
 With[{s=Table[Insert[Most[w],0,j],{j,Length[w]}]},(-Log[2] halfval[Most[w]]-Total[halfval/@DeleteCases[s,w]])/Count[s,w]]];
step[v_,rev_]:=Module[{advance,wt},
 advance[{},k_]:=v[[k+1]];
 advance[w_,k_]:=advance[w,k]=outer[[1+First[w]]].advance[Rest[w],k];
 wt[w_]:=If[rev,(-1)^Length[w] halfval[1-Reverse[w]],halfval[w]];
 Table[Total[Table[Total[Table[wt[w]advance[w,k-j],{w,Tuples[{0,1,2},j]}]],{j,0,k}]],{k,0,7}]
];
xx=step[N[bc,65],False];Print["half ",SessionTime[]];
xt=step[xx,True];Print["tangent ",SessionTime[]];
proj=Fold[Dot,IdentityMatrix[4n],Table[MatrixPower[Normal[outer[[2]]]+j IdentityMatrix[4n],3],{j,1,6}]];
residual=Max[Abs[Flatten[xt.Transpose[proj]]]];Print["residual ",residual];check[residual<10^-40];
