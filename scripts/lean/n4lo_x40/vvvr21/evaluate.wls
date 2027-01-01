SetDirectory[Environment["X31VVR"]];
dir=DirectoryName[$InputFileName]<>"/../../n4lo_x31/vvr_integration/";
Get[dir<>"system.wl"];Get[dir<>"kernels.wl"];
{p,kk}=Get[f<>".series"];
{lo,bc,low}=Get[f<>".bc"];
start=lo+p-If[f==="V",6,4];depth=-start;
check[Length[kk]===depth+1];
ord=FirstPosition[Map[Union[Flatten[#]]=!={0}&,kk],True][[1]]-1;
Print["depth ",depth," start ",ord," bc ",Length[bc]];
check[depth-ord<Length[bc]];
(* Nonnegative endpoint modes are excluded by boundary tests. *)
m=invert[outer[[2]]];
rt=kk[[All,2]].m;
pars=Table[kk[[All,i]]-rt.outer[[i]],{i,3}];
Print["depth ",depth," ",ord," residual ",Count[Flatten[pars[[2]]],Except[0]]];
row[{i_},l_]:=pars[[i+1,l+1]];
row[w_,l_]:=row[w,l]=row[Most[w],l].outer[[1+Last[w]]];
answer=ConstantArray[0,depth+1];
Do[
 Do[answer[[l+j+1]]+=pars[[1,l+1]].low[[j+1]],{j,0,depth-l}];
 Do[
  words=Tuples[{0,1,2},k];
  Do[
   q=row[w,l];
   If[Union[q]==={0},Continue[]];
   Do[
    t=Expand[q.bc[[j+1]]];
    If[t=!=0,answer[[l+k+j+1]]+=g[w] t];
   ,{j,0,depth-l-k}];
  ,{w,words}];
 ,{k,1,depth-l}];
 Print[l," ",SessionTime[]];
 Clear[row];row[{i_},lev_]:=pars[[i+1,lev+1]];
 row[tuple_,lev_]:=row[tuple,lev]=row[Most[tuple],lev].outer[[1+Last[tuple]]];
,{l,ord,depth}];
pref=If[f==="V",Get["V.pref"],Normal[Series[-2 Cos[Pi e]Exp[Sum[(3(-1)^k+5-3*2^k)Zeta[k]e^k/k,{k,2,depth}]]/((1-e)(1-2e)),{e,0,depth}]]];
series=Table[Expand[Sum[Coefficient[pref,e,i]answer[[j-i+1]],{i,0,j}]],{j,0,depth}];
Print[Take[series,UpTo[4]]];
Print[Length/@series];
Put[{start,series},f<>".value"];
