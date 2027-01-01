Get[FileNameJoin[{DirectoryName[$InputFileName],"reduce71.wls"}]];
(* U_b(t)=(1-t)^(-e) t 2F1(1,1-2e;2-b e;t)/(1-b e). *)
coeff[b_,{1}]=1;
coeff[b_,w_] := coeff[b,w]=(b-First[w])coeff[b,Rest[w]] + Boole[Total[w]==Length[w]];
comb[w_,j_]:=coeff[4,dual[Take[w,j]]]coeff[3,Drop[w,j+1]];
ang[n_]:=Expand[Total[Table[red[w]Sum[comb[w,j],{j,1,n-2}],{w,words[n]}]]];
angular=Table[ang[k],{k,3,11}];
h=1-e;
outer=(4h-1)(4h-2)/((3h-1)(3h-2)) * (5h-1)(5h-2)(5h-3)/((4h-1)(4h-2)(4h-3));
rat=Factor[outer*(4h-1)(4h-2)/(2h-1)^2 * (3h-1)/(h-1) * (4h-3)(3h-2) * (1-2e)];
z[n_]:=red[binary[{n}]];
logcoeff=Sum[(2^n-2)z[n] e^n/n,{n,2,8}];
ans=Expand[Normal[Series[rat Exp[logcoeff] Sum[e^(k-1)angular[[k]],{k,1,9}],{e,0,7}]]];
parts=Association[Table[ToString[k]->StringReplace[ToString[Coefficient[ans,e,k],InputForm],{"^"->"**"," "->""}],{k,-1,7}]];
Export["tag71.json",parts,"RawJSON"];
