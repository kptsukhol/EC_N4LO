(* Nonalternating convergent MZVs are HPL words with first bit 0 and last bit 1. *)
check[ok_,msg_] := If[!TrueQ[ok],Print["Failure ",msg];Exit[1]];
words[n_Integer]:=words[n]=Map[Join[{0},#,{1}]&,Tuples[{0,1},n-2]];
dual[w_]:=1-Reverse[w];
can[w_] := can[w]=First[Sort[{w,dual[w]}]];
comp[w_] := comp[w]=Differences[Join[{0},Flatten[Position[w,1]]]];
binary[q_] := binary[q]=Flatten[(Append[ConstantArray[0,#-1],1]& /@ q)];
prefix[x_,lst_] := Prepend[#,x]& /@ lst;
sh[{},v_] := {v}; sh[u_,{}] := {u};
sh[u_,v_] := sh[u,v]=Join[prefix[First[u],sh[Rest[u],v]],prefix[First[v],sh[u,Rest[v]]]];
st[{},v_]:={v};st[u_,{}]:={u};
st[u_,v_] := st[u,v]=Join[prefix[First[u],st[Rest[u],v]],prefix[First[v],st[u,Rest[v]]],
                            prefix[First[u]+First[v],st[Rest[u],Rest[v]]]];
stuff[u_,v_] := binary /@ st[comp[u],comp[v]];
zletters={z2,z3,z5,z7,z9,z11,mz53,mz73,mz533};
seeds={ {2}->z2,{3}->z3,{5}->z5,{7}->z7,{9}->z9,{11}->z11,{5,3}->mz53,{7,3}->mz73,{5,3,3}->mz533};
red[w_]:=reduced[can[w]];
make[n_] := Module[{un,xx,eq,co,rr,mat,col,vals,mon,sol},
 un=DeleteDuplicates[can /@ words[n]];
 xx=Array[x,Length[un]];
 Do[q[un[[i]]]=xx[[i]],{i,Length[un]}];
 eq=Reap[
   Do[If[Total[First[r]]==n,Sow[q[can[binary[First[r]]]]-Last[r]]],{r,seeds}];
   Do[Sow[Total[q/@(can /@ sh[u,v])]-red[u]red[v]];
      Sow[Total[q/@(can /@ stuff[u,v])]-red[u]red[v]],
      {i,2,Floor[n/2]},{u,words[i]},{v,words[n-i]}];
   (* In each product with zeta(1) the first term is the same divergent word. *)
   If[n>=3,Do[Sow[Total[q/@(can /@ Rest[sh[{1},v]])]-Total[q/@(can /@ Rest[stuff[{1},v]])]],{v,words[n-1]}]];
 ][[2,1]];
 check[FreeQ[eq,_q|_reduced],{"unknown words",n,Take[Cases[eq,_q|_reduced,Infinity],UpTo[5]]}];
 {co,mat}=CoefficientArrays[eq,xx];
 col=Normal@CoefficientRules[#,zletters]& /@ Normal[-co];mon=Union[Flatten[Keys/@col,1]];
 rr=Table[Lookup[Association[c],Key[m],0],{c,col},{m,mon}];
 Print[{n,Dimensions[mat],Length[mon]}];
 check[MatrixRank[mat,Modulus->1000003]==Length[un],{"independence",n}];
 sol=Quiet@LinearSolve[mat,rr];
 check[MatrixQ[sol] && mat.sol==rr,{"system",n}];
 vals=sol.(Times@@(zletters^#)& /@ mon);
 Do[reduced[un[[i]]]=Expand[vals[[i]]],{i,Length[un]}];
 Print[{n,red[binary[{n}]]}]];
Do[make[k],{k,2,11}];
