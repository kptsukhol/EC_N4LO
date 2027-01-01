(* Independent scalar boundary check. No detector or graph numerator enters. *)
If[$VersionNumber<15,Exit[1]];
SetDirectory[Environment["X31VVR"]];
check[t_]:=If[!TrueQ[t],Exit[1]];
Get["definitions.wl"];
rotate[m_,v_]:=Module[{powers=NestList[m.#&,IdentityMatrix[Length[m]],8]},
 Table[Expand[Total[Table[(I Pi)^j/j! (powers[[j+1]].v[[k-j+1]]),{j,0,k}]]],{k,0,8}]];
jump[m_,v_]:=Module[{powers=NestList[m.#&,m,8]},
 Table[Expand[Total[Table[(I Pi)^j/(j+1)! (powers[[j+1]].v[[k-j+1]]),{j,0,k,2}]]],{k,0,8}]];
transfer[a_,b_,v_]:=Module[{step},
 step[{},k_]:=v[[k+1]];
 step[w_,k_]:=step[w,k]=If[First[w]==0,a,b].step[Rest[w],k];
 Table[Expand[Total[Table[Total[Table[g[w]step[w,k-j],{w,Tuples[{0,1},j]}]],{j,0,k}]]],{k,0,8}]];
(* Continue across x=0 at y small and take the regularized value at 1-z=0. *)
corner[my_,mz_,mbz_,v_,rot_:rotate]:=Module[{a,b,t},
 a=transfer[mz+mbx,mx+mbz,v];
 b=transfer[my,mx,a];
 t=transfer[mx,mbz,rot[mx,b]];
 Expand[t.Transpose[mbz]]];
Do[
 {mx,my,mz,mbx,mby,mbz}=Get[Environment["CANONICAL"]<>"/"<>family<>".m"];
 c=Get[Environment["CANONICAL"]<>"/"<>family<>".c"];
 lo=Min[#[[4]]&/@c];
 c=MapIndexed[If[#[[5]]==lo+8,SeriesData[eps,0,Append[#[[3]],missing[family,First[#2]]],#[[4]],lo+9,1],#]&,c];
 b=Table[Expand[SeriesCoefficient[c,{eps,0,lo+k}]/.Mzv[m_]:>Zeta[m]],{k,0,8}];
 v0=transfer[my,mbx,rotate[my,b]].Transpose[mbx];
 v1=corner[my,mz,mbz,b];
 v2=corner[mz,my,mby,transfer[my,mz,b]];
 j0=transfer[my,mbx,jump[my,b]].Transpose[mbx];
 j1=corner[my,mz,mbz,b,jump];
 j2=corner[mz,my,mby,transfer[my,mz,b],jump];
 result=Expand[{v0,v1,v2,j0,j1,j2}];
 vars=Union[Cases[b,_missing,Infinity]];
 eqs=DeleteCases[Union[Flatten[result]],0];
 check[MatrixRank[Outer[D,eqs,vars]]==Length[vars]];
 solutions=Solve[Thread[eqs==0],vars];
 check[Length[solutions]==1];
 subs=First[solutions];
 check[FreeQ[Last/@subs,_missing]];
 errs=Expand[result/.subs];
 check[Union[Flatten[errs]]==={0}];
 Print[family," residual counts ",Count[Flatten[#],Except[0]]&/@errs," ranks ",
       MatrixRank[Outer[D,Flatten[result],vars]]," / ",Length[vars]," ",TimeUsed[]];
 Put[subs,family<>".support"];
,{family,{"PA","NA","NB"}}];
