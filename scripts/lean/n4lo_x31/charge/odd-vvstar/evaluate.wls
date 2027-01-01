If[$VersionNumber<15,Quit[1]];
Get[FileNameJoin[{Environment["vv"],"matrices.wl"}]];
check[cond_]:=If[!TrueQ[cond],Print["Failed: ",HoldForm[cond]]; Quit[1]];
(* Tangent at r=0. t=y/r, Y=y^-e, Z=z^-e, cc=Gamma(1+e) Gamma(1-e). *)
uu={1,1,Y,Z,Y+Z-1-cc Y Z,0,0};
uu2=Map[Function[p,Expand[Y Z Times@@uu[[p]]]],pairs];
beta[p_,q_,k_]:=beta[p,q,k]=Expand[Normal[Series[
 4/(1-2e)^2 Exp[Sum[e^n Zeta[n]/n (p^n+q^n-(p+q)^n + k(1+(-1)^n) + 2(-1)^n + 3 - 2*2^n),{n,2,7}]],
 {e,0,7}]]];
bd[expr_,i_]:=Total[Map[Function[t,With[{p=t[[1,1]],q=t[[1,2]],k=t[[1,3]]},t[[2]] beta[p,q,k] rho^(p+q) If[i==1,-1/p,1/q]]],CoefficientRules[expr,{Y,Z,cc}]]];
bc=Join[bd[#,1]&/@uu2,ConstantArray[0,28],bd[#,3]&/@uu2,ConstantArray[0,28]];
vec[m_]:=Coefficient[bc,rho,m];
Do[check[Union[Expand[outer[[1]].vec[m]+m vec[m]]]==={0}],{m,2,6}];
initial=Expand[bc/.rho->1];
lower=Expand[Sum[-vec[m]/m,{m,2,6}]];
(* K0 contains a separate e^-2 contribution at r=0. Remaining integrals are tangential GPL values. *)
g[{}]=1;
g[w_]:=g[w]=If[Last[w]!=0,G@@w,With[{s=Table[Insert[Most[w],0,j],{j,Length[w]}]},-Total[g/@DeleteCases[s,w]]/Count[s,w]]];
(* The integrated total inner derivative gives kin . J = 0.
   Confirm the boundary and all three connection matrices preserve this relation. *)
kin=Join[Sequence@@(Normal/@inner),2];
check[Union[Expand[kin.initial]]==={0}];
Do[check[MatrixRank[Join[kin,kin.mm]]==MatrixRank[kin]],{mm,outer}];
sys=Join[Normal[outer[[2]]],kin];
Do[
 kk=Get[col<>".series"];
 rt=Transpose[LinearSolve[Transpose[sys],Transpose[kk[[All,2]]]]];
 check[rt.sys===kk[[All,2]]];
 rt=rt[[All,1;;112]];
 pars=Transpose[{kk[[All,1]]-rt.outer[[1]],kk[[All,3]]-rt.outer[[3]]}];
 row[{i_},l_]:=pars[[l+1,1+i/2]];
 row[w_,l_]:=row[w,l]=row[Most[w],l].outer[[1+Last[w]]];
 answer=ConstantArray[0,8];
 Do[
  answer[[1+l]]+=Coefficient[pars[[l+1,1]].lower,e,0];
  Do[answer[[1+l+j]]+=Coefficient[pars[[l+1,1]].lower,e,j],{j,1,7-l}];
  Do[
    words=Tuples[Prepend[ConstantArray[{0,1,2},m-1],{0,2}]];
    Do[
      q=Expand[row[w,l].initial];
      If[q===0,Continue[]];
      Do[answer[[1+l+m+j]]+=g[w]Coefficient[q,e,j],{j,0,7-l-m}];
    ,{w,words}];
  ,{m,1,7-l}];
 ,{l,0,7}];
 Clear[row];
 answer=Expand[answer];
 Print[col," ",answer[[1;;4]]," lengths ",Length/@answer];
 Put[answer,col<>".result"];
,{col,{"FFF","FFA","FAA"}}];
