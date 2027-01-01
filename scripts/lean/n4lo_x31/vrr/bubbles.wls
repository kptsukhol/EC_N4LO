(* Four-body moments with a virtual bubble or a one-mass triangle. Arguments: vrr.json, output directory. *)
ClearAll["Global`*"];
If[$VersionNumber<15, Exit[2]];
{source,dir}=Take[$CommandLine,-2];
SetAttributes[assert,HoldAll];
assert[test_]:=If[!TrueQ[test],Print["Failed at ",id," ",HoldForm[test]];Exit[1]];
data=Import[source,"RawJSON"];
assert[ListQ[data]&&Length[data]>0];
slots[v_] := Flatten@Position[Take[v,4],Except[0],{1},Heads->False];
parts=Range[4];
dot[i_,j_] := If[i==j,0,sp[Min[i,j],Max[i,j]]];
virt[g_]:=Pick[g["den"],Last/@g["den"],1];
(* The Feynman parameter weights at shifts 0, A, A+B are -e, 1, -e.
   Numerators containing l^2 leave a scaleless on-shell bubble. *)
tri[{},a_,b_]:=1;
tri[{i_},a_,b_]:=(dot[i,a]-e (dot[i,a]+dot[i,b]))/(1-2e);
tri[{i_,j_},a_,b_]:=((1-2e)^2 tri[{i},a,b]tri[{j},a,b]+dot[i,a]dot[j,a]-
 e (dot[i,a]+dot[i,b])(dot[j,a]+dot[j,b])+e dot[i,j]dot[a,b])/((1-2e)(2-2e));
(* Pinching the middle propagator gives a bubble. Contract its rank-one numerator separately. *)
Do[assert[Together[tri[{1,i},1,2]+e(dot[i,1]+dot[i,2])dot[1,2]/(2(1-2e))]===0],{i,4}];
integer[s_]:=(assert[StringMatchQ[s,RegularExpression["-?[0-9]+"]]];ToExpression[s]);
cf[poly_] := Total[KeyValueMap[integer[#2] d^integer[#1]&,poly]];
reduce[g_] := Module[{vs=g["den"],ps=g["pow"],xs=g["extra"],pp,ext,num,n,loop,term,a,b},
 loop=virt[g];n=Length[loop];
 assert[Last[loop]=={0,0,0,0,1}&&Pick[ps,Last/@vs,1]==ConstantArray[1,n]];
 assert[AllTrue[Flatten[Most/@loop],MemberQ[{-1,0},#]&]];
 pp=slots[First[loop]];
 ext=Flatten[MapThread[ConstantArray,{slots/@Pick[vs,Last/@vs,0],Pick[ps,Last/@vs,0]}],1];
 assert[AllTrue[xs,Total[#]==2&&AllTrue[#,MemberQ[{0,1},#]&]&]];
 If[n==3,
   a=First@slots[loop[[2]]];assert[MemberQ[pp,a]&&Length[pp]==2];
   b=First@DeleteCases[pp,a];AppendTo[ext,pp]];
 term[{powers_,co_}]:=Module[{list,ii,sc},
   list=Flatten[MapThread[ConstantArray,{xs,powers}],1];
   ii=Flatten[slots/@Select[list,Last[#]==1&]];
   sc=Times@@(dot@@slots[#]&/@Select[list,Last[#]==0&]);
   assert[Length[ii]<n];
   sc cf[co] If[n==3,(1-2e)/e tri[ii,a,b],
     If[ii=={},1,Sum[dot[First[ii],j],{j,pp}]/2]]
 ];
 num=Total[term/@g["terms"]];
 {pp,ext,num}
];
choose[{pp_,ext_,num_}] := Module[{den=Append[ext,pp],cand,other},
 cand=Select[parts,Function[i,AllTrue[den,Length[#]!=3||FreeQ[#,i]&]]];
 If[MemberQ[ext,{}],AppendTo[den,{1}]];
 Do[
  other=Union[Flatten@Select[den,(Length[#]==2&&MemberQ[#,i])||Length[#]==1&]];
  other=DeleteCases[other,i];
  If[Length[other]<=1,Return[Join[{i},other,Complement[parts,Prepend[other,i]]],Module]],
 {i,cand}];{}
];
(* Gamma[n+c e] = rational(e) gm[c]. Keep gm unexpanded until actual pole depths are known. *)
ga[a_]:=ga[a]=Module[{n=a/.e->0,c=Coefficient[a,e]},assert[IntegerQ[n]&&IntegerQ[c]&&(c!=0||n>0)];
 If[c==0,1,gm[c]] If[n>0,Product[j+c e,{j,n-1}],1/Product[j+c e,{j,n,0}]]];
bt[a_,b_]:=ga[a]ga[b]/ga[a+b];
base=bt[2-2e,2-2e]bt[1-e,2-2e]bt[1-e,1-e]^2;
(* Conditional r,T mean. With a tag inside the jet the hypergeometric sum is finite after Gauss summation. *)
angular[a_,b_,c_,f_,m_] := angular[a,b,c,f,m]=Module[{n=Expand[b-c-f]},
 If[m==0,Return[bt[a,b]bt[c,f]]];
 assert[IntegerQ[n]&&n>=0];
 bt[a,b]bt[c,f] Sum[Binomial[n,j] Pochhammer[m,j] Pochhammer[f,j]/Pochhammer[c+f,j] *
  ga[a+b]ga[Expand[a+b-m-f-j]]/(ga[a+b-m]ga[a+b-f]),{j,0,n}]
];
moment[{u_,w_,z_,zz_,v_,vv_,r_,rr_,k_,m_}] := Module[{h=k/2},
 If[OddQ[k],Return[0]];
 (Pochhammer[1/2,h]/Pochhammer[1-e,h]) *
 bt[1-e+z+h,2-2e+zz]bt[1-e+v+h,1-e+vv+h]*
 angular[2-2e+u,2-2e+w,1-e+r+h,1-e+rr+h,-m]/base
];
vars={u,w,z,zz,v,vv,r,rr,h,y};
chart[{pp_,ext_,num_},{a_,b_,c_,f_}]:=Module[{map,den,pos,cr,dp,terms},
 map={dot[a,b]->w zz r,dot[a,c]->w (v rr+z vv r+2 h),dot[a,f]->w (vv rr+z v r-2 h),
 dot[b,c]->u zz v,dot[b,f]->u zz vv,dot[c,f]->u z};
 den[x_] := Switch[Length[x],4,1,3,u,2,dot@@x/.map,0,If[a==1,w,zz y]];
 dp[x_] := Module[{p=den[x]},assert[Head[p]=!=Plus&&FreeQ[p,_Plus]];Exponent[p,#]&/@vars];
 pos=Total[Prepend[dp/@ext,e dp[pp]]];
 cr=CoefficientRules[Expand[num/.map/.d->4-2e],vars];
 terms=Total[Map[(Last[#]moment[First[#]-pos])&,cr]];
 Factor[terms]
];
supported[loop_]:=Length[loop]==2||Length[loop]==3&&Length/@(slots/@loop)=={2,1,0};
bids=Select[Range[Length[data]],supported[virt[data[[#]]]]&];
red=Association@Table[i-1->Block[{id=i-1},reduce[data[[i]]]],{i,bids}];
charts=Select[Map[choose,red],Length[#]==4&];
Print["bubble and triangle reductions ",Length[red]," analytic charts ",Length[charts]];
Export[FileNameJoin[{dir,"covered.json"}],Keys[charts],"RawJSON","Compact"->True];
Put[KeyDrop[red,Keys[charts]],FileNameJoin[{dir,"remaining_moments.wl"}]];
results=Association@KeyValueMap[Function[{i,perm},i->Block[{id=i},chart[red[i],perm]]],charts];
save[x_,file_]:=Export[FileNameJoin[{dir,file}],ToString[x,InputForm,PageWidth->Infinity]<>"\n","Text"];
save[results,"bubble_moments.wl"];
volume=ga[1-e]^3 ga[2-2e]/(ga[4-4e] ga[3-3e]);
bubble=ga[e]ga[1-e]^2/ga[2-2e];
total=Together[Total[Values[results]] volume bubble/(2-2e)];
save[total,"bubble_total.wl"];
lo=Exponent[Numerator[total],e,Min]-Exponent[Denominator[total],e,Min];
Print["lowest power ",lo];
expanded=total/.gm[c_]:>Exp[-EulerGamma c e+Sum[(-c e)^n Zeta[n]/n,{n,2,1-lo}]];
ans=Expand[Normal[Series[expanded Exp[3 EulerGamma e] Cos[Pi e],{e,0,1}]]];
assert[FreeQ[ans,EulerGamma|_gm|_Gamma]];
Print["sum ",InputForm[ans]];
save[ans,"bubble_series.wl"];
Export[FileNameJoin[{dir,"d16.json"}],N[Values[results]/.gm[c_]:>Gamma[1-6c]/.e->-6],"RawJSON"];
