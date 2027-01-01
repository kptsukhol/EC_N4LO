(* Full CF^3 control from the independent commuting-generator source. *)
If[$VersionNumber<15,Exit[2]];
{fff,ab}=Take[$CommandLine,-2];
check[cond_]:=If[!TrueQ[cond],Print["Failure ",HoldForm[cond]];Exit[1]];
SetAttributes[check,HoldAll];
ref=Select[Import[ab,"RawJSON"],#["channel"]=="qqgg"&];
test=Import[fff,"RawJSON"];
check[Length[ref]==170&&Length[test]>0];
pol[x_]:=Module[{y=x["num"]},
 check[StringMatchQ[y,RegularExpression["[s0-9tdu+*/^()-]+"]]];
 check[x["tag"]===1];ToExpression[y]];
table[records_]:=GroupBy[records,#["den"]&->pol,Total];
diff=Merge[{table[test],Map[-#&,table[ref]]},Expand[Total[#]]&];
check[Union[Values[diff]]==={0}];
Print["CF^3 control passed for ",Length[diff]," distinct supports."];
Do[
 η=DiagonalMatrix[Join[{1},ConstantArray[-1,d-1]]];
 P=UnitVector[d,1];
 outer[p_,q_]:=Outer[Times,p,q];
 swap[u_]:=Transpose[u,{2,3,1}];
 cubic[u_,v_,w_]:=outer[η,u-v]+swap[outer[η,v-w]]+swap[swap[outer[η,w-u]]];
 self[n_]:=Module[{a=(P+n)/2,b=(P-n)/2,h},
 h=cubic[-P,a,b];
 {Table[Tr[η.h[[i]].η.Transpose[h[[j]]]]/2,{i,d},{j,d}]+outer[a,b],
 4 (outer[a,b]+outer[b,a]-η/2)}];
 sums=Mean[self/@Join[Rest[IdentityMatrix[d]],-Rest[IdentityMatrix[d]]]];
 check[sums===Outer[Times,{(3 d-2)/(2(d-1)),-2(d-2)/(d-1)},η-outer[P,P]]]
,{d,4,10,2}];
Print["Gluon, ghost and quark bubble tensor checks passed."];
