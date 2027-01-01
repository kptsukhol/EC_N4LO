(* Integrate the seven diagonal ggg groups by recursive two-body phase space. *)
check[ok_] := If[!TrueQ[ok], Print["Failed check"]; Exit[1]];
dir = Directory[];
raw = Import[FileNameJoin[{dir, "ggg.json"}], "RawJSON"];
keys = Select[Keys[raw], Length[DeleteDuplicates[StringSplit[#, ","]]] == 4 &];
maps = Import[FileNameJoin[{dir,"ggg.maps.json"}],"RawJSON"];
check[Length[keys] == 7 && AllTrue[maps,(#[[1]]==#[[2]]) == MemberQ[keys,Last[#]]&]];
(* h=(d-2)/2. Include Born divisor and use a placeholder X for 2 q.p1. *)
source[key_] := Factor[ToExpression[raw[key]]/((d-2)*X*(Times@@(ToExpression /@ Rest[StringSplit[key,","]])))/.d->2+2h];
(* Joint moments of A=P^2/Q^2, B=R^2/Q^2, z=P.p1/Q.p1 for Q -> P+R. *)
rf[a_,n_] := If[n>=0, Product[a+k,{k,0,n-1}],1/Product[a-k,{k,1,-n}]];
joint[m_,n_,i_,j_,k_] := rf[(m-1)h,i+k] rf[n h,j]/rf[(m+n-1)h,i+j+k] *
  rf[m h,i] rf[(n-1)h,j]/rf[(m+n)h,i+j];
avg[f_,vars_,moment_] := Module[{p=Expand[Cancel[f]],terms,idx},
  terms=If[Head[p]===Plus,List@@p,{p}];
  Factor[Total[Table[idx=Exponent[term,#]& /@ vars;
     With[{c=Cancel[term/(Times@@(vars^idx))]}, check[FreeQ[c,Alternatives@@vars]]; c (moment@@idx)],{term,terms}]]]];
branch[f_,A_,B_,z_,m_,n_] := avg[f,{A,B,z},joint[m,n,##]&];
beta[f_,x_,a_,b_] := avg[f,{x},rf[a,#]/rf[a+b,#]&];

(* R123 -> (12)+3 or 1+(23), T=s123. *)
inner[f_,True] := branch[f/.{s12->T w,s13->T w(1-u)/u,s23->T(1-w/u)},w,unused,u,2,1];
inner[f_,False] := beta[beta[f/.{s12->T(1-w)u,s13->T(1-w)(1-u),s23->T w},u,h,h],w,h,2h];
(* R1234 -> R123 + 4. Average p4 around the tag, leaving z=R123.p1/R1234.p1. *)
chain[f_,mode_] := Module[{b,r,c,t},
  b=Cancel[f/.{s15->X(1-v),s1234->S,s123->T,s34->S-T-s14-s24}];
  check[Exponent[b,s24]<=1];
  r=s12+s13;
  c=Cancel[b/.s24->(s12+s23)s14/r + (S-T-2T s14/r)s12/r /. s14->r(1-z)/z];
  t=inner[c,mode];
  branch[branch[t/.T->a S,a,unused,z,3,1],S,unused,v,4,1]];
(* q -> R123 + R45. First average over the R45 decay. *)
fork[f_,mode_] := branch[inner[f/.{s15->X(1-v)/2,s123->T},mode],T,s45,v,3,2];

(* q -> R1234 + 5, R1234 -> 1 + R234. *)
outer[f_] := Module[{b},
  b=Cancel[f/.{s15->X(1-v),s1234->S,s234->T,s24->T(1-w)-s34,s23->T w,s13->(S-T)(1+w)/4}];
  branch[beta[beta[b/.T->a S,w,h,2h],a,2h,2h],S,unused,v,4,1]];
(* q -> R12 + R345. First symmetrize under 3 <-> 4 and then average p5. *)
pair[f_] := Module[{b},
  b=(f+(f/.{s13->s14,s14->s13,s35->s45,s45->s35}))/2;
  b=Cancel[b/.{s345->B,s34->B w,s45->B(1-w)-s35,s14->(1-v)X-s13-s15}];
  check[FreeQ[b,s13|s35] && Exponent[b,s15]<=1];
  branch[beta[b/.s15->(1-v)X(1-w)/2,w,h,2h],s12,B,v,2,3]];
integrate[key_] := Module[{f=source[key],result},
  result=Which[
    !FreeQ[f,s2345] || f===0,f,
    !FreeQ[f,s234],outer[f],
    !FreeQ[f,s345],pair[f],
    !FreeQ[f,s1234],chain[f,!FreeQ[f,s12^(-1)]],
    True,fork[f,!FreeQ[f,s12^(-1)]]];
  Print[key," ",result];
  check[Variables[{Numerator[result],Denominator[result]}] === If[result===0,{},{h}]];
  result];
values = AssociationMap[integrate, keys];
volume = Exp[3 EulerGamma e] Gamma[h]^4 Gamma[2h]/(Gamma[5h] Gamma[4h])/.h->1-e;
all=Append[values,"diagonal_sum"->Factor[Total[Values[values]]]];
answer=Map[Function[x,<|"phase_average"->ToString[x,InputForm],
    "B3_through_e1"->ToString[Expand[Normal[Series[volume (x/.h->1-e),{e,0,1}]]/. PolyGamma[2,m_Integer]:>2(HarmonicNumber[m-1,3]-Zeta[3])],InputForm]|>],all];
Print[answer["diagonal_sum"]];
Export[FileNameJoin[{dir,"diagonal.json"}],answer,"RawJSON"];
