(* Expand the two twisted derivatives in epsilon. Each recursion subtracts
   an ordinary primitive multiplied by a logarithmic connection. *)
SetDirectory[Environment["X31VVR"]];
dir=DirectoryName[$InputFileName]<>"/../../n4lo_x31/";
Get[dir<>"vvr_integration/system.wl"];
vvs=If[MemberQ[{"PE","NB"},f],Flatten[Get[f<>".full"]],Get[f<>".row"]];
order[u_]:=Exponent[Numerator[u],e,Min]-Exponent[Denominator[u],e,Min];
check[Length[vvs]===n];
p=Min[order/@DeleteCases[vvs,0]];
{lo,bc,low}=Get[f<>".bc"];
depth=If[f==="V",6,4]-p-lo;
Print["start ",{f,n,p,lo,depth}," ",SessionTime[]];

(* Collect a common denominator. The factors in e separate completely. *)
fac=FactorList[Denominator[#]]&/@vvs;
kin=Map[Association[Rule@@@Select[#,(!NumberQ[First[#]]&&FreeQ[#,e])&]]&,fac];
efac=Map[Times@@Power@@@Select[#,NumberQ[First[#]]||!FreeQ[#,e]&]&,fac];
check[FreeQ[efac,y|z]];
den=Merge[kin,Max];
factor[a_]:=Times@@KeyValueMap[Power,a];
diff[a_]:=diff[a]=Times@@KeyValueMap[#1^(#2-Lookup[a,#1,0])&,den];
Print["factors ",den];
idy[t_,a_,l_]:=Exponent[t/.l->l+a,l,Min];
dy=idy[factor[den]/.z->r-y,#,y]&/@poles;
dr=idy[factor[den]/.z->r-y,#,r]&/@{0,1,2};
sgn=Cancel[factor[den]/.z->r-y]/(Times@@((y-poles)^dy)Times@@((r-{0,1,2})^dr))//Cancel;
check[NumberQ[sgn]];
(* Expand numerators through the required e order in their original y,z
   variables. Rows use one common e denominator inverse per distinct factor. *)
inv[t_]:=inv[t]=With[{a=Exponent[t,e,Min]},
  {a,PadRight[CoefficientList[Normal[Series[e^a/t,{e,0,depth}]],e],depth+1]}];
entries=Table[If[u===0,{},Module[{a,cf,poly,cc},
  {a,cf}=inv[efac[[i]]];
  poly=Expand[Numerator[u] diff[kin[[i]]]/sgn];
  cc=CoefficientRules[poly,{e,y,z}];
  check[Min[cc[[All,1,1]]]>=p+a];
  Map[Function[q,With[{j=q[[1,1]]-p-a},
   If[j>depth,Nothing,{q[[1,2]],q[[1,3]],i,q[[2]] PadLeft[Take[cf,depth+1-j],depth+1]}]]],cc]
 ]],{i,n},{u,{vvs[[i]]}}]//Flatten[#,2]&;
maxpow=Max[Total/@entries[[All,{1,2}]]];
mon=Flatten[Table[{i,j},{i,0,maxpow},{j,0,maxpow-i}],1];
monidx=AssociationThread[mon,Range[Length[mon]]];
Print["expanded ",{dy,dr,maxpow,Length[entries]}," ",SessionTime[]];

(* Label (s-a)^m with m<0 by {a,m} and s^m by {0,m} otherwise. *)
basis[loc_,d_,j_]:=Join[Flatten[MapThread[Table[{#1,-i},{i,1,#2}]&,{loc,d}],1],
 Table[{0,i},{i,0,Max[j,0]}]];
eval[set_,var_]:=((var-First[#])^Last[#]&/@set);
mul[{a_,k_}]:={{{If[k===-1,0,a],k+1},1},{{a,k},a}};
div[{a_,k_},b_]:=Which[
 k>=0,Join[{{{b,-1},If[k===0,1,b^k]}},Table[{{0,k-1-i},If[i===0,1,b^i]},{i,0,k-1}]],
 a===b,{{{a,k-1},1}},
 True,Join[{{{b,-1},(b-a)^k}},Table[{{a,-i},-(b-a)^(k+i-1)},{i,1,-k}]]];
step[{a_,k_},b_]:=If[k===-1,{},Map[{First[#],Last[#]/(k+1)}&,div[{a,k+1},b]]];
(* The degree bounds permit intermediate terms before cancellations.
   Each operator application is checked below with exact rational probes. *)
yb=basis[poles,dy,maxpow-Total[dy]];
rb=basis[{0,1,2},dr+Total[dy]+1,maxpow+1];
{ny,nr}=Length/@{yb,rb};
rid=IdentityMatrix[nr,SparseArray];rz=0rid;
yid=IdentityMatrix[ny,SparseArray];
ymap=AssociationThread[yb,Range[ny]];rmap=AssociationThread[rb,Range[nr]];
op[set_,map_,fun_]:=Module[{width=Length[set],out,idx},
 out=ConstantArray[0,{width,width}];
 Do[Do[idx=map[First[q]];If[IntegerQ[idx],out[[i,idx]]+=Last[q]],{q,fun[set[[i]]]}],{i,width}];out];
rm=SparseArray[op[rb,rmap,mul]];
rd=Table[SparseArray[op[rb,rmap,div[#,b]&]],{b,0,2}];
tr[cf_]:=tr[cf]=Module[{q=Factor[cf],pw,c,b},
 If[NumberQ[q],Return[q rid]];
 pw=Exponent[Numerator[q],r]-Exponent[Denominator[q],r];
 b=SelectFirst[{0,1,2},NumberQ[Cancel[q/(r-#)^pw]]&];
 c=Cancel[q/(r-b)^pw];check[NumberQ[c]];
 c MatrixPower[If[pw>0,rm-b rid,rd[[1+b]]],Abs[pw]]
 ];
yop[fun_]:=SparseArray[ArrayFlatten[Map[tr,op[yb,ymap,fun],{2}]]];
ym=yop[mul];zm=KroneckerProduct[yid,rm]-ym;
yd=Table[yop[div[#,b]&],{b,poles}];
zt=Table[yop[step[#,b]&],{b,poles}];
rt=Table[SparseArray[op[rb,rmap,step[#,b]&]],{b,0,2}];
Print["operators ",{ny,nr}," ",SessionTime[]];

(* Convert the common monomial numerator to the product basis. *)
unit=SparseArray[{{ymap[{0,0}],rmap[{0,0}]}->1},{ny,nr}];
seed=unit;
Do[Do[seed=seed.rd[[j]],{dr[[j]]}],{j,3}];
seed=Flatten[seed];
Do[Do[seed=seed.yd[[j]],{dy[[j]]}],{j,4}];
blocks=NestList[#.ym&,seed,maxpow];
convert=SparseArray[Flatten[Table[NestList[#.zm&,blocks[[i+1]],maxpow-i],{i,0,maxpow}],1]];
Print["converted ",Dimensions[convert]," ",SessionTime[]];
edge={};
probes={{7/11,3/11},{11/17,4/17}};
Do[
  point={r->pt[[1]],y->pt[[2]],z->pt[[1]]-pt[[2]]};
  test=Flatten[Outer[Times,eval[yb,y],eval[rb,r]]]/.point;
  bv=(If[Last[#]==-1,0,(y-First[#])^(Last[#]+1)/(1+Last[#])]&/@yb)/.point;
  br=(If[Last[#]==-1,0,(r-First[#])^(Last[#]+1)/(1+Last[#])]&/@rb)/.point;
  (* A finite power basis truncates the maps near its outer edge. Verify
     that all affected rows carry zero weight at every iteration. *)
  edge=Union[Flatten[Table[Position[Normal[zt[[j]].test]-
       Flatten[Outer[Times,bv,eval[rb,r]/.point]]/((y-poles[[j]])/.point),
        Except[0],{1},Heads->False],{j,4}]],edge];
  Do[check[Normal[rt[[j]].(eval[rb,r]/.point)]===br/((r+1-j)/.point)],{j,3}];
  check[Normal[convert.test]===((sgn (y^#[[1]] z^#[[2]])/factor[den]&/@mon)/.point)];
 ,{pt,probes}];
Print["monomial probes passed ",SessionTime[]];

(* Residues pull out the logarithmic rows. *)
logs1=Table[With[{j=ymap[{b,-1}]},Range[(j-1)nr+1,j nr]],{b,poles}];
logs2=Table[rmap[{b,-1}],{b,0,2}];
getLogs[u_]:=SparseArray[Join@@Table[u[[All,idx]],{idx,logs1}]];
cin=Transpose/@inner;cout=Transpose/@outer;
sin=0;sout=0;
(* Group polynomial entries with duplicate monomials before sparse assembly. *)
coeff=GroupBy[entries,({#[[3]],monidx[#[[{1,2}]]]}&)->Last,Total];
ce=Keys[coeff];cv=Transpose[Values[coeff]];
Print["grouping ",Length[ce]," ",SessionTime[]];
kk=Table[
  numer=SparseArray[Thread[ce->cv[[lev+1]]],{n,Length[mon]}];
  aa=numer.convert-sin;
  check[Union[Flatten[Normal[aa[[All,edge]]]]]==={0}];
  sin=Total[Table[cin[[j]].aa.zt[[j]],{j,4}]];
  bb=getLogs[aa]-sout;
  sout=Total[Table[cout[[j]].bb.rt[[j]],{j,3}]];
  Print[lev," ",SessionTime[]," ",ByteCount[aa]];
  Normal[Transpose[bb[[All,logs2]]]]
 ,{lev,0,depth}];
check[Dimensions[kk]==={depth+1,3,4n}&&FreeQ[kk,r|e|y|z]];
Print[Map[Count[#,Except[0]]&,kk,{2}]];
If[FileExistsQ[f<>".series"],check[Get[f<>".series"]==={p,kk}];Print["existing series reproduced"]];
Put[{p,kk},f<>".fast"];
