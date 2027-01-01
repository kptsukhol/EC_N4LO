(* Five-body tagged averages with one mass raised to a noninteger power. *)
ClearAll["Global`*"];
If[$VersionNumber<15,Exit[2]];
rrr=FileNameJoin[{DirectoryName[$InputFileName],"..","..","n4lo_x31","rrr","nested.wls"}];
ToExpression[First@StringSplit[Import[rrr,"Text"],"inputs=Import"]];
SetDirectory[Last[$CommandLine]];
rows=Import["moments.json","RawJSON"];
check[AssociationQ[rows],rows];
h=1-e;
Clear[rf];
ga[x_]:=ga[x]=Module[{n=x/.e->0,c=Coefficient[x,e]},
 check[IntegerQ[n]&&IntegerQ[c]&&(n>0||c!=0),{x,n,c}];
 If[c==0,1,gm[c]] If[n>0,Product[j+c e,{j,n-1}],1/Product[j+c e,{j,n,0}]]];
rf[_,0]=1;
rf[x_,n_]:=rf[x,n]=ga[x+n]/ga[x];
dot[i_,j_]:=s[2^(i-1),2^(j-1)];
sub=Flatten@Table[Symbol["s"<>ToString[i]<>ToString[j]]->dot[i,j],{i,5},{j,i+1,5}];
loop=Array[Symbol["t"<>ToString[#]]&,5];
(* D0=l^2,D1=(l+a)^2,D2=(l+a+b)^2. The shifts in the numerator are negative. *)
av[i_,a_,b_]:=-dot[i,a]+e (dot[i,a]+dot[i,b]);
tri[{},a_,b_]:=1;
tri[{i_},a_,b_]:=av[i,a,b]/(1-2e);
tri[{i_,j_},a_,b_]:=(av[i,a,b]av[j,a,b]+dot[i,a]dot[j,a]-
 e (dot[i,a]+dot[i,b])(dot[j,a]+dot[j,b])+e dot[i,j]dot[a,b])/((1-2e)(2-2e));
(* Cut D0 and D2 in the parent rest frame. Weight the polar angle by 1/(1-y). *)
polar[i_]:=-((1+y)dot[i,1]+(1-y)dot[i,2])/2;
perp[i_,j_]:=(dot[i,1]dot[j,2]+dot[i,2]dot[j,1]-dot[1,2]dot[i,j])/(2(2-2e));
cut[f_]:=Together[Expand[f]/.{y^2->1/(1-2e),y->1/(1-2e)}];
Do[
 check[cut[polar[i]-tri[{i},1,2]]===0,i];
 check[cut[polar[i]polar[j]+(1-y^2)perp[i,j]-tri[{i,j},1,2]]===0,{i,j}],
 {i,5},{j,i,5}];
reduce[row_]:=Module[{vs=row["loops"],num,indices,a,b,coeff,term},
 indices=FromDigits/@Characters[Last[vs]];
 num=ToExpression[row["num"]]/.sub/.d->4-2e;
 If[Length[vs]==2,
  check[FreeQ[num,u]&&Exponent[num/.Thread[loop->w loop],w]<=1,id];
  Return[Factor[num/.Thread[loop->Table[-Total[dot[i,#]&/@indices]/2,{i,5}]]]]];
 check[Length[vs]==3&&Length[indices]==2,id];
 a=FromDigits[vs[[2]]];b=First@DeleteCases[indices,a];
 coeff=CoefficientRules[num/.u->0,loop];
 term[r_]:=Module[{ii=Flatten[MapThread[ConstantArray,{Range[5],First[r]}]]},
   check[Length[ii]<=2,id];Last[r] tri[ii,a,b]];
 Factor[(1-2e)/e Total[term/@coeff]]];
average[row_]:=Module[{tree=row["tree"],den=row["den"],ins,cross,jedge,ids={1,2,4,8,16},p,path,vars,eval,terms,q,a,b,l,r},
 ins=Total[2^(FromDigits[#]-1)&/@Characters[Last[row["loops"]]]];
 cross=!MemberQ[First/@den,ins];
 p=reduced[id]/x[31] (Times@@(m[#[[1]]]^(-#[[2]])& /@ den));
 path=Select[tree,OddQ[First[#]]&];
 If[cross,
    jedge=FirstPosition[path[[All,3]],ins-1];
    check[ListQ[jedge]&&Last[path[[First[jedge]]]]>0,id];
    jedge=First[jedge]];
 Do[{q,a,b}=Take[node,3];ids=Complement[ids,{a,b}];
    p=Factor[merge[p,node,ids]];AppendTo[ids,q],{node,Complement[tree,path]}];
 Do[ids=DeleteCases[ids,node[[3]]];p=Factor[split[p/x[node[[1]]]^Last[node],node,ids]],{node,Reverse[path]}];
 check[FreeQ[p,_s|_t],{id,p}];
 vars=Join[m/@DeleteCases[tree[[All,1]],31],z/@Rest[path[[All,1]]],{x[path[[1,1]]]}];
 eval[term_]:=Module[{ex=Exponent[term,#]& /@ vars,c,idx,i,j,k},
   c=Cancel[term/(Times@@(vars^ex))];
   check[FreeQ[c,_m|_x|_z],term];
   idx=AssociationThread[vars,ex];
   If[cross,
      idx[x[path[[1,1]]]]-=e;Do[idx[z[path[[j,1]]]]+=e,{j,2,jedge}],
      idx[m[ins]]-=e];
   Do[{q,a,b,l,r}=node[[{1,2,3,5,6}]];
      {i,j,k}=Lookup[idx,{m[a],m[b],If[a==1,x[q],z[q]]},0];
      c*=moment[l,r,i,j,k,Last[node]+If[cross&&q==path[[jedge,1]],e,0]];
      If[q!=31,idx[m[q]]+=i+j+If[a==1,k,0]],{node,tree}];
   c];
 terms=Expand[p];
 Factor[Total[eval/@If[Head[terms]===Plus,List@@terms,{terms}]]/.d->4-2e]];
pinch[row_]:=Module[{num=reduce[row],edges=Lookup[row,"pinch",{}],mass},
 If[edges=={},Return[num]];
 mass[edge_]:=Total[dot@@@Subsets[FromDigits/@Characters[edge],{2}]];
 num=Cancel[num/(Times@@(mass/@edges))];
 check[FreeQ[Denominator[num],_s],id];num];
reduced=Association@KeyValueMap[Function[{key,row},Block[{id=key},key->pinch[row]]],rows];
Export["sample_input.json",ToString[Factor[#/.Reverse/@sub/.e->-4],InputForm]&/@reduced,"RawJSON"];
values=Association@KeyValueMap[Function[{key,row},Block[{id=key},Print[key];key->average[row]]],rows];
Export["averages.json",ToString[#,InputForm]&/@values,"RawJSON"];
vol=ga[h]^4 ga[2h]/(ga[4h]ga[5h]);
bubble=ga[e]ga[h]^2/ga[2h];
total=Together[vol bubble Total[Values[values]]/(2h)];
lo=Exponent[Numerator[total],e,Min]-Exponent[Denominator[total],e,Min];
Print["lowest power ",lo];
series=Expand[Normal[Series[(total/.gm[c_]:>Exp[-EulerGamma c e+Sum[(-c e)^n Zeta[n]/n,{n,2,-lo}]])Exp[4 EulerGamma e]Cos[Pi e],{e,0,0}]]];
check[FreeQ[series,EulerGamma|_gm|_Gamma|d]&&Complement[Variables[Together[series]//Numerator],{e,Pi,Zeta[3],Zeta[5]}]==={},series];
Print[InputForm[series]];
Export["bare.json",Association@Table[ToString[k]->ToString[Coefficient[series,e,k],InputForm],{k,lo,0}],"RawJSON"];
