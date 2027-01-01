(* Uniform massless phase-space average at q^2=1, x1=2 q.p1. *)
check[ok_,detail_] := If[!TrueQ[ok],Print["Nested integral failed: ",detail];Exit[1]];
m[31]=1;
m[a_Integer] /; BitAnd[a,a-1]==0 := 0;
s[i_,i_] := 2m[i];
s[i_Integer,j_Integer] /; i>j := s[j,i];
(* Average products of 2 v.p_i over a transverse sphere.
   cov returns 4 v^2 p_i(perp).p_j(perp) before dividing by the dimension. *)
angular[p_,ids_,dim_,cov_] := Module[{pair,vars=t/@ids},
  If[FreeQ[p,_t], Return[p]];
  pair[{}]=1;
  pair[l_]:=pair[l]=Sum[cov[First[l],l[[k]]] pair[Delete[l,{{1},{k}}]],{k,2,Length[l]}]/(dim+Length[l]-2);
  Total[Map[Function[r,If[OddQ[Total[First[r]]],0,
    Last[r] pair[Flatten[MapThread[ConstantArray,{ids,First[r]}]]]]],CoefficientRules[p,vars]]]];
(* Merge a pair of daughters away from the tag, retaining their invariant masses. *)
merge[p_,{q_,a_,b_,___},ids_] := Module[{r,v,rules,cov},
  r=(m[q]+m[a]-m[b])/(2m[q]); v=m[a]-r^2 m[q];
  rules=Join[{s[a,b]->m[q]-m[a]-m[b]},Flatten[Table[
    {s[a,i]->r s[q,i]+t[i],s[b,i]->(1-r)s[q,i]-t[i]},{i,ids}]]];
  cov[i_,j_] := v(2s[i,j]-s[q,i]s[q,j]/m[q]);
  angular[p/.rules,ids,d-1,cov]];
(* Split q -> a+b along the tag path, z[q]=x[a]/x[q]. *)
split[p_,{q_,a_,b_,___},ids_] := Module[{r,v,u,proj,cov,rules},
  If[a==1, Return[p/.s[1,b]->x[q]]];
  r=1/z[q]-1; u=m[q]-m[a]-m[b]-2r m[a]; v=m[b]-r u-r^2 m[a];
  proj[i_]:=Total[s[i,#]& /@ ids];
  cov[i_,j_]:=2v (s[i,j]-(proj[i] s[1,j]+proj[j] s[1,i])/x[a]+2m[a] s[1,i] s[1,j]/x[a]^2);
  rules=Join[{x[q]->x[a]/z[q],s[1,b]->r x[a]},
    Table[s[i,b]->r proj[i]+u s[1,i]/x[a]+t[i],{i,DeleteCases[ids,1]}]];
  angular[p/.rules,DeleteCases[ids,1],d-2,cov]];
rf[u_,n_Integer] := rf[u,n] = If[n>=0,Product[u+i,{i,0,n-1}],1/Product[u-i,{i,1,-n}]];
moment[l_,r_,i_,j_,k_,edge_] := moment[l,r,i,j,k,edge] = If[l==1,
  rf[(r-1)h,j] rf[2h,k]/rf[(r+1)h,j+k],
  rf[(l-1)h,i+k] rf[r h,j-edge]/rf[(l+r-1)h,i+j+k-edge] *
  rf[l h,i] rf[(r-1)h,j]/rf[(l+r)h,i+j]];
integrate[{tree_,den_,num_,pow_}] := Module[
 {ids={1,2,4,8,16},p,off,path,vars,eval,terms,out,q,a,b,l,r},
 p=x[31]^(-pow) (Times@@(m[#[[1]]]^(-#[[2]])& /@ den)) *
    (Times@@((Total[s@@@Subsets[#[[1]],{2}]])^#[[2]]& /@ num));
 path=Select[tree,OddQ[First[#]]&];off=Complement[tree,path];
 Do[{q,a,b}=Take[node,3];ids=Complement[ids,{a,b}];
    p=merge[p,node,ids];AppendTo[ids,q],{node,off}];
 (* A crossing edge to the emitted massless leg equals x[q](1-z[q]). *)
 Do[ids=DeleteCases[ids,node[[3]]];p=split[p/x[node[[1]]]^Last[node],node,ids],{node,Reverse[path]}];
 check[FreeQ[p,_s|_t],p];
 vars=Join[m/@DeleteCases[tree[[All,1]],31],z/@Rest[path[[All,1]]],{x[path[[1,1]]]}];
 eval[term_]:=Module[{ex=Exponent[term,#]& /@ vars,c,idx,i,j,k},
   c=Cancel[term/(Times@@(vars^ex))];
   check[FreeQ[c,_m|_x|_z],term];
   idx=AssociationThread[vars,ex];
   Do[{q,a,b,l,r}=node[[{1,2,3,5,6}]];
      {i,j,k}=Lookup[idx,{m[a],m[b],If[a==1,x[q],z[q]]},0];
      c*=moment[l,r,i,j,k,Last[node]];
      If[q!=31,idx[m[q]]+=i+j+If[a==1,k,0]],{node,tree}];
   c];
 terms=Expand[p];
 out=Factor[Total[eval/@If[Head[terms]===Plus,List@@terms,{terms}]]/.h->d/2-1];
 check[FreeQ[out,Indeterminate|ComplexInfinity] && Complement[Variables[{Numerator[out],Denominator[out]}],{d}]==={},out];
 ToString[out,InputForm]];
inputs=Import["input.json","RawJSON"];
Export["output.json",integrate/@inputs,"RawJSON"];
