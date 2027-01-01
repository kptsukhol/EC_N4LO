(* Subtract exact rational primitives, solving the shifted residue system. *)
ibp[f_,s_,a_,m_]:=Module[{p,neg,pos,n,j,h,q,prim,logs,inv},
 n=Length[f];
 inv[res_,k_]:=inv[res,k]=SparseArray[Map[Together,Inverse[k IdentityMatrix[n,SparseArray]+e res],{2}]];
 p=Together[f];
 prim=ConstantArray[0,n];
 Print["start ",s," ",SessionTime[]," ",ByteCount[p]];
 Do[
  neg=Min[Map[Function[t,If[t===0,0,Exponent[Denominator[t]/.s->s+a[[j]],s,Min](-1)]],p]];
  If[neg>=-1,Continue[]];
  Print["pole ",j," ",neg," ",SessionTime[]];
  Do[
   h=Together[(s-a[[j]])^(-k) p]/.s->a[[j]];
   If[AllTrue[h,#===0&],Continue[]];
   q=Together[h.inv[m[[j]],k+1]];
   prim+=q (s-a[[j]])^(k+1);
   p=Together[p-h (s-a[[j]])^k-e (s-a[[j]])^(k+1) Sum[If[l==j,0,q.m[[l]]/(s-a[[l]])],{l,Length[a]}]];
  ,{k,neg,-2}];
 ,{j,Length[a]}];
 pos=Max[Map[Function[t,Exponent[Numerator[t],s]-Exponent[Denominator[t],s]],p]];
 Print["polynomial ",s," ",pos," ",SessionTime[]];
 Do[
  h=Map[Function[t,With[{de=Exponent[Denominator[t],s]},Coefficient[Numerator[t],s,de+k]/Coefficient[Denominator[t],s,de]]],p];
  q=Together[h.inv[Total[m],k+1]];
  prim+=q s^(k+1);
  p=Together[p-h s^k-e s^k Sum[a[[l]] q.m[[l]]/(s-a[[l]]),{l,Length[a]}]];
 ,{k,pos,0,-1}];
 logs=Table[Together[(s-b) p]/.s->b,{b,a}];
 check[FreeQ[logs,Indeterminate|ComplexInfinity|s]];
 Print["residual ",s," ",SessionTime[]];
 check[Union[Together[p-Total[logs/(s-a)]]] === {0}];
 check[Union[Together[f-D[prim,s]-e Sum[prim.m[[l]]/(s-a[[l]]),{l,Length[a]}]-p]]==={0}];
 Print["done ",s," ",SessionTime[]," ",ByteCount[logs]];
 Flatten[logs]
];
toSeries[f_,k_]:=Module[{p=Numerator[f],q=Denominator[f],cf,b},
 b=Coefficient[q,e,0]; check[b=!=0];
 cf=Table[0,k+1];
 Do[cf[[j+1]]=Together[(Coefficient[p,e,j]-Sum[Coefficient[q,e,l]cf[[j+1-l]],{l,j}])/b],{j,0,k}];
 cf
];
(* primitive splitting polynomials from poles of order >=2 and logs *)
prim[f_]:=prim[f]=Module[{q=Apart[f,r],terms,lg={0,0,0},res=0,t,b,m,num},
 terms=If[Head[q]===Plus,List@@q,{q}];
 Do[
  If[PolynomialQ[t,r],res+=t r/(1+Exponent[t,r]);Continue[]];
  b=SelectFirst[{0,1,2},(Denominator[t]/.r->#)===0&];
  m=Exponent[Denominator[t],r];
  num=Together[t(r-b)^m];
  If[m==1,lg[[b+1]]+=num,res+=num(r-b)^(1-m)/(1-m)];
 ,{t,terms}];
 check[Together[f-D[res,r]-lg.(1/(r-{0,1,2}))]===0];
 {res,lg}
];
outerSeries[jj_,outer_,depth_]:=Module[{coef,shift,vvs,kk},
coef=Transpose[toSeries[Together[#],depth]&/@jj];
Print["series ",SessionTime[]];
shift=ConstantArray[0,Length[jj]];
kk=Table[
 vvs=prim/@Together[coef[[k]]-shift];
 shift=Sum[vvs[[All,1]].outer[[j]]/(r-(j-1)),{j,3}];
 Print[k," ",SessionTime[]];
 Transpose[vvs[[All,2]]],
{k,depth+1}];
check[Dimensions[kk]=={depth+1,3,Length[jj]} && FreeQ[kk,r|e]];
kk
];
