If[$VersionNumber<15,Quit[1]];
SetAttributes[check,HoldFirst];
check[cond_]:=If[!TrueQ[cond],Print["Failed: ",HoldForm[cond]]; Quit[1]];
f=Environment["FAMILY"];
{mx,my,mz,mbx,mby,mbz}=Get[f<>".m"];
n=Length[mx];id=IdentityMatrix[n];
{mx,my,mz}={mx,my,mz}-{id,id,id};
poles={0,1,r,r-1};
inner=SparseArray/@{my,mby,mz,mbz};
zero=SparseArray[{},{n,n}];
outer=Table[SparseArray[ArrayFlatten[Table[If[i==j,
 Switch[b,0,mbx,1,mx,2,zero]+
 Total[Table[If[k!=i && ((poles[[i]]-poles[[k]]/.r->b)==0),inner[[k]],0],{k,4}]],
 If[((poles[[i]]-poles[[j]]/.r->b)==0),-inner[[j]],zero]],{i,4},{j,4}]]],{b,0,2}];
