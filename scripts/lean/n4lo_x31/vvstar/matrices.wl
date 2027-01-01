(* dU/e = M_a dlog(a) U in the order 1,x^-e,y^-e,z^-e,Fx,Fy,Fz *)
xyz={x,y,z};
u=Array[v,7];
pairs=Flatten[Table[{i,j},{i,7},{j,i,7}],1];
Dlog[f_,g_]:=dl[f]-dl[g];
dc[i_,j_,k_,a_,b_,c_]:=(dl[a]-dl[b]-dl[c]) v[i+4] -
 (v[j+1]-v[1]) Dlog[1-b,c]-(v[k+1]-v[1]) Dlog[1-c,b];
du={0,-v[2]dl[x],-v[3]dl[y],-v[4]dl[z],dc[1,2,3,x,y,z],dc[2,3,1,y,z,x],dc[3,1,2,z,x,y]};
ds=Map[Function[p,With[{i=First[p],j=Last[p]},Expand[du[[i]]v[j]+du[[j]]v[i]-(dl[x]+dl[y]+dl[z])v[i]v[j]]]],pairs];
rows=Map[Function[p,If[SameQ@@p,Coefficient[ds,v[First[p]],2],Coefficient[Coefficient[ds,v[First[p]]],v[Last[p]]]]],pairs];
mat[a_]:=SparseArray[Transpose[Coefficient[rows,dl[a]]]];
poles={0,1,r,r-1};
inner=mat/@{y,1-y,z,1-z};
outer=Table[SparseArray[ArrayFlatten[Table[If[i==j,
 Switch[b,0,mat[1-x],1,mat[x],2,SparseArray[{},{28,28}]]+
 Total[Table[If[k!=i && ((poles[[i]]-poles[[k]]/.r->b)==0),inner[[k]],0],{k,4}]],
 If[((poles[[i]]-poles[[j]]/.r->b)==0),-inner[[j]],SparseArray[{},{28,28}]]],{i,4},{j,4}]]],{b,0,2}];
