Get[DirectoryName[$InputFileName]<>"/gpl.wl"];
raw=Get["hv.raw"];
check[Dimensions[raw]==={6,6,4}];
t[{x_,y_,z_}]:={1-z,1-y,y+z};
ratio[p:{x_,y_,z_},a_]:=Module[{u,aL,aR,r,s},
 u=IdentityMatrix[3]-Outer[Times,t[p],{1,1,1}]/2;
 aL=Transpose[{{y,z,0},{x,0,z},{1,0,0}}];
 aR=Transpose[{{y,z,0},{0,x,y},{0,-1,0}}];
 r=-y/4 u.aL.a[[1;;3]];
 s= z/4 u.aR.a[[4;;6]];
 check[Max[Abs[Join[r[[All,1]]-{1,0,-1},s[[All,1]]-{0,1,-1}]]]<10^-50];
 2x {(2-2eps)r[[1]]+2eps s[[1]],(2-2eps)s[[2]]+2eps r[[2]],-2(r[[3]]+s[[3]])}];
proj=Expand[MapThread[ratio,{points,raw}]];
(* Check each tag vs Garland's one-loop CDR amplitudes. *)
{gram,amp,ma}=Get["garland.wl"];
tree={0,0,0,0,0,0,2/(y z)};
logR=Sum[((-1)^k+2-2^k)Zeta[k]eps^k/k,{k,2,5}];
box[u_,v_,w_]:=Module[{li},
 li[k_]:=Sum[eps^j PolyLog[j,k],{j,1,5}];
 (v^-eps li[-u/w]+w^-eps li[-u/v]-li[-u/(v w)])/u];
garland[p_]:=Module[{s,u,v,w,b,c,vals},
 {u,v,w}=p;
 vals=Join[eps {1,u^-eps,v^-eps,w^-eps},{box[w,u,v],box[v,u,w],box[u,v,w]}];
 s=Join[Thread[{x,y,z}->p],{d->4-2eps},Thread[ma->vals]];
 b=Table[2 tree.gram[[i]].amp[[j]],{i,3},{j,2}]/.s;
 c=Normal[Series[Exp[I Pi eps+logR]b/((1-2eps)eps^2),{eps,0,2}]];
 N[Table[Coefficient[c,eps,k],{k,-2,2}],prec]];
ref=garland/@points;
vis=Table[Coefficient[proj[[All,All,2]],eps,k],{k,-2,2}];
vis=Transpose[Table[Coefficient[vis/.Nf->0,Nc,k],{k,{-1,1}}],{4,2,1,3}];
err=Max[Abs[ref-vis]]; Print["Garland residual ",err];
Print[N[{ref[[1,4]],vis[[1,4]]}]];
check[err<10^-40];
(* Sum over all permutations so any IBP relabeling is immaterial. *)
{ns,ps}=Expand[Total[MapThread[(1/t[#1]).#2&,{points,proj}]][[3;;4]]];
color[p_,n_,f_]:=Coefficient[Coefficient[p,Nc,n],Nf,f];
cols={4color[ns,-2,0],-4color[ns,-2,0]-2color[ns,0,0],
 Sum[color[ns,n,0],{n,-2,2,2}],-2color[ns,-1,1],color[ns,1,1]+color[ns,-1,1],Coefficient[ps,Nc,1]/2};
answer=Transpose[Table[Re[Coefficient[cols,eps,k]],{k,-4,1}]];
check[MatrixQ[answer,NumericQ]];
check[Max[Abs[Table[Coefficient[Coefficient[ns,Nf,2],eps,k],{k,-4,1}]]]<10^-40];
check[Max[Abs[Table[Coefficient[Coefficient[ps,Nc,-1]+4Coefficient[ps,Nc,1],eps,k],{k,-4,1}]]]<10^-40];
Print[N[answer,8]];
Put[AssociationThread[{"FFF","FFA","FAA","FFf","FAf","S"},answer],"helicity.wl"];
