(* Independent quark and gluon helicity check, six permuted phase points. *)
If[$VersionNumber<15,Exit[1]];
SetDirectory[Environment["X31VVR"]];
check[t_,label_]:=If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
pts=Permutations[{9,10,11}/30];
hv=Environment["HELICITY"];
raw=Get[hv<>"/hv.raw"];
check[Dimensions[raw]==={6,6,4},"amplitudes"];
helicity[{x_,y_,z_},input_]:=Module[{t,u,l,r,G,b1,b2,h},
 t={1-z,1-y,1-x};
 u=IdentityMatrix[3]-Outer[Times,t,{1,1,1}]/2;
 l=-y/4 u.Transpose[{{y,z,0},{x,0,z},{1,0,0}}].input[[1;;3]];
 r= z/4 u.Transpose[{{y,z,0},{0,x,y},{0,-1,0}}].input[[4;;6]];
 G=2x {{2-2eps,2eps},{2eps,2-2eps}};
 h=MapThread[List,{l,r},2]/.Nf->0;
 b1=-2 Coefficient[Expand[h[[All,2]]],Nc,-1];
 b2=4 Coefficient[Expand[h[[All,3]]],Nc,-2];
 Sum[b2[[i]].G.(Conjugate[b1[[i]]]/.Conjugate[eps]->eps)/t[[i]],{i,3}]];
ref=Expand[Total[MapThread[helicity,{pts,raw}]]];
ref=Table[Re[Coefficient[ref,eps,k]],{k,-6,-2}];
check[VectorQ[ref,NumberQ],"helicity result"];
li[t_]:=Sum[e^i PolyLog[i,t],{i,1,5}];
box[u_,v_,w_]:=v^-e li[-u/w]+w^-e li[-u/v]-li[-u/(v w)];
one[{x_,y_,z_}]:=Normal[Series[N[{1,x^-e,y^-e,z^-e,box[x,y,z],box[y,x,z],box[z,x,y]},66],{e,0,5}]];
v=one/@pts;
tot=0;
Do[
  {lo,q}=Get[hv<>"/"<>f<>".fixed"];
  a=Get[f<>".full"];
  Do[
    mat=Map[Together,(a e^(lo+4))/.Thread[{y,z}->Rest[pts[[j]]]],{2}];
    l=Min[(Exponent[Numerator[#],e,Min]-Exponent[Denominator[#],e,Min])&/@DeleteCases[Flatten[mat],0]];
    check[l>=-1,{"canonical pole",f,l}];
    t=Normal@Series[mat,{e,0,4}];
    tot+=Expand[(e^Range[0,5].q[[j]]).t.v[[j]]],
   {j,Length[pts]}];
 Print[TimeUsed[]," ",f],
{f,{"PA","NA","NB","PE"}}];
pref=Normal@Series[-2 Cos[Pi e]Exp[3 Sum[((-1)^k+2-2^k)Zeta[k]e^k/k,{k,2,6}]]/(1-2e),{e,0,6}];
ans=Table[Coefficient[N[pref,66]tot,e,k],{k,0,4}];
err=Max[Abs[ans-ref]];
Print[N[{ans,ref},12]," residual ",err];
check[err<10^-38,"HV comparison"];
Put[{ans,ref,err},"check.wl"];
