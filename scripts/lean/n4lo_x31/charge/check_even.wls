(* Independent parity-even replay from bare DIS and timelike longitudinal cuts.
   Derive the bare coupling from its RG equation. At the critical point,
   [a^4] (3-2 epsilon)(B-1+[L/R]_{a..a^3}) gives the physical X40. *)
$HistoryLength=0;
If[$VersionNumber<15,Exit[1]];
check[ok_,what_]:=If[!TrueQ[ok],Print["FAIL ",what];Exit[2]];
imp[s_]:=Import[s,"RawJSON"];
rd[s_]:=ToExpression[StringReplace[s,{"**"->"^","ep"->"e"}]]/.{z4->2z2^2/5,z6->8z2^3/35};
u["QFA"]=qfa;u["QFF"]=qff;
u[s_]:=Times@@(Characters[s]/.{"F"->CF,"A"->CA,"f"->f});
row[r_]:=Total@KeyValueMap[e^ToExpression[#1] rd[#2]&,r];
col[v_,s_]:=Fold[Coefficient[#1,#2,Exponent[u[s],#2]]&,v,{CF,CA,f,qfa,qff}];
numeric[v_]:=N[v/.{z2->Zeta[2],z3->Zeta[3],z5->Zeta[5],z7->Zeta[7]},20];
colors[1]={"F"};colors[2]={"FF","FA","Ff"};
colors[3]={"FFF","FFA","FAA","FFf","FAf","Fff"};
colors[4]={"FFFF","FFFA","FFAA","FAAA","FFFf","FFAf","FAAf","FFff","FAff","Ffff","QFA","QFF"};
v="results/lean/n4lo_x40/dis/charge/";
p="results/lean/n4lo_x31/charge/";
b4=imp[v<>"B4.json"]; l=imp["scripts/lean/n4lo_x40/dis/charge/even_x22/even_x22.json"];
r=imp["results/lean/n4lo_x31/inputs.json"];
b3=imp[p<>"bare.json"]; ref=imp[p<>"even_x31.json"]["assembled"];
even=imp[v<>"even.json"]["detector"];
out=imp[v<>"physical_even.json"];
check[Sort[Keys[b4]]===Sort[Join@@Array[colors,4]],"DIS colors"];
check[Sort[Keys[b3]]===Sort[Most[colors[3]]]&&Sort[Keys[ref]]===Sort[Keys[out["slopes"]]]===Sort[colors[3]],"cut colors"];
check[out["pending"]==={}&&Sort[Keys[out["physical"]]]===Sort[colors[4]],"physical colors"];
Do[
 names=If[StringFreeQ[c,"f"],{"RRR","VRR","VVR","VVsR"},{"RRR","VRR","VVR"}];
 check[Sort[Keys[b3[c]]]===Sort[names],{"cuts",c}];
 Do[orders=Sort[ToExpression/@Keys[b3[c][k]]];
    check[Min[orders]<=0&&orders===Range[Min[orders],1],{"depth",c,k}],{k,names}],
 {c,Keys[b3]}];
b0=(11CA-4f)/3;b1=(34CA^2-20CA f-12CF f)/3;
b2=2857CA^3/54+(2CF^2-205CF CA/9-1415CA^2/27)f+(44CF/9+158CA/27)f^2;
y=a+y2 a^2+y3 a^3+y4 a^4;
y=y/.First@Solve[Thread[Table[Coefficient[D[y,a]a(e+b0 a+b1 a^2+b2 a^3)-e y,a,k],{k,2,4}]==0],{y2,y3,y4}];
zB[k_]:=Sum[u[c]rd[b4[c]],{c,colors[k]}];
zL[1]=CF row[l["L1"]];
zL[2]=Sum[u[c](row[l["colors"][c]["RR"]]+row[l["colors"][c]["RV"]]),{c,colors[2]}];
zL[3]=Sum[u[c]Total[row/@Values[b3[c]]],{c,Keys[b3]}]+u["Fff"]row[imp[v<>"even_chain.json"]["Fff"]["bare_L"]];
as[k_,m_]:=Coefficient[Expand[y^m],a,k];
ell[0]=0;ell[-1]=0;
Do[
 ell[k]=Expand[Sum[as[k,m]zL[m],{m,k}]-rd[r["R1"]]ell[k-1]-rd[r["R2"]]ell[k-2]];
 check[PolynomialQ[ell[k],e],{"timelike poles",k}],{k,3}];
Do[
 sl=col[Expand[(2e-3)ell[3]],c];
 x31=Coefficient[sl,e,1];x30=Coefficient[sl,e,0];
 check[Expand[x30-rd[ref[c]["X30"]]]===Expand[x30-rd[even[c]["X"]]]===0,{"X30",c}];
 check[Expand[x31-rd[ref[c]["X31"]]]===Expand[x31-rd[out["slopes"][c]]]===0,{"X31",c}];
 Print[c," X31 ",numeric[x31]],{c,colors[3]}];
Do[
 wil[k]=Expand[Sum[as[k,m]zB[m],{m,k}]];
 check[PolynomialQ[wil[k],e],{"DIS poles",k}];
 diff[k]=Expand[(3-2e)(wil[k]+If[k==4,0,ell[k]])],{k,4}];
star=-a(b0+b1 a+b2 a^2);
ans=Expand[Sum[Coefficient[diff[k],e,j]Coefficient[Expand[star^j],a,4-k],{k,4},{j,0,4-k}]];
Do[
 vv=col[ans,c];result=out["physical"][c];
 check[Expand[vv-rd[result["X"]]]===0,{"X40",c}];
 check[Expand[3vv/2+rd[result["aQ"]]]===0,{"aQ",c}];
 Print[c," X40 ",numeric[vv]],{c,colors[4]}];
Print["All six X31 and twelve X40 and aQ coefficients agree exactly."];
Exit[0];
