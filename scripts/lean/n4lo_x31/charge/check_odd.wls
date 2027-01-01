$HistoryLength=0;
If[$VersionNumber<15,Exit[1]];
imp[s_]:=Import[s,"RawJSON"];
rd[s_]:=ToExpression[StringReplace[s,{"**"->"^","ep"->"e"}]]/.{Pi->Sqrt[6z2],Zeta[3]->z3,Zeta[5]->z5,z4->2z2^2/5,z6->8z2^3/35};
u[s_]:=Times@@(Characters[s]/.{"F"->CF,"A"->CA,"f"->f});
row[r_]:=Total@KeyValueMap[e^ToExpression[#1] rd[#2]&,r];
col[v_,s_]:=Fold[Coefficient[#1,#2[[1]],#2[[2]]]&,v,{{CF,StringCount[s,"F"]},{CA,StringCount[s,"A"]},{f,StringCount[s,"f"]}}];
v="results/lean/n4lo_x40/dis/charge/";
b0=(11CA-4f)/3;b1=(34CA^2-20CA f-12CF f)/3;
b2=2857CA^3/54+(2CF^2-205CF CA/9-1415CA^2/27)f+(44CF/9+158CA/27)f^2;
(* derive coupling substitution via RG *)
y=a+y2 a^2+y3 a^3+y4 a^4;
y=y/.First@Solve[Thread[Table[Coefficient[D[y,a]a(e+b0 a+b1 a^2+b2 a^3)-e y,a,k],{k,2,4}]==0],{y2,y3,y4}];

assert[b_,s_]:=If[!TrueQ[b],Print["Fail ",s];Exit[2]];
base="scripts/lean/n4lo_x40/dis/charge/";
v0="scripts/lean/n4lo_x31/charge/odd-vertex/";
p="results/lean/n4lo_x31/charge/vertex/";
p2="results/lean/n4lo_x31/charge/";
r=imp[p<>"integrated.json"]["totals"];
vv=imp[p<>"vertex.json"];
real=imp[p2<>"odd_real.json"];
prev=imp[p2<>"odd_x31.json"]["assembled"];
cross=imp[v0<>"q31.json"]["columns"]["B12_bare"];
det=imp[v<>"odd.json"]["detector"];
vv4=imp[v<>"V4.json"];
l=imp[base<>"odd_x22/x22.json"];
ch[s_]:=rd[StringDrop[First[Select[Import[v<>"odd.txt","Lines"],StringStartsQ[#,s<>" "]&]],StringLength[s]+1]];
sum1=CF (ch["R 0"]+ch["V 0"]);
sum2=Total@Table[u[c]Total[row[l[c][#]]&/@{"RR","RV","VV"}],{c,{"FF","FA","Ff"}}];
sum3=CF f^2 (ch["R 2"]+ch["V 2"]);
Do[
 Eucl=row[r[c<>"_V"]["coeff"]]+row[r[c<>"_D"]["coeff"]];
 timelike=Expand[Eucl Sum[(-54 z2)^j e^(2j)/(2j)!,{j,0,3}]+rd[cross[c]]];
 b30=Sum[Coefficient[timelike,e,j]e^j,{j,-5,1}];
 assert[Expand[b30-row[vv[c]["VVV"]]]===0,"timelike "<>c];
 sum3+=u[c](b30+Total[row/@Values[real[c]["real"]]]),
 {c,{"FFf","FAf"}}];
cf=CF;ca=CA;h=f;ep=e;
Get[base<>"fourth.wl"];
zf=1-4CF a+CF(22CF-107CA/9+4f/9)a^2+
 CF a^3 (CA^2(56z3-2147/27)+CA CF(5834/27-160z3)+
 2CA f(32z3/3+356/81)+CF^2(96z3-370/3)-
 2CF f(32z3/3+62/27)+208f^2/81)+a^4(zf4/.{z4->2z2^2/5,qff->0,qfa->0});
star=-b0 a-b1 a^2-b2 a^3;
lf=Normal@Series[Log[zf],{a,0,4}];
ld=Normal@Series[D[lf,a]/(1-star/e),{a,0,3}];
lnz=Sum[a^j Coefficient[ld,a,j-1]/j,{j,1,4}];
z=Normal@Series[Exp[lnz],{a,0,4}];
coef[k_,i_]:=coef[k,i]=Expand[Sum[Coefficient[z,a,j]Coefficient[y^i,a,k-j],{j,0,k-i}]];
aBare={1,sum1,sum2,sum3};
dis[0]=1;dis[j_]:=Sum[If[StringFreeQ[c,"Q"]&&StringLength[c]===j,u[c]rd[vv4[c]],0],{c,Keys[vv4]}];
Do[ax[j]=Expand[Sum[coef[j,i]aBare[[i+1]],{i,0,j}]],{j,0,3}];
Do[sl=col[ax[3],c];
 asc[c]=Coefficient[sl,e,1];
 assert[PolynomialQ[sl,e]&&Expand[Coefficient[sl,e,0]-rd[det[c]["X"]]]===0,"pole or finite "<>c];
 assert[Expand[asc[c]-(rd[prev[c]["X31"]]/.{hFFf->rd[vv["FFf"]["h"]],hFAf->rd[vv["FAf"]["h"]]})]===0,"h shift "<>c];
 Print[c," X31 ",InputForm[asc[c]]," ",N[asc[c]/.{z2->Zeta[2],z3->Zeta[3],z5->Zeta[5]},18]],
 {c,{"FFf","FAf"}}];
Do[wil[j]=Expand[Sum[coef[j,i]dis[i],{i,0,j}]],{j,0,4}];
assert[PolynomialQ[wil[4],e],"DIS pole"];
cj=1+Sum[If[StringFreeQ[c,"Q"],a^StringLength[c]u[c]rd[det[c]["CJ"]],0],{c,Keys[det]}];
fix[g_,n_]:=Sum[Sum[Coefficient[g[k],e,j]a^k star^j,{j,0,4-k}],{k,0,n}];
t=a star D[lf,a];
kernel=1+(-3/2+(2z2-5/2)star+(4z3-9/2)star^2)t+(11/4-5z2)t^2;
mul[g_,h0_]:=Sum[a^i Sum[Coefficient[g,a,j]Coefficient[h0,a,i-j],{j,0,i}],{i,0,4}];
res=Coefficient[mul[mul[cj,kernel],fix[wil,4]]-fix[ax,3],a,4];
Do[xx=Expand[col[res,c]];
 assert[Expand[xx-(rd[det[c]["X_formula"]]/.{x31FFf->asc["FFf"],x31FAf->asc["FAf"]})]===0,"X40 "<>c];
 Print[c," X40 ",InputForm[xx]," ",N[xx/.{z2->Zeta[2],z3->Zeta[3],z5->Zeta[5]},18]],{c,{"FFff","FAff"}}];
Exit[0];
