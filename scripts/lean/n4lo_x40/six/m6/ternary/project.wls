Get["prefix.wls"];
input=Import["input.json","RawJSON"];
raw=Import["../source.json","RawJSON"];
project[key_]:=Module[{idx=input[key][[1]],tag,legs,P,external,S,al,mean,cov,poly,rule,pair,terms,vals,proj,c},
 tag=!MemberQ[{146,147},idx];legs=If[tag,{1,2,4,8,16,32},{4,8,16,32,1,2}];
 (* Inner four-body mass = 1, X = 2 p1.A. *)
 external={b1,b2,n1,n2,z};
 S[i_]:=Which[i<5,Total[Table[If[j==i,0,p[Min[i,j],Max[i,j]]],{j,4}]],i==5,b1,True,b2];
 al[i_]:=Which[i==1,0,i<=4,p[1,i]/X,i==5,n1,True,n2];
 mean[i_,j_]:=If[tag,al[i] S[j]+al[j] S[i]-2al[i]al[j], S[i]S[j]/2];
 cov[{i_,a_},{j_,b_}]:=(If[i==j,0,p[Min[i,j],Max[i,j]]]-mean[i,j]) (If[a==b,0,z]-mean[a,b])/If[tag,d-2,d-1];
 pair[{}]=1;
 pair[{v_}]:=mean@@v;
 pair[{v_,w_}]:=pair[{v}]pair[{w}]+cov[v,w];
 pair[{v_,w_,y_}]:=pair[{v}]pair[{w,y}]+cov[v,w]pair[{y}]+cov[v,y]pair[{w}];
 rule=Flatten[Table[s[legs[[i]],legs[[j]]]->Which[j<=4,p[i,j],i==5,z,True,t[i,j]],{i,5},{j,i+1,6}]];
 poly=ToExpression[raw[key]]/.rules/.rule;
 terms=Flatten[Table[{i,j},{i,4},{j,5,6}],1];
 vals=CoefficientRules[poly,t@@@terms];
 check[Max[Total/@Keys[vals]]<=3,idx];
 proj=Total[Map[Last[#] pair[Flatten[MapThread[ConstantArray,{terms,First[#]}],1]]&,vals]]/If[tag,X,1];
 proj=proj/.{p[1,4]->X-p[1,2]-p[1,3],p[3,4]->1-X-p[2,3]-p[2,4]};
 c=If[tag,-Coefficient[Coefficient[proj,n1,1],n2,1]/4,Coefficient[proj,z,2]];
 c=Factor[c/.{b1->0,b2->0,n1->0,n2->0,z->0}];
 check[Factor[proj-c If[tag,
  -4n1 n2-4n2^2+2n2 b1+(d-4)n1 n2 b1-2n2^2 b1+2n1 b2-(d-4)n1^2 b2+4n2 b2+2n1 n2 b2-2z+(d-4)n1 z+2n2 z,
  z(z-b1 b2)]]===0,idx];
 (* Restore four powers of the inner cluster mass before spectator insertion. *)
 rule={p[1,2]->s12,p[1,3]->s13,p[2,3]->s23,p[2,4]->s24,X->s12+s13+s14};
 c=Factor[(c/.rule)/.{s12->s12/Q,s13->s13/Q,s14->s14/Q,s23->s23/Q,s24->s24/Q}];
 c=Factor[Q^4 c/.Q->s12+s13+s14+s23+s24+s34];
 check[PolynomialQ[c,{s12,s13,s14,s23,s24,s34,d}],idx];
 Print[idx," ",LeafCount[c]];
 ToString[c,InputForm]];
Export["scalar.json",AssociationMap[project,Keys[Select[input,Last[#]!="0"&]]],"RawJSON"];
