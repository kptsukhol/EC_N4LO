(* Average 23 and 456 at fixed masses, then integrate w=s45/s456. *)
Get["prefix.wls"];
raw=Import["source.json","RawJSON"];
key="x1,s123,s1456,s23,s23,s45,s45,s456,s456";
f=Factor[ToExpression[raw[key]]]/.rules;
p=merge[f,{6,2,4},{1,8,16,32}];
p=merge[p,{24,8,16},{1,6,32}];
p=merge[p,{56,24,32},{1,6}];
a=s[1,6]; b=s[1,56]; c=s[6,56];
check[Factor[p+2(d-2)^3 m[6]m[24](m[24]+m[56])(m[56]a^2+m[6]b^2-a b c)]===0,p];
p=Factor[p/(m[6]^2 m[24]^2 m[56]^2) /. {c->1-m[6]-m[56]-a-b,m[24]->w m[56]}];
q=Factor[Sum[Coefficient[Numerator[p],w,j] rf[h,j-Exponent[Denominator[p],w]]/rf[3h,j-Exponent[Denominator[p],w]],
     {j,0,Exponent[Numerator[p],w]}]/(Denominator[p]/.w->1) /.h->d/2-1];
proj=Factor[q/.{m[6]->u t,m[56]->v (1-t),a->r t,b->r (1-t)}];
check[Factor[proj-8(d-3)(d-2)^3 r^2(1-r-u-v)/((d-4)(1-t)u v^2)]===0,proj];
