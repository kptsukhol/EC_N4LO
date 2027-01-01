Off Statistics;
Symbols d,u,v,w;
Dimension d;
Indices mu,nu;
Vectors p,r,k,l,t,q;
L T=g_(1,p,nu,l,mu,t,nu,q,mu)-2*g_(1,p,nu,l,p,t,nu,q,r);
L W=g_(1,p,nu,l,r,t,nu,q,r);
tracen,1;
.sort
id l=p+k;
id t=p+r+k;
id q=p+r;
id p.p=0;
id r.r=0;
id p.r=1/2;
id k.k=u;
id p.k=(v-u)/2;
id r.k=(w-v-1)/2;
print;
.end
