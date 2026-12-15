\\ Fresh arithmetic, p=11. Inputs are certified order data, checked short labels and optional prime hints.
default(nbthreads,1);
hints=Map();
orders=Map();
need(ok,msg)=if(!ok,error(msg));
unitnorm(B,h)=h*sign(nfeltnorm(B,h));
factors(n)=Vec(factor(n)[,1]);
primes_over(B,n)=if(n==1,[],concat(apply(q->idealprimedec(B,q),factors(n))));
generator(B,I)={
  my(t=bnfisprincipal(B,I,3),g=nfbasistoalg(B,t[2]));
  need(t[1]==0*t[1] && idealhnf(B,g)==idealhnf(B,I),"generator");
  g
};
monomial(B,I,e,C=1)={
  my(R=idealhnf(B,C));
  for(i=1,#I,if(e[i],R=idealmul(B,R,idealpow(B,I[i],e[i])))); R
};
\\ Independent sign-normalized square classes through quadratic residue symbols.
independent(B,H,w)={
  my(rows=List(),n=#H,F=B.pol,nm=apply(z->nfeltnorm(B,z),H));
  forprime(q=3,2003,
    if(10*w%q==0,next);
    for(j=1,#H,if(valuation(nm[j],q),next(2)));
    my(R=polrootsmod(F,q));
    for(j=1,#R,
      my(bits=vector(n,k,(1-kronecker(lift(subst(lift(H[k]),x,R[j])),q))/2));
      need(setminus(Set(bits),[0,1])==[],"nonunit in character test");
      if(matrank(Mod(1,2)*Mat(concat(Vec(rows),[bits~])))>#rows,listput(rows,bits~));
      if(#rows==n,return(q))));
  error("incomplete square-class test")
};
coprime_ideals(B,w)={
  my(I=apply(J->idealmul(B,J,idealcoprime(B,J,210*w)),B.gen));
  for(j=1,#I,need(gcd(idealnorm(B,I[j]),210*w)==1,"avoidance"));
  I
};
\\ For K the only numerical class group input needed is v_2(h).
\\ Check also the coordinates of each defect by an exact principal ideal.
bases(B,I,C,m)={
  my(n=B.cyc,a=bnfisprincipal(B,C,0),L=List(),ranges=vector(#n));
  if(m==4 && C!=1,generator(B,monomial(B,I,-a,C)));
  for(j=1,#n,
    my(h=gcd(n[j],m),k=n[j]/h);
    if(a[j]%h,return([]));
    my(s=if(k==1,0,lift(Mod(-a[j]/h,k)/(m/h))));
    ranges[j]=vector(h,t,s+(t-1)*k));
  forvec(t=vector(#n,j,[1,#ranges[j]]),
    my(e=vector(#n,j,m*ranges[j][t[j]]));
    listput(L,generator(B,monomial(B,I,e,C))));
  Vec(L)
};
\\ Quadratic data. d carries the sign of z.
quad(d,w,evenY)={
  my(B=bnfinit(x^2-d,1),C=[1],V=List(),P=primes_over(B,w));
  need(bnfcertify(B)==1,"quadratic certification");
  my(I=coprime_ideals(B,w),U=if(d<0,[1],powers(B.fu[1],4)));
  if(evenY,
    my(T=idealprimedec(B,2));need(#T==2,"2 must split");
    C=[1,idealdiv(B,T[1],T[2]),idealdiv(B,T[2],T[1])]);
  for(j=1,#C,
    my(G=bases(B,I,C[j],5));
    for(k=1,#G,for(l=1,#U,
      my(v=G[k]*U[l]);
      if(v==1 || v==-1,next);
      if(prod(i=1,#P,nfislocalpower(B,P[i],v,5)),listput(V,v)))));
  print("L ",[d,evenY,B.cyc,#V]);
  [B,Vec(V)]
};
\\ Table of constant and radical coefficients modulo 25.
table25(d,v,w)={
  my(H=List(),v0=Mod(polcoef(lift(v),0),25),v1=Mod(polcoef(lift(v),1),25));
  for(r=0,4,for(s=0,4,
    my(c=r^5+10*d*r^3*s^2+5*d^2*r*s^4,l=5*r^4*s+10*d*r^2*s^3+d^2*s^5);
    my(a=lift(c*v0+d*l*v1),b=lift(l*v0+c*v1));
    if((w%5 || a%5) && setsearch(sq25,a),listput(H,[b,a]))));
  Set(Vec(H))
};
\\ At q away from 10w only use representatives that are units above q.
data_at(B,h,u,q,m)={
  my(P=idealprimedec(B,q));
  apply(t->my(R=nfmodprinit(B,t),e=q^t.f-1);[nfmodpr(B,h,R),1/nfmodpr(B,u,R),e/gcd(e,m)],P)
};
power_ok(s,T)=prod(i=1,#T,my(c=(s-T[i][1])*T[i][2]);c==0 || c^T[i][3]==1);
quad_pass(H,v,M,w)={
  my(B=H[1],c=nfeltnorm(B,v),h=-M*Mod(x,B.pol));
  forprime(q=7,101,
    if(q%5!=1 && q%5!=4 || w%q==0 || valuation(c,q),next);
    my(T=data_at(B,h,v,q,5),ok=0);
    for(r=0,(q-1)/2,if(power_ok(r^2,T),ok=1;break));
    if(!ok,return(0)));
  1
};
\\ Compute the list of classes in the pure quintic only when needed.
quint(m,w)={
  setrand(m);
  my(B=bnfinit(x^5-m,1),R=idealprimedec(B,5),C=[1],I=coprime_ideals(B,w));
  need(B.sign==[1,2],"signature");
  \\ Exact h from an already certified, possibly isomorphic, field.
  \\ The ideal and unit checks below are still performed in this presentation.
  if(!mapisdefined(orders,m),error("new quintic radicand outside the certified list m=",m));
  my(info=mapget(orders,m));
  need(info[2]==B.disc && info[3]==B.no && prod(z=1,#B.cyc,B.cyc[z])==B.no,"certified order mismatch");
  print("REUSE ",[m,info[1],B.disc,B.no]);
  if(#R==2,
    need(Set(apply(t->[t.e,t.f],R))==[[1,1],[4,1]],"5 split");
    if(w%5,my(j=if(R[1].e==4,1,2));C=[1,idealdiv(B,R[j],R[3-j])]),
    need(#R==1 && R[1].f==1 && R[1].e==5,"5 ramified"));
  my(U=apply(h->unitnorm(B,h),B.fu),H=U);
  for(j=1,2,need(denominator(nfalgtobasis(B,U[j]))==1 && nfeltnorm(B,U[j])==1,"unit"));
  for(j=1,#I,
    if(B.cyc[j]%2 && #C==1,next);
    my(g=generator(B,idealpow(B,I[j],B.cyc[j])));
    if(B.cyc[j]%2==0,H=concat(H,[unitnorm(B,g)])));
  my(bound=independent(B,H,w),P=primes_over(B,prod(q=1,#factors(w),my(l=factors(w)[q]);if(valuation(w,l)%5,1,l))),V=List(),logs=List(),P2=idealprimedec(B,2),Z=idealstar(B,16,2,4),Z4=0,O=List());
  my(L=apply(t->ideallog(B,t,Z),U));
  if(m==w,
    my(t=select(r->r.f==4,P2));
    need(#t==1 && t[1].e==1,"degree four at two");
    Z4=idealstar(B,idealpow(B,t[1],4),2,4));
  my(L4=if(m==w,apply(t->ideallog(B,t,Z4),U)),count=0);
  for(k=1,#C,
    my(G=bases(B,I,C[k],4));
    for(h=1,#G,
      my(g=unitnorm(B,G[h]),lg=ideallog(B,g,Z),lg4=if(m==w,ideallog(B,g,Z4)));
      for(i=0,3,for(j=0,3,
        count++;
        if(#P && !prod(l=1,#P,nfislocalpower(B,P[l],g*U[1]^i*U[2]^j,4)),next);
        listput(V,[g,i,j]);
        if(m==w,listput(O,vector(#lg4,l,(lg4[l]+i*L4[1][l]+j*L4[2][l])%Z4.cyc[l])~));
        listput(logs,vector(#lg,l,(lg[l]+i*L[1][l]+j*L[2][l])%Z.cyc[l])~)))));
  print("K ",[m,B.disc,B.cyc,valuation(B.no,2),bound,count,#V]);
  [B,Vec(V),Z,Vec(logs),Z4,U,Vec(O)]
};
sq25=Set(vector(25,i,(i-1)^2%25));
odd_targets(K,h,N)={
  my(T=List());
  for(r=0,15,if((r^5+N)%16<=1,listput(T,ideallog(K[1],r-h,K[5]))));
  Set(Vec(T))
};
pool=concat([3,7,11,13,17,19,29,31,41,61],setminus(primes([23,499]),[29,31,41,61]));
pool=concat(pool,[509,521,601,641,661,761,769,811,1021,1321,1601,2141]);
polycoeffs(a,r,q)=vector(r,k,lift(Mod(polcoef(lift(a),k-1),q)));
joint(K,h,u,H,M,v,N,w,id)={
  my(B=K[1],L=H[1],delta=Mod(x,L.pol),c=nfeltnorm(B,u)*nfeltnorm(L,v));
  my(localpool=pool);
  if(mapisdefined(hints,[id[1],id[3]]),localpool=concat(mapget(hints,[id[1],id[3]]),pool));
  for(i=1,#localpool,
    my(q=localpool[i]);
    if(w%q==0 || valuation(c,q),next);
    my(T=data_at(B,h,u,q,4),S=data_at(L,-M*delta,v,q,5));
    my(Y=select(y->power_ok(y,T),[0..q-1]));
    my(R=Set(apply(y->(y^5+N)%q,Y)),hit=0);
    if(#R,for(r=0,(q-1)/2,if(setsearch(R,r^4%q) && power_ok(r^2,S),hit=1;break)));
    if(!hit,
      if(q>499,print("AUX ",[id,q,(-N)%q,polycoeffs(B.pol,6,q),polycoeffs(L.pol,3,q),polycoeffs(h,5,q),polycoeffs(u,5,q),M%q,polycoeffs(v,2,q)]));
      return(q)));
  0
};
five_conflict(K,u,vals,tag)={
  my(P=select(r->r.e==4,idealprimedec(K[1],5)));
  if(!#P,return(0));
  my(defect=idealval(K[1],u,P[1])%4);
  need(defect==0 || defect==1,"5 defect");
  if(sum(j=1,#vals,(vals[j]%5==0)==defect),return(0));
  print("FIVE ",[tag,vals,defect]);1
};
run(w,bs,skip)={
  my(Ks=Map(),Ls=Map());
  forstep(e=-1,1,2,for(ib=1,#bs,
    my(b=bs[ib],AA=concat(vector(1+19\b,k,b*(k-1)),[20..39]));
    for(ia=1,#AA,
      my(A=AA[ia],N=e*2^A*w^b,d=core(N),M=sqrtint(N/d),ev=(A==0 && N%16==1),id=[e*w,b,A],H,K);
      if(setsearch(skip,[e*w,A]),next);
      need(d*M^2==N,"quadratic model");
      if(ispower(w,5) && A%5==0,print("F ",id);next);
      if(d==1,print("S ",id);next);
      if(!mapisdefined(Ls,[d,ev],&H),
        H=quad(d,w,ev);
        H=concat(H,[apply(v->table25(d,v,w),H[2])]);
        mapput(Ls,[d,ev],H));
      my(V=List(),constants=List());
      for(j=1,#H[2],
        my(R=select(t->t[1]==M%25,H[3][j]));
        if(#R && quad_pass(H,H[2][j],M,w),listput(V,j);listput(constants,Set(apply(t->t[2],R)))));
      if(!#V,print("Q ",id);next);
      my(i=lift(Mod(A,5)/b),m=2^i*w);
      if(!mapisdefined(Ks,i,&K),
        K=quint(m,w);mapput(Ks,i,K));
      my(h=-e*2^((A-i*b)/5)*Mod(x,K[1].pol)^b);
      need(h^5==-N,"quintic model");
      my(target=if(A,ideallog(K[1],if(A>=20,1,1-h),K[3]),odd_targets(K,h,N)),qstates=0,events=List());
      for(j=1,#K[2],
        if(if(A,K[4][j]!=target,!setsearch(target,K[7][j])),next);
        my(t=K[2][j],u=t[1]*K[6][1]^t[2]*K[6][2]^t[3]);

        qstates++;
        for(k=1,#V,
          my(tag=concat(id,[j,V[k]]),q=joint(K,h,u,H,M,H[2][V[k]],N,w,tag));
          if(!q && w%5 && five_conflict(K,u,constants[k],tag),q=5);
          if(!q,
            error("unresolved joint test");
            print("LEFT ",tag);
            if(!A,print("ODD ",[tag,select(r->(r^5+N)%16<=1 && ideallog(K[1],r-h,K[5])==K[7][j],[0..15])])));
          listput(events,q)));
      print("R ",concat(id,[m,#V,qstates,Vec(events)])))));
  print("OK ",w)
};
