\\ Independent reconstruction of the norm-class sieves (paper v10, Section 7).
\\ All inputs arrive as literals from gp45.py. No archive, prior log or TeX input.
default(nbthreads,1);
sure(test,why)=if(!test,error(why));
cofactor(z,n) = lift(Mod(z,n));
positive(B,t) = if(nfeltnorm(B,t)<0,-t,t);
factorsW(w)=if(w==1,[],Vec(factor(w)[,1]));
square25=Set(vector(25,i,i^2%25));
four64=Set(vector(64,i,i^4%64));
auxL=select(q->q%5==1 || q%5==4,primes([3,499]));
auxBoth=concat(primes([3,499]),[641,1021,661,769]);
auxLong=setminus(primes([3,2500]),Set(auxBoth));

\\ Work with the actual certified cyclic group, without any archived bound.
\\ For small cyclic factors it is simplest to solve each congruence by inspection.
\\ Each returned record is [representative, ideal H, N(H), defect, class, unit].
allclasses(B,D,k,w,tag) = {
  my(cyc=B.cyc, a=Vec(bnfisprincipal(B,D,0)), rankU=#B.fu, rows=List());
  my(pool=vector(#cyc,j,select(t->(a[j]+k*t)%cyc[j]==0,[0..cyc[j]-1])));
  my(total=prod(j=1,#cyc,#pool[j]), units=vector(k^rankU));
  for(n=1,#units,
    units[n]=prod(j=1,rankU,B.fu[j]^(((n-1)\k^(j-1))%k));
    sure(abs(nfeltnorm(B,units[n]))==1 && denominator(nfalgtobasis(B,units[n]))==1,"bad unit"));
  for(id=0,total-1,
    my(t=id,b=vector(#cyc), H=idealhnf(B,1));
    for(j=1,#cyc,
      b[j]=pool[j][1+t%#pool[j]]; t=t\#pool[j];
      if(b[j],H=idealmul(B,H,idealpow(B,B.gen[j],b[j]))));
    if(H!=idealhnf(B,1),
      H=idealred(B,H);
      H=idealmul(B,H,idealcoprime(B,H,210*w)));
    my(nH=idealnorm(B,H));
    sure(denominator(H)==1 && gcd(nH,210*w)==1,"non-coprime ideal");
    my(b1=Vec(bnfisprincipal(B,H,0)));
    for(j=1,#b,sure((b1[j]-b[j])%cyc[j]==0,"wrong ideal class"));
    my(J=idealmul(B,D,idealpow(B,H,k)), data=bnfisprincipal(B,J,3), g=nfbasistoalg(B,data[2]));
    sure(data[1]==0*data[1] && idealhnf(B,g)==idealhnf(B,J),"bad generator");
    my(neutral=tag==0 && b==vector(#b));
    if(neutral,sure(H==idealhnf(B,1),"neutral ideal");g=Mod(1,B.pol));
    for(l=1,#units,
      if(k==5 && neutral && l==1,next);
      my(z=g*units[l]);
      if(k==4,z=positive(B,z);sure(nfeltnorm(B,z)==nH^4,"wrong norm"));
      listput(rows,[z,H,nH,tag,b,l-1])));
  [a,total,Vec(rows)]
};

buildfield(k,r,w,split2) = {
  my(F=if(k==4,x^5-r,x^2-r),B=bnfinit(F,1),rankU=if(k==4,2,r>0));
  sure(bnfcertify(B)==1,"full certification failed");
  sure(#B.fu==rankU && B.no==prod(j=1,#B.cyc,B.cyc[j]),"rank or class order");
  sure(if(k==4,B.tu[1]==2,gcd(5,B.tu[1])==1),"unit torsion");
  my(P2=idealprimedec(B,2), P5=idealprimedec(B,5), defects=[1]);
  if(k==4 && w%5 && #P5==2,
    my(ram=select(p->p.e==4,P5), lin=select(p->p.e==1,P5));
    sure(#ram==1 && #lin==1 && ram[1].f==1 && lin[1].f==1,"5 decomposition");
    defects=[1,idealdiv(B,ram[1],lin[1])]);
  if(k==5 && split2,
    sure(#P2==2,"2 must split");
    defects=[1,idealdiv(B,P2[1],P2[2]),idealdiv(B,P2[2],P2[1])]);
  my(prs=List(),count=List(),R=List(), P=factorsW(w));
  for(j=1,#P,my(Q=idealprimedec(B,P[j]));for(h=1,#Q,listput(prs,Q[h])));
  for(j=1,#defects,
    my(raw=allclasses(B,defects[j],k,w,j-1), C=raw[3], n0=#R);
    for(i=1,#C,
      if(prod(s=1,#prs,nfislocalpower(B,prs[s],C[i][1],k)),listput(R,C[i])));
    listput(count,[raw[1],raw[2],#C,#R-n0]));
  print("FIELD ",[k,r,split2,B.disc,B.no,B.cyc,rankU,B.tu[1],Vec(count)]);
  [B,Vec(R),P2,P5]
};

\\ At good primes compute in the polynomial quotients F_q[X]/f by factoring
\\ the defining polynomial. If H is not a unit here, multiply it by a local
\\ correction; this merely scales the representative by a kth power.
allowed(B,row,q,k,offset) = {
  my(rep=row[1]);
  if(row[3]%q==0,
    my(b=idealcoprime(B,row[2],q));
    sure(idealnorm(B,idealmul(B,row[2],b))%q,"bad local normalization");
    rep*=nfbasistoalg(B,b)^k);
  my(T=factormod(B.pol,q), V=if(k==5,Set(vector(q,h,h^2%q)),[0..q-1]));
  for(f=1,matsize(T)[1],
    my(A=T[f,1], N=q^poldegree(A)-1, h=gcd(N,k));
    sure(T[f,2]==1,"bad auxiliary prime");
    if(h==1,next);
    my(e=N/h,s=Mod(Mod(1,q)*lift(offset),A),a=Mod(Mod(1,q)*lift(rep),A)^e);
    sure(a!=0,"nonunit at good prime");
    V=select(i->(i+s)==0 || (i+s)^e==a,V);
    if(!#V,break));
  V
};

testL(L,row,delta,M,w,lim) = {
  my(v=row[1],B=L[1],ok=List());
  for(i=0,4,for(j=0,4,
    my(P=lift(v*(i+j*delta)^5),c=cofactor(polcoef(P,0),25));
    if((w%5 || c%5) && setsearch(square25,c) && cofactor(polcoef(P,1),25)==M%25,
      listput(ok,c))));
  if(!#ok,return([]));
  for(t=1,#auxL,
    my(q=auxL[t]); if(q>lim,break);
    if(w%q && !#allowed(B,row,q,5,M*delta),return([])));
  Set(Vec(ok))
};

atTwo(K,row,xi,N,j,refine) = {
  my(B=K[1],P=K[3],u=row[1]);
  if(j>0,
    my(h=if(j>=20,1,1-xi)/u);
    return(prod(s=1,#P,nfislocalpower(B,P[s],h,4))));
  if(!refine,
    my(Q=select(p->p.f==4,P));
    sure(#Q==1 && Q[1].e==1,"2 factor");
    for(y=0,15,if((y^5+N)%16<=1 && nfislocalpower(B,Q[1],(y-xi)/u,4),return(1)));
    return(0));
  for(y=0,63,
    if(!setsearch(four64,(y^5+N)%64),next);
    if(prod(s=1,#P,nfeltval(B,y-xi,P[s])>2*P[s].e || nfislocalpower(B,P[s],(y-xi)/u,4)),return(1)));
  0
};

atFive(K,row,xi,N,vals,refine) = {
  my(B=K[1],P=K[4],u=row[1]);
  if(#P==2,
    my(Q=select(p->p.e==4,P),ord=nfeltval(B,u,Q[1])%4);
    sure(ord==row[4],"wrong five defect");
    vals=select(c->(c%5==0)==ord,vals);
    if(!#vals,return(0)));
  if(!refine,return(1));
  my(R=Set(apply(t->t^4%125,select(t->setsearch(vals,t^2%25),[0..124]))));
  for(y=0,124,
    if(!setsearch(R,(y^5+N)%125),next);
    if(prod(s=1,#P,nfeltval(B,y-xi,P[s])>=3*P[s].e || nfislocalpower(B,P[s],(y-xi)/u,4)),return(1)));
  0
};

obstruction(K,L,U,V,xi,offset,N,w,pool) = {
  for(i=1,#pool,
    my(q=pool[i]);if(10*w%q==0,next);
    my(Y=allowed(K[1],U,q,4,-xi));
    if(!#Y,return(q));
    my(X2=allowed(L[1],V,q,5,offset));
    my(X4=Set(apply(t->t^2%q,X2)),rhs=Set(apply(t->(t^5+N)%q,Y)));
    if(!#setintersect(X4,rhs),return(q)));
  0
};

recompute(w,grid)={
  my(ver=version(),Lc=Map(),Kc=Map());
  sure(lex(ver,[2,19,1])>=0,"PARI 2.19.1 or newer required");
  print("VERSION ",ver);
  setrand(220000+w);
  for(i=1,#grid,
    my(key=grid[i],s=key[1],r=key[2],j=key[3],N=sign(s)*2^j*w^r);
    sure(abs(s)==w,"w key");
    if(ispower(abs(N),5),print("ROW ",[key,1]);next);
    if(issquare(N),print("ROW ",[key,2]);next);
    my(d=core(N),M=sqrtint(N/d),ev=(j==0 && N%16==1),L,K);
    sure(d*M^2==N && d!=1,"quadratic model");
    if(!mapisdefined(Lc,[d,ev],&L),L=buildfield(5,d,w,ev);mapput(Lc,[d,ev],L));
    my(delta=Mod(x,L[1].pol),VL=List(),refine=(s>=727 && r==13));
    for(t=1,#L[2],
      my(A=testL(L,L[2][t],delta,M,w,101));
      if(#A,listput(VL,[t,A])));
    if(!#VL,print("ROW ",[key,3]);next);
    if(refine,
      VL=select(t->#testL(L,L[2][t[1]],delta,M,w,499),Vec(VL));
      if(!#VL,print("ROW ",[key,4]);next));
    my(m=2^lift(Mod(j,5)/r)*w);
    if(!mapisdefined(Kc,m,&K),K=buildfield(4,m,w,0);mapput(Kc,m,K));
    my(theta=Mod(x,K[1].pol),xi=-sign(s)*2^((j-valuation(m,2)*r)/5)*theta^r);
    sure(xi^5==-N,"quintic model");
    my(events=List(),keep=List(),kidx=List(),lidx=apply(t->L[2][t[1]][4..6],Vec(VL)));
    for(t=1,#K[2],
      my(U=K[2][t]);
      if(!atTwo(K,U,xi,N,j,refine),next);
      listput(kidx,U[4..6]);
      for(h=1,#VL,
        my(V=L[2][VL[h][1]],q=0);
        if(w%5 && !atFive(K,U,xi,N,VL[h][2],refine),q=5);
        if(!q,q=obstruction(K,L,U,V,xi,M*delta,N,w,auxBoth));
        if(!q && refine,q=obstruction(K,L,U,V,xi,M*delta,N,w,auxLong));
        listput(events,q);
        if(!q,listput(keep,[U[4..6],V[4..6]]))));
    print("ROW ",[key,5,m,lidx,Vec(kidx),Vec(events),Vec(keep)]));
  print("END ",[w,#grid])
};
