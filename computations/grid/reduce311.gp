\\ Addition of the class [(s,t)-infinity] on Y^2 = X^5 + 33 over F_311.
q=311;
F=Mod(1,q)*(x^5+33);
degree701(s,t)={
  my(a=F^0,b=0*x,u,v,c,A,B,M);
  for(k=1,701,
    u=subst(a,x,s); v=subst(b,x,s);
    if(!u && v==-t,
      a=a\(x-s); b=b%a,
      c=if(u,(t-v)/u,subst((F-b^2)\a,x,s)/(2*v));
      A=a*(x-s); B=b+c*a;
      if((F-B^2)%A,error("interpolation"));
      if(poldegree(A)==3,
        a=(F-B^2)\A; b=(-B)%a,
        a=A; b=B)
    );
    if(pollead(a)!=1 || poldegree(b)>=poldegree(a) || (F-b^2)%a,error("bad pair"))
  );
  poldegree(a)
}
check311()={
  my(r=Mod(x,x^2+Mod(1,q)),n1=1,n2=1,s,t,f,z,counts=vector(3),d);
  for(i=0,q-1,
    s=Mod(i,q); f=s^5+33;
    if(issquare(f,&t),
      d=degree701(s,t); counts[1+d]+=1; n1++;
      if(t,d=degree701(s,-t); counts[1+d]+=1; n1++)
    );
    for(j=0,q-1,
      z=lift((s+j*r)^5+33);
      n2+=1+kronecker(lift(polcoef(z,0)^2+polcoef(z,1)^2),q)
    )
  );
  print("n1, n2, order: ",[n1,n2,(n1^2+n2)/2-q]);
  print("Counts for degrees 0, 1, 2: ",counts);
  if([n1,n2]!=[271,96823] || counts!=[0,0,270],error("unexpected counts"));
  print("PASS")
}
iferr(check311(),E,print(E);quit(1))
