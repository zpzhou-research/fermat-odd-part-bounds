\\ The ten columns in the proof of the genus-six rank bound.
\\ All computations after the global norm check are modulo 49 = (pi)^12.
check(t,msg) = if(!t,error(msg))
F = sum(i=0,6,2^(6-i)*x^(3*i));
B = bnfinit(F,1);
check(B.no==1 && bnfcertify(B)==1,"class number")
print("certified class number = ",B.no);
alpha = Mod(x,F);
z = (alpha^3/2)^5;
th = alpha/z;
pi7 = z-1;
check(z^7==1 && z!=1 && th^3==2, "generators")
u = -2*z^4-z^3-2*z-1+(z^5+z^4+z)*th-(z^5+z^2+z)*th^2;
n = z^5+z^4-z;
check(n*(-z^5-2*z^4-2*z-1)==1, "inverse")
\\ Norm of a+b*th+c*th^2 = a^3+2b^3+4c^3-6abc.
aa=-2*z^4-z^3-2*z-1; bb=z^5+z^4+z; cc=-z^5-z^2-z;
check(aa^3+2*bb^3+4*cc^3-6*aa*bb*cc==n,"relative norm")
r = Mod(x*Mod(1,49),F);
red(t) = subst(liftall(t),x,r)
p0 = red(pi7); h = red(th);
\\ In the unit group modulo 49 the exponent divides 342*49.
expo = 342*49;
localclass(c) = {
  my(X=2+pi7*c, A=red((2-X^7)/pi7^6), v=h^2, Y);
  for(i=1,4,v=(2*v+A*v^(expo-2))/3);
  check(v^3==A,"cube root");
  Y=p0^2*v;
  prod(i=0,2,subst(liftall(Y),x,r*18^i)-h)
}
\\ Express the coefficient of th^i as a polynomial in pi7.
s = Mod(y,subst(polcyclo(7),x,1+y));
coef(t,i) = lift(sum(k=0,5,polcoef(liftall(t),3*k+i)*2^k*(1+s)^(3*k+i)))
\\ From pi7^6 = -7 modulo pi7^7 the sixth digit is -constant/7.
column(t) = {
  my(a=t^342, out=List(), w, v);
  for(j=1,6,for(i=0,2,
     w=coef(a-1,i);
     v=lift(Mod(if(j==6,-polcoef(w,0)/7,polcoef(w,j)),7));
     listput(out,v);
     a*=(1+p0^j*h^i)^(expo-v)
  ));
  check((a-1)*p0^5==0,"digits");
  Vec(out)~
}
L=apply(c->column(localclass(c)),[th,2*th,th^2,2*th^2,pi7*th]);
G=vector(5,i,column(subst(liftall(u^3/n),x,h*red(z)^i)));
M=matconcat(concat(L,G));
D=matdet(Mod(1,7)*vecextract(M,[2,5,8,9,11,12,14,15,17,18],[1..10]));
print("columns = ",M);
print("minor = ",D);
check(D==6,"wrong determinant")
print("PASS")
