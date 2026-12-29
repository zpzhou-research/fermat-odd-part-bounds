\\ Run gp -fq local.gp and check for the final PASS and empty stderr.
g(w)=10*w^4+4*w^3+2*w^2+2*w-1;
h(w)=25*w^3+20*w^2+14*w+14;
f(w,v)=4*w^5*h(w)-v*(4*w-1);
liftder(w)=(4*w-1)/(4*w^5*(75*w^2+40*w+14));
test(ok,msg)=if(!ok,error(msg));
degs(P)=vecsort(apply(poldegree,factor(Mod(1,3)*P)[,1]));
{
test(f(x,t)==g(x)^2-(1-t)*(1-4*x),"fibre");
test((4*x-1)*deriv(f(x,t),x)-4*f(x,t)==280*x^4*g(x),"derivative");
test(poldisc(f(x,t),x)==-2^28*5^12*7^7*t^4*(t-1)^4,"discriminant");
test(poldisc(h(x))==-2^2*5^7*7 && poldisc(g(x))==-2^6*5^2*7^3,"good primes");
test(g(1/4)==-35/128,"g(1/4)");
test(degs(h(x))==[3]~ && degs(g(x))==[4]~ && degs(f(x,2))==[1,2,5]~,"3");
forstep(u=-1,1,2,
  test(degs(56*x^5+u)==[1,4]~ && degs(4*x*(25*x^7-u))==[1,1,6]~,"3 scaled")
);
test(Mod(4^4*g(1/4)/10,3)==-1,"3 norm");
test(ellcard(ellinit([0,-154,0,6125,0],3))==2,"E at 3");
test(ellcard(ellinit([0,-154,0,6125,0],13))==16,"E at 13");
test(Mod(1,5)*(f(x,t)-(x+1)*(x^5+t))==0 && Mod(1,5)*(g(x)-4*(x+1)^3)==0,"5");
test(Mod(1,7)*(f(x,t)-(4*x-1)*(4*x^7-t))==0 && Mod(1,7)*(g(x)-10*(x-1/4)^4)==0,"7");
test(f(1,4)==280 && subst(deriv(f(x,4),x),x,1)==1960,"counterexample");
test(Mod(3,7)^4==-3 && Mod(2,7)^5==4,"local solution mod 7");
print("Fibre, discriminants, local identities and E point counts checked.");
print("At eta = 4: f(1) = 280, f'(1) = 1960.");
K=nfinit(subst(nfsplitting(h(x)),x,y)); a=nfroots(K,h(x)); A=a[1];
test(poldegree(K.pol)==6,"splitting field degree");
s=a[2]+x*liftder(a[2])+O(x^2);t0=a[3]+x*liftder(a[3])+O(x^2);
P=g(s)*g(t0)/(1-x); W=(2-4*(s+t0)-2*P)/(P-1);
B=5*W^3+28*W^2+70*W+70; D=(B-70/P)/W;
Q=polcoef(W,1)/polcoef(D,0);
V=matrix(6,3,j,k,polcoef(lift(A^(k-1)),j-1));
L=[liftder(A),polcoef(s+t0,0),polcoef(s+t0,1),polcoef(P,0),polcoef(P,1),polcoef(W,0),polcoef(W,1),polcoef(D,0),Q];
expect=[[1,2,0],[1,2,0],[1,1,0],[0,1,2],[0,2,1],[1,1,0],[1,1,1],[1,0,2],[0,1,1]];
for(i=1,#L,
  tmp=matsolve(V,vector(6,j,polcoef(lift(L[i]),j-1))~);
  test(tmp~%3==expect[i],"pair identities")
);
test(Q==(126-14*A+265*A^2)/153664 && trace(Q)/2==131/76832 && trace(Q)/2%3==1,"trace");
print("Omitted root a: W'/D = (126-14*a+265*a^2)/153664.");
print("Sum of the three differential coefficients = ",trace(Q)/2,", residue 1 mod 3.");
print("PASS");
}
