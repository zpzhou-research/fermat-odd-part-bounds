\\ Replacing h by h*d^k preserves its class as a local k-th power.
\\ d is the positive denominator of its integral-basis coordinates.
checkedpower(B,P,h,k)={
  my(d=denominator(nfalgtobasis(B,h)),a=h*d^k);
  need(gcd(d,P.p)==1,"unexpected denominator");
  need(denominator(nfalgtobasis(B,a))==1,"nonintegral input");
  nfislocalpower(B,P,a,k)
};
