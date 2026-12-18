import mpmath as mp
from plot import minimum
roots={2:.0154213814655,4:.0230464653565,3:.0773219229455}
from numerical import relative_tail,transform
from fractions import Fraction
from cutoffs import balance
from intervals import lt
mp.mp.dps=72
for r in [2,3,4]:
 m=3 if r==3 else 2
 def g(x,w):
  u,wp=transform(r,x,w)
  return relative_tail(r,x,w,m)/relative_tail(r,u,wp,1)
 def deriv(x,w):
  return mp.diff(lambda y:g(x,y),w)
 root=mp.findroot(lambda x:deriv(x,mp.mpf(1)/3-x/2),roots[r])
 if abs(root-roots[r])>mp.mpf('5.1e-13'):raise ValueError(r)
 print('Cutoff by direct tail differentiation',r,mp.nstr(root,21))
 for f in [Fraction(1,10000),Fraction(1,100),Fraction(1,20),Fraction(1,10),Fraction(1,9)]:
  x=mp.mpf(f.numerator)/f.denominator
  w=minimum(r,x)
  wstar=mp.findroot(lambda t:deriv(x,t),w,solver='newton')
  if abs(wstar-w)>mp.mpf('1e-14'):raise ArithmeticError('curve mismatch')
  frac=Fraction(str(w))
  delta=Fraction(1,10**14)
  if not lt(balance(r,f,frac-delta),1) or not lt(1,balance(r,f,frac+delta)):raise ValueError('interval mismatch')
 print('PASS independent weight values',r)
