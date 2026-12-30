import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gar import *
def gens(n,word): return [s(n,i-1) for i in word]
I=lambda n: tuple(range(n))
def H(n,a,b): return halftwist(n,a,b) if b>a else I(n)
bad=0
# case (iii) formula
for l in range(1,4):
  for e in range(1,5):
    n=3*l+e; X=H(n,1,2*l); Y=H(n,l+1,n); D=H(n,1,n)
    A=H(n,1,l);B=H(n,l+1,2*l);E=H(n,2*l+1,2*l+e);F=H(n,n-l+1,n)
    if normalize(n,[X,Y]*3)!=normalize(n,[D,D,A,A,B,B,E,F,F]): bad+=1; print('iii fail',l,e)
# conj 2 formula (xy)^3 = D^2 s_i s_{n-i} s_i Lambda, and w^3 = D^2 Lambda
for n in range(4,12):
  m=n+1; D=H(m,1,m); L=H(m,2,n-1); y=H(m,1,n)
  w=gens(m,[n])+[y]
  if normalize(m,w*3)!=normalize(m,[D,D,L]): bad+=1; print('w3 fail',n)
  for i in range(2,n-1):
    if normalize(m,(gens(m,[i,n])+[y])*3)!=normalize(m,[D,D]+gens(m,[i,n-i,i])+[L]): bad+=1; print('c2 fail',n,i)
# B4 base
print('B4',normalize(4,(gens(4,[3,1,2,1]))*3)==normalize(4,[H(4,1,4)]*2))
print('bad',bad)
