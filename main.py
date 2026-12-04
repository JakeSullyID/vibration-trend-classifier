import json,math,os
from statistics import median as M
# v3: conditional active filter (3*min unless it collapses, then 0.5*median);
# rule-C tail check hoisted with a pre-tail baseline guard; single-reading
# spike rule (1.3-2.7x); walk-back onset refinement with a gap guard, a
# 25-day cap, and an abrupt-edge guard (stop at a >30% level drop).
u="insufficient_data";w="no_change";x="spike_recovery"
def S(p):
 n=len(p);a=[0.];b=[0.]
 for y in p:a+=[a[-1]+y];b+=[b[-1]+y*y]
 def f(c,d):
  g=a[d]-a[c];h=b[d]-b[c];return h-g*g/(d-c)
 t=f(0,n);r=(-1,0)
 for i in range(8,n-8):
  d=t-f(0,i)-f(i,n)
  if d>r[0]:r=(d,i)
 return r[0]/max(t,1e-9),r[1]
def C(t,v):
 m=min(v);c=sum(1 for q in v if q>=3*m)
 A=[(p,q)for p,q in zip(t,v)if q>=(3*m if c>=15 else .5*M(v))]or[*zip(t,v)]
 T,V=zip(*A);n=len(A)
 if n<15 or T[-1]-T[0]<14:return u,None
 B=[M(V[max(0,i-1):i+2])for i in range(n)]
 L=[math.log(max(y,1e-9))for y in B]
 if n<17:return w,None
 r,s=S(L);G=M(B[:max(6,n//4)]);E=M(B[-max(1,n//4):])
 e=n
 while e>0 and V[e-1]>G*1.5:e-=1
 if 2<=n-e<=5 and e>0 and T[-1]-(T[e-1]+T[e])/2<7 and M(B[max(0,e-5):e])<G*1.2:return u,None
 if r<.25 or M(B[s:])<M(B[:s])*1.12:
  j=6
  while j<n-1:
   if V[j]>G*1.2 and V[j+1]>G*1.2:
    k=j
    while k+1<n and V[k+1]>G*1.2:k+=1
    P=max(V[j:k+1])
    if P>G*1.5 and E<G*1.3 and E<P*.85 and T[k]-T[j]>=.5:
     N=n-j
     if N>5 and j>=6 and T[j-1]-T[0]>=10 and N>=7 and T[-1]-T[j]>=14:
      return x,(T[j-1]+T[j])/2
    j=k+1
   else:j+=1
  for i in range(6,n-1):
   if V[i]>G*1.3 and V[i]<G*2.7 and V[i-1]<G*1.2 and V[i+1]<G*1.2:
    if E<G*1.3 and T[i-1]-T[0]>=10 and n-i>=7 and T[-1]-T[i]>=14:
     return x,(T[i-1]+T[i])/2
  return w,None
 q=max(6,n//4);X=T[:q];Y=L[:q];mx=sum(X)/q;my=sum(Y)/q
 dn=sum((a-mx)**2 for a in X);sl=0
 if dn>1e-12:
  sl=sum((a-mx)*(b-my)for a,b in zip(X,Y))/dn
  sl=max(-.002,min(.006,sl))
 ia=my-sl*mx;z=None
 for k in range(6,n-5):
  if all(B[k+r]>math.exp(ia+sl*T[k+r])*1.08 for r in range(5)):
   z=k;break
 if z is None:
  h=G*1.18;i=s
  while i>0 and B[i]>h:i-=1
  z=i+1
 j=z
 while j>6 and T[z]-T[j]<25:
  if T[j]-T[j-1]>3:break
  if j<z and B[j]<B[j+1]*.7:j+=1;break
  lb=M(B[max(0,j-10):j])
  if M(B[j-1:j+2])<=lb*1.02:break
  j-=1
 z=j
 if z+1<n and V[z]<=math.exp(ia+sl*T[z])*1.05 and V[z+1]>math.exp(ia+sl*T[z+1])*1.08:
  o=(T[z]+T[z+1])/2
 else:o=T[-1]if z>=n-1 else(T[z-1]+T[z])/2
 if n-z<7 or z<6 or T[z-1]-T[0]<10 or T[-1]-T[z]<14:return u,None
 D=M(B[:z]);Y=B[z:];k=max(1,len(Y)//4);Q1=M(Y[2:2+k]);Q3=M(Y[2*k:3*k]);Q4=M(Y[-k:]);E=M(Y[-max(1,len(Y)//4):]);K=max(Y)
 if K>D*1.35 and E<K*.85 and E-D<.5*(K-D):return x,o
 return("sustained_rise"if Q4>Q1*1.12 and Q4>Q3*.95 else"step_stable"),o
if __name__=="__main__":
 I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(O,exist_ok=True)
 for f in os.listdir(I):
  if f.endswith(".in"):
   d=json.load(open(I+"/"+f));l,o=C(d["timestamps"],d["values"])
   open(O+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":o}))
