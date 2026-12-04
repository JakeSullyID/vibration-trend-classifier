import json,math,os
from statistics import median as M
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
 m=min(v);A=[(p,q)for p,q in zip(t,v)if q>=3*m]or[*zip(t,v)]
 T,V=zip(*A);n=len(A)
 if n<15 or T[-1]-T[0]<14:return u,None
 B=[M(V[max(0,i-1):i+2])for i in range(n)]
 L=[math.log(max(y,1e-9))for y in B]
 if n<17:return w,None
 r,s=S(L);G=M(B[:max(6,n//4)])
 if r<.25 or M(B[s:])<M(B[:s])*1.12:
  K=max(B);E=M(B[-max(1,n//4):])
  if K>G*1.35 and E<G*1.3 and E<K*.85:
   z=0
   for j in range(6,len(B)-1):
    if B[j]>G*1.2 and B[j+1]>G*1.2:
     z=1
     N=n-j
     if N<7 or T[j-1]-T[0]<10 or T[-1]-T[j]<14:continue
     return x,(T[j-1]+T[j])/2
   if z:return u,None
  return w,None
 h=G*1.18;i=s
 while i>0 and B[i]>h:i-=1
 o=T[-1]if i>=n-1 else(T[i]+T[i+1])/2;z=i+1
 if n-z<7 or z<6 or T[z-1]-T[0]<10 or T[-1]-T[z]<14:return u,None
 D=M(B[:z]);Y=B[z:];k=max(1,len(Y)//3);F=M(Y[k:2*k]);H=M(Y[-k:]);E=M(Y[-max(1,len(Y)//4):]);K=max(Y)
 if K>D*1.35 and E<K*.85 and E-D<.5*(K-D):return x,o
 return("sustained_rise"if H>F*1.08 else"step_stable"),o
if __name__=="__main__":
 I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(O,exist_ok=True)
 for f in os.listdir(I):
  if f.endswith(".in"):
   d=json.load(open(I+"/"+f));l,o=C(d["timestamps"],d["values"])
   open(O+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":o}))
