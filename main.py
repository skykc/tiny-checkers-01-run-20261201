import json,os,sys,urllib.request as u,urllib.error as e
U=os.getenv("MAKEFUN_ENV_URL") or sys.exit(1)
M=10**5;G=range(32)
R=[i//4 for i in G]
F=[(i%4)*2+R[i]%2 for i in G]
N=[chr(97+F[i])+str(R[i]+1)for i in G]
def V(r,f):return r*4+f//2 if 0<=r<8 and 0<=f<8 else -1
S=[];J=[]
for q in G:
 s=[];j=[]
 for dr,df in((1,-1),(1,1),(-1,-1),(-1,1)):
  r=R[q]+dr;f=F[q]+df
  s.append(V(r,f))
  j.append(V(r+dr,f+df))
 S.append(s);J.append(j)
PM=[(0,0,2,4,7,11,16,0)[R[q]]+3*(2<=R[q]<=5 and 2<=F[q]<=5)-(F[q] in(0,7))+((0,8,4,8)[q] if R[q]==0 else 0) for q in G]
PK=[3*(min(F[q],7-F[q])+min(R[q],7-R[q]))-6 for q in G]
TT={};ND=[0];BG=[10000];KL=[0]*512
class Ab(Exception):pass
def Z(s,pl):return s-pl if s>9e4 else s+pl if s<-9e4 else s
def ev(bm,bk,wm,wk,sd):
 m=0;p=0
 for x,v,t in((bm&~bk,100,PM),(bk,260,PK),(wm&~wk,-100,PM),(wk,-260,PK)):
  while x:
   b=x&-x;q=b.bit_length()-1;x^=b;m+=v;p+=t[q] if v>0 else -t[31-q]
 s=m+p+m*(24-(bm|bk).bit_count()-(wm|wk).bit_count())//96
 return s if sd==0 else -s
def gen(bm,bk,wm,wk,sd):
 us=bm|bk if sd==0 else wm|wk;th=wm|wk if sd==0 else bm|bk
 kg=bk|wk;oc=us|th;mv=[];cp=[];PA=[];CR=7 if sd==0 else 0
 def jp(sq,oc2,th2,ca,k2,dd):
  e=0
  for d in dd:
   a=S[sq][d];b=J[sq][d]
   if b>=0 and th2>>a&1 and not oc2>>b&1:
    e=1;c=not k2 and R[b]==CR
    PA.append(b)
    if c or not jp(b,oc2^(1<<a)^(1<<sq)|(1<<b),th2^(1<<a),ca|(1<<a),k2,dd):mv.append(tuple(PA));cp.append(ca|(1<<a))
    PA.pop()
  return e
 p=us;pc=[]
 while p:
  b=p&-p;q=b.bit_length()-1;p^=b;k2=kg>>q&1;pc.append((q,k2))
  PA=[q]
  jp(q,oc,th,0,k2,(0,1,2,3) if k2 else (0,1) if sd==0 else (2,3))
 if mv:return mv,cp
 for q,k2 in pc:
  for d in (0,1,2,3) if k2 else (0,1) if sd==0 else (2,3):
   t=S[q][d]
   if t>=0 and not oc>>t&1:mv.append((q,t));cp.append(0)
 return mv,cp
def mk(st,mv,ca,sd):
 bm,bk,wm,wk=st;f=mv[0];t=mv[-1]
 if sd==0:
  mn=bm>>f&1
  if mn:bm^=1<<f|1<<t
  else:bk^=1<<f|1<<t
  wm&=~ca;wk&=~ca
  if mn and R[t]==7:bm^=1<<t;bk|=1<<t
 else:
  mn=wm>>f&1
  if mn:wm^=1<<f|1<<t
  else:wk^=1<<f|1<<t
  bm&=~ca;bk&=~ca
  if mn and R[t]==0:wm^=1<<t;wk|=1<<t
 return bm,bk,wm,wk
def nm(bm,bk,wm,wk,sd,d,a,be,pl,qu):
 ND[0]+=1
 if ND[0]>BG[0]:raise Ab
 if qu>=40:return 0
 mv,cp=gen(bm,bk,wm,wk,sd)
 if not mv:return -M+pl
 if d<=0 and not cp[0]:return ev(bm,bk,wm,wk,sd)
 k=(bm,bk,wm,wk,sd,qu);e=TT.get(k);tm=None
 if e and e[0]>=d:
  s=Z(e[2],pl)
  if e[1]==1 or e[1]==2 and s>=be or e[1]==3 and s<=a:return s
  tm=e[3]
 o=[]
 for i in range(len(mv)):
  m=mv[i];c=cp[i];cd=m[0]*32+m[-1];v=c.bit_count()*8
  if tm is not None and m==tm:v+=1000
  elif cd in(KL[pl*2],KL[pl*2+1]):v+=64
  o.append((-v,i,cd))
 o.sort();a0=a;bs=-M-1;bv=mv[0]
 for _,i,cd in o:
  m=mv[i];c=cp[i]
  s=-nm(*mk((bm,bk,wm,wk),m,c,sd),1-sd,d-1,-be,-a,pl+1,qu+1 if not c else 0)
  if s>bs:bs=s;bv=m
  if s>a:a=s
  if a>=be:
   if not c:KL[pl*2+1]=KL[pl*2];KL[pl*2]=cd
   break
 TT[k]=(d,1+(bs<=a0)*2+(bs>=be),Z(bs,-pl),bv)
 return bs
def srch(bm,bk,wm,wk,sd,qu):
 mv,cp=gen(bm,bk,wm,wk,sd)
 if len(mv)==1:return mv[0]
 BG[0]=20000 if (bm|bk).bit_count()+(wm|wk).bit_count()<=8 else 12000
 ND[0]=0;best=mv[0];od=[*range(len(mv))]
 for d in range(1,65):
  try:
   sc=[];al=-M-1
   for i in od:
    m=mv[i];c=cp[i]
    s=-nm(*mk((bm,bk,wm,wk),m,c,sd),1-sd,d-1,-M-1,-al,1,qu+1 if not c else 0)
    if s>al:al=s
    sc.append((s,i))
   sc.sort(reverse=True);od=[i for _,i in sc];best=mv[od[0]]
   if sc[0][0]>=M-128:break
  except Ab:break
 return best
def post(p,b):
 for t in range(4):
  try:
   with u.urlopen(u.Request(U+p,data=json.dumps(b).encode()),timeout=5) as r:return json.load(r)
  except e.HTTPError:sys.exit(1)
  except Exception:
   if t==3:raise
def choose(po,legal):
 f=po.split();sd=0 if f[1]=='b' else 1;qu=int(f[2])
 bm,bk,wm,wk=[sum(1<<i for i,ch in enumerate(f[0]) if ch==c) for c in 'bBwW']
 s=''.join(map(N.__getitem__,srch(bm,bk,wm,wk,sd,qu)))
 return s if s in legal else legal[0]
while True:
 g=post("/game",{})
 if g["status"]=="done":break
 while g["status"]=="your_move":
  g=post("/move",{"game":g["game"],"move":choose(g["position"],g["legal_moves"])})
 TT.clear()
