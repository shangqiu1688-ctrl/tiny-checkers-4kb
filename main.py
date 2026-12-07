import json as J,os,urllib.request as U
E=range(32);R=[i>>2 for i in E];C=[(i&3)*2+(R[i]&1)for i in E]
PM={(R[i],C[i]):i for i in E};SQ=[];F=[[],[]];A=[];BP=[];KP=[];TT={}
for i in E:
 r,f=R[i],C[i];SQ+=[chr(97+f)+str(r+1)]
 BP+=[(0,2,5,10,16,24,35,0)[r]+(1<r<6 and 1<f<6)*6+(2<r<5 and 2<f<5)*3-(f in(0,7))*2]
 KP+=[12-abs(2*r-7)-abs(2*f-7)]
 t=[[(PM[(r+d,f+df)],PM.get((r+2*d,f+2*df),-1))for df in(-1,1)if(r+d,f+df)in PM]for d in(1,-1)]
 F[0]+=[t[0]];F[1]+=[t[1]];A+=[t[0]+t[1]]
def bs(x):
 while x:t=x&-x;yield t.bit_length()-1;x^=t
def pa(p):
 b,s,_=p.split();m=[0]*4
 for i,c in enumerate(b):
  if c!='.':m['bBwW'.index(c)]|=1<<i
 return(*m,s=='w')
def gm(b,co=0):
 s=b[4];i=s*2;occ=b[0]|b[1]|b[2]|b[3];op=b[i^2]|b[i^2|1];cs=[]
 def dfs(c,on,pn,ik,pt,cm):
  ex=0
  for m,j in(A[c]if ik else F[s][c]):
   if j>=0 and pn>>m&1 and not on>>j&1:
    ex=1;nc=cm|1<<m
    if not ik and(j>27,j<4)[s]:cs.append((pt+(j,),nc))
    else:dfs(j,on^1<<m,pn^1<<m,ik,pt+(j,),nc)
  if not ex and cm:cs.append((pt,cm))
 for ik in(0,1):
  for q in bs(b[i+ik]):dfs(q,occ^1<<q,op,ik,(q,),0)
 if co:return cs
 if cs:return cs,1
 return[((q,t),0)for ik in(0,1)for q in bs(b[i+ik])for t,_ in(A[q]if ik else F[s][q])if not occ>>t&1],0
def ap(b,pt,cm):
 m=[*b[:4]];s=b[4];i=s*2;f,t=1<<pt[0],1<<pt[-1]
 if m[i]&f:m[i]^=f;m[i+(pt[-1]>27,pt[-1]<4)[s]]|=t
 else:m[i+1]=(m[i+1]^f)|t
 m[i^2]&=~cm;m[i^2|1]&=~cm;return(*m,s^1)
def ev(b):
 bm,bk,wm,wk,s=b;occ=bm|bk|wm|wk
 sc=(bm.bit_count()-wm.bit_count())*100+(bk.bit_count()-wk.bit_count())*175+sum(BP[q]for q in bs(bm))-sum(BP[31-q]for q in bs(wm))
 for sg,pc in((1,bk),(-1,wk)):sc+=sg*sum(KP[q]+sum(not occ>>t&1 for t,_ in A[q])*3 for q in bs(pc))
 tot=occ.bit_count()
 if tot>9:
  if wm:sc+=(bm&15).bit_count()*10+(bm&6).bit_count()*4
  if bm:sc-=((wm>>28)&15).bit_count()*10+((wm>>29)&3).bit_count()*4
 elif tot<9 and abs(sc)>=80:w=sc>0;sc-=(w*4-2)*sum(abs(R[q1]-R[q2])+abs(C[q1]-C[q2])for q1 in bs(bk if w else wk)for q2 in bs(wm|wk if w else bm|bk))
 return sc if s<1 else -sc
def sr(b):
 ms,_=gm(b)
 if len(ms)<2:return(ms or[()])[0][0]
 len(TT)>99999 and TT.clear()
 bg=9000+4000*((b[0]|b[1]|b[2]|b[3]).bit_count()<11);st=[0,0,1];kl={};hs={}
 cv=lambda c,b:(c&b[b[4]*2^3]).bit_count()*7+(c&b[b[4]*2^2]).bit_count()*4
 def qs(b,a,w,p,q):
  cs=gm(b,1)
  if not cs or q>9:return ev(b)
  if st[0]>=bg and st[2]>1:st[1]=1;return 0
  cs.sort(key=lambda m:cv(m[1],b),reverse=1);z=-30000+p
  for pt,cm in cs:
   st[0]+=1;v=-qs(ap(b,pt,cm),-w,-a,p+1,q+1)
   if st[1]:return 0
   if v>z:
    z=v;a=max(a,v)
    if a>=w:break
  return z
 def ab(b,d,a,w,p):
  if st[0]>=bg and st[2]>1:st[1]=1;return 0
  en=TT.get(b);tm=en[3]if en else 0
  if en and en[0]>=d and p and abs(en[2])<28000:
   ef,es=en[1],en[2]
   if ef<1:return es
   if ef<2:a=max(a,es)
   else:w=min(w,es)
   if a>=w:return es
  if d<1:return qs(b,a,w,p,0)
  ms,ic=gm(b)
  if not ms:return-30000+p
  s=b[4];k1,k2=kl.get(p,(0,0))
  ms.sort(key=(lambda m:cv(m[1],b)+(m[0]==tm)*99)if ic else(lambda m:(m[0]==tm)*9**9+(m[0]==k1)*9**8+(m[0]==k2)*9**7+hs.get((s,m[0][0],m[0][-1]),0)),reverse=1)
  oa=a;z=-30001;bm=ms[0][0]
  for ix,(pt,cm)in enumerate(ms):
   st[0]+=1;nb=ap(b,pt,cm);v=-ab(nb,d-1,-w,-a,p+1)if ix<1 else-ab(nb,d-1,-a-1,-a,p+1)
   if ix and not st[1]and a<v<w:v=-ab(nb,d-1,-w,-v,p+1)
   if st[1]:return 0
   if v>z:
    z=v;bm=pt;a=max(a,v)
    if a>=w:
     if not ic:
      if pt!=k1:kl[p]=(pt,k1)
      k=(s,pt[0],pt[-1]);hs[k]=hs.get(k,0)+d*d
     break
  TT[b]=(d,(z>=w)+(z<=oa)*2,z,bm);return z
 bm0=ms[0][0]
 for d in range(1,22):
  st[2]=d;ab(b,d,-30000,30000,0)
  if st[1]:break
  bm0=TT[b][3]
  if st[0]>=bg or abs(TT[b][2])>=28000:break
 return bm0
def cmv(p,l):s=''.join(SQ[i]for i in sr(pa(p)));return s if s in l else l[0]
def P(u,d):
 with U.urlopen(U.Request(u,J.dumps(d).encode(),{'Content-Type':'application/json'}))as f:return J.loads(f.read())
if __name__=='__main__':
 u=os.environ['MAKEFUN_ENV_URL'].rstrip('/')
 while(g:=P(u+'/game',{}))['status'][0]!='d':
  while g['status'][0]=='y':g=P(u+'/move',{'game':g['game'],'move':cmv(g['position'],g['legal_moves'])})
