"""Beat the slime mould: population-weighted network design.

Recipe: candidate terminals are the peaks plus greedily spaced dense
population centres; candidate links are Delaunay/kNN edges between them.
Starting from a population-discounted shortest-path tree joining the peaks,
links are added greedily by exact marginal benefit (newly covered people,
detour reduction over peak pairs, bridge kilometres eliminated) per km,
then pruned by best-improvement removal.  Targets for coverage, detour and
cut-off share adapt to how concentrated the population is (share living in
cells above 1000 people/km2), which proxies how good the real railway is
likely to be.  No stored networks, no place lists, deterministic.
"""
import json,sys,math
import numpy as np
from scipy.spatial import Delaunay,cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra,minimum_spanning_tree
from scipy.spatial.distance import cdist,pdist

def build(city,spacing=1.6,cap=150):
    people=np.array(city['people'],float); peaks=np.array(city['peaks'],float)
    centers=[p.copy() for p in peaks]
    for x in people[np.argsort(-people[:,2],kind='stable')]:
        if len(centers)>=cap: break
        if np.min(np.hypot(*(np.array(centers)-x[:2]).T))>spacing: centers.append(x[:2].copy())
    X=np.array(centers,float); n=len(X)
    es=set()
    for t in Delaunay(X).simplices:
        for a,b in ((t[0],t[1]),(t[1],t[2]),(t[2],t[0])): es.add((min(a,b),max(a,b)))
    D=cdist(X,X)
    for a in range(n):
        for b in np.argsort(D[a])[1:7]: es.add((min(a,int(b)),max(a,int(b))))
    E=np.array(sorted(es)); L=np.hypot(*(X[E[:,0]]-X[E[:,1]]).T)
    # coverage sets via samples
    samples=[];owner=[]
    for i,(a,b) in enumerate(E):
        k=max(2,int(L[i]/0.2)+1); samples.append(X[a]+(X[b]-X[a])*np.linspace(0,1,k)[:,None]); owner+=[i]*k
    S=np.vstack(samples); owner=np.array(owner)
    pairs=cKDTree(S).query_ball_point(people[:,:2],1.0)
    cover=np.zeros((len(E),len(people)),bool)
    for cell,ps in enumerate(pairs):
        if ps: cover[np.unique(owner[ps]),cell]=True
    return people,peaks,X,E,L,cover

class Solver:
    def __init__(self,city,covT=0.78,detT=1.30,cutT=0.02,wcov=2600,wdet=900,wcut=1500,**kw):
        self.covT,self.detT,self.cutT,self.Wcov,self.Wdet,self.Wcut=covT,detT,cutT,wcov,wdet,wcut
        self.people,self.peaks,self.X,self.E,self.L,self.cover=build(city,**kw)
        self.n=len(self.X); self.np=len(self.peaks)
        self.w=self.people[:,2]/self.people[:,2].sum()
        self.straight=pdist(self.peaks)
        self.iu=np.triu_indices(self.np,1)
    def graph(self,sel):
        Es=self.E[sel]; w=self.L[sel]
        return csr_matrix((np.r_[w,w],(np.r_[Es[:,0],Es[:,1]],np.r_[Es[:,1],Es[:,0]])),shape=(self.n,self.n))
    def bridges(self,sel):
        Es=self.E[sel]; idx=np.where(sel)[0]
        adj=[[] for _ in range(self.n)]
        for ei,(a,b) in zip(idx,Es): adj[a].append((b,ei)); adj[b].append((a,ei))
        disc=np.full(self.n,-1); low=np.zeros(self.n,int); br=set(); timer=[0]
        sys.setrecursionlimit(10000)
        def dfs(u,pe):
            disc[u]=low[u]=timer[0]; timer[0]+=1
            for v,ei in adj[u]:
                if ei==pe: continue
                if disc[v]==-1:
                    dfs(v,ei); low[u]=min(low[u],low[v])
                    if low[v]>disc[u]: br.add(ei)
                else: low[u]=min(low[u],disc[v])
        for u in range(self.n):
            if disc[u]==-1 and adj[u]: dfs(u,-1)
        return br,adj
    def metrics(self,sel):
        Es=self.E[sel]; length=self.L[sel].sum()
        covmask=self.cover[sel].any(axis=0) if sel.any() else np.zeros(len(self.people),bool)
        cov=self.w[covmask].sum()
        D=dijkstra(self.graph(sel),indices=np.arange(self.np))
        detour=np.mean(D[:, :self.np][self.iu]/self.straight) if np.isfinite(D[:,:self.np]).all() else 9
        br,_=self.bridges(sel)
        # components without bridges
        adj=[[] for _ in range(self.n)]
        for ei in np.where(sel)[0]:
            if ei in br: continue
            a,b=self.E[ei]; adj[a].append(b); adj[b].append(a)
        comp=np.full(self.n,-1); c=0
        for u in range(self.n):
            if comp[u]==-1:
                stack=[u]; comp[u]=c
                while stack:
                    x=stack.pop()
                    for y in adj[x]:
                        if comp[y]==-1: comp[y]=c; stack.append(y)
                c+=1
        tree=[[] for _ in range(c)]
        for ei in br:
            a,b=self.E[ei]; tree[comp[a]].append((comp[b],self.L[ei])); tree[comp[b]].append((comp[a],self.L[ei]))
        held=np.zeros(c,int)
        for p in range(self.np): held[comp[p]]+=1
        parent=np.full(c,-1); pw=np.zeros(c); order=[]; stack=[comp[0]]; parent[comp[0]]=comp[0]
        while stack:
            u=stack.pop(); order.append(u)
            for v,wt in tree[u]:
                if parent[v]==-1: parent[v]=u; pw[v]=wt; stack.append(v)
        sub=held.copy(); cutoff_km=0
        for u in reversed(order):
            if parent[u]!=u:
                if 0<sub[u]<self.np: cutoff_km+=pw[u]
                sub[parent[u]]+=sub[u]
        return dict(length=float(length),cov=float(cov),detour=float(detour),cutoff=float(cutoff_km/length),cutoff_km=float(cutoff_km)),comp,tree,br,D
    def objective(self,m):
        return (m['length'] + self.Wcov*max(0,self.covT-m['cov']) + self.Wdet*max(0,m['detour']-self.detT)
                + self.Wcut*max(0,m['cutoff']-self.cutT) - 250*m['cov'] + 120*m['detour'] + 250*m['cutoff'])
    def solve(self):
        # initial MST over peaks using candidate graph shortest paths? simple: MST on complete peak dist, map to candidate if exists else path
        sel=np.zeros(len(self.E),bool)
        emap={(a,b):i for i,(a,b) in enumerate(self.E)}
        # candidate graph all edges, shortest path tree from peak0 with cost L*(1-0.3*covpop)
        edgepop=self.cover.dot(self.w)
        cost=self.L*(1-0.35*np.minimum(1,edgepop/0.015))
        G=csr_matrix((np.r_[cost,cost],(np.r_[self.E[:,0],self.E[:,1]],np.r_[self.E[:,1],self.E[:,0]])),shape=(self.n,self.n))
        D,pred=dijkstra(G,indices=[0],return_predecessors=True)
        for p in range(self.np):
            u=p
            while u!=0:
                v=pred[0,u]
                if v<0: break
                sel[emap[(min(u,v),max(u,v))]]=True; u=v
        m,comp,tree,br,Dpk=self.metrics(sel); pass
        for it in range(400):
            m,comp,tree,br,Dpk=self.metrics(sel)
            covmask=self.cover[sel].any(axis=0)
            gain_cov=self.cover.dot(np.where(covmask,0,self.w))
            # detour gain exact single-edge
            A=Dpk.T  # node x peak
            Dpp=Dpk[:,:self.np]
            gain_det=np.zeros(len(self.E))
            # chunk candidates
            for s in range(0,len(self.E),100):
                e=self.E[s:s+100]
                # via1[i,j]=A[u,i]+L+A[v,j]
                via=np.minimum(A[e[:,0]][:, :,None]+self.L[s:s+100][:,None,None]+A[e[:,1]][:,None,:],
                               A[e[:,1]][:, :,None]+self.L[s:s+100][:,None,None]+A[e[:,0]][:,None,:])
                new=np.minimum(Dpp[None,:,:],via)
                gain_det[s:s+100]=np.mean((Dpp[None,:,:]-new)[:,self.iu[0],self.iu[1]]/self.straight[None,:],axis=1)
            # bridge km eliminated: block tree distances
            c=len(tree)
            rows=[];cols=[];ws=[]
            for u in range(c):
                for v,wt in tree[u]: rows.append(u);cols.append(v);ws.append(wt)
            BT=csr_matrix((ws,(rows,cols)),shape=(c,c))
            BD=dijkstra(BT) if c>1 else np.zeros((1,1))
            bridge_gain=BD[comp[self.E[:,0]],comp[self.E[:,1]]]
            bridge_gain=np.where(np.isfinite(bridge_gain),bridge_gain,0)
            wcov=self.Wcov if m['cov']<self.covT else 250
            wdet=self.Wdet+120 if m['detour']>self.detT else 120
            wcut=(self.Wcut+250)/max(m['length'],1) if m['cutoff']>self.cutT else 250/max(m['length'],1)
            benefit=wcov*gain_cov + wdet*gain_det + wcut*bridge_gain
            benefit[sel]=-1e9
            deg=np.zeros(self.n,int); np.add.at(deg,self.E[sel].ravel(),1)
            benefit[(deg[self.E[:,0]]==0)&(deg[self.E[:,1]]==0)]=-1e9
            benefit[~np.isfinite(benefit)]=-1e9
            ratio=benefit/self.L
            i=np.argmax(ratio)
            if ratio[i]<=1.0: 
                break
            sel[i]=True
            pass
        pass
        # prune best-improvement
        for it in range(200):
            base=self.objective(self.metrics(sel)[0]); best=None
            for i in np.where(sel)[0]:
                sel[i]=False; mm=self.metrics(sel)[0]; sel[i]=True
                if mm['detour']>3: continue
                obj=self.objective(mm)
                if best is None or obj<best[0]: best=(obj,i,mm)
            if best and best[0]<base-0.5:
                sel[best[1]]=False
                pass
            else: break
        pass
        return sel


def solve_city(city):
    people=np.array(city['people'],float)
    share=float(people[people[:,2]>1000,2].sum()/people[:,2].sum()) if len(people) else 0.7
    cfg=dict(covT=min(.79,.31+.55*share),detT=min(1.42,max(1.30,1.58-.28*share)),
             cutT=min(.06,max(.016,.22-.25*share)),wcov=3400,wdet=1300,wcut=2000)
    s=Solver(city,**cfg)
    sel=s.solve()
    # keep only the component joining the peaks
    adj=[[] for _ in range(s.n)]
    for ei in np.where(sel)[0]:
        a,b=s.E[ei]; adj[a].append(b); adj[b].append(a)
    seen={0}; stack=[0]
    while stack:
        u=stack.pop()
        for v in adj[u]:
            if v not in seen: seen.add(v); stack.append(v)
    links=[[int(a),int(b)] for ei,(a,b) in enumerate(s.E) if sel[ei] and a in seen and b in seen]
    return {"nodes":[[float(x),float(y)] for x,y in s.X],"links":links,"peaks":list(range(s.np))}

if __name__=='__main__':
    city=json.load(open(sys.argv[1]))
    json.dump(solve_city(city),open(sys.argv[2],'w'))
