# solx.py MODEL.mps.gz SOL > x.txt: the values of a MIPLIB solution in the order of the model's columns (for the traced builds), checked against the rows
import sys,gzip,collections
f,sol=sys.argv[1:3]; X={}
for l in open(sol):
    p=l.split()
    if len(p)==2 and not p[0].startswith(('=','#')): X[p[0]]=float(p[1])
s='';cols=[];row={};kind={};act=collections.defaultdict(float);rhs=collections.defaultdict(float);rng={}
for l in gzip.open(f,'rt'):
    if l[0] in'*\n': continue
    if l[0]!=' ': s=l.split()[0]; continue
    p=l.split()
    if s=='ROWS': kind[p[1]]=p[0]
    elif s=='COLUMNS' and 'MARKER' not in l:
        if not cols or cols[-1]!=p[0]: cols.append(p[0])
        for r,v in zip(p[1::2],p[2::2]): act[r]+=float(v)*X.get(p[0],0.)
    elif s=='RHS':
        q=p if len(p)%2==0 else p[1:]
        for r,v in zip(q[0::2],q[1::2]): rhs[r]=float(v)
    elif s=='RANGES':
        q=p if len(p)%2==0 else p[1:]
        for r,v in zip(q[0::2],q[1::2]): rng[r]=float(v)
bad=0
for r,k in kind.items():
    a,b=act[r],rhs[r]
    if k=='N': sys.stderr.write(f'objective {a}\n'); continue
    lo,up={'L':(-1e99,b),'G':(b,1e99),'E':(b,b)}[k]
    if r in rng: R=rng[r]; lo,up=(b-abs(R),b) if k=='L' else (b,b+abs(R)) if k=='G' else (min(b,b+R),max(b,b+R))
    bad=max(bad,lo-a,a-up)
sys.stderr.write(f'{len(cols)} columns, largest row violation {bad}\n'); print('\n'.join(repr(X.get(c,0.)) for c in cols))
