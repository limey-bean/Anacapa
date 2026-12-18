import sys
def load(p):
    d={}
    for l in open(p):
        f=l.rstrip('\n').split('\t')
        if len(f)<3: d[f[0]]=None
        else:
            tax=[x.split(':',1)[1] for x in f[1].strip(';').split(';')]
            conf=[float(x.split(':')[1]) for x in f[2].strip(';').split(';')]
            d[f[0]]=(tax,conf)
    return d
names=sys.argv[1::2]; runs=[load(p) for p in sys.argv[2::2]]
def short(t):
    if t is None: return 'Unclassified'
    if t=='-': return '(not in output)'
    tax,conf=t
    return ' / '.join('%s %.0f'%(x.split(' ')[-1] if i==6 else x,cf) for i,(x,cf) in enumerate(zip(tax,conf)) if i>=3)
allq=sorted(set().union(*runs), key=lambda x:(x.split('_')[0],int(x.split('_')[-1]) if x.split('_')[-1].isdigit() else 0, x))
for q in allq:
    vals=[r.get(q,'-') for r in runs]
    s=[short(v) for v in vals]
    flag='' if len(set(s))==1 else '   <-- differs'
    print(q+flag)
    for n,x in zip(names,s): print('  %-8s: %s'%(n,x))
