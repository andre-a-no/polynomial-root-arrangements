from collections import deque
def reach(w,params,sg,known,eligible):
    p,q,i,j=params;k=p+q
    a=w[:i]+'X'+w[i:j]+'Y'+w[j:];seen={a};work=deque([a])
    while work:
        s=work.popleft();x=s.index('X');y=s.index('Y');speeds=[]
        for i,c in enumerate(s):
            if c in 'XY' or int(c)>k:speeds.append({0});continue
            d=int(c);left=max(0,p-d);right=max(0,q-d)
            if i<x:signs={(-1)**(k-d)}
            elif i>y:signs={1}
            elif k-d==left+right:signs={(-1)**right}
            else:signs={-1,0,1}
            curvature=(-1)**s[i+1:].count(str(d+1))
            speeds.append({-sg*t*curvature for t in signs})
            if s[i:i+3]=='010' and any(sg*t*(-1)**s[i+1:].count('2')>0 for t in signs):return 0
        for i,(l,r) in enumerate(zip(s,s[1:])):
            if l in 'XY' or r in 'XY':
                if l in 'XY' and r in 'XY':continue
                if int(min(l,r))<(p if 'X' in (l,r) else q):continue
            elif abs(int(l)-int(r))<2:continue
            if not any(a>b or a==b!=0 for a in speeds[i] for b in speeds[i+1]):continue
            z=s[:i]+r+l+s[i+2:];ww=z.replace('X','').replace('Y','')
            if ww in known:return 0
            if ww in eligible and z not in seen:seen.add(z);work.append(z)
    return len(seen)
