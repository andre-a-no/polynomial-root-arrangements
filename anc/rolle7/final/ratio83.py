"""Upper envelope for the positive part of exterior coefficients."""
def envelope(key,v,l,h,S,A,B):
    i,j,k=key
    assert A<=i<j<k<=B and len(v)==B-A
    x=max(v[i-A:j-A]);y=max(v[j-A:k-A])
    d=1;c=0
    if i>A:
        z=max(v[:i-A])
        if z>0:
            b=h[(A*28+i)*28+k]
            if b==S:return
            c+=z*b;d=S-b
    if k<B:
        z=max(v[k-A:])
        if z>0:
            a=l[(i*28+k)*28+B]
            if a==0:return
            c=c*a+d*z*(S-a);d*=a
    return d*x+c,d*y+c
