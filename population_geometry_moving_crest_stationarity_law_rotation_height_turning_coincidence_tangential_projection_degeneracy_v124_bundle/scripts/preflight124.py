"""Small geometric check on reference only."""
import inspect_population_geometry_v123 as p
from inspect_population_geometry_v123 import h,v,cross,dot
def probe(x,y,n,L,M):
    arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
    def pair(s):return tuple(q.at(s) for q in arcs)
    def det(s):
        a,b=pair(s);return cross(a[1],b[1])
    points=[det(i/n) for i in range(n+1)]
    for i,(l,r) in enumerate(zip(points,points[1:])):
        if l*r>=0:continue
        s=sum(p.locate(det,i/n,(i+1)/n))/2
        a,b=pair(s);t=a[1]/abs(a[1])
        ca=cross(t,a[2]);cb=cross(t,b[2])
        f=ca/(ca-cb)
        print(x,n,s,f,dot(t,a[0]-b[0]),cross(t,a[0]-b[0]),dot(a[1],b[1]),sep=',')
if __name__=='__main__':
    L,M=v.load()
    print('x,n,s,predicted_frame,projection,height,tangent_dot')
    for x,y in v.D['bridges']:
        for n in [32,128]:probe(x,y,n,L,M)
