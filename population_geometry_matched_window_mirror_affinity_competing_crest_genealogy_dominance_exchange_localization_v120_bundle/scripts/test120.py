from inspect_population_geometry_v120 import *
def check():
    for n in (256,512,1024):
        def z(f):
            return [(1.2-.4*f)*math.exp(-((j/n-.64)/.032)**2)+(.79+.4*f)*math.exp(-((j/n-.94)/.025)**2) for j in range(n+1)]
        a,b=v.extrema(z(.5),1);d,c=v.extrema(z(.54),1)
        l,r,sep,depth=localize(z,.5,.54,a,b,c,d)
        print(n,l,r)
        v.need(abs((l+r)/2-.5125)<.00025,'off-grid localization')
    v.need(not link([(.5,1)],[(.49,1),(.51,1)]),'tie guard')
    v.need(score([0,-1,0,1,0],(.25,-1),(.75,1),.2)[1]<1e-14,'symmetric profiles')
if __name__=='__main__':check()
