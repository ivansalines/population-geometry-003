"""Exploratory post hoc higher-order prediction from the parent trajectory."""
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
v=root/'population_geometry_v131'
key=['x','y','model','n']
def read(p):return pd.read_csv(v/(p+'.csv'),float_precision='round_trip')
def predict(q,fc,lam,radius,degree):
    x=q.frame-fc;u=q.frame-1.625;a=q.vp;b=q.vm;g=np.exp(lam*u);den=a*a+(g*b)**2
    om=np.degrees(g*(a*q.km-b*q.kp+lam*a*b)/den)
    ol=u*(a*a-(g*b)**2)/den*om+np.degrees(g*a*b/den)
    take=abs(x)<=radius
    def coeff(f):return np.polynomial.polynomial.polyfit(x[take]/radius,f[take],degree)/radius**np.arange(degree+1)
    A,B,E,F,G=coeff(om)[2:7]
    a,b,c,d,e=coeff(ol)[:5]
    l2=-A/(4*a);m2=-(B/4+l2*b)/(2*A)
    J=(4*E*m2+F/4+d*l2)/A-B*(3*B*m2+E/4+c*l2)/A**2
    K=-3*B/(16*A);Q=4*K*K-3*E/(20*A)
    U=-(2*K*Q+K**3/3+B/A*(.75*Q+11*K**2/8)+E/A*.75*K+F/A*27/256+J*9/64)/.75
    H=(5*F*m2+G/4+e*l2)/A-E*(3*B*m2+E/4+c*l2)/A**2
    V=-(2*K*U+Q**2+K*K*Q+B/A*(.75*U+2.75*K*Q+K**3)+E/A*(.75*Q+1.75*K*K)+.75*K*(F/A+J)+G/A*207/2240+H*9/80)/.75
    return dict(G=G,e=e,H=H,V=V,radius=radius,degree=degree,A=A,B=B,E=E,F=F,a=a,b=b,c=c,d=d,l2=l2,m2=m2,J=J,K=K,Q=Q,U=U)
def compute():
    p=pd.read_csv(v/'inputs/path.csv',usecols=key+['frame','vp','vm','kp','km'],float_precision='round_trip')
    cr=read('inputs/critical').set_index(key);s=read('summary').set_index(key)
    scan=read('scan');rows=[]
    for k,q in p.groupby(key):
        C=cr.loc[k];ms=s.loc[k]
        pts=scan.set_index(key).loc[[k]].query('order==24')
        w=pts.width.to_numpy();off=pts.offset.to_numpy()
        for h,n in [(.0625,8),(.09375,10),(.125,12),(.15625,12)]:
            e=predict(q,C.critical_f,C.critical,h,n)
            K,Q,U=e['K'],e['Q'],e['U']
            err=off-(K*w+Q*w*w);err3=err-U*w**3
            rms=lambda z:np.sqrt(np.mean(z**2))
            err4=err3-e["V"]*w**4
            z=dict(zip(key,k),**e,rms4=rms(err4),max4=max(abs(err4)),rms2=rms(err),rms3=rms(err3),max3=max(abs(err3)))
            if K>0:
                wp=K/(-Q+np.sqrt(Q*Q-3*K*U));wc=2*K/(-Q+np.sqrt(Q*Q-4*U*K))
                def only(poly):
                    a=[x.real for x in np.polynomial.polynomial.polyroots(poly) if abs(x.imag)<1e-10 and .012<x.real<.064]
                    assert len(a)==1
                    return a[0]
                wp4=only([K,2*Q,3*U,4*e['V']]);wc4=only([K,Q,U,e['V']])
                z.update(wp4=wp4,wc4=wc4,rho4=wp4/wc4,peak4_err=ms.peak_w-wp4,cross4_err=ms.cross_w-wc4,rho4_err=ms.rho-wp4/wc4,wp=wp,wc=wc,rho3=wp/wc,drho3=-U*K/(8*Q**2),peak_err=ms.peak_w-wp,cross_err=ms.cross_w-wc,rho_err=ms.rho-wp/wc)
            rows.append(z)
    return pd.DataFrame(rows)
if __name__=='__main__':
    df=compute()
    z=df.query('radius==0.125').copy()
    print(z.query('n==4096')[['x','model','K','Q','U','wp','wc','rho3','rms2','rms3','max3','peak_err','cross_err','rho_err']].to_string(index=False))
    print(df.groupby(['x','model']).agg({'U':['min','max'],'rho3':['min','max']}))
    print((z.rms2/z.rms3).groupby(z.x).agg(['min','max']))
