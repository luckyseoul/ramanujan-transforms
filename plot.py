"""Rebuild the illustrative figure. The proof and checks are independent of it."""
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

mp.mp.dps = 60
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
                     'font.size':10,'axes.labelsize':11,'pdf.fonttype':42})


def minimum(r,x):
    m = 3 if r==3 else 2
    t = mp.root(1-x,m)
    s = (1-t)/(1+(r-1)*t)
    u = s**m
    l,Z = 1-2*u,4*u*(1-u)
    J = (1+(r-1)*s)**(1 if r==4 else 2)
    D = {2:2*s*(1-s),3:4*s*(1-u)/(1+2*s),4:3*s*(1-u)/(1+3*s)}[r]
    f = 2*(r-1)*x*(1-x)/r**2
    g = 540*(x*(1-x)/27)**2 if r==3 else 0
    alpha,beta = 1+f+g,(f+2*g)*(1-2*x)
    I = J-alpha
    y,p,e = beta/alpha,D/J,(D-beta)/I
    a = mp.mpf(1)/r
    z0 = mp.hyper([a,1-a,mp.mpf('0.5')],[1,1],Z)-1
    z1 = a*(1-a)*Z/2*mp.hyper([1+a,2-a,mp.mpf('1.5')],[2,2],Z)
    q,T = p+m*l*z1/(J*z0),J*z0
    b = (I*e+T*q)/(I+T)
    v = (q-b)/(p-y)
    A,B,C = v-1,v*(p+y)-(b+q),v*p*y-b*q
    return float((-B+mp.sqrt(B*B-4*A*C))/(2*A))


def plot():
    xmax = 1/9
    roots = {2:.0154213814655,4:.0230464653565,3:.0773219229455}
    colors = {2:'#145FA7',4:'#AC4D0A',3:'#7753A5'}
    ink = '#172F3F'
    fig,ax = plt.subplots(figsize=(8.15,4.25))
    fig.subplots_adjust(left=.098,bottom=.155,top=.965,right=.971)
    ax.set(xlim=(0,xmax),ylim=(0,1.1))
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['bottom','left']].set_color('#99ABB5')
    ax.tick_params(axis='both',colors=ink,length=3,pad=5)
    ax.set_xticks([0,.02,.04,.06,.08,.10,xmax],
                  ['0','0.02','0.04','0.06','0.08','0.10','1/9'])
    ax.set_yticks([.0,.2,.4,.6,.8,1.0])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    ax.grid(axis='y',lw=.65,color='#DCE5EA')
    ax.set_axisbelow(True)
    ax.set_xlabel('Upper limit on '+r'$x$'+'  '+r'$(X)$',color=ink,labelpad=6)
    ax.set_ylabel('Minimizing weight  '+r'$w$',color=ink,labelpad=7)
    for i,r in enumerate([2,4,3]):
        tau = roots[r]
        xs = sorted([xmax*(i/480)**2 for i in range(1,481)]+[tau])
        ys = [minimum(r,mp.mpf(x)) for x in xs]
        j = xs.index(tau)
        c = colors[r]
        ax.plot([0]+xs[:j+1],[0]+ys[:j+1],lw=2.4,color=c)
        ax.plot(xs[j:],ys[j:],lw=1.8,color=c,ls=(0,(3.7,2.3)))
        ax.plot([tau,tau],[0,1/3-tau/2],color=c,lw=.85,ls=':',alpha=.85)
        xx = [.090,.091,.1025][i]
        yy = minimum(r,mp.mpf(xx))
        ax.text(xx-.001,yy+.054,f'Signature {r}',color=c,ha='center',
                fontsize=10,weight='bold',bbox=dict(fc='white',ec='none',pad=.5))
    teal = '#006251'
    width = lambda x: 1/3-x/2
    for j,(a,b) in enumerate(zip([0,*roots.values()],[*roots.values(),xmax])):
        ax.plot([a,b],[width(a),width(b)],lw=[1,2.3,3.3,4.3][j],
                color=teal,solid_capstyle='round',zorder=4)
    for r,x in roots.items():
        ax.scatter([x],[width(x)],s=41,c=colors[r],edgecolor='white',lw=1,zorder=5)
    ax.scatter([xmax],[width(xmax)],s=57,c=teal,clip_on=False,zorder=6,ec='white')
    ax.text(.045,.348,'Weight limit  '+r'$W(X)$',color=teal,ha='center',fontsize=10)
    ax.annotate('All three reach the limit',xy=(.095,width(.095)-.011),xytext=(.092,.093),
                color=teal,fontsize=10,weight='bold',ha='center',
                arrowprops=dict(arrowstyle='-',lw=1,color=teal))
    ax.text(.004,.979,'Solid lines show the minimizing weights.',fontsize=10,color=ink,bbox=dict(fc='white',ec='none',pad=1.3))
    ax.text(.004,.902,'Dashes show where they would go without the limit.',fontsize=10,color=ink)
    fig.savefig('weights.pdf',metadata={'CreationDate':None,'ModDate':None})
    fig.savefig('weights.png',dpi=175)
    plt.close(fig)


if __name__=='__main__':
    plot()
