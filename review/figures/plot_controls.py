"""Regenerate Figures 3, 4, 5 and S4 from the shipped records, without running a solver.
Run python review/figures/plot_controls.py from the extracted research directory.
Only Figure 4's threshold counts omit the ill-conditioned equality endpoint.
"""
from pathlib import Path
import csv, hashlib, json, warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
CONTROLS = 'analysis/mode_controls/'
INPUTS = {}
MODES = ('pressure', 'rate')
TITLES = ('Constant pressure drop', 'Constant Darcy flux')
BLUE, ORANGE, GREEN, PURPLE = '#2267A0', '#D16A24', '#22885B', '#8A56A3'
CIN = [.05,.01]
LEVELS = np.linspace(.5,1,101)
STYLES = {
    'linear':('#707070',':','Uncapped linear'),
    'capped_linear':(BLUE,'--','Capped linear'),
    'charging_linear':('#00865E','-.','Charging then linear'),
    'multistage':(ORANGE,'-','Multistage')
}
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':12, 'axes.spines.top':False,
    'axes.spines.right':False, 'axes.titleweight':'normal','axes.titlesize':12,
    'axes.labelsize':11.5,'xtick.labelsize':10.5,'ytick.labelsize':10.5,
    'axes.grid':True,'grid.alpha':.18,'axes.axisbelow':True,'lines.linewidth':1.75,
    'pdf.fonttype':42, 'savefig.dpi':300})
def source(name):
    f=ROOT/name
    INPUTS[name]=hashlib.sha256(f.read_bytes()).hexdigest()
    return f
def trajectory(name):
    return np.loadtxt(source(CONTROLS+name+'.csv'), delimiter=',', skiprows=1)
def save(fig,n):
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'Figure_{n}.{ext}',metadata={'Creator':'Matplotlib'})
    plt.close(fig)

def mode():
    report=json.loads(source(CONTROLS+'results.json').read_text())
    p,q=[trajectory('pure_dynamic_'+m+'_n320') for m in MODES]
    np.testing.assert_allclose(p[:,0],q[:,0],atol=1e-10)
    assert abs(p[-1,0]-6)<1e-9
    fig,axes=plt.subplots(2,2,figsize=(10.4,7.1),layout='constrained')
    a,b,c,d=axes.flat
    for i,color in enumerate((BLUE,ORANGE)):
        a.plot(p[:,0],p[:,i+2]/CIN[i],color=color,label=f'Type {i+1}, constant Δp')
        a.plot(q[::10,0],q[::10,i+2]/CIN[i],ls='none',marker='o',ms=3.8,mfc='white',
               color=color,label=f'Type {i+1}, constant U')
    a.set(xlabel='Injected pore volumes',ylabel='Outlet / inlet concentration',title='(a) Pure dynamic rates, 320 cells')
    a.legend(fontsize=9.2,loc='best')
    for panel,key,xkey,title,xlab,color,symbol in [
        (b,'pure_dynamic_refinement','n','(b) Independent time integrations','Cell width',BLUE,'o-'),
        (c,'static_rate_sweep','eta','(c) Effect of static rates, 160 cells','Static-rate multiplier',ORANGE,'s-')]:
        rec=report[key]
        x=np.array([r[xkey] for r in rec])
        y=[r['comparison']['maximum_state_trajectory_difference'] for r in rec]
        if xkey=='n':
            assert list(x)==[80,160,320]
            panel.loglog(1/x,y,symbol,color=color)
        else: panel.plot(x,y,symbol,color=color)
        panel.set(xlabel=xlab,ylabel='Maximum state difference',title=title)
    d.plot(p[:,0],p[:,4]/p[0,4],color=BLUE,label='Flux ratio at constant pressure drop')
    d.plot(q[:,0],q[0,5]/q[:,5],'--',color=ORANGE,label='Inverse Δp ratio at constant Darcy flux')
    d.set(xlabel='Injected pore volumes',ylabel='Normalized hydraulic response',title='(d) Reciprocal hydraulic relation')
    d.legend(fontsize=9.2,loc='best')
    save(fig,'03')

def quality():
    fig,axes=plt.subplots(2,2,figsize=(10.4,7.1),layout='constrained')
    for j,m in enumerate(MODES):
        a,b=axes[:,j]
        for law,(color,ls,label) in STYLES.items():
            name='control_'+m+'_'+law
            x=trajectory(name)
            assert abs(x[-1,0]-14)<1e-9
            with np.load(source(CONTROLS+name+'_fields.npz')) as data:
                assert data['final'].shape==(2,2,160)
                np.testing.assert_allclose(data['PV'],x[:,0],atol=1e-10)
                theta=data['quality_levels']
                count=data['quality_good_pv_after_initial_pv'][-1]
                np.testing.assert_allclose(theta,LEVELS,rtol=0,atol=1e-13)
                assert len(count)==101 and np.all(np.diff(count)>=-1e-11)
            a.plot(x[:,0],np.max(x[:,2:4]/CIN,axis=1),color=color,ls=ls,label=label)
            # Omit the equality test only for display. No interpolation to θ = 1.
            line,=b.plot(theta[:-1],count[:-1],color=color,ls=ls,label=label)
            assert abs(line.get_xdata()[-1]-.995)<1e-12
        a.axhline(.95,color='#999999',lw=.8,zorder=1)
        a.set(xlabel='Injected pore volumes',ylabel='Maximum normalized outlet',ylim=(0,1.1),
              title=f'({chr(97+j)}) '+TITLES[j])
        b.set(xlabel='Outlet threshold θ',ylabel='Qualifying volume (PV)',xlim=(.5,1),
              title=f'({chr(99+j)}) '+TITLES[j])
        b.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    h,l=axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,loc='outside lower center',ncol=4,fontsize=10.3)
    save(fig,'04')

def histories():
    styles={'LL':(BLUE,'-'),'HL':(ORANGE,'--'),'LH':(GREEN,'-.'),'HH':(PURPLE,':')}
    hist={case:np.loadtxt(source('analysis/history/history_'+case+'_n160.csv'),delimiter=',',skiprows=1) for case in styles}
    fig,axes=plt.subplots(2,2,figsize=(9,6.5),sharex=True,layout='constrained')
    a,b,c,d=axes.flat
    for i,col in enumerate([BLUE,ORANGE]):
        for case,ls,txt in [('HH','-','preconditioned'),('LL',':','baseline')]:
            row=hist[case]
            initial,final=row[0,15+i],row[-1,15+i]
            a.plot([0,2,2,10],[initial,initial,final,final],color=col,ls=ls,label=f'Type {i+1}, {txt}')
    a.legend(fontsize=8.2,loc='upper right')
    a.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    for case in ('LL','HH','LH','HL'):
        h=hist[case]
        assert np.allclose(h[:,4],10) and np.isclose(h[-1,0],10)
        color,ls=styles[case]
        for ax,idx in [(b,5),(c,6),(d,3)]:
            ax.plot(h[:,0],h[:,idx],color=color,ls=ls)
    for i,(axis,name,ylab) in enumerate(zip(axes.flat,
             ['Prescribed inlet histories','Type 1 loading','Type 2 loading','Constant pressure drop'],
             ['Inlet volume fraction','Mean retained type 1','Mean retained type 2','Darcy flux $U^*$'])):
        axis.set_title(f'({chr(97+i)}) {name}',loc='left',pad=10)
        axis.axvspan(0,2,color='#D8D8D8',alpha=.25,lw=0)
        axis.axvline(2,color='#777777',lw=.8,ls=':')
        axis.set(xlim=(0,10),ylabel=ylab)
        if i>=2:axis.set_xlabel('Time $t^*=U_0t/L$')
    fig.legend(handles=[Line2D([0],[0],color=c,ls=l,label=k) for k,(c,l) in styles.items()],
               loc='outside lower center',ncol=4,fontsize=10.5)
    save(fig,'05')

def exceedance():
    curves={}
    with source('strengthening/robustness/quality/quality_curves.csv').open() as f:
        for r in csv.DictReader(f):
            curves.setdefault((r['mode'],r['kinetics'],int(r['n'])),[]).append((float(r['theta']),float(r['exceedance_PV'])))
    assert len(curves)==18
    for k,points in curves.items():
        vals=np.array(points)
        np.testing.assert_allclose(vals[:,0],LEVELS,rtol=0,atol=1e-13)
        curves[k]=vals[:,1]
    fig,axes=plt.subplots(1,2,figsize=(9,3.8),sharey=True,layout='constrained')
    for i,(ax,m,title) in enumerate(zip(axes,MODES,TITLES)):
        ax.axhline(0,color='#666666',lw=1,label='Capped linear reference')
        for key,col,lab in [('charging_linear',GREEN,'Charging then linear'),('multistage',ORANGE,'Multistage')]:
            stack=np.array([curves[(m,key,n)]-curves[(m,'capped_linear',n)] for n in (80,160,320)])
            ax.fill_between(LEVELS,stack.min(axis=0),stack.max(axis=0),color=col,alpha=.17,lw=0)
            ax.plot(LEVELS,stack[-1],color=col,label=lab)
        ax.set(xlabel='Outlet threshold θ',title=f'({chr(97+i)}) '+title,xlim=(.5,1))
    axes[0].set_ylabel('Exceedance difference $\\Delta X_\\theta$ (PV)')
    axes[1].legend(fontsize=9,loc='upper left')
    fig.get_layout_engine().set(rect=(0,.075,1,.925))
    fig.text(.5,.013,'Positive values indicate greater exceedance over PV 1–14. Lines use 320 cells and bands span 80–320 cells.',ha='center',fontsize=9)
    save(fig,'S4')
if __name__=='__main__':
    mode()
    quality()
    histories()
    exceedance()
    saved=json.loads((ROOT/'SHA256SUMS.json').read_text())
    changed=[p for p,h in INPUTS.items() if saved.get(p)!=h]
    for p in sorted(changed):
        warnings.warn(f'{p} differs from the archive. Using SHA-256 {INPUTS[p]}.',RuntimeWarning)
    (OUT/'controls_inputs.json').write_text(json.dumps(INPUTS,indent=2,sort_keys=True)+'\n')
    print('Compared',len(INPUTS),'input records with the archive.',len(changed),'differ.')
