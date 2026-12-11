import pandas as pd, numpy as np
codes=['QoL','PA','MET','6MWD','VO2peak','VO2max']
raw=pd.read_csv('direct_trials.csv')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8.2,'axes.unicode_minus':True})
mods=pd.read_csv('../regression/moderators.csv').merge(pd.read_csv('population.csv')[['trial','group']],on='trial',validate='many_to_one')
d=raw.rename(columns={'study':'trial'});d['panel']=d.outcome.map(dict(zip(codes,'ABCDEF')))
d=d.merge(mods,on=['panel','trial'],validate='many_to_one');assert len(d)==len(raw)
d.loc[d.b!='UC','uc_mean']=np.nan
d['label']=d.a+' vs '+d.b
d.to_csv('modifier_by_comparison.csv',index=False)
for i,o in enumerate(codes):
    x=d[d.outcome==o]
    labs=sorted(x.label.unique());xt=np.arange(len(labs))
    m=mods[mods.panel=='ABCDEF'[i]];unit=x.uc_unit.iloc[0]
    fig,axs=plt.subplots(3,2,figsize=(7.45,7.3))
    fig.subplots_adjust(left=.068,right=.986,top=.964,bottom=.135,wspace=.205,hspace=1.43)
    for ax,(key,title,col) in zip(axs.ravel(),[('female','Women (%)','#ED8181'),('age','Mean age (years)','#89E789'),('months','Follow-up (months)','#9E2ADC'),('year','Publication year','#55B2D5'),('uc_mean',f'Usual-care outcome ({unit})','#F2A160'),('group','Trial population','#000000')]):
        ax.set_axisbelow(True);ax.grid(color='#B8B8B8',lw=.45);ax.spines[:].set_visible(False)
        ax.tick_params(axis='both',length=0,pad=1.6,labelsize=7.3)
        ax.set_title(title,loc='left',fontsize=9.3,pad=14)
        vals=[x.loc[x.label==a,key].dropna() for a in labs]
        for j,v in enumerate(vals):ax.text(j,1.017,str(len(v)),ha='center',va='bottom',transform=ax.get_xaxis_transform(),fontsize=7)
        if key=='group':
            base=np.zeros(len(labs));colours=dict(ACS='#37A3D6',MI='#A451A3',PCI='#EA8128',CAD='#21875B')
            for cat in ['ACS','MI','PCI','CAD']:
                y=np.array([(v==cat).mean() for v in vals])*100
                if y.max()>0:ax.bar(xt,y,.9,bottom=base,color=colours[cat],label=cat);base+=y
            ax.set_ylim(0,100);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
            ax.legend(ncol=4,loc='lower right',bbox_to_anchor=(1,1.07),fontsize=6.8,handlelength=.75,columnspacing=.6,handletextpad=.3,frameon=False,borderpad=0)
        else:
            for j,v in enumerate(vals):
                if not len(v):continue
                if len(v)==1:ax.hlines(v.iloc[0],j-.35,j+.35,color='#333333',lw=.85)
                else:ax.boxplot(v.to_numpy(),positions=[j],widths=.68,showcaps=False,patch_artist=True,boxprops={'facecolor':col,'edgecolor':'#333333','linewidth':.72},medianprops={'color':'black','linewidth':.88},whiskerprops={'color':'#444444','linewidth':.7},flierprops={'marker':'.','markersize':2.7,'markeredgecolor':'#333333'})
            avg=x[['trial',key]].dropna().drop_duplicates()[key].mean()
            ax.axhline(avg,color='#D64444',lw=.82)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=key=='year'));ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
            ax.margins(y=.15)
        ax.set_xlim(-.5,len(labs)-.5);ax.set_xticks(xt,labs,rotation=60,ha='right',rotation_mode='anchor');ax.tick_params(axis='x',labelsize=7.2)
    fn=o+'_trans.png';fig.savefig(fn,dpi=450,bbox_inches='tight',pad_inches=.035);plt.close(fig)
