"""Measured terminal transfers, independent coherent predictions and phase stress."""
from phase_figures import *
def terminal(data):
    fig,axs=plt.subplots(2,2,figsize=(7.15,5.75))
    fig.subplots_adjust(left=.096,right=.978,top=.944,bottom=.098,wspace=.318,hspace=.48)
    a,b,c,d=axs.ravel()
    for ax,t in zip(axs.ravel(),[
        '(a)  Fundamental transfer at the final bend',
        '(b)  Conditional model minus native readout',
        '(c)  Route 118, fixed incident amplitudes',
        '(d)  Route 610, fixed upstream powers']):annotate(ax,t)
    labels=['209','421','MM','UU','O0','O1','O2'];ticks=['209','421','118\nM','118\nU','610\nO0','610\nO1','610\nO2']
    observed={(q['history'],q['scope']):q for q in data if q['table']=='actual'}
    x=np.arange(7);leg=dict(frameon=False,ncol=3,handlelength=.8,handletextpad=.24,columnspacing=.83,loc='upper center')
    for idx,(k,title,marker,color) in enumerate([
            ('diagonal_transfer_db','Diagonal','s',C1),('predicted_transfer_db','Coherent','o',C0),
            ('native_transfer_db','Native','D',INK)]):
        a.plot(x+.18*(idx-1),[val(observed[h,'fund'],k) for h in labels],ls='none',ms=4.25,c=color,
               marker=marker,mec='white',mew=.45,label=title)
    a.set(ylim=(-.035,.245),ylabel='Terminal loss (dB)');a.axhline(0,c=INK,lw=.65,ls=':')
    a.legend(**leg)
    b.axhspan(-5,5,fc='#e7edf3',zorder=-1)
    b.axhline(0,c=INK,lw=.65,ls=':')
    for idx,(sc,title,marker,color) in enumerate([
            ('fund','Fund.','o',C0),('guided','Three modes','s',C2),('window','Window','^',C1)]):
        b.plot(x+.17*(idx-1),[val(observed[h,sc],'transfer_error_db')*1000 for h in labels],ls='none',
               ms=4.25,marker=marker,c=color,mec='white',mew=.45,label=title)
    b.set(ylim=(-12,8.5),ylabel='Transfer error (mdB)',yticks=[-10,-5,0,5]);b.legend(**leg)
    for ax in a,b:
        ax.set(xlim=(-.54,6.54));ax.set_xticks(x,ticks);ax.tick_params(axis='x',pad=4)
    angles=np.linspace(-180,180,721)
    extra=[]
    for tag,title,ls,color,marker in [('MM','M history','-',C0,'o'),('UU','U history','--',C1,'s')]:
        q=next(q for q in data if q['table']=='phase' and q['history']==tag)
        A,X,Y=[val(q,k) for k in ('odd_mean_power','odd_cos','odd_sin')]
        signal=A+X*np.cos(np.radians(angles))+Y*np.sin(np.radians(angles))
        loss=-10*np.log10(signal/val(q,'input'))
        assert abs(loss[360]-val(observed[tag,'fund'],'predicted_transfer_db'))<1.e-10
        c.plot(angles,loss,c=color,ls=ls,lw=1.3,label=title)
        c.plot(0,val(observed[tag,'fund'],'native_transfer_db'),color=color,marker=marker,ls='none',
               ms=4.6,mew=.6,mec='white',zorder=6)
        extra.extend(dict(table='curve',history=tag,turn_deg=x,raw_transfer_db=y,source_hash=q['source_hash']) for x,y in zip(angles,loss))
    c.axvline(0,c=INK,lw=.63,ls=':')
    c.set(xlim=(-180,180),ylim=(-.025,.349),xticks=[-180,-90,0,90,180],xlabel='Additional odd-mode phase (°)',
          ylabel='Fundamental terminal loss (dB)')
    handles,texts=c.get_legend_handles_labels()
    handles.append(Line2D([0],[0],c=INK,marker='o',ls='none',ms=4.1));texts.append('Native')
    c.legend(handles,texts,frameon=False,ncol=3,loc='upper center',handlelength=1.42,columnspacing=.8,handletextpad=.3)
    tx=['O2 − O0','O2 − O1','O1 − O0']
    d.axhspan(-5,5,fc='#e7edf3',zorder=-1)
    d.axhline(0,c=INK,lw=.69,ls=':')
    for i,sc,col,mark,text in [(0,'fund',C0,'o','Fundamental'),(1,'guided',C1,'s','Three modes')]:
        rows=[next(v for v in data if v['table']=='ranges' and v['scope']==sc and v['contrast']==tag) for tag in ('O2-O0','O2-O1','O1-O0')]
        for j,r in enumerate(rows):
            xpos=j+.14*(2*i-1)
            lo,hi,ne,ls,hs=[val(r,k)*1000 for k in ('independent_min_db','independent_max_db','actual_total_delta_db','common_min_db','common_max_db')]
            d.vlines(xpos,lo,hi,lw=1,colors=col)
            d.hlines([lo,hi],xpos-.044,xpos+.044,lw=.95,colors=col)
            d.vlines(xpos,ls,hs,lw=3.6,colors=col,alpha=.74)
            d.plot(xpos,ne,ls='none',ms=4.8,marker=mark,mew=.7,mec='white',color=col,label=text if not j else None)
    d.legend(frameon=False,ncol=2,loc='upper center',handlelength=.87,columnspacing=1.3,handletextpad=.3)
    d.set(xlim=(-.5,2.5),ylim=(-53.,56.),yticks=[-40,-20,0,20,40],xlabel='Route-pair contrast',ylabel='Total loss difference (mdB)')
    d.set_xticks([0,1,2],tx);d.tick_params(axis='x',pad=4)
    return fig,extra
def main():
    folder=Path.cwd();q=load(folder/'input.json')
    assert folder.is_relative_to(R/q['folder']) and q['table_sha256']==sha(folder/'source.csv')
    data=read(folder/'source.csv');assert len(data)==q['source_records']
    name=q['base'];fig,extra=terminal(data)
    table(folder/(name+'_data.csv'),data+extra);export(fig,folder,name)
    save(folder/'verified.json',dict(rows=len(data),drawing_rows=len(data)+len(extra),plan=sha(folder/'input.json'),
         source_sha256=sha(folder/'source.csv'),native_table=sha(folder/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
