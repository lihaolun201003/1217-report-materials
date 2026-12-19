"""Second layout of the frozen 34-point study with the two trajectory-replay checks archived."""
from fig_drift import *
def main():
    d=Path.cwd();q=load(d/'input.json')
    assert d.parent.parent==B and q['style']=='straight_wrap_v2' and sha(d/'source.csv')==q['table_sha256']
    name=q['base'];rows=read(d/'source.csv')
    data=[z for z in rows if z['part']=='step'];checks=[z for z in rows if z['part']=='replay']
    assert len(checks)==2 and all(float(v['maximum_complex_change'])<1.e-8 for v in checks)
    fig,src=draw(data,d,name)
    grid=fig.axes[0].get_gridspec();grid.update(bottom=.16,hspace=.55)
    fig.legends[0].set_bbox_to_anchor((.531,.57))
    for ax in fig.axes[2:4]:ax.set_xlabel('$k_x Δx/π$',labelpad=1.8)
    fig.texts[0].set_y(.081)
    table(d/(name+'_data.csv'),rows);export(fig,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(data),plan=sha(d/'input.json'),
        source_sha256=sha(d/'source.csv'),native_table=sha(d/(name+'_data.csv')),figure=name,
        spectra=src,script=sha(Path(__file__)),helper=sha(P/'fig_drift.py')))
if __name__=='__main__':main()
