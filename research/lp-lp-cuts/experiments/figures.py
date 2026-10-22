"""Generate standalone research figures from saved experiments."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def save(fig,target):
    fig.savefig(target.with_suffix('.pdf'),bbox_inches='tight')
    fig.savefig(target.with_suffix('.png'),dpi=180,bbox_inches='tight')
    plt.close(fig)


def rational_example(out):
    x=np.linspace(0,1,1001)
    hpr=np.minimum(x,.5)
    response=np.minimum(x,np.maximum(x,1-x)/2)
    hull=np.minimum(x,(1+x)/4)
    fig,ax=plt.subplots(figsize=(7.1,4.3))
    ax.fill_between(x,0,hpr,color='#e8edf3',label='High-point relaxation')
    ax.fill_between(x,0,response,color='#8ab8d8',alpha=.9,label='Bilevel-feasible projection')
    ax.plot(x,hull,color='#9d3b2d',lw=2,label=r'Map cut: $v\leq(1+x)/4$')
    ax.scatter([.5],[.5],color='#263445',zorder=5)
    ax.annotate('HPR optimum\nvalue −3/8',(.5,.5),xytext=(.61,.42),
                arrowprops={'arrowstyle':'->','color':'#263445'})
    ax.scatter([1/3,1],[1/3,.5],color='#9d3b2d',zorder=5)
    ax.text(.04,.45,r'Leader: $\min\ x/4-v$',fontsize=11)
    ax.text(.53,.17,'Cut bound = bilevel optimum = −1/4',fontsize=10)
    ax.set(xlabel='Leader decision x',ylabel='Selected follower coordinate v',
           xlim=(0,1),ylim=(0,.55),title='A joint response cut strengthens every x-only value cut')
    ax.spines[['top','right']].set_visible(False)
    ax.legend(loc='lower right',fontsize=9)
    save(fig,out/'rational_example')


def comparison(data,out):
    methods=['mccormick','value','response','minorant','hinge','partition']
    labels=['McCormick SD','Box value','Affine map','Direction minorant','Hinge map','Partitioned map']
    colors=['#525b6b','#b58a44','#376b93','#539781','#8f6da8','#aa5f66']
    fig,axes=plt.subplots(1,2,figsize=(11.4,4.2),sharey=True)
    for ax,root,title in zip(axes,[True,False],['Root relaxations','Local boxes']):
        rows=[r for r in data['records'] if r['status']=='optimal' and
              r['instance'].startswith('random_') and ((r['domain']=='root')==root) and
              r['optimum']-r['methods']['hpr']['bound']>1e-6]
        if not rows:
            continue
        for method,label,color in zip(methods,labels,colors):
            values=sorted(100*(r['methods'][method]['bound']-r['methods']['hpr']['bound'])/
                          (r['optimum']-r['methods']['hpr']['bound']) for r in rows)
            ax.step(np.clip(values,0,100),np.arange(1,len(values)+1)/len(values),
                    where='post',label=label,color=color,lw=1.7)
        ax.set(xlim=(-1,101),ylim=(0,1.02),xlabel='HPR objective gap closed (%)',
               title=f'{title} ({len(rows)} positive gaps)')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.15)
    axes[0].set_ylabel('Fraction of instances at or below this closure')
    axes[1].legend(loc='upper left',fontsize=8)
    fig.suptitle('Tiny generated instances; up to 8 cut rounds; failed certificates rejected',fontsize=11)
    fig.tight_layout()
    save(fig,out/'gap_closure')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',default='results/benchmark60.json')
    parser.add_argument('--output',default='results/figures')
    args=parser.parse_args()
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'pdf.fonttype':42,'ps.fonttype':42})
    rational_example(out)
    if Path(args.results).exists():
        comparison(json.loads(Path(args.results).read_text()),out)


if __name__=='__main__':
    main()
