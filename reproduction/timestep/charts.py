"""Japanese-language plots of the H6 step-size sensitivity data."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'], 'font.size':11,
                     'text.color':'#172f43', 'axes.labelcolor':'#344b5f',
                     'axes.edgecolor':'#9eafba', 'xtick.color':'#344b5f',
                     'ytick.color':'#344b5f', 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.titleweight':'bold', 'axes.titlesize':13, 'axes.titlepad':10,
                     'legend.fontsize':10, 'legend.frameon':False, 'axes.axisbelow':True,
                     'axes.formatter.useoffset':False})
DARK, BLUE, GREEN, ORANGE, LIGHT = '#1d3950','#006bb3','#008074','#c45119','#93b5ca'
DIVISORS = (1,2,4)
KEYS = [
    ('S','A　配向度',r'$S$'),
    ('B','B　二軸性',r'$B$'),
    ('flip_over_Dr','C　両端の反転',r'$\rho/D_r$'),
    ('eta_star','D　相対粘度',r'$\eta^*$'),
    ('N1','E　第一法線応力差',r'$N_1/(n k_B T)$'),
    ('minusN2','F　第二法線応力差（符号反転）',r'$-N_2/(n k_B T)$')]


def header(fig, label, sub):
    fig.text(.061,.946,label,fontsize=19,fontweight='bold')
    fig.text(.061,.90,sub,fontsize=11,color='#425f74')


def base(ax,title,y):
    ax.set_title(title,loc='left')
    ax.grid(axis='y',lw=.7,alpha=.27)
    ax.set_ylabel(y)
    ax.set_xticks(range(3),[r'$\Delta t$',r'$\Delta t/2$',r'$\Delta t/4$'])
    ax.set_xlim(-.4,2.4)


def estimate(ax,frame,key,color=BLUE,offset=0,marker='o',ls='-',label=None):
    s=frame[frame.metric==key].sort_values('divisor')
    ax.errorbar(np.arange(3)+offset,s.estimate,yerr=s.high95-s.estimate,
                color=color,marker=marker,linestyle=ls,ms=6,capsize=4,elinewidth=1.6,
                lw=1.6,zorder=5,label=label)


def render(root,dest,dpi):
    dest.mkdir(parents=True,exist_ok=True)
    for name in ('levels.png','diagnostics.png'):
        if (dest/name).exists():
            raise FileExistsError(f'Use --dest to select a fresh directory: {dest/name}')
    summary=pd.read_csv(root/'summary.csv')
    all_data=summary[summary.window=='full']
    if set(all_data.divisor) != set(DIVISORS):
        raise ValueError('All three step sizes are required to plot')
    trials=pd.read_csv(root/'replicas.csv')
    full=trials[trials.window=='full']
    fig,axs=plt.subplots(2,3,figsize=(14.2,8.7))
    fig.subplots_adjust(left=.074,right=.974,top=.814,bottom=.162,hspace=.46,wspace=.37)
    header(fig,'時間刻みを変えたときの配向・反転・応力',
           'HI あり、Pe = 10⁶、30本。各条件で同じ5つの初期配置を使用。観測ひずみは150〜800。')
    for ax,(key,title,y) in zip(axs.flat,KEYS):
        base(ax,title,y)
        paper=all_data[all_data.metric==key].paper.iloc[0]
        if key == 'minusN2':
            ax.axhline(0,color=DARK,lw=.8)
        ax.axhline(paper,color=ORANGE,ls='--',lw=1.8)
        for i,div in enumerate(DIVISORS):
            sample=full[full.divisor==div].sort_values('seed')[key]
            ax.scatter(i+np.linspace(-.1,.1,5),sample,s=25,lw=0,color=LIGHT,alpha=.9)
        estimate(ax,all_data,key)
        ax.margins(y=.13)
    fig.legend([Line2D([],[],lw=2,marker='o',color=BLUE),Line2D([],[],ls='',marker='o',color=LIGHT),
                Line2D([],[],lw=1.6,color=ORANGE,ls='--')],
               ['代表値と95%区間','個別の試行','論文の図の読取値'],loc='lower left',ncol=3,
               bbox_to_anchor=(.054,.061))
    fig.text(.06,.046,'S と B は平均した配向テンソルから算出。縦線は試行間のばらつきから推定した区間で、刻み間の差の区間は別表に記載。',fontsize=10)
    fig.text(.06,.019,'C は流れ方向の成分が反対側の |pₓ| ≥ 0.5 に達した回数を用いた補助判定。橙線は Cunha et al. (2026) Fig. 1、2、4 の該当点。',fontsize=10)
    with (dest/'levels.png').open('xb') as dst:
        fig.savefig(dst,format='png',dpi=dpi)
    plt.close(fig)

    fig,axs=plt.subplots(2,2,figsize=(12.8,8.7))
    fig.subplots_adjust(left=.092,right=.969,top=.814,bottom=.136,hspace=.51,wspace=.28)
    header(fig,'観測の仕方と平均区間による違い',
           '各点は5試行の代表値。上段はひずみ150〜800の平均と95%区間。下段はひずみ50ずつの区間平均。')
    a,b,c,d=axs.flat
    for ax,title in [(a,'A　符号変化の頻度'),(b,'B　両端の反転と正味の通過頻度')]:
        base(ax,title,r'$\rho/D_r$')
    estimate(a,all_data,'sign_over_Dr',ORANGE,-.045,'^','-','毎ステップ')
    estimate(a,all_data,'sign_fixed_over_Dr',BLUE,.045,'o','--','元の刻みごと')
    a.legend(loc='upper left')
    estimate(b,all_data,'flip_over_Dr',BLUE,-.045,'o','-','両端の反転')
    estimate(b,all_data,'net_over_Dr',GREEN,.045,'s','--','正味の通過')
    b.axhline(all_data[all_data.metric=='flip_over_Dr'].paper.iloc[0],color=ORANGE,ls=':',lw=1.6)
    b.margins(y=.26)
    b.legend(loc='upper center',ncol=2)
    history=pd.read_csv(root/'history.csv')
    for ax,key,title,y in [(c,'eta_star','C　相対粘度の推移',r'$\eta^*$'),
                          (d,'N1','D　第一法線応力差の推移',r'$N_1/(n k_B T)$')]:
        ax.set_title(title,loc='left')
        ax.set_ylabel(y)
        ax.set_xlabel('累積ひずみ')
        ax.axvline(475,ls=':',lw=1.2,color='#70787d')
        ax.grid(axis='y',lw=.7,alpha=.27)
        ax.set_xlim(150,800)
        ax.set_xticks([150,300,475,650,800])
        for div,col,mark,name in zip(DIVISORS,[DARK,BLUE,GREEN],'os^',
                                     [r'$\Delta t$',r'$\Delta t/2$',r'$\Delta t/4$']):
            vals=history[(history.divisor==div)&(history.mid_strain>150)].groupby('mid_strain')[key].mean()
            ax.plot(vals.index,vals,marker=mark,color=col,label=name,ms=4,lw=1.65)
        ax.margins(y=.21)
    c.legend(loc='upper center',ncol=3)
    fig.text(.06,.038,'B の点線は Fig. 2(c) の読取値。C と D の縦線は観測区間を前後半に分ける位置。応力は前回と同じ原版の評価方法。',fontsize=10)
    with (dest/'diagnostics.png').open('xb') as dst:
        fig.savefig(dst,format='png',dpi=dpi)
    plt.close(fig)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--dest',type=Path)
    p.add_argument('--dpi',default=170,type=int)
    args=p.parse_args()
    render(args.root,args.dest or args.root,args.dpi)
