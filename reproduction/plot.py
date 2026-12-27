"""Plot independent replicas and comparisons from analyse.py and sampling.py."""
from pathlib import Path
import argparse

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'], 'font.size':11,
                     'text.color':'#172f43', 'axes.labelcolor':'#344b5f',
                     'axes.edgecolor':'#9eafba', 'xtick.color':'#344b5f',
                     'ytick.color':'#344b5f', 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.titleweight':'bold', 'axes.titlesize':13, 'axes.titlepad':10,
                     'legend.fontsize':9, 'legend.frameon':False, 'axes.axisbelow':True})
blue, orange, dark, teal, gray = '#006dba', '#c65213', '#192f45', '#008477', '#8496a4'


def panel(ax, title, x, y):
    ax.set_title(title, loc='left')
    ax.grid(axis='y', alpha=.22, lw=.75)
    ax.set_xlabel(x)
    ax.set_ylabel(y)


def header(fig, title, subtitle):
    fig.text(.066,.949,title,fontsize=19,fontweight='bold')
    fig.text(.066,.912,subtitle,fontsize=11,color='#476278')


def legend(ax, **kwargs):
    ax.legend(handlelength=1.75, handletextpad=.55, borderaxespad=.2, **kwargs)


def main(root):
    r = pd.read_csv(root/'replicas.csv')
    tbl = pd.read_csv(root/'summary.csv').set_index(['code','metric'])
    ref = pd.read_csv(root/'figures.csv').set_index(['code','metric'])
    def get(code, key):
        return tbl.loc[(code,key), 'estimate']
    def paper(code, key):
        row = ref.loc[(code,key)]
        return np.nan if row.status in ('obscured','pooled') else row.paper

    ds = ['D'+str(k) for k in range(2,7)]
    pe = 10.**np.arange(2,7)
    fig, ax = plt.subplots(2,2, figsize=(13.25,9.2))
    fig.subplots_adjust(left=.09, right=.972, top=.84, bottom=.122, hspace=.54, wspace=.29)
    header(fig,'定常せん断下の棒状粒子　｜　原論文と再計算の比較',
           'Cunha et al. (2026)   Fig. 1, 2, 4　　10球の棒、5試行ずつ。× は原論文から読み取った値。')
    for i, (key, title, y) in enumerate([('S','A　希薄系の配向度',r'$S$'),
                                          ('flip_over_Dr','B　希薄系の反転頻度',r'$\rho/D_r$')]):
        a=ax[0,i]
        panel(a,title,r'$Pe=\dot\gamma/D_r$',y)
        a.set_xscale('log')
        a.set_xticks(pe)
        vals=np.array([get(c,key) for c in ds])
        dg=r[r.code.isin(ds)]
        a.scatter(dg.Pe,dg[key],s=20,color=gray,alpha=.55,lw=0,label='各試行')
        a.plot(pe,vals,'o-',color=blue,ms=6,lw=2,label='再計算' if not i else '両端の反転')
        if i:
            a.set_yscale('log')
            a.plot(pe,[get(c,'sign_over_Dr') for c in ds],'^--',color=orange,ms=5,
                   label='毎ステップの符号変化')
            a.plot(pe,.215*pe**(2/3),ls=':',color=dark,lw=2,label=r'$0.215\,Pe^{2/3}$')
            a.set_ylim(1.0,2.5e6)
        else:
            a.set_ylim(min(.42,dg.S.min()-.05),1.025)
        a.plot(pe,[paper(c,key) for c in ds],'x',mew=2,ms=9,color=dark,label='論文',zorder=6)
        legend(a,loc='lower right',ncol=1 if not i else 2,
               bbox_to_anchor=(.99,.005) if not i else (.99,.0))

    a=ax[1,0]
    panel(a,'C　30本の配向度と流体相互作用',r'同じせん断速度での比較　（HI 基準の Pe）',r'$S$')
    a.set_xticks([0,1],[r'$10^4$',r'$10^6$'])
    a.set_xlim(-.48,1.48)
    a.set_ylim(.76,1.01)
    for prefix,suffix,dx,col,label in [('H','',-.23,blue,'HI あり'),('F','',0,orange,'HI なし'),
                                        ('F','half',.23,teal,'HI なし、刻み半減')]:
        for j,k in enumerate(['4','6']):
            c=prefix+k+suffix
            vals=r[r.code==c].S
            x=j+dx
            a.scatter(x+np.linspace(-.055,.055,len(vals)),vals,color=col,s=27,alpha=.45,lw=0)
            a.plot([x-.08,x+.08],[get(c,'S')]*2,color=col,lw=3.5,solid_capstyle='butt',
                   label=label if not j else '')
            if not suffix:
                a.plot(x,paper(c,'S'),'x',mew=2,ms=9,color=dark,zorder=5)
    legend(a,loc='lower center',ncol=3,columnspacing=1.1)
    a=ax[1,1]
    panel(a,'D　相対粘度のせん断速度依存性',r'$Pe=\dot\gamma/D_r$',r'$\eta^*$')
    a.set_xscale('log')
    a.set_yscale('log')
    a.set_xticks(pe[2:])
    for cs,col,lab,off in [(ds[2:],teal,'希薄系',.965),(['H4','H6'],blue,'30本、HI あり',1.04)]:
        for j,c in enumerate(cs):
            x=10**int(c[-1])
            a.scatter(np.full(len(r[r.code==c]),x*off),r[r.code==c].eta_star,
                      color=col,s=22,alpha=.38,lw=0)
            a.plot(x,paper(c,'eta_star'),'x',mew=2,ms=9,color=dark,zorder=5)
        a.plot([10**int(c[-1]) for c in cs],[get(c,'eta_star') for c in cs],
               'o-',color=col,ms=6,lw=2,label=lab)
    a.set_xlim(6000,1.55e6)
    a.set_yticks([5,10,20,40,60],['5','10','20','40','60'])
    legend(a,loc='upper right')
    fig.text(.065,.046,'淡い点は各試行。配向度は5試行の平均配向テンソルから計算。反転は流れ方向の成分が反対側の |pₓ| ≥ 0.5 に達したときに計数。',fontsize=10)
    fig.text(.065,.022,'30本は nL³ = 1.11。HI なしの Pe は HI の約1.21倍。C の左側の HI なしは論文の記号が重なり、D の希薄系の右端は挿入図からの概算。',fontsize=10)
    fig.savefig(root/'comparison.png',dpi=175)
    plt.close(fig)

    fig, ax = plt.subplots(2,3,figsize=(14.2,8.8))
    fig.subplots_adjust(left=.075,right=.977,top=.837,bottom=.135,hspace=.58,wspace=.32)
    header(fig,'ブラウン運動を止めたときの配向と反転　｜　補足図5の検証',
           '30本、HI あり、打切り距離は棒長と同じ。各試行の開始からの累積平均を薄線、4試行の平均を太線で表示。')
    nb = []
    for file in sorted((root/'runs').glob('N_*/blocks.tsv')):
        data = pd.read_csv(file,sep=r'\s+')
        w = data.end-data.begin
        series = data[['Qxx','Qyy','Qzz','eta_xy']].mul(w,axis=0).cumsum().div(data.end,axis=0)
        for k in ['flip','sign']:
            series[k+'_over_gamma'] = data[k].cumsum()/(data.end*30)
        series['end'] = data.end
        nb.append(series.rename(columns={'eta_xy':'eta_star'}))
    for a,(key,title,y) in zip(ax.flat,[
            ('Qxx','A　流れ方向',r'$Q_{xx}$'),('Qyy','B　速度勾配方向',r'$Q_{yy}$'),
            ('Qzz','C　渦度方向',r'$Q_{zz}$'),
            ('sign_over_gamma','D　毎ステップの符号変化',r'$\rho/\dot\gamma$'),
            ('flip_over_gamma','E　両端の反転',r'$\rho/\dot\gamma$'),
            ('eta_star','F　相対粘度',r'$\eta^*$')]):
        panel(a,title,'累積ひずみ',y)
        target=paper('N',key)
        w=ref.loc[('N',key),'paper_bar_half']
        a.axhspan(target-w,target+w,color=orange,alpha=.11,lw=0)
        a.axhline(target,color=orange,ls='--',lw=1.8)
        for data in nb:
            a.plot(data.end[9:],data[key][9:],color=blue,alpha=.30,lw=1.25)
        a.plot(nb[0].end[9:],np.mean([s[key][9:] for s in nb],axis=0),color=blue,lw=2.2)
        a.set_xlim(0,5000)
        a.set_xticks([0,1000,2500,4000,5000])
        a.ticklabel_format(axis='y',style='plain',useOffset=False)
    fig.legend([Line2D([0],[0],lw=2,color=blue),Line2D([0],[0],lw=2,color=orange,ls='--')],
               ['今回の平均','論文の図の中心値'],loc='lower left',bbox_to_anchor=(.061,.044),
               ncol=2,fontsize=10)
    fig.text(.07,.025,'帯は図から読み取ったバーの概算。D と E は同じ論文値と比較。初期ひずみ0〜50も平均に含め、曲線は50から表示。',fontsize=10)
    fig.savefig(root/'athermal.png',dpi=170)
    plt.close(fig)

    if (root/'sampling.csv').is_file():
        s = pd.read_csv(root/'sampling.csv').groupby('stride').mean()
        fig, a=plt.subplots(figsize=(9.6,5.65))
        fig.subplots_adjust(left=.115,right=.94,top=.785,bottom=.21)
        header(fig,'観測間隔で反転頻度がどう変わるか',
               '希薄系、Pe = 10⁴。同じ5本の軌跡を異なる間隔で集計。横軸は観測間のひずみ。')
        panel(a,'',r'$\dot\gamma \Delta t_{\mathrm{sample}}$',r'$\rho/D_r$')
        a.set_xscale('log')
        a.set_yscale('symlog', linthresh=65)
        a.set_ylim(-16,26000)
        ticks = [0,50,100,300,1000,3000,10000]
        a.set_yticks(ticks,[str(t) for t in ticks])
        for k,col,style,lab in [('sign',orange,'o-','符号変化'),('net',teal,'^--','正味の通過'),
                               ('flip5',blue,'s-','両端の反転')]:
            a.plot(s.spacing,s[k],style,color=col,label=lab,ms=5,lw=1.8)
        a.axhline(paper('D4','flip_over_Dr'),color=dark,lw=1.4,ls=':',label='論文 Fig. 2(c)')
        a.fill_between(s.spacing,s[['flip3','flip5','flip7']].min(axis=1),
                        s[['flip3','flip5','flip7']].max(axis=1),color=blue,alpha=.2)
        legend(a,loc='upper right')
        fig.text(.07,.05,'閾値は |pₓ| = 0.5、帯は 0.3〜0.7 の範囲。縦軸は65以下で線形、65以上で対数。粗い観測では正味の通過方向を誤りうる。',fontsize=10)
        fig.savefig(root/'sampling.png',dpi=165)
        plt.close(fig)


if __name__ == '__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('root',type=Path)
    main(arg.parse_args().root)
