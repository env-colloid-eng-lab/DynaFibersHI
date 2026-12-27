"""Render source readings and independent simulations as distinct panels."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogFormatterMathtext, LogLocator, NullFormatter
from analyse_panels import HERE, A_N, A_PE, E_PE, DENSITIES, frequency, km

DARK='#16314a'
GREY='#596f82'
BLACK='#131b22'
COLORS = [BLACK,'#0072bd','#d94f12','#d59a00','#62982f']
MARKS = ['x','o','s','^','D']
LABS = ['希薄系','1.11','2.22','4.44','8.89']
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'], 'font.size':11,
    'axes.edgecolor':'#7e94a2', 'text.color':DARK, 'axes.labelcolor':DARK,
    'xtick.color':DARK,'ytick.color':DARK,'axes.titlecolor':DARK,
    'axes.axisbelow':True,'axes.titlesize':13,'legend.frameon':False,
    'mathtext.fontset':'stix','axes.linewidth':.9, 'savefig.facecolor':'white'})


def save(fig,out,name,dpi):
    with (out/(name+'.png')).open('xb') as stream:
        fig.savefig(stream,dpi=dpi,format='png')
    plt.close(fig)


def tag(fig,number,title,note):
    fig.text(.045,.944,number,fontsize=16,weight='bold',color='#007390',va='center')
    fig.text(.165,.944,title,fontsize=18,weight='bold',va='center')
    fig.text(.046,.894,note,fontsize=11,color=GREY,va='center')


def sphere_view(fig,arr,left,title):
    fig.text(left+.20,.836,title,fontsize=14,weight='bold',ha='center')
    for j,pe in enumerate(A_PE):
        fig.text(left+.065+.135*j,.783,rf'$Pe=10^{{{int(np.log10(pe))}}}$',ha='center',fontsize=14)
    for i,nl in enumerate(A_N):
        h=.595-.188*i
        fig.text(left-.007,h+.062,LABS[DENSITIES.index(nl)],ha='right',va='center',fontsize=11)
        for j in range(3):
            ax=fig.add_axes([left+.135*j,h-.025,.13,.176])
            ax.set_axis_off()
            if not np.isfinite(arr[i,j]).any():
                continue
            data=arr[i,j]
            # Fill only for interpolation. Clip the image at the sampled radius.
            v=np.linspace(-1,1,data.shape[0])
            u,w=np.meshgrid(v,v)
            lim=.97 if len(v)==61 else 1.
            valid=(u**2+w**2<=lim**2)&np.isfinite(data)
            from scipy.ndimage import distance_transform_edt
            ii=distance_transform_edt(~valid,return_distances=False,return_indices=True)
            filled=data[tuple(ii)]
            img=ax.imshow(np.log10(np.clip(filled,1e-3,1)),origin='lower',
                extent=[-1-1/(len(v)-1),1+1/(len(v)-1)]*2,interpolation='bilinear',
                cmap='jet',vmin=-3,vmax=0)
            img.set_clip_path(plt.Circle((0,0),lim,transform=ax.transData))
            ax.set(xlim=(-1,1),ylim=(-1,1))


def orientations(folder,out,dpi):
    src=np.load(HERE/'paper1a.npz')
    sim=np.load(folder/'orientation.npz')
    fig=plt.figure(figsize=(14.3,9))
    tag(fig,'Fig. 1(a)','棒の向きの確率分布', '列はせん断の強さ、行は濃度 nL³。色は球面上の相対密度を対数で表示。')
    sphere_view(fig,src['psi'],.074,'論文図の読み取り')
    sphere_view(fig,sim['psi'],.56,'ブラウン動力学による再計算')
    fig.add_artist(Line2D([.505,.505],[.19,.858],lw=.9,color='#d1dce3',transform=fig.transFigure))
    a=fig.add_axes([.05,.025,.109,.148])
    a.set_aspect('equal')
    a.set(xlim=(-1,1),ylim=(-.83,1.01))
    a.axis('off')
    for k,label in enumerate('xyz'):
        dx,dy=src['basis'][:2,k]
        a.annotate('',(dx,dy),(0,0),arrowprops={'arrowstyle':'->','color':DARK,'lw':1.15})
        a.text(1.12*dx,1.06*dy,label,fontsize=12,ha='center',va='center',style='italic')
    cb=fig.add_axes([.194,.136,.61,.018])
    mpl.colorbar.ColorbarBase(cb,cmap='jet',norm=mpl.colors.LogNorm(vmin=.001,vmax=1),orientation='horizontal')
    fig.text(.5,.171,r'$\psi(\mathbf{p})/\psi_{\max}$',ha='center',fontsize=14)
    fig.text(.193,.057,'x は流れ、y は速度勾配、z は渦度。右は前後対称性と z の鏡映対称性を用いた球面密度推定（平滑幅 5°）。',fontsize=10,color=GREY)
    fig.text(.193,.028,'左は輪郭の混色を避けて半径の97%まで読取。各球の最大密度で規格化し、0.001以下は同じ濃青。',fontsize=10,color=GREY)
    save(fig,out,'fig1a',dpi)


def scatter(ax,d,reference):
    for k,nl in enumerate(DENSITIES):
        for kind in ('dilute','HI','FD'):
            rows=d[(d.nL3==nl)&(d.model==kind)]
            if len(rows)==0:
                continue
            # Overlapped groups are shown, never used in the differences.
            y=rows.value if reference else rows.rho_Dr
            ax.plot(rows.Pe_axis,y,ls='none',marker=MARKS[k],ms=5.8 if k else 7,
                    color=COLORS[k],mec=COLORS[k],mfc='white' if kind=='FD' else COLORS[k],
                    mew=1.15 if (not k or kind=='FD') else .7,zorder=4 if not k else 3)


def inset(ax,d,original,old):
    a=ax.inset_axes([.117,.505,.393,.458])
    a.set_xscale('log');a.set_yscale('log')
    a.set(xlim=(.16,10),ylim=(.0014,.081))
    a.tick_params(labelsize=8,which='both',direction='in',top=True,right=True)
    a.set_xlabel(r'$\Theta$',fontsize=11,labelpad=-1)
    a.set_ylabel(r'$\rho/\dot{\gamma}$',fontsize=11,labelpad=0)
    th=np.geomspace(.16,10)
    a.plot(th,.01*th/(1+.078*th),ls='--',lw=1,color=BLACK)
    if original:
        data=pd.read_csv(HERE/'inset2c.csv')
        for aspect,marker in [(10,'*'),(16,'v'),(25,'o')]:
            sub=data[(data.model=='NB')&(data.aspect==aspect)]
            a.plot(sub.theta,sub.value,marker=marker,ls='',ms=5.5,mew=.85,mfc='white',mec=BLACK)
        h=data[data.model=='HI']
    else:
        a.plot(30/27/np.log(5),old[old.model=='NB'].flip_over_gamma.mean(),marker='*',
               ms=9,mec=BLACK,mfc='white',ls='',zorder=5)
        h=d[(d.model=='HI')&(d.Pe==1e6)].rename(columns={'rho_gamma':'value'})
    for _,row in h.iterrows():
        k=DENSITIES.index(row.nL3)
        a.plot(row.theta,row.value,marker=MARKS[k],ms=5.1,color=COLORS[k],ls='none')
    a.xaxis.set_minor_formatter(NullFormatter())
    a.yaxis.set_minor_formatter(NullFormatter())


def frequencies(folder,out,dpi):
    src=pd.read_csv(HERE/'paper2c.csv')
    sim=pd.read_csv(folder/'fig2c.csv')
    old=pd.read_csv(folder/'replicas.csv')
    fig,axes=plt.subplots(1,2,figsize=(14.8,7.9))
    fig.subplots_adjust(left=.072,right=.974,top=.79,bottom=.225,wspace=.20)
    tag(fig,'Fig. 2(c)','平均反転頻度とペクレ数','実線は論文の式 (2)。塗りつぶしは HI あり、白抜きは HI なし（FD）。× は希薄極限。')
    for ax,df,ref,title in zip(axes,(src,sim),(True,False),('論文図の読み取り','ブラウン動力学による再計算')):
        ax.set_xscale('log');ax.set_yscale('log')
        ax.set(xlim=(.5,2e6),ylim=(.75,4.3e5))
        ax.set_xticks(10.**np.arange(7));ax.set_yticks(10.**np.arange(6))
        ax.set_title(title,fontweight='bold',pad=11)
        ax.tick_params(which='both',direction='in',right=True,top=True)
        ax.set_xlabel(r'$Pe$',fontsize=16,labelpad=-2)
        ax.set_ylabel(r'$\rho/D_r$',fontsize=16)
        xx=np.geomspace(8.,1.5e6,256)
        for k,n in enumerate([1,30,60,120,240]):
            ax.plot(xx,frequency(xx,n),color=COLORS[k],lw=1.25)
        scatter(ax,df,ref)
        inset(ax,df,ref,old)
        ax.plot([1e5,8e5],[1.1e4,8.8e4],ls=(0,(4,3)),lw=1,color=GREY)
        ax.text(1.55e5,6.1e4,r'$\sim Pe$',fontsize=12,ha='center')
        ax.plot([1.2e4,1.2e5],[27,27*10**(2/3)],ls=(0,(4,3)),lw=1,color=GREY)
        ax.text(5e4,16,r'$\sim Pe^{2/3}$',fontsize=12,ha='center')
    fig.legend([Line2D([],[],ls='',marker=m,color=c,ms=7) for m,c in zip(MARKS,COLORS)],
        [LABS[0]]+['nL³ = '+x for x in LABS[1:]],loc='lower center',ncol=5,bbox_to_anchor=(.5,.089))
    fig.text(.05,.063,'右は両端の反転を数える補助判定。FD の横軸は γ̇/Dᵣ*、縦軸は全条件で ρ/Dᵣ。原図で重なり判別できない記号は個別の誤差評価から除外。',fontsize=10,color=GREY)
    fig.text(.05,.031,'挿入図は Pe = 10⁶ と熱揺らぎなし（黒）。破線は式 (1) の近似。左の黒は L/(2a) = 10、16、25、右の黒は 10 の1条件。',fontsize=10,color=GREY)
    save(fig,out,'fig2c',dpi)


def pdf_curves(folder,out,dpi):
    ref=pd.read_csv(HERE/'paper2e.csv')
    g=pd.read_csv(folder/'intervals.csv')
    gaps=g[g.clock=='strain']
    x=np.linspace(0,3.5,351)
    h=.10
    fig,axes=plt.subplots(2,3,figsize=(13.8,9.4),sharex=True,sharey=True)
    fig.subplots_adjust(left=.125,right=.968,top=.79,bottom=.176,wspace=.07,hspace=.20)
    tag(fig,'Fig. 2(e)','同じ棒が次に反転するまでの時間',
        '上段は原図の折れ線から読み取った密度。下段は棒の両端の反転で数えた間隔からの推定。縦軸は両段で共通。')
    ymax=1.6
    for j,pe in enumerate(E_PE):
        axes[0,j].set_title(rf'$Pe=10^{{{int(np.log10(pe))}}}$',fontsize=16,pad=9)
        for k,nl in enumerate(DENSITIES):
            r=ref[(ref.Pe==pe)&(ref.nL3==nl)]
            a=axes[0,j];b=axes[1,j]
            a.plot(r.tau_star,r.pdf,color=COLORS[k],lw=1.55)
            sub=gaps[(gaps.Pe==pe)&(gaps.nL3==nl)]
            if len(sub)==0:
                continue
            pos,mass=km(sub.tau_star.values,sub.observed.values)
            # Kernel plot only. Reflection avoids mass loss across zero.
            sm=(np.exp(-.5*((x[:,None]-pos)/h)**2)+np.exp(-.5*((x[:,None]+pos)/h)**2))@mass
            y=sm/(h*np.sqrt(2*np.pi))
            ymax=max(ymax,np.ceil(y.max()*5)*.2)
            b.plot(x,y,color=COLORS[k],lw=1.65)
    for ax in axes.flat:
        ax.set(xlim=(0,3.5),ylim=(0,ymax),xticks=[0,1,2,3])
        ax.tick_params(direction='in',right=True,top=True)
        ax.grid(axis='y',alpha=.18)
    for i,label in enumerate(('論文図','再計算')):
        axes[i,0].set_ylabel(r'$P(\Delta\tau^*)$',fontsize=16)
        fig.text(.042,.659-i*.335,label,ha='center',fontsize=13,weight='bold')
    fig.text(.54,.113,r'$\Delta\tau^*=\Delta\tau\,D_r\,F(\Theta,Pe)$',ha='center',fontsize=16)
    fig.legend([Line2D([],[],color=c,lw=2) for c in COLORS],
        [LABS[0]]+['nL³ = '+x for x in LABS[1:]],loc='lower center',ncol=5,bbox_to_anchor=(.54,.047))
    fig.text(.052,.022,'右打切りを考慮。下段の表示には全条件共通のガウス平滑幅 0.10 を使用。原図と同じ推定ビン幅での比較は別図に掲載。',fontsize=10,color=GREY)
    save(fig,out,'fig2e',dpi)


def pdf_detail(folder,out,dpi):
    df=pd.read_csv(folder/'fig2e.csv')
    df=df[df.clock=='strain']
    fig,axes=plt.subplots(5,3,figsize=(13.9,14.4),sharex=True,sharey=True)
    fig.subplots_adjust(left=.111,right=.977,top=.825,bottom=.105,wspace=.085,hspace=.18)
    tag(fig,'Fig. 2(e)','原図と同じ推定ビン幅での比較',
        '線は原図の読み取り。棒は再計算。N は観測区間内で2回の反転がそろった同一棒の間隔数。')
    meta=pd.read_csv(folder/'fig2e_stats.csv')
    top=max(1.6,np.ceil(df.pdf.max()*5)/5)
    for i,nl in enumerate(DENSITIES):
        for j,pe in enumerate(E_PE):
            ax=axes[i,j]
            if i==0:
                ax.set_title(rf'$Pe=10^{{{int(np.log10(pe))}}}$',fontsize=16)
            if j==0:
                ax.set_ylabel('希薄系' if not i else f'nL³ = {nl:.2f}',color=COLORS[i],weight='bold',fontsize=12)
            ax.set(xlim=(0,3.5),ylim=(0,top),xticks=[0,1,2,3])
            ax.grid(axis='y',lw=.6,alpha=.25)
            sub=df[(df.nL3==nl)&(df.Pe==pe)]
            if sub.empty:
                continue
            ax.bar(sub.tau_star,sub.pdf,width=sub.bin_width*.95,color=COLORS[i],alpha=.36,lw=0)
            ax.plot(sub.tau_star,sub.paper_pdf,color=COLORS[i],lw=1.8)
            row=meta[(meta.nL3==nl)&(meta.Pe==pe)&(meta.clock=='strain')].iloc[0]
            ax.text(.96,.87,'N = '+str(int(row.pairs)),transform=ax.transAxes,ha='right',fontsize=10)
    fig.text(.026,.483,r'$P(\Delta\tau^*)$',fontsize=16,rotation='vertical')
    fig.text(.546,.063,r'$\Delta\tau^*=\Delta\tau\,D_r\,F(\Theta,Pe)$',ha='center',fontsize=16)
    fig.text(.08,.033,'再計算の密度は次の反転が来る前に観測が終了した区間も用いた Kaplan–Meier 推定。縦軸は15条件で共通。',color=GREY,fontsize=11)
    save(fig,out,'fig2e_bins',dpi)


def counting(folder,out,dpi):
    data=pd.read_csv(folder/'fig2c.csv')
    data=data[(data.model!='FD')&(data.status!='pooled')]
    fig,axes=plt.subplots(1,3,figsize=(14.8,7.6))
    fig.subplots_adjust(left=.078,right=.975,top=.78,bottom=.234,wspace=.24)
    tag(fig,'Fig. 2(c)','反転の定義で頻度がどれだけ変わるか',
        '希薄系と HI ありの計算値を論文の読取値で割った。破線の 1 が一致。左と中央・右で縦軸の範囲が異なる。')
    for j,(ax,key,title) in enumerate(zip(axes,['sign_Dr','net_Dr','rho_Dr'],
                       ['論文本文の符号変化','流れ方向の正味通過','両端の反転'])):
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(title,fontweight='bold',pad=11)
        ax.set_xlabel(r'$Pe$',fontsize=15)
        ax.axhline(1,color=GREY,ls='--',lw=1.)
        for k,nl in enumerate(DENSITIES):
            s=data[data.nL3==nl].sort_values('Pe')
            ax.plot(s.Pe,s[key]/s.paper,ms=6,lw=1.1,marker=MARKS[k],color=COLORS[k])
        ax.set(xlim=(6,1.7e6),xticks=10.**np.arange(1,7))
        if j==0:
            ax.set_ylim(.7,max(2000,1.5*(data[key]/data.paper).max()))
            ax.set_ylabel('再計算値 / 論文の読取値',fontsize=13)
        else:
            lo=min(.5,.90*(data[['net_Dr','rho_Dr']].min(axis=1)/data.paper).min())
            hi=max(2,1.1*(data[['net_Dr','rho_Dr']].max(axis=1)/data.paper).max())
            ax.set_ylim(max(.1,lo),hi)
            ax.set_yticks([.5,.75,1,1.5,2],labels=['0.50','0.75','1.00','1.50','2.00'])
            ax.yaxis.set_minor_formatter(NullFormatter())
        ax.grid(which='major',alpha=.19)
    fig.legend([Line2D([],[],lw=1.1,marker=m,color=c,ms=6) for m,c in zip(MARKS,COLORS)],
        [LABS[0]]+['nL³ = '+x for x in LABS[1:]],loc='lower center',ncol=5,bbox_to_anchor=(.52,.085))
    fig.text(.05,.063,'左は各積分ステップで pₓpᵧ が負から正に移る回数。中央は pₓ = 0 の順方向の通過数から逆方向を引いた値。',fontsize=10,color=GREY)
    fig.text(.05,.031,'右は pₓ ≥ 0.5 と pₓ ≤ −0.5 の間の移動。点は個別に読めた条件のみ。線は同じ濃度の点を結んだもの。',fontsize=10,color=GREY)
    save(fig,out,'counting',dpi)


def consistency(folder,out,dpi):
    df=pd.read_csv(folder/'consistency.csv')
    fig,axes=plt.subplots(2,3,figsize=(13.8,9.6),sharex=True,sharey='row')
    fig.subplots_adjust(left=.113,right=.97,top=.788,bottom=.203,wspace=.10,hspace=.17)
    tag(fig,'Fig. 2(c,e)','反転間隔の平均と相対的なばらつき',
        '点と実線は Fig. 2(e) の同じビンで比較した値。上段の破線は Fig. 2(c) の反転頻度から予想する平均間隔。')
    for j,pe in enumerate(E_PE):
        d=df[df.Pe==pe].set_index('nL3').reindex(DENSITIES)
        axes[0,j].set_title(rf'$Pe=10^{{{int(np.log10(pe))}}}$',fontsize=16,pad=10)
        for i,col in enumerate(['mean','cv']):
            ax=axes[i,j]
            ax.set_xticks(range(5),labels=LABS)
            ax.grid(axis='y',alpha=.21)
            ax.set_xlim(-.23,4.23)
            for label,marker,color in [('read','o',DARK),('sim','D','#c54c0c')]:
                ax.plot(range(5),d[col+'_'+label],marker=marker,lw=1.7,ms=6.5,
                        color=color,mfc='white' if label=='read' else color,mew=1.4)
                if i==0:
                    ax.plot(range(5),d['implied_'+label],ls='--',lw=1.3,color=color,alpha=.82)
    axes[0,0].set_ylabel(r'$\langle\Delta\tau^*\rangle$',fontsize=16)
    axes[1,0].set_ylabel('標準偏差 / 平均',fontsize=13)
    axes[1,1].set_xlabel('濃度 nL³（条件ごとに等間隔）',labelpad=8,fontsize=12)
    handles=[Line2D([],[],marker='o',mfc='white',mew=1.4,color=DARK),
             Line2D([],[],marker='D',color='#c54c0c'),
             Line2D([],[],ls='--',color=DARK),Line2D([],[],ls='--',color='#c54c0c')]
    fig.legend(handles,['原図の間隔','再計算の間隔','原図の頻度から予想','再計算の頻度から予想'],
               loc='lower center',bbox_to_anchor=(.54,.069),ncol=4)
    fig.text(.052,.052,'予想値は式 (2) の F を無次元反転頻度で割った値。定常状態で全間隔を等重みにしたときに成立。',fontsize=10,color=GREY)
    fig.text(.052,.024,'実線は原図で読めた範囲のビン中心で算出。原図で記号が重なり、頻度を識別できなかった箇所は破線を省略。',fontsize=10,color=GREY)
    save(fig,out,'consistency',dpi)


def render(folder,out,dpi):
    out.mkdir(parents=True,exist_ok=True)
    for fun in [frequencies,orientations,pdf_curves,pdf_detail,counting,consistency]:
        fun(folder,out,dpi)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--dpi',type=int,default=185)
    args=p.parse_args()
    render(args.folder,args.out or args.folder,args.dpi)
