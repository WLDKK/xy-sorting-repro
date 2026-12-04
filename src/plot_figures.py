"""Draw Figures 2 and 3 from the archived measurements. Requires Matplotlib."""
import argparse
from pathlib import Path
from statistics import median
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import FormatStrFormatter
from study_results import plot_data
from scaling import PHASE_KEYS

BLUE="#214c69"; AMBER="#a34b20"; GREY="#545760"; INK="#263039"
PHASE_COLOURS=("#9cc9cc","#355774","#d4a863","#827e91","#e0e2e1")
def fonts(lang):
    available={f.name for f in fm.fontManager.ttflist}
    serif=next((s for s in ("Times New Roman","Liberation Serif","DejaVu Serif") if s in available),"DejaVu Serif")
    cj=next((s for s in ("SimSun","Noto Serif CJK SC","Source Han Serif SC","Songti SC") if s in available),None)
    if lang=="zh" and not cj:raise RuntimeError("Chinese figures require SimSun or a CJK Serif font.")
    plt.rcParams.update({"font.family":[serif]+([cj] if cj else []),"font.size":9,
        "axes.labelsize":9,"axes.linewidth":.55,"axes.edgecolor":INK,"axes.labelcolor":INK,
        "axes.unicode_minus":False,"xtick.color":INK,"ytick.color":INK,"text.color":INK,
        "xtick.labelsize":8.4,"ytick.labelsize":8.4,"legend.fontsize":8.2,
        "legend.frameon":False,"svg.fonttype":"path","pdf.fonttype":42,"svg.hashsalt":"pair-sum-figures"})
def style(ax,grid):
    for name in ("right","top"):ax.spines[name].set_visible(False)
    ax.tick_params(length=2.7,pad=3,width=.55)
    ax.grid(axis=grid,color="#d8dcdf",linewidth=.5)
    ax.set_axisbelow(True)
def save(fig,folder,num):
    for ext in ("svg","pdf"):
        fig.savefig(folder/f"figure{num}.{ext}",facecolor="white",
                    metadata={"Creator":"Publication figures from archived operation counts and timings"})
    plt.close(fig)

def draw_rows(data,folder,zh):
    f=plt.figure(figsize=(6.08,2.22));ax=f.add_axes([.145,.235,.736,.58])
    style(ax,"y")
    styles=[("linear",BLUE,"o","-"),("outliers",AMBER,"s","--"),("scales",GREY,"^","-.")]
    legend=[]
    for label,col,marker,line in styles:
        records=sorted((r for r in data["row_merge"] if r["family"]==label),key=lambda r:r["n"])
        v=[r["speedup"] for r in records];assert len(v)==4
        handle,=ax.plot(range(4),v,label=label,color=col,linestyle=line,linewidth=1.3,
                         marker=marker,markersize=4.6,markerfacecolor="white",markeredgewidth=1.0)
        legend.append(handle)
        ax.annotate(f"{v[-1]:.2f}",(3,v[-1]),xytext=(8,0),textcoords="offset points",va="center",color=col,fontsize=9)
    ax.axhline(1,color="#747a7d",ls=(0,(2,2)),lw=.75)
    ax.set_xticks(range(4),["512","1024","2048","4096"]);ax.set_xlim(-.13,3.38)
    ax.set_ylim(.72,2.03);ax.set_yticks([.75,1,1.25,1.5,1.75,2]);ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel("每轴长度 n" if zh else "Array length $n$",labelpad=3)
    ax.set_ylabel("相对堆归并加速比" if zh else "Speedup over heap merge",labelpad=5)
    f.legend(handles=legend,loc="upper center",bbox_to_anchor=(.52,.991),ncol=3,
             handlelength=2.6,columnspacing=2.5,handletextpad=.55)
    save(f,folder,2)

def draw_kernel(data,folder,zh):
    f=plt.figure(figsize=(6.08,2.58));left=f.add_axes([.087,.30,.367,.53]);right=f.add_axes([.609,.41,.362,.32])
    style(left,"y");style(right,"x")
    left.set_title("(a) 各轮活动代表" if zh else "(a) Active representatives",loc="left",fontsize=9.7,pad=8)
    f.text(.585,.885,"(b) CPython 各阶段用时" if zh else "(b) CPython time by phase",fontsize=9.7)
    handles=[]
    for family,col,marker in (("blocks",BLUE,"o"),("scales",AMBER,"s")):
        for policy,ls in (("T","-"),("D","--")):
            rr,=[r for r in data["representatives"] if r["family"]==family and r["policy"]==policy]
            y=rr["percent"]
            line,=left.plot(range(len(y)),y,color=col,linestyle=ls,linewidth=1.15,
                            marker=marker,markersize=3.7,markerfacecolor="white" if policy=="D" else col,
                            markeredgewidth=.8,label=f"{family} {policy}")
            handles.append(line)
    left.set_xlim(-.14,4.14);left.set_xticks(range(5));left.set_ylim(0,104);left.set_yticks([0,25,50,75,100])
    left.set_ylabel("占初始代表的比例 (%)" if zh else "Representatives remaining (%)",labelpad=3)
    left.set_xlabel("轮次" if zh else "Round",labelpad=1.6)
    f.legend(handles=handles,loc="lower center",bbox_to_anchor=(.272,.004),ncol=2,
             fontsize=7.8,handlelength=2.0,columnspacing=1.05,labelspacing=.25,handletextpad=.4)
    names=["见证抽样","核采样","分组核验","排序与写出","其余"] if zh else ["Sampling","Field kernel","Group/check","Sort/output","Other"]
    hh=[]
    for i,(key,col,label) in enumerate(zip((*PHASE_KEYS,"other_ns"),PHASE_COLOURS,names)):
        starts=[sum(r["percent"][k] for k in (*PHASE_KEYS,"other_ns")[:i]) for r in data["phase_shares"]]
        values=[r["percent"][key] for r in data["phase_shares"]]
        cont=right.barh([1,0],values,left=starts,height=.54,color=col,edgecolor="white",linewidth=.45,label=label)
        hh.append(cont)
        if i<2:
            for y,x,width in zip((1,0),starts,values):
                right.text(x+width/2,y,f"{width:.1f}",ha="center",va="center",fontsize=7.3,
                           color="white" if i==1 else "#162b36")
    right.set_ylim(-.55,1.55);right.set_xlim(0,100);right.set_yticks([1,0],["256","4096"])
    right.set_xticks([0,25,50,75,100]);right.set_xlabel("占端到端用时 (%)" if zh else "End-to-end time (%)",labelpad=2)
    right.set_ylabel("$n$",rotation=0,labelpad=4.5,va="center")
    right.tick_params(axis="y",length=0,pad=2)
    f.legend(handles=hh,loc="lower center",bbox_to_anchor=(.778,.004),ncol=2,
             fontsize=7.5,handlelength=.95,columnspacing=.95,labelspacing=.20,handletextpad=.38)
    save(f,folder,3)
def run(raw,out,lang):
    out.mkdir(parents=True,exist_ok=True);fonts(lang)
    data=plot_data(raw);draw_rows(data,out,lang=="zh");draw_kernel(data,out,lang=="zh")
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path,required=True);parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--lang",choices=("zh","en"),default="en")
    a=parser.parse_args();run(a.raw,a.out,a.lang)
