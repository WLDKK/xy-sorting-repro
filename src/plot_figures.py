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

# Paul Tol's muted scheme. An input family keeps its colour and marker across figures.
FAMILY_STYLES = {
    "linear": ("#332288", "o"),
    "outliers": ("#CC6677", "s"),
    "scales": ("#117733", "^"),
    "blocks": ("#882255", "D"),
}
INK = "#1C2630"
PHASE_COLOURS = ("#88CCEE", "#332288", "#DDCC77", "#AA4499", "#DDDDDD")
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
    for ext, dates in (("svg", {"Date": None}), ("pdf", {"CreationDate": None, "ModDate": None})):
        fig.savefig(folder/f"figure{num}.{ext}",facecolor="white",
                    metadata={"Creator":"Publication figures from archived operation counts and timings", **dates})
    plt.close(fig)

def draw_rows(data,folder,zh):
    # Use the full English plot area so both experimental figures share a
    # printable width without enlarging the type on the single-panel figure.
    left, width, legend_center = (.145, .736, .52) if zh else (.093, .892, .50)
    f = plt.figure(figsize=(6.08, 2.22))
    ax = f.add_axes([left, .235, width, .58])
    style(ax,"y")
    styles = (("linear", "-"), ("outliers", "--"), ("scales", "-."))
    legend=[]
    for label, line in styles:
        col, marker = FAMILY_STYLES[label]
        records=sorted((r for r in data["row_merge"] if r["family"]==label),key=lambda r:r["n"])
        v=[r["speedup"] for r in records];assert len(v)==4
        handle,=ax.plot(range(4),v,label=label,color=col,linestyle=line,linewidth=1.3,
                         marker=marker,markersize=4.6,markerfacecolor="white",markeredgewidth=1.0)
        legend.append(handle)
        ax.annotate(f"{v[-1]:.2f}",(3,v[-1]),xytext=(8,0),textcoords="offset points",va="center",color=INK,fontsize=9)
    ax.axhline(1,color="#747a7d",ls=(0,(2,2)),lw=.75)
    ax.set_xticks(range(4),["512","1024","2048","4096"]);ax.set_xlim(-.13,3.38)
    ax.set_ylim(.72,2.03);ax.set_yticks([.75,1,1.25,1.5,1.75,2]);ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel("每轴长度 n" if zh else "Array length $n$",labelpad=3)
    ax.set_ylabel("相对堆归并加速比" if zh else "Speedup over heap merge",labelpad=5)
    f.legend(handles=legend,loc="upper center",bbox_to_anchor=(legend_center,.991),ncol=3,
             handlelength=2.6,columnspacing=2.5,handletextpad=.55)
    save(f,folder,2)

def draw_kernel(data,folder,zh):
    f=plt.figure(figsize=(6.08,2.58));left=f.add_axes([.087,.30,.367,.53]);right=f.add_axes([.594,.36,.273,.47])
    style(left,"y");style(right,"x")
    left.set_title("(a) 各轮活动代表" if zh else "(a) Active representatives",loc="left",fontsize=9.7,pad=8)
    f.text(.535,.885,"(b) 两种实现的阶段用时" if zh else "(b) Time by phase and implementation",fontsize=9.7)
    handles=[]
    for family in ("blocks", "scales"):
        col, marker = FAMILY_STYLES[family]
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
    lookup={(r["n"],r["implementation"]):r for r in data["phase_shares"]}
    row_keys=[(n,impl) for n in (256,4096) for impl in ("CPython","C++17")]
    if set(lookup)!=set(row_keys):
        raise ValueError("Figure 3(b) requires the CPython and C++17 phase records at both sizes.")
    rows=[lookup[k] for k in row_keys]
    positions=(3.5,2.6,1.0,0.1)
    phase_keys=(*PHASE_KEYS,"other_ns")
    hh=[]
    for i,(key,col,label) in enumerate(zip(phase_keys,PHASE_COLOURS,names)):
        starts=[sum(r["percent"][k] for k in phase_keys[:i]) for r in rows]
        values=[r["percent"][key] for r in rows]
        edge = "#697177" if key == "other_ns" else "white"
        cont=right.barh(positions,values,left=starts,height=.65,color=col,edgecolor=edge,linewidth=.35,label=label)
        hh.append(cont)
        if i < 3:
            for y,x,width in zip(positions,starts,values):
                # Allow a print margin inside the shortest Group/check segments.
                size = 6.2 if i == 2 and width < 12 else 7.3
                right.text(x+width/2,y,f"{width:.1f}",ha="center",va="center",fontsize=size,
                           color="white" if i==1 else "#1A2733")
    right.set_ylim(-.48,4.25);right.set_xlim(0,100)
    right.set_yticks(positions,[r["implementation"] for r in rows])
    right.set_xticks([0,25,50,75,100]);right.set_xlabel("占端到端用时 (%)" if zh else "End-to-end time (%)",labelpad=2)
    right.tick_params(axis="y",length=0,pad=2,labelsize=7.7)
    def figure_y(y):
        return f.transFigure.inverted().transform(right.transData.transform((0,y)))[1]
    f.text(.504,.81,"$n$",ha="center",va="bottom",fontsize=7.7)
    for size,y in [(256,(positions[0]+positions[1])/2),(4096,(positions[2]+positions[3])/2)]:
        f.text(.504,figure_y(y),str(size),ha="center",va="center",fontsize=7.7)
    # The last two segments are narrower than a printed number. Align their
    # labels with the bars but leave their widths on the original 0–100 scale.
    tail_header = "排序/写出" if zh else "Sort/out."
    for x, label, key in ((.911, tail_header, PHASE_KEYS[3]), (.972, names[4], "other_ns")):
        f.text(x, .81, label, ha="center", va="bottom", fontsize=7.1)
        for y, row in zip(positions,rows):
            f.text(x, figure_y(y), f"{row['percent'][key]:.1f}%", ha="center", va="center", fontsize=7.3)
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
