"""Draw Figure 4 from paired_runs.csv using PyMuPDF."""
import csv
from pathlib import Path
from statistics import median
import itertools
import pymupdf as pdf

root = Path(__file__).resolve().parent
doc = pdf.open()
p = doc.new_page(width=500, height=177)
for fname in ['tiro','tiit','tibo']:
    p.insert_font(fontname='F'+fname, fontbuffer=pdf.Font(fname).buffer)
ink = (.09,.14,.22)
blue = (.19,.13,.62)
green = (.0,.48,.21)
pale = (.84,.86,.89)
def label(x,y,txt,align="l",size=9.1,font="tiro",color=(0,0,0)):
    length = pdf.get_text_length(txt,fontname=font,fontsize=size)
    p.insert_text((x-length*{'l':0,'c':.5,'r':1}[align],y),txt,fontname="F"+font,fontsize=size,color=color)
def line(x1,y1,x2,y2,color=ink,weight=.45,dash=None):
    p.draw_line((x1,y1),(x2,y2),color=color,width=weight,dashes=dash)
rows = list(csv.DictReader((root/'paired_runs.csv').open(encoding='utf-8')))
groups = [(k,list(g)) for k,g in itertools.groupby(rows,lambda r:(r['case'],r['n']))]
names = dict(blocks="blocks", scales="scales", progressions="Original", symmetric="Symmetric", distinct="distinct")
label(2,11,"Input",font="tibo")
label(75,11,"n","r",font="tiit")
for j,((name,n),rr) in enumerate(groups):
    y=28+16*j
    label(2,y+3,names[name])
    label(75,y+3,n,"r")
    if j in (1,3,6):
        line(1,y+8,499,y+8,pale,.4)
for h,(field,head,c) in enumerate([('R','(a) Remaining representatives',blue),('comparisons','(b) Pair-sum comparisons',green)]):
    left=88+213*h
    width=162
    label(left+width/2,11,head,'c',9.4,'tibo')
    label(left+width+32,11,'Median','r',8.7,'tiit')
    for j in range(8):
        x=left+width*j/7
        line(x,17,x,149,ink if j==4 else pale,.7 if j==4 else .35,"[2 2] 0" if j==4 else None)
        if j%2==0:
            label(x,160,'%.1f'%(j/4),'c',8.7)
    line(left,149,left+width,149)
    for j,(k,rr) in enumerate(groups):
        ratio=[int(t[field])/int(t[field+'0']) for t in rr]
        y=28+16*j
        xlo,x,xhi=[left+width*a/1.75 for a in (min(ratio),median(ratio),max(ratio))]
        line(xlo,y,xhi,y,c,1)
        for z in (xlo,xhi):line(z,y-2,z,y+2,c,.7)
        if h==0:
            p.draw_circle((x,y),2.35,color=c,fill=c,width=.55)
        else:
            p.draw_rect((x-2.25,y-2.25,x+2.25,y+2.25),color=c,fill=(1,1,1),width=1.1)
        label(left+width+32,y+3,"%.2f"%median(ratio),"r",8.8)
label(275,174,"Ratio to the same batch without forest constraints",'c',9.3)
doc.save(root/'figure4.pdf',garbage=4,deflate=True)
