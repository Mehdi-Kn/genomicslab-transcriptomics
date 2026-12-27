"""Plot the follow-up results. Adjacent markers stay visible when estimates coincide."""
import io
import os
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from run import LABS, ROOT, read

os.environ["SOURCE_DATE_EPOCH"] = "946684800"
plt.rcParams.update({"font.size":11, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.spines.left":False, "svg.fonttype":"none", "pdf.fonttype":42,
                     "svg.hashsalt":"genomicslab-practice", "text.color":"#15364c"})
SPEC = {
    "01": ("What remains after review?", "Libraries", "Reads", "Retained (%)", 100),
    "02": ("The same deviations, two divisors", "Divide by n", "Divide by n − 1", "SD (thousand reads)", 220),
    "03": ("Rounding before a decision", "Use raw values", "Round first", "Rule outcome", 1),
    "05": ("How much of the reference qualifies?", "All placements", "Clear placements", "Breadth (%)", 100),
    "06": ("One extra reference observation", "Original", "With one more REF", "ALT share (%)", 60),
    "07": ("Changing the weight of each event", "Equal events", "Equal size-by-type bins", "Recall (%)", 100),
    "08": ("Weighting the RNA libraries", "Equal libraries", "Pooled counts", "Counts per million", 15000),
    "09": ("Does one donor change the direction?", "Group A", "Group B", "Average positive fraction (%)", 100),
    "10": ("Two views of community differences", "Use amounts", "Use shares", "Dissimilarity (%)", 40),
    "11": ("Distances within each model", "Model A", "Model B", "Distance (Å)", 15),
    "12": ("The price of unused capacity", "Busy", "Idle", "Worker-minutes", 16),
    "13": ("The effect of pooling", "Within groups", "Pooled frequencies", "Expected heterozygosity", .5),
    "14": ("What counts toward a split?", "All columns", "Informative only", "Columns favoring AB|CD (%)", 100),
}


def draw(code):
    title, first, second, unit, limit = SPEC[code]
    rows = read("practice"+code)
    fig, ax = plt.subplots(figsize=(8.4, 2.1 + .63*len(rows)), layout="constrained")
    fig.suptitle(f"{code}    /    {title}", weight="bold", fontsize=15, x=.02, ha="left")
    for i,row in enumerate(rows):
        if i%2 == 0:
            ax.axhspan(i-.47,i+.47,color="#f1f6f7",zorder=-1)
    for key,label,shape,color,offset in zip(LABS[code][1:], (first,second), ("o","D"),
                                            ("#135480","#a33716"),(-.17,.17)):
        ax.scatter([],[],label=label,marker=shape,color=color,s=50)
        for i,row in enumerate(rows):
            if row[key]=="NA":
                ax.text(limit*.04,i+offset,"Undefined",va="center",color=color)
                continue
            x = float(row[key])
            ax.scatter(x,i+offset,marker=shape,s=55,color=color,zorder=3)
            if code!="03":
                value = f"{x:,.2f}".rstrip("0").rstrip(".")
                right = x > .82*limit
                ax.annotate(value,(x,i+offset),xytext=(-10 if right else 10,0),
                            ha="right" if right else "left",va="center",textcoords="offset points",color=color)
    ax.set_yticks(range(len(rows)),[r["case"] for r in rows])
    ax.set(xlim=(-.04*limit,1.04*limit),ylim=(len(rows)-.48,-.52),xlabel=unit)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    if code=="03":
        ax.set_xticks([0,1],["Review","Pass"])
    ax.grid(axis="x",color="#d2e1e6",zorder=0)
    ax.tick_params(length=0,pad=7)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.0),ncol=2,frameon=False,fontsize=10)
    fig.text(.99,.01,"Simulation" if code=="12" else "Synthetic",fontsize=8,ha="right")
    return fig


if __name__=="__main__":
    target = ROOT / "results/figures"
    target.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(ROOT / "results/practice-figures.zip","w") as bundle:
        for number in ["08"]:
            fig = draw(number)
            fig.savefig(target/f"practice{number}.png",dpi=180)
            for ext in ("pdf","svg"):
                stream = io.BytesIO()
                fig.savefig(stream,format=ext)
                bundle.writestr(zipfile.ZipInfo(f"practice{number}.{ext}"),stream.getvalue(),zipfile.ZIP_DEFLATED)
            plt.close(fig)
