"""Shared matplotlib style for research_review figures (colours match ccrccreport.sty)."""
import matplotlib as mpl
INK="#1F2933"; ACCENT="#1B4F72"; MUTED="#52606D"; RULE="#CBD2D9"; PANEL="#F3F6F9"
GOOD="#1A7F5A"; INFO="#2166AC"; WARN="#B35806"; BAD="#B2182B"; NEUTRAL="#616E7C"
def apply():
    mpl.rcParams.update({
        "font.family":"sans-serif","font.sans-serif":["Helvetica","Arial","DejaVu Sans"],
        "font.size":8,"axes.edgecolor":MUTED,"axes.labelcolor":INK,"text.color":INK,
        "xtick.color":MUTED,"ytick.color":MUTED,"axes.spines.top":False,"axes.spines.right":False,
        "axes.linewidth":0.6,"pdf.fonttype":42,"figure.dpi":150,"axes.titlesize":8.5,
        "axes.titleweight":"bold","axes.titlelocation":"left"})
