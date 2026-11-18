import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#52514e", "axes.labelcolor": "#1f2933", "xtick.color": "#52514e", "ytick.color": "#52514e",
    "text.color": "#1f2933", "figure.dpi": 100,
})
# categorical slots 1..8 (reference palette, light mode, fixed order)
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]
SEQ = ["#eaf1fb", "#9ec2ee", "#2a78d6", "#12457f"]  # one-hue sequential, light to dark
INK = "#1f2933"; MUTED = "#52606d"; RULE = "#cbd2d9"
