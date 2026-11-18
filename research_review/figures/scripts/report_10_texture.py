"""Figures: renal texture of the embedded tiles on 16 slides, and a tile montage from the 7 local GDC working copies.
The external drive is gone, so the montage reads local files only."""
import json

import h5py
import openslide
from PIL import Image
from report_10_common import *

D = OUT / "s2f_slide_texture"
t = pd.read_csv(D / "slide_texture_table.csv", index_col=0)
corr = pd.read_csv(D / "texture_correlations.csv").set_index("pair")
receipts = pd.DataFrame(json.loads((ROOT / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "gdc_working_copies" / "working_copy_receipts.json").read_text())).set_index("patient")

fig, axes = plt.subplots(1, 2, figsize=(7.3, 2.9), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.28))
ax = axes[0]
order = t.sort_values("normal_share").index
groups = [("Cancer texture", ["cancer_share"], BLUE), ("Normal renal texture", ["normal_share"], ORANGE), ("Stroma", ["stroma_share"], AQUA), ("Other, blood, empty", ["other_share", "blood_share", "empty_share"], BAND)]
left = np.zeros(len(order))
for label, columns, color in groups:
    values = t.loc[order, columns].sum(axis=1).to_numpy()
    ax.barh(np.arange(len(order)), values, left=left, height=0.78, color=color, edgecolor="white", linewidth=0.8, label=label)
    left += values
ax.set_yticks(np.arange(len(order)), [p.replace("TCGA-", "") for p in order], fontsize=6.0)
ax.set_xlim(0, 1)
ax.set_xlabel("Share of the 1000 embedded tiles")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.07), ncol=4, handlelength=1.0, handletextpad=0.3, columnspacing=0.8, fontsize=6.2)
panel(ax, "a", "")
ax.title.set_position((0, 1.0))
ax = axes[1]
ax.scatter(t.normal_share.clip(lower=0.0005), t.mil_pt, s=16, color=BLUE, edgecolors="white", linewidths=0.4, zorder=3)
ax.set_xscale("log")
ax.set_xticks([0.001, 0.01, 0.1, 1], ["0.1%", "1%", "10%", "100%"])
ax.minorticks_off()
ax.set_xlabel("Normal-texture share of tiles (log scale)")
ax.set_ylabel("MIL image PT score")
ax.grid(True)
c = corr.loc["normal share vs MIL image PT"]
ax.text(0.03, 0.05, f"Spearman {c.rho:+.3f} ({c.lo:+.3f}, {c.hi:+.3f}), n = {int(c.n)}", transform=ax.transAxes, fontsize=6.4)
panel(ax, "b", "")
save(fig, "texture")

rng = np.random.default_rng(20261105)
classes = {2: "cancer", 3: "normal", 4: "stroma", 5: "other"}
cols = 12
canvas = Image.new("RGB", (cols * 170 + 110, len(classes) * 170), "white")
used = []
local = [p for p in t.index if p in receipts.index]
pool = []
for patient in local:
    data = np.load(D / "tiles" / f"{patient}.npz")
    labels = data["probabilities"].argmax(1)
    for index in classes:
        for pick in np.flatnonzero(labels == index):
            pool.append((index, patient, int(pick)))
pool = pd.DataFrame(pool, columns=["index", "patient", "pick"])
for row, (index, name) in enumerate(classes.items()):
    part = pool[pool["index"] == index]
    chosen = part.iloc[rng.choice(len(part), cols, replace=False)]
    for column, item in enumerate(chosen.itertuples()):
        data = np.load(D / "tiles" / f"{item.patient}.npz")
        with h5py.File(ROOT / "data" / "embeddings" / f"{item.patient}.h5", "r") as handle:
            tile_l0 = int(handle.attrs["tile_l0"])
        slide = openslide.OpenSlide(receipts.loc[item.patient, "local_path"])
        x, y = data["coords"][item.pick]
        tile = slide.read_region((int(x), int(y)), 0, (tile_l0, tile_l0)).convert("RGB").resize((166, 166), Image.Resampling.LANCZOS)
        slide.close()
        canvas.paste(tile, (110 + column * 170, row * 170 + 2))
        used.append(dict(texture_class=name, patient=item.patient, tile_index=item.pick, x=int(x), y=int(y)))
pd.DataFrame(used).to_csv(D / "montage_tiles.csv", index=False)
fig = plt.figure(figsize=(7.3, 7.3 * canvas.size[1] / canvas.size[0]))
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(canvas)
ax.axis("off")
for row, name in enumerate(classes.values()):
    ax.text(100, row * 170 + 85, name, ha="right", va="center", fontsize=7.5, color=INK)
fig.savefig(FIG / "tile_montage.png", dpi=300)
plt.close(fig)
