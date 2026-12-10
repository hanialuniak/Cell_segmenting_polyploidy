#!/usr/bin/env python3
"""
Per-nucleus DNA content from Hoechst/DAPI widefield images.

Measures integrated nuclear intensity (proportional to DNA content) for every
nucleus in a set of single-channel 16-bit TIFFs, and compares conditions.

Usage
-----
    python dna_content.py  DMSO=/path/to/dmso/*.tif  9uM=/path/to/treated/*.tif

or edit the CONDITIONS dict below and run with no arguments.

Requirements: numpy, pandas, scipy, scikit-image, tifffile, matplotlib

IMPORTANT ASSUMPTIONS
---------------------
* All images were acquired with IDENTICAL exposure, illumination and objective.
  If any changed, the intensities are not comparable and pooling is invalid.
* Images are WIDEFIELD (or a sum-projection), not a single confocal plane.
  A confocal slice samples only part of the nucleus, so its integrated
  intensity is not proportional to DNA content.
* Nothing has been sharpened, denoised or display-scaled before saving.

WHY THERE IS A MINIMUM-INTENSITY FILTER
---------------------------------------
Out-of-focus nuclei (cells sitting above the focal plane, often on top of other
cells) are nucleus-shaped and nucleus-sized but much dimmer. Their light is
spread over a wide area at low amplitude, so most of it falls outside whatever
boundary a segmenter draws, and their integrated intensity reads about 5x too
low - more than a whole ploidy step. Left in, they create a phantom sub-2n
population.

Otsu thresholding excludes them implicitly: below the threshold, they are not
there. Cellpose does not - it finds nucleus-SHAPED objects whatever their
brightness - so the filter has to be explicit. Measured on RPE-1 Hoechst images
(8 Dec 2026): out-of-focus nuclei had median mean-intensity 1.9e3 against 6.1e3
for in-focus ones, and the two populations separated cleanly around 3000.

Check MIN_MEAN_INTENSITY against your own data before trusting it: plot a
histogram of mean_intensity from nuclei_all.csv and look for the two modes. It
depends on exposure, illumination and dye concentration, so it is not portable
between imaging sessions.
"""

import sys, glob, os
import numpy as np
import pandas as pd
import tifffile
from skimage import filters, morphology, measure, segmentation
from scipy import ndimage as ndi, stats
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- settings
CONDITIONS = {                       # edit these, or pass NAME=glob on the command line
    "DMSO": "images/DMSO/*.tif",
    "9uM":  "images/9uM/*.tif",
}
MIN_AREA, MAX_AREA = 150, 6000       # px; drops debris and large merged blobs
MIN_SOLIDITY       = 0.85            # drops irregular objects (often merged nuclei)
MIN_MEAN_INTENSITY = 3000            # drops out-of-focus nuclei; see docstring.
                                     # SESSION-SPECIFIC - check it against your data
EDGE_MARGIN        = 5               # px; nuclei touching the frame are cut off
SMOOTH_SIGMA       = 2               # px; smoothing used ONLY to find the threshold
NEIGHBOUR_RADIUS   = 300             # px; for the local-crowding covariate
PLOIDY_GATES       = (1.5, 3.0)      # 2n | 4n | >=8n, in units of the 2n peak


# ---------------------------------------------------------------- segmentation
def segment_nuclei(img):
    """Return (labels, background). Background is the image median, which is
    dominated by empty space between cells."""
    bg = float(np.median(img))

    # Smooth a COPY for thresholding only. The measurement below uses the raw
    # pixels, so smoothing never enters the numbers we report.
    smooth = filters.gaussian(img.astype(float), sigma=SMOOTH_SIGMA)

    mask = smooth > filters.threshold_otsu(smooth)
    mask = ndi.binary_fill_holes(mask)
    mask = morphology.remove_small_objects(mask, min_size=80)

    # Split touching nuclei: each nucleus has a local maximum in the distance
    # transform, and watershed floods outward from those seeds.
    dist = ndi.distance_transform_edt(mask)
    seeds, _ = ndi.label(morphology.local_maxima(filters.gaussian(dist, 3)))
    labels = segmentation.watershed(-dist, seeds, mask=mask)
    return labels, bg


def measure_field(path, condition):
    img = tifffile.imread(path)
    if img.dtype != np.uint16:
        print(f"  WARNING {os.path.basename(path)} is {img.dtype}, not uint16")
    if img.max() == np.iinfo(img.dtype).max:
        print(f"  WARNING {os.path.basename(path)} has saturated pixels")

    labels, bg = segment_nuclei(img)
    props = measure.regionprops_table(
        labels, intensity_image=img,
        properties=("label", "area", "mean_intensity", "bbox",
                    "centroid", "solidity", "eccentricity"))
    d = pd.DataFrame(props)
    if d.empty:
        return d

    # THE MEASUREMENT: total signal above background inside the nucleus.
    # Proportional to DNA content, and - unlike area or peak brightness -
    # insensitive to exactly where the segmentation boundary falls.
    d["integrated"] = (d["mean_intensity"] - bg) * d["area"]

    h, w = img.shape
    d["touches_edge"] = ((d["bbox-0"] <= EDGE_MARGIN) | (d["bbox-1"] <= EDGE_MARGIN) |
                         (d["bbox-2"] >= h - EDGE_MARGIN) | (d["bbox-3"] >= w - EDGE_MARGIN))

    # local crowding: neighbouring nuclei add out-of-focus light, so this is a
    # covariate worth carrying through the analysis
    xy = d[["centroid-0", "centroid-1"]].values
    dist = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
    d["n_neighbours"] = (dist < NEIGHBOUR_RADIUS).sum(1) - 1

    d["field"] = os.path.basename(path)
    d["condition"] = condition
    d["background"] = bg
    return d


# ---------------------------------------------------------------- main
def main(conditions):
    parts = []
    for cond, pattern in conditions.items():
        files = sorted(glob.glob(pattern))
        print(f"{cond}: {len(files)} files")
        if not files:
            print(f"  no files matched {pattern!r}")
        for f in files:
            parts.append(measure_field(f, cond))

    cells = pd.concat([p for p in parts if not p.empty], ignore_index=True)
    cells["keep"] = (~cells.touches_edge
                     & cells.area.between(MIN_AREA, MAX_AREA)
                     & (cells.solidity >= MIN_SOLIDITY)
                     & (cells.mean_intensity >= MIN_MEAN_INTENSITY))
    cells.to_csv("nuclei_all.csv", index=False)
    k = cells[cells.keep]
    print(f"\n{len(cells)} objects, {len(k)} kept after filtering")
    print(f"  dropped {int(cells.touches_edge.sum())} touching the image edge")
    print(f"  dropped {int((~cells.area.between(MIN_AREA, MAX_AREA)).sum())} on area")
    print(f"  dropped {int((cells.solidity < MIN_SOLIDITY).sum())} on solidity")
    n_dim = int((cells.mean_intensity < MIN_MEAN_INTENSITY).sum())
    print(f"  dropped {n_dim} below MIN_MEAN_INTENSITY "
          f"({100*n_dim/len(cells):.1f}% - likely out of focus)")
    for cond in conditions:
        c = cells[cells.condition == cond]
        print(f"    {cond:>8}: {100*(c.mean_intensity < MIN_MEAN_INTENSITY).mean():.1f}% dim")

    # 2n reference: the mode of the control distribution. Searched over the
    # lower part of the range so that G2 cells cannot win the peak.
    ref_name = list(conditions)[0]
    ctrl = k[k.condition == ref_name]["integrated"].values
    kde = stats.gaussian_kde(ctrl, bw_method=0.25)
    grid = np.linspace(np.percentile(ctrl, 1), np.percentile(ctrl, 65), 3000)
    peak2n = grid[np.argmax(kde(grid))]
    print(f"2n reference ({ref_name} mode) = {peak2n:.4e}")

    k = k.copy()
    k["dna"] = k["integrated"] / peak2n

    # ---- summaries
    print("\nper-field medians (one value per field avoids pseudo-replication):")
    fm = k.groupby(["condition", "field"])["dna"].median().reset_index()
    print(fm.groupby("condition")["dna"].describe()[["count", "25%", "50%", "75%"]]
            .to_string(float_format=lambda v: f"{v:.2f}"))

    print("\nploidy fractions:")
    lo, hi = PLOIDY_GATES
    for cond in conditions:
        v = k[k.condition == cond]["dna"].values
        print(f"  {cond:>6}: 2n {100*np.mean(v < lo):5.1f}%   "
              f"4n {100*np.mean((v >= lo) & (v < hi)):5.1f}%   "
              f">=8n {100*np.mean(v >= hi):5.1f}%   (n={len(v)})")

    print("\ncrowding check (does local density inflate the signal?):")
    for cond in conditions:
        d = k[k.condition == cond]
        rho, p = stats.spearmanr(d.n_neighbours, d.integrated)
        print(f"  {cond:>6}: Spearman rho = {rho:+.3f}  p = {p:.1e}")

    # ---- figure
    fig, axes = plt.subplots(len(conditions), 1, figsize=(3.5, 2.0 * len(conditions)),
                             sharex=True, squeeze=False)
    bins = np.arange(0, 6.01, 0.12)
    for ax, cond in zip(axes[:, 0], conditions):
        v = k[k.condition == cond]["dna"].values
        ax.hist(v, bins=bins, color="#4a7c93", edgecolor="none")
        for p in (1, 2, 4):
            ax.axvline(p, color="#c8102e", lw=0.8, ls="--", zorder=0)
        ax.set_title(f"{cond}   n = {len(v)}", loc="left")
        ax.set_ylabel("nuclei")
    axes[-1, 0].set_xlabel(f"DNA content ({ref_name} 2n peak = 1)")
    axes[-1, 0].set_xlim(0, 6)
    fig.tight_layout()
    fig.savefig("dna_content.png", dpi=220)
    plt.close(fig)

    # diagnostic: is MIN_MEAN_INTENSITY in the right place for THIS session?
    fig2, ax2 = plt.subplots(figsize=(4.5, 3))
    pre = cells[~cells.touches_edge & cells.area.between(MIN_AREA, MAX_AREA)
                & (cells.solidity >= MIN_SOLIDITY)]
    ax2.hist(pre.mean_intensity, bins=60, color="#4a7c93")
    ax2.axvline(MIN_MEAN_INTENSITY, color="#c8102e", ls="--")
    ax2.set_xlabel("mean nuclear intensity")
    ax2.set_ylabel("nuclei")
    ax2.set_title("cutoff should sit in the valley", loc="left")
    fig2.tight_layout()
    fig2.savefig("intensity_cutoff_check.png", dpi=220)
    plt.close(fig2)

    print("\nwrote nuclei_all.csv, dna_content.png, intensity_cutoff_check.png")
    print("CHECK intensity_cutoff_check.png: the red line should fall in the dip "
          "between the dim and bright populations.")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if "=" in a]
    conds = dict(a.split("=", 1) for a in args) if args else CONDITIONS
    main(conds)
