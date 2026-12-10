# rpe1-dna-content

Per-nucleus DNA content from Hoechst or DAPI widefield images.

Measures **integrated nuclear intensity** for every nucleus in a set of 16-bit TIFFs
and compares conditions, so a population can be classified as 2n, 4n or higher. Built
for scoring polyploidy in hTERT RPE-1 cells after CDK1 inhibition (RO-3306), but
nothing in it is specific to that system.

## What it does

1. Segments nuclei per field (Gaussian smoothing, Otsu threshold, watershed split)
2. Measures integrated intensity = (mean - background) x area for each nucleus
3. Filters out edge-touching, mis-sized, irregular and out-of-focus nuclei
4. Normalises to the control 2n peak and reports ploidy fractions
5. Writes a per-nucleus table and two figures

## Install

```bash
conda create -n imaging python=3.11 -y
conda activate imaging
conda install -c conda-forge numpy pandas scipy scikit-image tifffile matplotlib -y
```

or, from this repository:

```bash
conda env create -f environment.yml
conda activate imaging
```

## Use

```bash
python dna_content.py DMSO="images/DMSO/*.tif" 9uM="images/9uM/*.tif"
```

The first condition given is taken as the control and defines the 2n reference.
Any number of conditions can be passed. With no arguments it reads the `CONDITIONS`
dict at the top of the script.

### Output

| File | Contents |
| --- | --- |
| `nuclei_all.csv` | one row per nucleus: area, mean and integrated intensity, position, shape, local crowding, field, condition, whether it passed the filters |
| `dna_content.png` | DNA content histogram per condition, normalised to the control 2n peak |
| `intensity_cutoff_check.png` | diagnostic for `MIN_MEAN_INTENSITY` (see below) |

## Requirements of the input data

These are assumptions, not suggestions. Each one invalidates the result if broken.

- **Identical acquisition settings across every image being compared.** Exposure,
  illumination power and objective. If any changed mid-session, the intensities are
  not comparable and the fields must not be pooled.
- **Widefield, or a sum projection of a z-stack.** A single confocal plane samples
  only part of the nucleus, so its integrated intensity is not proportional to DNA
  content. On a spinning disk, bypass the disk or take a stack and sum-project
  (never max-project).
- **16-bit, unsaturated, unprocessed.** No sharpening, no denoising, no display
  scaling burned in. The script warns if an image is not uint16 or contains
  saturated pixels.

## Why integrated intensity, and not area or brightness

Integrated intensity is insensitive to exactly where the segmentation boundary falls;
area is not. Varying the mask by dilating it 0 to 15 px on real data moved the
treated/control **area** ratio from 2.05 to 1.37, while the **integrated intensity**
ratio held at 1.87 to 1.98.

Peak brightness is worse still. A large polyploid nucleus spreads its DNA over more
area, so its brightest pixel can be *lower* than a small diploid one even though it
holds twice the DNA.

## The filters

| Setting | Default | Removes |
| --- | --- | --- |
| `EDGE_MARGIN` | 5 px | nuclei cut by the frame, whose signal is partly outside the image |
| `MIN_AREA`, `MAX_AREA` | 150, 6000 px | debris and large merged blobs |
| `MIN_SOLIDITY` | 0.85 | irregular objects |
| `MIN_MEAN_INTENSITY` | 3000 | out-of-focus nuclei |

**`MIN_MEAN_INTENSITY` is session-specific.** Out-of-focus nuclei are nucleus-shaped
and nucleus-sized but much dimmer, and their integrated intensity reads about 5x too
low, which is more than a whole ploidy step. Otsu thresholding excludes them
implicitly; a deep-learning segmenter such as Cellpose does not, because it finds
nucleus-*shaped* objects whatever their brightness. The default of 3000 came from one
set of RPE-1 Hoechst images and will not transfer between imaging sessions. Check
`intensity_cutoff_check.png` each time: the cutoff should sit in the dip between the
dim and bright populations.

The script reports the dim fraction per condition. If those diverge, the exclusion is
biased and the comparison needs care.

## Validation

Segmentation was checked against Cellpose-SAM 4.2 on the same images:

- 242 of 244 threshold-based objects mapped 1:1 to a Cellpose object
- **zero** contained two Cellpose objects, so the watershed step is not merging
  touching nuclei
- Cellpose additionally returned 42 objects with no threshold-based counterpart, all
  of them out-of-focus nuclei (median mean-intensity 1.9e3 against 6.1e3 for in-focus
  nuclei). This is what `MIN_MEAN_INTENSITY` exists to remove.

Once both segmenters have an intensity filter they give equivalent medians, so the
result does not depend on the choice of segmenter. For well-separated nuclei the
threshold-based route is roughly 6x faster; Cellpose is worth its cost on crowded or
overlapping tissue.

## Method reference

RO-3306 block-and-release in RPE-1 follows Anglada T, Pulido-Artola N,
Rodriguez-Munoz M, Genesca A (2025). Controlled exit from the G2/M checkpoint in
RPE-1 cells using RO3306. *Int J Mol Sci* 26:4951.
https://doi.org/10.3390/ijms26104951

## Licence

MIT. See `LICENSE`.
