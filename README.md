# Reproducing data in "Decoding the clinical masking effect in SAA-positive Parkinson’s disease: from central mechanistic dichotomy to a peripheral diagnostic panel" with a random number generator

**Summary**

- The heights of all 570 per-patient dots in Figure 5A (plasma levels, "NPX (Z-score)", of FAM3B, ACTA2, ATL3, PEBP4 and BTNL10P in Subtype 1 and Subtype 2, 57 dots per violin) equal, to within 0.00015 Z-score units, NumPy's `np.random.seed(42)` followed by ten calls `np.random.normal(mean, sd, 57)`, with means such as 0.8 and −0.5 and SDs of 0.3, 0.35 or 0.4. `python replay.py` reproduces all 570.
- The ten violins use draws 0–569 of one stream in panel order. The dots' horizontal spread within each violin equals the next 570 draws, `np.random.uniform(-0.1, 0.1)` (draws 570–1139), so one program drew the values and then plotted them.
- The paper presents the panel as patient measurements: "Leveraging the paired plasma proteome, we identified a parsimonious five-protein panel (FAM3B, ACTA2, ATL3, PEBP4, and BTNL10P) that exhibited highly significant differential expression" (Results), from a PPMI cohort of "N = 114" (Methods). It does not say the values were simulated.
- The dashed quartile lines inside each violin equal the quartiles of the generated dots (largest difference 0.00002), so the violins were drawn from the same values. Figure 3D/E and 3G show 39 patients per subtype; Figure 5A shows 57.

## Paper

Cheng Zuo, Wenke Li, Wencai Chen, Per Saris. "Decoding the clinical masking effect in SAA-positive Parkinson’s disease: from central mechanistic dichotomy to a peripheral diagnostic panel". *npj Parkinson's Disease* 12, 318 (2026).
DOI: [10.1038/s41531-026-01536-z](https://doi.org/10.1038/s41531-026-01536-z) · Europe PMC: [PMC13816901](https://europepmc.org/article/PMC/PMC13816901)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article PDF from [https://doi.org/10.1038/s41531-026-01536-z](https://doi.org/10.1038/s41531-026-01536-z), page 6, Figure 5A ("Differential Expression of Top 5 Plasma Biomarkers"): five violin panels, each with a Subtype 1 (red) and Subtype 2 (blue) violin and one black dot per patient. The values are the heights of those 570 dots on each panel's "NPX (Z-score)" axis. The figure is vector graphics, so the dot positions can be read exactly; `NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots.csv` in this repository holds them, as read by `extract_figure_points.py` (protein, group, dot number in drawing order, PDF x and y in points, and the value on the axis), so they can be checked against the figure.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots.git
   cd NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy global generator (`np.random.seed`, the same `RandomState` stream), which has not changed between NumPy versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   FAM3B    Subtype 1 = normal(0.8, 0.4), Subtype 2 = normal(-0.5, 0.4): 114 of 114 dots within 0.0005
   ACTA2    Subtype 1 = normal(0.6, 0.3), Subtype 2 = normal(-0.4, 0.3): 114 of 114 dots within 0.0005
   ATL3     Subtype 1 = normal(-0.6, 0.35), Subtype 2 = normal(0.7, 0.35): 114 of 114 dots within 0.0005
   PEBP4    Subtype 1 = normal(-0.4, 0.3), Subtype 2 = normal(0.5, 0.3): 114 of 114 dots within 0.0005
   BTNL10P  Subtype 1 = normal(0.5, 0.4), Subtype 2 = normal(-0.3, 0.4): 114 of 114 dots within 0.0005
   largest |published - generated|: 0.000149 Z-score (heights), 0.000113 category widths (horizontal jitter)
   horizontal jitter: 570 of 570 dot offsets equal np.random.uniform(-0.1, 0.1) draws 570-1139 within 0.0005

   570 of 570 Figure 5A dot heights (NPX Z-score) within 0.0005 of np.random.seed(42) normal draws 0-569
   ```
   Success is the last line `570 of 570 ...` and exit status 0. It writes `compare.csv` with the published, generated and diff value of every dot.
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   fam3b_s1 = np.random.normal(0.8, 0.4, 57)
   print(np.round(fam3b_s1[:4], 4))
   ```
   prints `[0.9987 0.7447 1.0591 1.4092]`. In Figure 5A, FAM3B, Subtype 1, the first four dots the PDF draws are at heights 0.9987, 0.7447, 1.0590 and 1.4093 on the NPX (Z-score) axis (dots 1–4 in the CSV, PDF y = 120.03, 126.94, 118.39 and 108.87 pt).

## Dataset

Figure 5 caption: "A Distribution of the core circulating biomarkers in the peripheral plasma, demonstrating the tentative translation of central neurodegenerative signals into a detectable systemic footprint." Each panel prints "P < 0.0001" above the two violins.

- Results ("Non-invasive translation to a peripheral plasma biomarker panel"): "Leveraging the paired plasma proteome, we identified a parsimonious five-protein panel (FAM3B, ACTA2, ATL3, PEBP4, and BTNL10P) that exhibited highly significant differential expression, effectively mirroring the central neurodegenerative dichotomy within the systemic circulation (Fig. 5A )."
- Methods ("Study design and participants"): "All participants included in the current analysis (N = 114) were required to meet the following stringent criteria". ("Dual-compartment proteomic quantification"): "All relative fluorescence units (RFU) or normalized protein expression (NPX) values were log2-transformed and Z-score standardized to satisfy the Gaussian distribution assumptions required for downstream parametric testing."
- Data availability: "The primary clinical and proteomic data utilized in this study are publicly available through the Parkinson’s Progression Markers Initiative (PPMI) platform ( www.ppmi-info.org )." and "The customized analytical pipelines, machine learning scripts, and processed data matrices generated during the current study are available from the corresponding author upon reasonable request."
- Code availability: "The machine learning code, feature selection pipelines, and prognostic modeling scripts used in this study are publicly available on GitHub at https://github.com/ChengZuo-cloud/PD_Subtype_Prediction ." Acknowledgements: "large language models (e.g., Gemini) were used to assist in the optimization of Python scripts for data visualization and machine learning pipelines".
- The only sentence with "simulated" concerns the pooled replication cohort of Figure 6: "This effectively simulated the pervasive “clinical dilution” effect that frequently confounds contemporary biomarker and therapeutic trials." No sentence says Figure 5A shows simulated values.

## Finding

```python
import numpy as np

np.random.seed(42)

# Figure 5A dot heights, NPX (Z-score): 57 dots per violin, panels left to right
fam3b_subtype1 = np.random.normal(0.8, 0.4, 57)      # draws 0-56
fam3b_subtype2 = np.random.normal(-0.5, 0.4, 57)     # draws 57-113
acta2_subtype1 = np.random.normal(0.6, 0.3, 57)      # draws 114-170
acta2_subtype2 = np.random.normal(-0.4, 0.3, 57)     # draws 171-227
atl3_subtype1 = np.random.normal(-0.6, 0.35, 57)     # draws 228-284
atl3_subtype2 = np.random.normal(0.7, 0.35, 57)      # draws 285-341
pebp4_subtype1 = np.random.normal(-0.4, 0.3, 57)     # draws 342-398
pebp4_subtype2 = np.random.normal(0.5, 0.3, 57)      # draws 399-455
btnl10p_subtype1 = np.random.normal(0.5, 0.4, 57)    # draws 456-512
btnl10p_subtype2 = np.random.normal(-0.3, 0.4, 57)   # draws 513-569

# horizontal jitter of the dots, in category widths, violins in the same order
jitter = []
for violin in range(10):
    jitter.append(np.random.uniform(-0.1, 0.1, 57))  # draws 570-1139
```

- Each violin is 57 consecutive normal draws, one per dot in the order the PDF draws the dots. The two violins of one protein share one SD (0.4 for FAM3B and BTNL10P, 0.3 for ACTA2 and PEBP4, 0.35 for ATL3); their means differ by 0.8 to 1.3.
- The constants were not tuned to the dots: a free least-squares fit of each violin against its draws gives a mean and SD within 0.0001 of the values above (for example 0.80001 and 0.40000 for FAM3B Subtype 1).
- The horizontal offsets are plotting jitter, not data. They are counted separately and show that the dots were plotted directly after the values were drawn, from the same seeded stream, with nothing else drawn in between.
- The paper does not say that these values were simulated.

**Tolerance.** A dot position has no printed digits. `extract_figure_points.py` takes each dot's centre from the PDF's vector graphics and converts it with the panel's tick marks (largest tick residual 0.00008). `replay.py` accepts a difference of up to 0.0005 Z-score units (at most 0.019 pt on the page, under 1.5% of the 1.27 pt dot). The largest difference is 0.000149.

## Published vs generated values

First and last dot of each violin (`compare.csv` has all 570). "Published" is the dot's height read off the axis; "generated" is the NumPy value. Draw = 0-based position in the `np.random.seed(42)` normal stream.

| Protein | Group | Dot | Draw | Published NPX (Z-score), read from the PDF | Generated | Difference |
|---|---|---|---|---|---|---|
| FAM3B | Subtype 1 | 1 | 0 | 0.9987 | 0.9987 | 3.33e-05 |
| FAM3B | Subtype 1 | 57 | 56 | 0.4642 | 0.4643 | -9.00e-05 |
| FAM3B | Subtype 2 | 1 | 57 | -0.6237 | -0.6237 | -3.05e-06 |
| FAM3B | Subtype 2 | 57 | 113 | 0.4854 | 0.4853 | 6.82e-05 |
| ACTA2 | Subtype 1 | 1 | 114 | 0.5423 | 0.5423 | 3.43e-05 |
| ACTA2 | Subtype 1 | 57 | 170 | 0.3331 | 0.3331 | -5.77e-05 |
| ACTA2 | Subtype 2 | 1 | 171 | -0.6447 | -0.6447 | 4.41e-05 |
| ACTA2 | Subtype 2 | 57 | 227 | -0.7234 | -0.7233 | -3.66e-05 |
| ATL3 | Subtype 1 | 1 | 228 | -0.8503 | -0.8504 | 4.53e-05 |
| ATL3 | Subtype 1 | 57 | 284 | 0.1465 | 0.1466 | -5.87e-05 |
| ATL3 | Subtype 2 | 1 | 285 | 0.0169 | 0.0168 | 9.87e-05 |
| ATL3 | Subtype 2 | 57 | 341 | 0.7854 | 0.7853 | 1.25e-04 |
| PEBP4 | Subtype 1 | 1 | 342 | -0.3265 | -0.3265 | -9.71e-07 |
| PEBP4 | Subtype 1 | 57 | 398 | -0.4343 | -0.4344 | 1.90e-05 |
| PEBP4 | Subtype 2 | 1 | 399 | 0.8714 | 0.8713 | 4.21e-05 |
| PEBP4 | Subtype 2 | 57 | 455 | 0.2621 | 0.2621 | -1.82e-05 |
| BTNL10P | Subtype 1 | 1 | 456 | 0.4573 | 0.4572 | 7.61e-05 |
| BTNL10P | Subtype 1 | 57 | 512 | 0.4044 | 0.4044 | -6.38e-05 |
| BTNL10P | Subtype 2 | 1 | 513 | -0.6630 | -0.6630 | 2.05e-05 |
| BTNL10P | Subtype 2 | 57 | 569 | -0.4405 | -0.4406 | 5.74e-05 |

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, which does not permit sharing adapted material, so the committed image contains no pixels of the published figure: it replots Figure 5A from the dot positions measured in the PDF (grey dots, the published tick values). Red ring: a measured dot that the generator reproduces; black `+`: the generated value, drawn at the dot's measured horizontal position; grey ring: not reproduced (none). `make_overlays.py` also draws the same markers on the published page crop, written under `sources/` for local checking only; there every ring sits on its dot.

![Figure 5: 570 of 570 points reproduced](overlays/figure_5_overlay.png)

Figure 5 of Zuo et al. 2026 (CC BY-NC-ND 4.0), replotted from the measured dot positions with markers added.

## Supporting observations (`python checks.py`)

1. **Dots per subtype.** Every Figure 5A violin has 57 dots, so each protein shows 57 + 57 = 114 patients, the cohort size in the Methods. Figure 3D and 3E (the same two subtypes) have 39 dots per violin, and the Figure 3G table gives 32 + 7 = 39 patients per subtype.
2. **The violins were drawn from these values.** The 30 dashed lines inside the violins (quartiles and median) equal `np.percentile` of each violin's plotted dots to within 0.00002.
3. **Not centred like a Z-score.** Over the 114 dots of each protein, the means are +0.114 (FAM3B), +0.126, +0.065, +0.054 and +0.042, and the SDs 0.720, 0.571, 0.751, 0.530 and 0.588. Values Z-score standardised over the cohort, as the Methods describe, would have mean 0 and SD 1 for each protein.
4. **The printed P values agree with the dots.** Welch t-tests on the plotted dots give P from 9.6e-21 (BTNL10P) to 2.1e-39 (ATL3), and Mann–Whitney tests P ≤ 9.3e-17; all are below the printed "P < 0.0001".
5. **Separation.** In the plotted dots each protein alone separates the subtypes with an AUC of 0.952 (BTNL10P) to 0.999 (ATL3). The paper reports a mean cross-validated AUC of 0.867 for the five-protein model (Figure 5B).

## Not explained

- Whether Figure 5B (ROC curve, AUC 0.867) and Figure 5C (model weights) were computed from the Figure 5A values or from other data. In the plotted values every single protein separates the subtypes better than the reported five-protein model (observation 5).
- Why Figure 5A has 57 patients per subtype while Figure 3D/E/G have 39 per subtype (observation 1).
- The other dot plots were not reproduced: the screen of the whole PDF matched only Figure 5A. The Figure 3D and 3E dots (156, four violins of 39) were screened again with `rngdetect screen` against every generator and seed of its main index (`screen/`: 4 sequences, no hits).

## Open checks

- The authors' GitHub repository (Code availability) was not read: it could not be fetched from this environment. A person should look there for the Figure 5A plotting code (`np.random.seed(42)`, `np.random.normal`) before any decision.
- The Supplementary Information PDF was not examined.

## Technical notes

- The screen's kit (`rngdetect_replay_kit/`, "Generator details" below) fits each violin in PDF page coordinates (points, y increasing downwards, hence the negative scale), and holds 11 dots near the plot's edge aside as "at the column's bound". Its tolerance is 1e-8 relative, the float32 precision of a page coordinate, so it reports "0 of 559" reproduced even though every value is within 0.004 pt of its fit. `replay.py` here converts to axis units with the tick marks and uses the round means and SDs, and it reproduces all 570 dots.
- NumPy's legacy `normal` draws standard normals in pairs (polar method). The ten calls of 57 use 570 normals, an even number, so no cached normal is left over, and the first `uniform` call takes the next 32-bit words of the stream directly.

## Status

- Found with `rngdetect` version 0.6.1 (Europe PMC article PDF screen, 2026-12-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `125.4365828572339 + -10.879118609144799 * np.random.standard_normal(57)` | — | 0–56 | 0 of 56 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `160.79322810255186 + -10.87957009179113 * np.random.standard_normal(114)` | — | 57–113 | 0 of 55 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `129.68961216934733 + -11.216398656348767 * np.random.standard_normal(171)` | — | 114–170 | 0 of 56 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `167.07816958129143 + -11.216733691303492 * np.random.standard_normal(228)` | — | 171–227 | 0 of 55 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `159.24102621373217 + -9.290477577022205 * np.random.standard_normal(285)` | — | 228–284 | 0 of 55 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `124.7330048667271 + -9.290772544145252 * np.random.standard_normal(342)` | — | 285–341 | 0 of 55 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `163.84625534136498 + -11.592422244176216 * np.random.standard_normal(399)` | — | 342–398 | 0 of 57 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `129.06765337329554 + -11.59253434216103 * np.random.standard_normal(456)` | — | 399–455 | 0 of 56 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `139.49063334025416 + -11.11332762659666 * np.random.standard_normal(513)` | — | 456–512 | 0 of 57 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13816901.1/PMC13816901.1.pdf [page 6], y 'p6-fam10' | `np.random.seed(42)`, then `161.71955197094908 + -11.114422299363893 * np.random.standard_normal(570)` | — | 513–569 | 0 of 57 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `NPJ-Parkinsons-Disease-2026-PMC13816901-10.1038--s41531-026-01536-z-plasma-panel-violin-dots.csv` | the 570 Figure 5A dots: protein, group, dot, PDF position, NPX (Z-score), horizontal offset |
| `axes.csv` | y-axis tick marks of each Figure 5A panel |
| `violin_lines.csv` | the dashed quartile and median lines inside each violin |
| `fig3de_dots.csv` | positions of the Figure 3D and 3E dots (counted and screened, not reproduced) |
| `extract_figure_points.py` | reads the dots, ticks and lines from the article PDF (`sources/`, not committed) and writes the CSV files |
| `replay.py` | regenerates every dot with NumPy and writes `compare.csv`; exits non-zero on any mismatch |
| `compare.csv` | published, generated and diff for every dot height and horizontal offset |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/figure_5_overlay.png` | Figure 5A replotted with the generated values |
| `screen/` | `rngdetect screen` inputs and output for the Figure 3D and 3E dots |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "No funding was received for this research."
