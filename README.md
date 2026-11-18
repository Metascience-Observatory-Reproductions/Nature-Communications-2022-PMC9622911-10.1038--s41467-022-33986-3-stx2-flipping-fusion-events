# Reproducing data in "Plasma membrane flipping of Syntaxin-2 regulates its inhibitory action on insulin granule exocytosis" with a random number generator

**Summary**

- In sheet "Fig.1" of the paper's Source Data file, **150 cells in 11 columns** equal, at their printed two decimals, windows of MATLAB's default `randn` stream (`rng(0)`): the per-cell fusion-event summaries behind Fig. 1e, f (53 cells), the SEM columns of the Fig. 1c, d time courses (57 cells) and their per-minute averages (40 cells).
- The recipe is `a + b*randn` with round `a`, `b` (summary and SEM columns) or `integer base + b*randn` (average columns).
- The paper presents the values as TIRF-microscopy fusion counts from human β-cells ("Data obtained from 5 pancreatic islets donors") and does not say anything was simulated.
- 24 more cells of the same columns do not reproduce (one is about 40 above the generated value), and column C matches no window. The dots of Fig. 1e are the sheet's values; the dots of Fig. 1f are not.

## Paper

Fei Kang, Li Xie, Tairan Qin, Yifan Miao, Youhou Kang, Toshimasa Takahashi, Tao Liang, Huanli Xie, Herbert Y. Gaisano. "Plasma membrane flipping of Syntaxin-2 regulates its inhibitory action on insulin granule exocytosis." *Nature Communications* 13, 6512 (2022). DOI: [10.1038/s41467-022-33986-3](https://doi.org/10.1038/s41467-022-33986-3); Europe PMC: [PMC9622911](https://europepmc.org/article/PMC/PMC9622911).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Sheet "Fig.1" of the Source Data workbook (`41467_2022_33986_MOESM4_ESM.xlsx`, cell A1: "Figure 1 Stx2 deletion increases exocytosis of predocked and newcomer granules in human β-cells") has a time-course block (rows 6–22, one row per minute from −1 to 15) with average and SEM columns for control (C–F) and Stx2 KD (H–K) cells, a per-cell summary block (N–Q, rows 6–20) and two long single-granule diffusion columns (S, T).

Fig. 1 legend: "The number of fusion events of predocked and newcomer in control (c) and Stx2 KD (d) human β-cells at 1-min intervals during first and second phases of glucose (16.8 mM) stimulated insulin secretion. Data obtained from 5 pancreatic islets donors and shown mean + s.e.m. Summary of fusion events of predocked (e) and newcomer (f) granules calculated from (c, d), showing Stx2-KD increased the exocytosis of predocked and newcomer granules." Methods, "Imaging and data analysis": "A commercial inverted Nikon Eclipse Ti microscope equipped with a TIRF objective (Apo TIRF 100×/1.45, oil), ×1.5 magnification, was employed to monitor fusion dynamics". Data availability: "The authors declare that all data supporting the findings of this study are available within the paper and/or the Supplementary Information. Source data are provided with this paper." The article names no software besides plotting (IGOR Pro) and mentions no simulated or illustrative values.

## Finding

```matlab
rng(0);                                  % Mersenne Twister, seed 0 (MATLAB's default stream)
z = randn(560, 1);
% per-cell summary (Fig. 1e, f), printed to two decimals
N = 17.4  + 2.2  * z(1:15);              % rows 6-20
O = 26.13 + 3.7  * z(16:30);
Q = 92.13 + 15.7 * z(494:505);           % rows 6-17
P = 76.4  + 13.2 * z(531:543);           % rows 6-18
% SEM columns of the time courses, rows 6-22 (t = -1 .. 15 min)
D = 0.5  + 0.35 * z(2:18);
F = 0.5  + 0.25 * z(51:67);
I = 0.75 + 0.35 * z(53:69);
K = 0.5  + 0.15 * z(126:142);
% average columns: an integer base per minute plus noise
E = baseE + 0.5  * z(26:42);
H = baseH + 0.5  * z(76:92);             % baseH = [2 3 7 11 12 10 10 6 4 4 2 3 2 2 2 2 1]
J = baseJ + 0.65 * z(109:125);           % baseJ = [0 ? 6 7 4 6 4 3 2 3 2 2 0 0 0 1 1]
```

- **Base curves.** For H, J, E the published value minus `b*z` is within 0.005 of an integer in 14, 16 and 10 of 17 rows (for H all 17 are within 0.008). The base is read off the published values, so the test is that this happens at all: 14 of 17 has a chance probability of about 7e-26 for one offset and scale (`checks.py`, item 7). `baseE` is `[0 ? 2 2 2 1 2 1 1 ? 0 ? 1 ? ? ? ?]` (`?` = no integer base fits).
- **Stream positions** (0-based): 0 (N), 1 (D), 15 (O), 25 (E), 50 (F), 52 (I), 75 (H), 108 (J), 125 (K), 493 (Q), 530 (P). The windows overlap (F and I share 15 draws), so the columns were not drawn one after another.
- **The paper does not say the values were simulated.**

`python replay.py` regenerates the stream in plain NumPy and prints, as its last line:

```
150 of 150 claimed cells reproduced in 11 columns.
```

`octave --no-gui --quiet replay.m` prints the same line (MATLAB itself uses `rng(0); randn`). A cell counts as reproduced when the published value is within 0.005 of the generated one; `compare.csv` holds the unrounded generated values.

## Published vs generated values

Italic published values do not reproduce; the generated value in parentheses is what the recipe gives and "&mdash;" means no integer base fits. "SEM" columns are labelled by the average column they follow. Time courses (column C is not shown: no window reproduces it):

<!-- TABLE1 -->
<table>
<tr><th rowspan="3">sheet row</th><th rowspan="3">time (min)</th><th colspan="6">control (Fig. 1c)</th><th colspan="8">Stx2KD (Fig. 1d)</th></tr>
<tr><th colspan="2">D: SEM, newcomer</th><th colspan="2">E: avg predocked</th><th colspan="2">F: SEM, predocked</th><th colspan="2">H: avg newcomer</th><th colspan="2">I: SEM, newcomer</th><th colspan="2">J: avg predocked</th><th colspan="2">K: SEM, predocked</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>6</td><td>-1</td><td><i>0.69</i></td><td><i>(1.14)</i></td><td>0.52</td><td>0.52</td><td>0.28</td><td>0.28</td><td>1.3</td><td>1.30</td><td><i>0.45</i></td><td><i>(0.33)</i></td><td>1.11</td><td>1.11</td><td>0.46</td><td>0.46</td></tr>
<tr><td>7</td><td>0</td><td><i>0.51</i></td><td><i>(-0.29)</i></td><td><i>0.66</i></td><td>&mdash;</td><td><i>0.22</i></td><td><i>(0.52)</i></td><td>2.29</td><td>2.29</td><td><i>0.48</i></td><td><i>(0.36)</i></td><td><i>1.09</i></td><td>&mdash;</td><td><i>0.27</i></td><td><i>(0.66)</i></td></tr>
<tr><td>8</td><td>1</td><td>0.8</td><td>0.80</td><td>1.85</td><td>1.85</td><td>0.2</td><td>0.20</td><td>7.24</td><td>7.24</td><td>0.75</td><td>0.75</td><td>4.61</td><td>4.61</td><td>0.46</td><td>0.46</td></tr>
<tr><td>9</td><td>2</td><td>0.61</td><td>0.61</td><td>2.15</td><td>2.15</td><td>0.22</td><td>0.22</td><td>10.91</td><td>10.91</td><td>1.29</td><td>1.29</td><td>6.45</td><td>6.45</td><td>0.61</td><td>0.61</td></tr>
<tr><td>10</td><td>3</td><td><i>0.42</i></td><td><i>(0.04)</i></td><td>1.61</td><td>1.61</td><td>0.5</td><td>0.50</td><td>11.9</td><td>11.90</td><td>0.48</td><td>0.48</td><td>4.88</td><td>4.88</td><td>0.19</td><td>0.19</td></tr>
<tr><td>11</td><td>4</td><td>0.35</td><td>0.35</td><td>1.44</td><td>1.44</td><td>0.88</td><td>0.88</td><td>10.71</td><td>10.71</td><td>0.88</td><td>0.88</td><td>5.3</td><td>5.30</td><td>0.45</td><td>0.45</td></tr>
<tr><td>12</td><td>5</td><td>0.62</td><td>0.62</td><td>1.43</td><td>1.43</td><td>0.31</td><td>0.31</td><td><i>10.14</i></td><td><i>(10.15)</i></td><td>0.67</td><td>0.67</td><td>4.62</td><td>4.62</td><td>0.38</td><td>0.38</td></tr>
<tr><td>13</td><td>6</td><td>1.75</td><td>1.75</td><td>0.47</td><td>0.47</td><td>0.59</td><td>0.59</td><td>6.1</td><td>6.10</td><td>1.14</td><td>1.14</td><td>3.08</td><td>3.08</td><td>0.26</td><td>0.26</td></tr>
<tr><td>14</td><td>7</td><td>1.47</td><td>1.47</td><td>0.6</td><td>0.60</td><td>0.44</td><td>0.44</td><td>4.79</td><td>4.79</td><td>0.37</td><td>0.37</td><td>2.93</td><td>2.93</td><td>0.58</td><td>0.58</td></tr>
<tr><td>15</td><td>8</td><td><i>0.28</i></td><td><i>(0.03)</i></td><td><i>0.5</i></td><td>&mdash;</td><td>0.78</td><td>0.78</td><td><i>3.59</i></td><td><i>(3.60)</i></td><td>0.76</td><td>0.76</td><td>1.73</td><td>1.73</td><td>0.54</td><td>0.54</td></tr>
<tr><td>16</td><td>9</td><td><i>0.62</i></td><td><i>(1.56)</i></td><td>0.72</td><td>0.72</td><td>0.23</td><td>0.23</td><td>2.35</td><td>2.35</td><td>0.94</td><td>0.94</td><td>1.87</td><td>1.87</td><td>0.51</td><td>0.51</td></tr>
<tr><td>17</td><td>10</td><td><i>0.39</i></td><td><i>(0.75)</i></td><td><i>0.22</i></td><td>&mdash;</td><td>0.51</td><td>0.51</td><td><i>3.41</i></td><td><i>(3.42)</i></td><td>1.14</td><td>1.14</td><td>1.21</td><td>1.21</td><td>0.3</td><td>0.30</td></tr>
<tr><td>18</td><td>11</td><td>0.48</td><td>0.48</td><td>0.62</td><td>0.62</td><td>0.64</td><td>0.64</td><td>1.88</td><td>1.88</td><td>1.29</td><td>1.29</td><td>1.89</td><td>1.89</td><td>0.67</td><td>0.67</td></tr>
<tr><td>19</td><td>12</td><td>0.75</td><td>0.75</td><td><i>0.2</i></td><td>&mdash;</td><td>0.78</td><td>0.78</td><td>2.11</td><td>2.11</td><td>0.78</td><td>0.78</td><td>0.54</td><td>0.54</td><td>0.55</td><td>0.55</td></tr>
<tr><td>20</td><td>13</td><td>0.43</td><td>0.43</td><td><i>1.01</i></td><td>&mdash;</td><td>0.89</td><td>0.89</td><td>1.42</td><td>1.42</td><td>0.23</td><td>0.23</td><td>0.9</td><td>0.90</td><td>0.46</td><td>0.46</td></tr>
<tr><td>21</td><td>14</td><td>0.46</td><td>0.46</td><td><i>0.98</i></td><td>&mdash;</td><td>0.52</td><td>0.52</td><td>1.43</td><td>1.43</td><td>0.49</td><td>0.49</td><td>0.31</td><td>0.31</td><td>0.5</td><td>0.50</td></tr>
<tr><td>22</td><td>15</td><td><i>0.42</i></td><td><i>(1.02)</i></td><td><i>0.28</i></td><td>&mdash;</td><td>0.13</td><td>0.13</td><td>1.05</td><td>1.05</td><td>0.38</td><td>0.38</td><td>0.7</td><td>0.70</td><td>0.46</td><td>0.46</td></tr>
</table>
<!-- /TABLE1 -->

Per-cell summary (Fig. 1e, f):

<!-- TABLE2 -->
<table>
<tr><th rowspan="3">sheet row</th><th colspan="4">predocked (Fig. 1e)</th><th colspan="4">newcomer (Fig. 1f)</th></tr>
<tr><th colspan="2">N: ctrl</th><th colspan="2">O: stx2kd</th><th colspan="2">P: ctrl</th><th colspan="2">Q: stx2kd</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>6</td><td>18.58</td><td>18.58</td><td>25.37</td><td>25.37</td><td>79.64</td><td>79.64</td><td>93.58</td><td>93.58</td></tr>
<tr><td>7</td><td>21.43</td><td>21.43</td><td>25.67</td><td>25.67</td><td>77.32</td><td>77.32</td><td>119.29</td><td>119.29</td></tr>
<tr><td>8</td><td>12.43</td><td>12.43</td><td>31.64</td><td>31.64</td><td>68.37</td><td>68.37</td><td>82.58</td><td>82.58</td></tr>
<tr><td>9</td><td>19.3</td><td>19.30</td><td>31.34</td><td>31.34</td><td>60.26</td><td>60.26</td><td>80.56</td><td>80.56</td></tr>
<tr><td>10</td><td>18.1</td><td>18.10</td><td>31.37</td><td>31.37</td><td>80.58</td><td>80.58</td><td>64.66</td><td>64.66</td></tr>
<tr><td>11</td><td>14.52</td><td>14.52</td><td>28.61</td><td>28.61</td><td><i>98.67</i></td><td><i>(58.67)</i></td><td><i>106.43</i></td><td><i>(106.42)</i></td></tr>
<tr><td>12</td><td>16.45</td><td>16.45</td><td>21.66</td><td>21.66</td><td>62.78</td><td>62.78</td><td>105.74</td><td>105.74</td></tr>
<tr><td>13</td><td>18.15</td><td>18.15</td><td>28.78</td><td>28.78</td><td>93.97</td><td>93.97</td><td>90.88</td><td>90.88</td></tr>
<tr><td>14</td><td>25.27</td><td>25.27</td><td>32.16</td><td>32.16</td><td>70.87</td><td>70.87</td><td>106.24</td><td>106.24</td></tr>
<tr><td>15</td><td>23.49</td><td>23.49</td><td>27.94</td><td>27.94</td><td>74.55</td><td>74.55</td><td>95.01</td><td>95.01</td></tr>
<tr><td>16</td><td>14.43</td><td>14.43</td><td>29.96</td><td>29.96</td><td>88.28</td><td>88.28</td><td>96.7</td><td>96.70</td></tr>
<tr><td>17</td><td>24.08</td><td>24.08</td><td>28.82</td><td>28.82</td><td>72.44</td><td>72.44</td><td>93.9</td><td>93.90</td></tr>
<tr><td>18</td><td>19</td><td>19.00</td><td>25.01</td><td>25.01</td><td>89.99</td><td>89.99</td><td></td><td></td></tr>
<tr><td>19</td><td>17.26</td><td>17.26</td><td>27.22</td><td>27.22</td><td></td><td></td><td></td><td></td></tr>
<tr><td>20</td><td>18.97</td><td>18.97</td><td>23.22</td><td>23.22</td><td></td><td></td><td></td><td></td></tr>
</table>
<!-- /TABLE2 -->

## Supporting observations (`python checks.py`)

1. **Legend p-values** (output item 2). A t-test on N and O gives p = 5.8e-08 (legend: "p<0.001"); on P and Q p = 0.0048 (legend: "p=0.0048"). The published p-values come from the sheet's values, including the P value the recipe does not give.
2. **Time courses vs summaries** (item 3). The sums of the per-minute averages (15.3, 43.2, 54.4, 82.6) are not the means of the per-cell summaries (18.8, 27.9, 78.3, 94.6), though the summary is "calculated from (c, d)". No derived column was found.
3. **Where cells differ** (item 5). The minute 0 row (row 7) differs in 6 of the 7 time-course columns with a recipe (all but H); no other row differs in more than 3.
4. **Chance level** (item 7 and `window_search.py`). Sliding each recipe over the other offsets of the first 3,000 draws gives at most 3 hits (5 once) against 10–16 at the used offset (`screen/window_search_output.txt`). Column C's best window has 5 of 17 hits.

## Published figure

`figure_dots.py` (needs PyMuPDF; output in `screen/figure_dots_output.txt`) reads the dots of Fig. 1e, f from the PDF's vector graphics (axes calibrated from the tick labels). Panel e matches: its 30 dots equal the sorted values of N and O within 0.05. Panel f does not: the 13 control dots equal the sorted values of P minus 3.1; of the 12 Stx2 KD dots, 8 equal the sorted values of Q plus 1.0 and four are 6 to 10 away. A t-test on the figure's dots gives p = 9.3e-05, not the printed 0.0048. A calibration error would shift both groups equally. Panels c, d were not compared.

## Not explained

- **P row 11:** published 98.67, generated 58.67 (the other 12 cells of P reproduce). **Q row 11:** 106.43 against 106.4246, one unit in the last digit off, not claimed.
- **D:** rows 6, 7, 10, 15, 16, 17, 22 differ (by up to 0.94). **F** row 7, **I** rows 6, 7, **K** row 7 differ.
- **E:** rows 7, 15, 17, 19–22 fit no integer base. **H:** rows 12, 15, 17 differ by 0.006–0.008 (generated 10.1458, 3.5978, 3.4175; published 10.14, 3.59, 3.41). **J:** row 7.
- **Column C** (17 cells): no window of the first 3,000 draws (`screen/window_search_output.txt`); a `rngdetect screen` of column C alone found nothing (`screen/out_C/`).
- Why cells differ is not known; neutral possibilities are values edited after generation, or a second source for some rows.
- Other sheets: 79 segments searched in the same way (`scan_other_sheets.py`), 14 marked, none examined further; I found none with the pattern of Fig. 1.

## Open checks

- Fig. 1c, d against the sheet; the logD columns S, T (23,059 and 24,059 values) were not searched, and the screen's findings list nothing for them.
- The 14 marked segments of the other-sheet scan.
- Whether the shifts in Fig. 1f come from the plotting or my axis calibration.
- No earlier version found (two Europe PMC searches: title words; senior author).

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, supplementary spreadsheet, 2026-11-14).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match; it does not establish how or why the values entered the paper.

## Technical notes

MATLAB's `randn` is a 256-layer ziggurat on the Mersenne Twister (seed 5489 for `rng(0)`), two 32-bit words per attempt. `replay.py` re-implements it on NumPy's `RandomState(5489)` word stream; its first draws (0.5377, 1.8339, −2.2588, 0.8622) equal MATLAB's documented values. Parameters are the roundest `a`, `b` that reproduce every reproduced cell of a window. Kit blocks: N (F1B1), O (F1B2), F rows 8–22 (F1B3), I rows 8–22 (F1B4), P (F1B5), Q (F1B6); the kit counts Q row 11 via its looser tolerance (0.05). D, E, H, J, K and F row 6 were not in the screen's findings.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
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
| F1B1 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'Summary of fusion events of predocked (e) and newcomer (f) g | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–14 | — of 15 |
| F1B2 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'stx2kd' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 15–29 | — of 15 |
| F1B3 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'SEM' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 52–66 | — of 15 |
| F1B4 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'SEM' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 54–68 | — of 15 |
| F1B5 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'newcomer' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 530–542 | — of 12 |
| F1B6 | 41467_2022_33986_MOESM4_ESM.xlsx [Fig.1], column 'stx2kd' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 493–504 | — of 12 |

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
| `Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events.csv`, `fig1_logD_S_T.csv` | transcribed sheet "Fig.1" (written by `transcribe_source.py`) |
| `replay.py`, `replay.m`, `zig_randn_from_state.m`, `mt19937_seed5489_state.txt` | the replay in NumPy and MATLAB/Octave |
| `compare.csv`, `not_reproduced.csv` | reproduced cells; differing cells of the same columns |
| `checks.py` | checks that need no generator |
| `window_search.py`, `scan_other_sheets.py`, `figure_dots.py`, `readme_tables.py` | searches, figure dots, README tables |
| `screen/` | saved outputs of those scripts and of `rngdetect screen` on column C |
| `rngdetect_replay_kit/` | the detector's replay kit |
| `sources/` | article PDF and workbook; not committed |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This work was supported by a grant from the Canadian Institute of Health Research (CIHR PJT-159741) to H.Y.G. Some of the equipment used in this study was supported by the 3D (Diet, Digestive tract and Disease) Centre funded by the Canadian Foundation for Innovation and Ontario Research Fund, project number 19442."
