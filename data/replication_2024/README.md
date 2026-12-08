# Replicating the 2024 SPICE deconvolution (AraSim side)

This folder and the `REPLICATE_2024*` setup-file keys let the **current** AraSim reproduce the response that AraSim
`b44a913` / `8cf2f36` (August 2024) gave to Justin Flaherty's 2024 SPICE deconvolution. Verified for A1 run 13249,
event 19820: per-pair psiReco agrees to 3e-4 deg and the deconvolved waveforms to a residual power of 1e-9 or less
(full record: AraPolReco `issues_report/replicating_2024.pdf`).

Everything defaults to current behaviour. Nothing changes unless a `REPLICATE_2024*` key is in the setup file.

## Setup-file keys

`REPLICATE_2024=1` turns on every item below that is not set explicitly; e.g. `REPLICATE_2024=1` plus
`REPLICATE_2024_TRANSM=0` gives everything except the constant transmittance (useful for attributing effects).

| key | 2024 behaviour | kind |
|---|---|---|
| `REPLICATE_2024_SPLITTER` | splitter `1/sqrt(10^-0.34)` (A1-3), `1/sqrt(10^-0.14)` (A4-5) instead of `sqrt(...)` | bug (fixed upstream) |
| `REPLICATE_2024_GAIN_FILES` | ANTENNA_MODE 5 reads `antennas/realizedGain/` here: the b44a913 Kansas tables (60 freqs, 83.33-1066.67 MHz, no `n :` line); their SWR values < 1 are read as 1/SWR (same transmittance) | data change |
| `REPLICATE_2024_TRANSM` | transmittance fixed at its 1016.67 MHz value (60-frequency tables only) | bug: `freq_step = 56` wrap-around |
| `REPLICATE_2024_LOWBINS` | gain/phase rows 0-3 (83.33-133.33 MHz) hold rows 56-59 (1016.67-1066.67 MHz) | bug: same wrap-around |
| `REPLICATE_2024_GAIN_EXTRAP` | linear gain extrapolation below the first table frequency (pre-`fad9044`) | change |
| `REPLICATE_2024_ELECT_BANDPASS` | 150-850 MHz tanh window on the electronics amplitude (pre-`3afacb4`) instead of a 4th-order Butterworth on the complex response | change |
| `REPLICATE_2024_ELECT_PHASE` | with `ELECTRONICS_ANTENNA_CONSISTENCY=1`, keep the phase of `In_situ_Electronics_A<s>_C<c>.csv` (pre-`d46830d`) instead of `ARA_Electronics_TotalGain_TwoFilters.csv` | change |
| `REPLICATE_2024_STATION_DATA` | noise models (`noise/`), in-situ electronics (`gain/`) and trigger masks (`trigger/`) from this folder | data change |
| `REPLICATE_2024_NOISE_FIGURE` | amplifier noise figures from `amplifierNoiseFigures/` here (A1: the d7e5238 file is 100-10000x larger below ~145 MHz) | data change |
| `REPLICATE_2024_FREQ_GRID` | gain-table segment found with the hard-coded grid `freq_init = 83.333`, `freq_width = 16.667` MHz. Current AraSim uses the 2-decimal file labels (83.33, 16.67), whose 0.0033 MHz/step drift puts the bin just above a table frequency into the previous segment (8 bins in 100-500 MHz, up to ~0.1% in amplitude and ~1 deg in phase; every table point above ~700 MHz) | current bug (minor) |

The wrap-around (both bug items): 2024 AraSim hard-coded `freq_step = 56` for ANTENNA_MODE 5/6 while the Kansas
tables had been updated to 60 frequencies. Each receiver read wrapped around: rows 0-3 got the last four blocks, and
the frequency array briefly started at 1016.67 MHz when the transmittance was interpolated, so T(f) = T(1016.67 MHz)
at every frequency. The transmitter file (56 frequencies, read last) then restored the frequency array.

Files that no longer exist in current `data/` (A1 configs 4 and 5) are taken from this folder automatically, with a
note on stderr, even without `REPLICATE_2024_STATION_DATA`, so 2024 setups with `DETECTOR_STATION_LIVETIME_CONFIG=5`
run.

## What is in this folder

Copied from the `8cf2f36` checkout; only files that differ from current `data/` or were removed since. Gain tables
are gzipped (AraSim detects gzip by content). Station-specific PA files are not included.

## Use

1. Build this AraSim. `Settings` and `Detector` gained members, so rebuild everything that includes their headers
   (AraSim itself, and AraPolReco's `deconvolveWaveform` / `calculatearrivaldir_interf` against this checkout).
2. `ARA_SIM_DIR` = this checkout.
3. Add `REPLICATE_2024=1` to the setup file (or individual keys). AraSim prints the resolved items:
   `REPLICATE_2024 items: SPLITTER=1 GAIN_FILES=1 ...`.
4. AraPolReco needs its own 2024 switches (`POLRECO_REPLICATE_2024=1`) and the 2024 pipeline settings; see
   `replicating_2024.pdf`.

Not emulated: `freq_step = 56` also made gain zero above 1000 MHz; irrelevant at 0.5 ns sampling (Nyquist 1000 MHz).

## Checksums (md5 of the content)

```
c455bd62bc034eec7d57b8a86a893f15  amplifierNoiseFigures/amplifierNoiseFigure_A1.csv
d8dd4c422f0f9844e7c05002d7fcaad2  antennas/realizedGain/ARA_BVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz (decompressed)
9a8f37440c6677ccae4d3b8f79b4428c  antennas/realizedGain/ARA_Hpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz (decompressed)
5100bbfd139ab8644615e0e982013827  antennas/realizedGain/ARA_TVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz (decompressed)
6e5ccf0f580fe8f56538c3f4a65a2363  gain/In_situ_Electronics_A2_C1.csv
a89aa0c076bd968a1f079f1d6b60342d  gain/In_situ_Electronics_A2_C2.csv
8131161f01b27457f142cc227167a7fb  gain/In_situ_Electronics_A2_C3.csv
05611f5eaebb99c8b277b9a22ba74929  gain/In_situ_Electronics_A2_C5.csv
8ed408a0f842394b5a7ff02dbb658438  gain/In_situ_Electronics_A2_C6.csv
3a73288254a55d8b434b0a7d81cb70f9  gain/In_situ_Electronics_A3_C2.csv
c7bed1de31007708265f71ff980996e9  gain/In_situ_Electronics_A3_C3.csv
5e6e2d6f0180dba0d3a1c5e895a38c7b  gain/In_situ_Electronics_A3_C4.csv
c1987ac53fd450f637a90b0e786f91f2  gain/In_situ_Electronics_A3_C5.csv
e88f5a7011fc28cd11005fd447d496af  gain/In_situ_Electronics_A3_C7.csv
640425f8aec1d875f2406425576408ab  noise/sigmavsfreq_A_1_config_1.csv
35fc5f3a4851666f9596d6a4b1ab2819  noise/sigmavsfreq_A_1_config_2.csv
e0cb207125d9f261bd8ecda3204509ed  noise/sigmavsfreq_A_1_config_3.csv
29ef23192adb20cb201d7a9b7e1a5e92  noise/sigmavsfreq_A_1_config_4.csv
944acb2db24a1a3c37ce30753d53ddc5  noise/sigmavsfreq_A_1_config_5.csv
29fc4e37ed9fb717ff50cb873f41b814  noise/sigmavsfreq_A_2_config_1.csv
8d3bea4b51326d29f92e62d3e30bb6fb  noise/sigmavsfreq_A_2_config_2.csv
1159a807264f0c958e68efceb870d753  noise/sigmavsfreq_A_2_config_3.csv
8c6a95a54be59c65dc933fe209f0ec73  noise/sigmavsfreq_A_2_config_5.csv
2b4b5c2ca65815c5706af53bd3001ac0  noise/sigmavsfreq_A_2_config_6.csv
ac2c3efc3e552f9d6ae7815631209631  noise/sigmavsfreq_A_3_config_2.csv
f85dd297a444f441cc17327de12e2bdd  noise/sigmavsfreq_A_3_config_3.csv
b09c4d3827c1f6a1071a82887000cffc  noise/sigmavsfreq_A_3_config_4.csv
4a8071b9ebd419a8aa887fa8ac62efcb  noise/sigmavsfreq_A_3_config_5.csv
1e5a8b4f5041dae45bdbd50ea89dbdec  noise/sigmavsfreq_A_3_config_7.csv
fd8dc4f19a702508aba08a797640990e  noise/sigmavsfreq_A_5_config_1.csv
5cca4d3763d18f596f798cb8d3b7b97e  noise/sigmavsfreq_A_5_config_2.csv
a5fc9cdc72091428586fae76359d72f3  trigger/delays_masking_A1_C1.csv
66777a83972c8fa5b890b8485960776c  trigger/delays_masking_A1_C2.csv
a5fc9cdc72091428586fae76359d72f3  trigger/delays_masking_A1_C3.csv
8bdc8157743f861e6d2b3f10194b76e0  trigger/delays_masking_A1_C4.csv
8bdc8157743f861e6d2b3f10194b76e0  trigger/delays_masking_A1_C5.csv
c4d9f24c433538a84afe34165c045709  trigger/delays_masking_A3_C8.csv
c4d9f24c433538a84afe34165c045709  trigger/delays_masking_A3_C9.csv
51f00d67871378a1c34bbfa77a7ce4eb  trigger/delays_masking_A4_C1.csv
95b3eaeb7ad49c8f6500c9fa724e09c0  trigger/delays_masking_A4_C2.csv
95b3eaeb7ad49c8f6500c9fa724e09c0  trigger/delays_masking_A4_C3.csv
95b3eaeb7ad49c8f6500c9fa724e09c0  trigger/delays_masking_A4_C4.csv
```
