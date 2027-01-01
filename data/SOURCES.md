# Data sources

Every file in this directory was obtained from a public source. Nothing here
was reconstructed from memory, and no value was altered after transcription.

## Wonji-Shoa steam turbine cogeneration plant (Ethiopia)

| Item | Value |
|---|---|
| Authors | Shumet Sendek Sharew, Alessandro Di Pretoro, Abubeker Yimam, Stéphane Negny, Ludovic Montastruc |
| Title | Combining Exergy and Pinch Analysis for the Operating Mode Optimization of a Steam Turbine Cogeneration Plant in Wonji-Shoa, Ethiopia |
| Journal | Entropy (MDPI), volume 26, issue 6, article 453 |
| Year | 2024 (published 27 May 2024) |
| DOI | https://doi.org/10.3390/e26060453 |
| URL fetched | https://www.mdpi.com/1099-4300/26/6/453/htm |
| Retrieved | 2026-12-31 |
| Licence | Creative Commons Attribution (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/ ("© 2024 by the authors. Licensee MDPI, Basel, Switzerland.") |

### What the data are

The paper analyses an existing 31.5 MW steam turbine cogeneration plant that
supplies electricity to the national grid and steam to the Wonji-Shoa sugar
factory. The plant was simulated in ProSimPlus v3.7.6; the authors acknowledge
the Wonji-Shoa Sugar Factory and the Wonji Research Center "for enabling the
use of factory operational data for this study". The stream tables are
therefore simulation results for a real plant based on its operating data,
not direct plant measurements.

### Files

| File | Source in the paper | Content |
|---|---|---|
| `wonji_shoa_scenario_I.csv` | Appendix A, Table A1 "Stream result data for the HEN (Scenario I, cf Figure 2)" | 20 streams, Grid ON / Factory ON |
| `wonji_shoa_scenario_II.csv` | Appendix A, Table A2 "Stream result data for the HEN (Scenario II, cf Figure 3)" | 18 streams, Grid ON / Factory OFF |
| `wonji_shoa_scenario_III.csv` | Appendix A, Table A3 "Stream result data for the HEN (Scenario III, cf Figure 4)" | 11 streams, Grid OFF / Factory ON |
| `wonji_shoa_published_targets.csv` | Table 3 "Maximum heat energy recovery for the hot and cold sides" (columns Minimum and Maximum) and Table 4 "Maximum heat energy recovery and integration potential" (rows Max energy recovery and Pinch temperature) | published minimum hot and cold utility, total duties, maximum energy recovery and pinch temperature for the three scenarios |

The stream files keep the published columns and units: stream number, type
(Hot/Cold), state (L, V, LV), heat capacity flowrate m·Cp [MW/°C], inlet and
outlet temperature [°C] and heat load Q [MW]. The minimum temperature
difference stated in the paper (Section 4.1) is 10 °C.

### How the transcription was done

The article HTML was downloaded from the URL above and the table cells were
extracted with a script (Python `html.parser`), not retyped. Only the layout
was changed (CSV, ASCII column names, comment header).

### Notes on the source

These are properties of the published numbers, recorded here so that users of
the files are aware of them. The files reproduce the paper as published.

- In Table 3 the row order is Cold then Hot; "Minimum" is the utility target
  and "Maximum" the duty without heat recovery.
- Section 4.1 of the paper gives, for Scenario III, "Q_H,min = 108.73 MW and
  Q_C,min = 49.10 MW", which differs from Table 3 (Hot minimum 49.10 MW, Cold
  minimum 53.97 MW). The Table 3 values are used here; they are the ones
  consistent with Table A3 and Table 4.
- For Scenario II the sums of the Q column of Table A2 (hot 117.65 MW, cold
  145.20 MW) differ from the "Maximum" values of Table 3 (118.57 MW and
  147.64 MW), and the Table 3 and Table 4 values do not satisfy
  minimum = maximum - recovery (147.64 - 36.88 = 110.76 MW, published
  108.73 MW). Scenarios I and III are consistent to the printed precision.
- Several condensing streams are listed with a temperature change of
  0.01-0.02 °C. With temperatures rounded to two decimals (Tables A2, A3) the
  product m·Cp × ΔT does not always reproduce the listed Q (for example
  stream 5 of Scenario II: 640.273 × 0.02 = 12.81 MW against Q = 6.4027 MW).
  The heat load Q is therefore the more reliable column for those streams.
