# Alpha rhythm and spike transmission

Analysis and figure code for “Fewer but more effective spikes during a cortical rhythm in primates” (Jendritza & Reynolds, 2026). [Read the preprint on bioRxiv](https://doi.org/10.64898/2026.12.09.772377).

## Find the code

| Manuscript analysis | Start here |
| --- | --- |
| Fig. 1 · Recording sites, example traces, spike–field coupling and autocorrelograms | [Recording sites](Figure_nNeurons_AreaMap.m), [example traces](Figure_ExampleLFPandSpikes_pooled.m), [phase coupling and power spectra](Figure_PPC_pooled.m), [pooled autocorrelograms](Figure_ACG_pooled.m), [500-ms ACG frequency analysis](Analysis_ACG_peak_frequency.m) |
| Fig. 2 · Reaction time and eye traces | [Pooled reaction-time analysis](Figure_poolRTalphaCorr.m), [example eye trace](Figure_ExampleTrialEyeTrace.m) |
| Fig. 3 · Firing rates and spike transmission efficacy | [High versus low alpha](Figure_FR_and_eff_low_vs_high_alpha.m), [distance versus delay](Figure_Delay_vs_Distance.m), [example cross-correlograms](Figure_Example_CCGs.m) |
| Fig. 4 · Phase-resolved firing rates and efficacy | [Phase-resolved analysis and hysteresis](Figure_EfficacyPhase_and_Hysteresis.m), [example alpha and phase bins](Figure_Example_LFP_HighLowAlphaSegments_and_PhaseBins.m) |
| Supplementary Fig. 1 · Reaction-time cutoff control | [Pooled reaction-time analysis](Figure_poolRTalphaCorr.m), final RT-cutoff section |
| Supplementary Fig. 2 · Firing-rate changes by recording penetration | [High versus low alpha](Figure_FR_and_eff_low_vs_high_alpha.m), firing-rate differences by penetration |
| Supplementary Fig. 3 · Synaptic efficacy controls | [High versus low alpha](Figure_FR_and_eff_low_vs_high_alpha.m). Select `_CONDIFF_EQ_struct` for the presynaptic spike-count-matched control or `_CONDIFF_SPONT10MIN_struct` for the spontaneous-only control. |

Shared preprocessing and pooling functions are in the repository root. [Connectivity analysis](analysis_connectivity/) contains cross-correlogram calculations and baseline predictors, connection detection, and the functions that estimate transmission efficacy by alpha amplitude and phase. The spike-count-matched control is implemented in [getEfficAlphaLowVsHigh_equalized_nSpikes_control.m](analysis_connectivity/getEfficAlphaLowVsHigh_equalized_nSpikes_control.m).

## Setup and inputs

Use the repository root as the MATLAB current folder. Add `analysis_connectivity/` and any required external dependencies to the MATLAB path. Create `figures/` before running sections that export figures. MATLAB toolboxes used include Signal Processing Toolbox and Statistics and Machine Learning Toolbox.

See [data/README.md](data/README.md) for the expected filenames and variables, and [ext/README.md](ext/README.md) for upstream dependencies. The repository contains code and documentation. Running individual analyses requires their prepared inputs. Rebuilding the inputs from recordings also requires session configuration and lab loaders.
