# Analysis inputs and outputs

Paths are relative to the repository root unless a configuration field is shown. Put prepared inputs at the paths used by the script you want to run. The scripts mix per-session generation with pooled analysis and plotting. With existing pools, start at the pooled-data load section where the script provides one. The ACG pooling script uses per-session ACG files. Figures can be exported to a local `figures/` directory.

| Path or setting | Expected contents or purpose | Where used |
| --- | --- | --- |
| `data/poolData_ppc.mat` | Pooled spike–field coupling and power data, variable `poolPPC` | `Figure_PPC_pooled.m` and `Figure_nNeurons_AreaMap.m` |
| `data/poolData_acg.mat` and `data/poolData_acg_500ms.mat` | Outputs for the pooled ACG and 500-ms spectral analyses | `Figure_ACG_pooled.m` and `Analysis_ACG_peak_frequency.m`, respectively |
| `data/poolData_trt.mat` | Prepared pooled reaction-time data, variable `pooltrt` | `Figure_poolRTalphaCorr.m` loads this in the prepared-data section. The session-pooling section saves into `cfg.codeDir/statistics/pooldata/`. |
| `data/probeLocationData.mat` and `data/RecLoc_Coal_21072026_areaMapData.mat` | Prepared probe locations and cortical area outlines | `Figure_nNeurons_AreaMap.m` |
| `data/<sessionID>_cfg.mat` and `data/<sessionID>_LFPstruct.mat` | Session config `cfg` and processed LFP `lfps` for the selected example penetration | `Figure_Example_LFP_HighLowAlphaSegments_and_PhaseBins.m` |
| `data/prepared/statistics/pooldata/poolData_CONDIFF_struct.mat` | Main mean-based efficacy pool, variable `poolConDiff` | `Figure_FR_and_eff_low_vs_high_alpha.m` and `Figure_Delay_vs_Distance.m` |
| `data/prepared/statistics/pooldata/poolData_CONDIFF_EQ_struct.mat` and `poolData_CONDIFF_SPONT10MIN_struct.mat` | Presynaptic spike-count-matched and spontaneous-data controls, respectively | `Figure_FR_and_eff_low_vs_high_alpha.m` |
| `data/prepared/statistics/pooldata/poolData_con.mat` | Full-session connectivity pool, variable `poolcon`. Use the same analysis cohort as the efficacy pool when joining pairs. | `Figure_Delay_vs_Distance.m`. The example CCG and efficacy functions locate the same filename under `cfg.codeDir/statistics/pooldata/`. |
| `data/prepared/statistics/pooldata/poolData_condiffPhase_12bins_upper70pctile.mat` | Prepared 12-bin high-alpha phase pool, variable `poolConDiffPhase` | `Figure_EfficacyPhase_and_Hysteresis.m` in the pooled-data section |
| `data/pool-fallback/` | Optional mirror for the same `poolData_CONDIFF*_struct.mat` filenames. Use the same mean-based pools as in the primary location. | `Figure_FR_and_eff_low_vs_high_alpha.m` |
| `cfg.codeDir/statistics/output/<sessionID>/` | Per-penetration `_PPCStruct.mat`, `_ACGStruct.mat`, `_LFPstruct.mat`, `_TRTstruct.mat`, `_SACCSESSstruct.mat`, `_staConData.mat`, `_CONDIFF*_struct.mat` and `_CONDIFFPHASEstruct_upper70.mat` files, depending on the script | Session-level processing and pooling scripts. If you use the layout above for prepared session files, point `cfg.codeDir` to `data/prepared/`. |
| `ALPHA_LAB_CODE_DIR` | MATLAB code folder containing `getConfig.m` for optional path setup and `getSessionList.m` for the 500-ms ACG recomputation. The latter also checks `statistics/output/<sessionID>/` under this root for a legacy ACG to compare. | `Figure_PPC_pooled.m`, `Figure_ACG_pooled.m` and `Analysis_ACG_peak_frequency.m` |
| `cfg.datapath`, `cfg.datapathRaw` and session metadata | Sorted spike data, behavioral/eye data and recording locations such as `session01_g0_tcat.<probe>.lf.bin` and `*.lf.meta`. The 500-ms ACG script reads `clu.mat` and uses the LFP file size to determine the recording window. | Recording-level processing and example scripts. The `data/recordings/` placeholder in the pooled Fig. 3 section is a configuration value. |
| `figures/` and `cfg.codeDir/figures/RTalphaCorr/` | Main PDF exports and intermediate RT diagnostic PNGs, respectively | Figure scripts and `getRTalphaCorr.m` |

The main efficacy reader and generator use `_CONDIFF_struct.mat` with the underscore. The final save section of `Figure_Example_CCGs.m` still writes the historical example filename `_CONDIFFstruct.mat`. These are distinct files.
