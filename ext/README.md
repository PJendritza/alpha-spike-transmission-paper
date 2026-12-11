# External MATLAB dependencies

Install the tools needed for your chosen analysis and add them to the MATLAB path. Several scripts also search for packages installed locally under this folder.

| Dependency | Use |
| --- | --- |
| `circ_corrcl` from CircStat and `fdr_bh` | Circular–linear correlation and false-discovery-rate correction, respectively |
| `shadedErrorBar`, `cline`, `colorcet` and `crameri` | Plotting helpers and colormaps |
| `SGLX_readMeta` from SpikeGLX Datafile Tools | Metadata for raw LFP access |
| Lab functions `getConfig`, `getSessionList` and `loadSession` | Session configuration, recording lists and raw session loading |
| Lab functions `getSTA` and `discretizeSpkT` | Intermediate processing in `getRTalphaCorr.m` |

For the 500-ms ACG recomputation, set `ALPHA_LAB_CODE_DIR` to the lab code directory. The pooled PPC and ACG scripts also read this variable for optional MATLAB path setup.
