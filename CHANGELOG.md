
# MPQC Change-Log

### 2026/12/30
 * NEW FEATURE: `mpqc.plot.uniform_slide` supports ScanImage multi-ROI (mROI) images. Sumiya Kuroda

### 2026/12/15
 * NEW FEATURE: `mpqc.analyse.compute_quantalsize` takes an optional `known_zero` input, the pixel
   value at zero signal. When supplied, it is used as the zero level when converting to photons, in
   place of the X-intercept of the fit. The fit intercept is then the detector noise floor, returned
   as `noise_floor_var` and `noise_floor_photons`. This matters for noisy detectors such as SiPMs,
   where the X-intercept falls below the true zero and photon counts are inflated.
   `mpqc.analyse.get_quantalsize_from_file` passes the ScanImage channel offset as `known_zero`, or
   zero if the offset was subtracted at acquisition. Rob Campbell.

### 2026/12/09
 * DEV: `mpqc.yaml` is now pure MATLAB (`ReadYaml`, `WriteYaml`, `private/resolveScalar`), taken from
   BakingTray. This removes snakeyaml and the Java class path problems it caused. Anchors, aliases,
   tags, and multiple documents are no longer supported. A missing file now gives a warning and an
   empty structure. Rob Campbell.

### 2026/09/15
 * NEW FEATURE: `mpqc.record.MDFbackup` saves a timestamped copy of the ScanImage machine data file
   into today's data directory. ScanImage writes a new MDF each time it opens with no backup, so
   this protects against losing wiring settings after DAQ problems. Isabell Whiteley
   [PR #152](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/152).
 * `mpqc.plot.lens_paper` now supports multi-channel TIF images. Sumiya Kuroda
   [PR #149](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/149).

### 2026/07/27
 * First write of the YAML file has the curly bracket format throughout, including for empty fields. 
   This makes hand editing easier. 

### 2026/07/23
 * BUGFIX: Grid image was incorrectly rotated. 
 * DEV: `mpqc.interfaces.UniformSlideLive` creates a live preview version of the 
    uniform slide. This maybe will need to be moved to a better location. But it works
    for now, and it does help with alignment. 


### 2026/07/22
 * Disable blanking during uniform slid recording. These bright slides can induce enormous amp ringing that 
  create artifacts that look problematic at brighter signal levels, but are electrical rather than optical.

### 2026/07/22
 * Disable blanking during uniform slid recording. These bright slides can induce enormous amp ringing that 
  create artifacts that look problematic at brighter signal levels, but are electrical rather than optical.


### 2026/06/23
 * Prompts to edit default fields in YAML. More graceful failure if YAML is broken.
 * Bugfix so microscope name returned without funny characters.
 * `mpqc.settings.findSettingsFile` with no output argument now prints the settings-file path.

### 2026/06/04
* BUGFIX: Correctly handle standard source data with multiple channels.
* BUGFIX: Ensure PMT gains are displayed on the x axis.

### 2026/06/02
* PDF report generator updated to include power data and standard light source plots. Isabell Whiteley [PR #131](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/131).

### 2026/05/13
* Power recording GUI now prompts to save data when the figure is closed without saving. Isabell Whiteley [PR #121](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/121).

### 2026/04/23
 * BUGFIX: Fix typo that was causing numGains to not work for record.lens_paper

### 2026/04/15
* BUGFIX: `analyse.get_quantalsize_from_file` now fails gracefully if one of the channels does not work.

### 2025/04/02
* New ThorlabsPowerMeter class supporting PM100D, PM101, S425C, and S121C sensors. Isabell Whiteley [PR #97](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/97).

### 2026/03/17
* Merged in longitudinal electrical noise plots. 
* Bidi scanning disabled in bead stack recordings.
* Laser power is set to zero after completing a power series.

### 2026/03/10
* `measurePSF` reports to user if the Curve Fitting or Image Processing toolbox is not installed. 

### 2026/02/11
* Power meter zeroing function added. ThorlabsPowerMeter updated and tested on PM100D. Isabell Whiteley [PR #114](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/114).

### 2025/12/04
* Allow serial number of equipment to be numeric only. 
* Merge dev into master

### 2025/12/01
* Major improvements to power measurement to allow users to specify which beams to calibrate, if there are multiple beams configured. Sumiya Kuroda [Issues #108](https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/issues/108).

### 2025/06/18
* UPDATE: Convert power measurement code to a class and add features to enable automation 
     of power measurements. Streamline how the interface to the power meter is handled. RAAC

### 2025/03/07
* NEW: Add facility for checking calibrated power at the sample plane automatically. Isabell Whiteley [PR #95]([https://github.com/SWC-Advanced-Microscopy/multiphoton-qc/pull/95).

### 2025/02/27
* Run lens paper and standard source without ScanImage offset subtraction. 

### 2025/02/24
* NEW: filter uniform slide more aggressively, which is needed for cases with uniform images
* BUGFIX: correctly display photon counts in lens paper data where multiple channels were acquired at once.
* BUGFIX: if weighted fit fails do a Huber fit.
* BUGFIX: correctly loads ScanImage TIFFs from systems with 2 beams
* BUGFIX: deal nicely with low photon counts.
* Minor improvements to lens paper recorder.

### 2025/02/17
Merge of a bunch of recent changes by Rob Campbell
* BREAKING CHANGE! Renamed repo to multiphoton-qc, mpsf -> mpqc. Your settings file will
  now need to be renamed `MPQC_SystemSettings.yml`.
* General doc text tidying. 
* Add `CONTRIBUTION_GUIDELINES.md`
* Made a standalone `CHANGELOG.md` and tidied it and improve formatting.
* Lens paper function now saves all channels.
* Standard source and lens paper produce more similar data (same pixel size)
* Dark noise is longer recorded along with electrical noise.
* Electrical noise function now saves all available channels automatically. 
* Added simple code in `tools` for converting the standard source to photons. 

### 2024/07/19
* NEW FEATURE: `mpsf.record` functions now all accept parameter/value pairs via standard interface.
Inputs that are required not supplied when the function is called are requested interactively at the CLI. Isabell Whiteley [PR #70](https://github.com/SWC-Advanced-Microscopy/measurePSF/pull/70).

### 2024/07/05
* Updates to standard light source. Plotting of said. Bugfixes.

### 2024/06/14
* NEW FEATURE: Add standard light source function. Add dark noise to electrical noise.

### 2024/05/23
* Implement a more elaborate microscope settings (parameters) system.

### 2023/07/31
* NEW FEATURE: Integrate functionality of making PDF reports, uniform slide analyses, and plots of lens paper. 

### 2022/08/02
* NEW FEATURE: Add function for imaging electrical noise and document protocol.

### 2022/08/01
* NEW FEATURE: Add functions for recording lens paper and uniform slides.

### 2020/02/19
* Add tiff stack name to title of top right plot.

### 2020/02/18
* Tidy `measurePSF` PDF and add dummy values to demo mode.

### 2020/02/18
* Bug fixes, check coarse z acquisition works, add PDF saving.

### 2020/02/12
* Bugfixes

### 2020/01/30
* Add `mpsf_tools.meanFrame` for displaying a rolling frame average.

### 2020/01/14
* Add button that allows the current image to be saved to the desktop.

### 2020/01/14
* Add edit boxes and checkboxes to allow the user to modify on the fly what would otherwise have been input arguments.

### 2020/01/14
* Get voxel size from ScanImage TIFF header.

### 2020/01/14
* If no input args to `measurePSF`, bring up the load GUI.

### 2020/01/13
* Convert Grid2MicsPerPixel to a class and add buttons to interact with SI.

### 2020/01/08
* Grid2MicsPerPixel optionally can extract the grid image directly from ScanImage.

### 2018/11/09
* Add `record.PSF`

### 2017/11/28
* Simple GUI for interactive cropping of a desired bead.

### 2017/11/28
* Improve output data and don't display FWHM for directions in which the user defined no microns per pixel.

### 2017/11/27
* Convert `measurePSF` to a class so adding new features is easier.
