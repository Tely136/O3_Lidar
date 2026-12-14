# ozone_lidar
ozone retreival from the ozone lidar

### Aerosol correction

Pass aerosol settings as the third argument to `process` to enable the
iterative Kuang et al. (2011) correction. Set the same struct in
`o3_process.m` to enable it for batch processing. For example:

```matlab
aerosol = struct('start_km',1.2,'reference_km',6,'reference_beta',1.67e-7);
out = process(input_path,output_path,aerosol);
```

Choose the lower limit where the far-range offline photon-count signal is
fully overlapped and usable, and set the offline aerosol backscatter at the
reference altitude in m⁻¹ sr⁻¹. The inversion uses a lidar ratio of 60 sr
and an Ångström exponent of 0.5. The retrieved aerosol profile supplies the
near- and far-range corrections before ozone merging.

`out.aerosol` records the offline aerosol backscatter and the ozone
number-density adjustments. NaNs in the adjustments indicate bins that
retain the Rayleigh-only retrieval, including bins without a full derivative
window and profiles where the inversion fails to converge. The existing
photon-count uncertainty budget excludes uncertainty in the aerosol correction.

### Cloud screening

Pass cloud settings as the third argument to `process`, or set
`cloud_settings` in `o3_process.m` for batch processing.
To enable both features, pass aerosol settings third and cloud settings fourth.

```matlab
cloud_settings = struct('range_km',[0.5 10],'frame_length',11,...
    'positive_threshold',0.01,'negative_threshold',0.01);
out = process(input_path,output_path,cloud_settings);
out = process(input_path,output_path,aerosol,cloud_settings);
```

The peak thresholds are positive magnitudes in m⁻¹ and the frame length is
an odd number of bins used for smoothing and differentiation. The peak
thresholds above are starting values. The cloud top uses Li's −0.002 m⁻¹
gradient threshold.

`out.cloud` contains the range-corrected log-signal gradient, the cloud mask,
and the base and top altitudes (km) of each detected layer. Cloud bins are
excluded from signal merge fits. Ozone bins whose derivative windows touch a
detected cloud are also screened.
