# ozone_lidar
ozone retreival from the ozone lidar

### Cloud screening

Pass cloud settings as the third argument to `process`, or set
`cloud_settings` in `o3_process.m` for batch processing.

```matlab
cloud_settings = struct('range_km',[0.5 10],'frame_length',11,...
    'positive_threshold',0.01,'negative_threshold',0.01);
out = process(input_path,output_path,cloud_settings);
```

The peak thresholds are positive magnitudes in m⁻¹ and the frame length is
an odd number of bins used for smoothing and differentiation. The peak
thresholds above are starting values. The cloud top uses Li's −0.002 m⁻¹
gradient threshold.

`out.cloud` contains the range-corrected log-signal gradient, the cloud mask,
and the base and top altitudes (km) of each detected layer. Cloud bins are
excluded from signal merge fits. Ozone bins whose derivative windows touch a
detected cloud are also screened.
