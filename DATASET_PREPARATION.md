# Dataset preparation (editor item E5)

This describes how the analysis file N2_43condition_readings.csv is produced from the
laboratory records, so that the data can be rebuilt from the raw readings.

## 1. Raw records
- Each breakdown shot is recorded as the peak value shown by the AC peak voltmeter on the
  control panel, in kV. The meter is labelled "AC PEAK VOLTMETER"; the value is not RMS.
- Each gap-pressure condition has ten successive shots. A ramp of about 1 kV/s at 50 Hz is
  applied, and the trip voltage is the displayed peak value at breakdown.
- Gap: [CONFIRM: gap-setting mechanism], 1 to 15 mm. [CONFIRM: how the gap is read: graduated
  scale (resolution 1 mm) or dial gauge (accuracy ±0.01 mm). Photographs of the pressure vessel show a
  graduated scale on the electrode rod; if that is the reading method, the gap uncertainty must be
  revised in Section 2.2 and the uncertainty budget.]
- Pressure: gauge pressure in MPa, read from the chamber gauge. Absolute pressure is gauge + 0.1 MPa
  (atmosphere assumed 0.1 MPa; see Section 2.3 for the barometric uncertainty).

## 2. Conditions used
- Keep the gauge pressures 0.10, 0.20 and 0.30 MPa. Runs at 0.15 and 0.25 MPa are not in the analysis.
- 0.10 and 0.20 MPa: gaps 1-15 mm (15 conditions each).
- 0.30 MPa: gaps 1-13 mm (13 conditions). The 14 and 15 mm conditions were not conducted,
  because the expected breakdown voltage approaches the 100 kV rating of the test transformer.
- Total: 43 conditions, 430 shots. No shot was excluded.

## 3. Per-condition statistics
- Mean of the ten shots (kV).
- Standard deviation with n - 1 in the denominator (kV).
- Coefficient of variation = 100 * SD / mean (%).
- Reported average, equal to the mean in the file.
- Check: |mean - reported average| is 0.001 kV or less for every condition.

## 4. CSV layout (N2_43condition_readings.csv, 17 columns, one row per condition)
1. Pressure (MPa gauge)
2. Gap (mm)
3-12. Shot 1 ... Shot 10 (kV, peak)
13. Mean (kV)
14. SD (kV)
15. CV (%)
16. Reported avg (kV)   <- used as the target V in all analyses
17. |Mean - reported| (kV)

## 5. Input scaling used by the ANN (fixed physical bounds)
- d_hat = 2 (d - 1)/14 - 1 (d in mm)
- p_hat = 2 (pabs - 0.2)/0.2 - 1 (pabs = gauge + 0.1 MPa, in MPa)
- target = V / 100 (V in kV)
The bounds are the design-domain limits, not statistics estimated from the training data.

## 6. Re-creating the file
Given the raw shot values in kV for each condition, compute the statistics of Section 3, write
the rows in the layout of Section 4 (kV, MPa, mm; decimal point; comma separator; CRLF endings are accepted),
and run the readers in N2_load_data.m. The MATLAB and Octave scripts check the row count (43)
and the column count (17 or 13).
