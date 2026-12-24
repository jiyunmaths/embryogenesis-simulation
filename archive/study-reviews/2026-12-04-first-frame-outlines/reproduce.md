# Reproduction and independence

The only image inputs are the four time-zero TIFFs listed in sources.json. The stage guard checks the physical path, file digest and exact equality of the derived first-frame array digest to the previous study. The full-grid pair check reads only the first identity flag from each exposed calibration trajectory in the archived table. No other movie is needed.

To replay the study, run these commands from the study directory with the previous study present next to it and the data drive mounted. Restore the saved alias assignment for a reproduction. Give an independent reader only the ZIP in the assessment, which excludes the mapping and all outcomes.

```bash
mkdir -p /tmp/cal4-first-outlines
cp key.json /tmp/cal4-first-outlines/key.json
python frames.py
python reader.py
python sections.py
python zoom.py
python local.py
python panel.py
python lock_masks.py
python score.py
python -m pytest -q test_first_frame.py
python deliver.py package
```

The hashes record when the native decisions and the masked exercise outlines were closed. The larger benchmark uses the actual registered physical center and reference radius of each planted lens, including unequal initial volume, as in the earlier experiment. The independent reference contour check uses the measured footprint radius derived from its largest annotated section. The native TIFF scorer accepts future independent outlines with the declared seeded crop and can be invoked as `python native_score.py DIRECTORY_WITH_LABEL_TIFFS`. Score confident and tentative reference sets separately. No native targets were submitted in this run. Raw-image viewing used only the fixed central field and cannot exclude pockets outside it or below optical resolution.
