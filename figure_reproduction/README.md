# Reproduce the two article figures

Install Python 3 and the packages numpy and matplotlib. Liberation Serif is recommended for matching the article typography.

```bash
python recreate_figures.py . output
```

`census_circuits.csv`, `slp_runs.csv`, and `selected_matrices.csv` are the supplied verified experiment data. The census plot counts identical coordinate pairs; for the second figure, the blue circles represent nondominated Paar-style outcomes, orange squares all distinct distance-guided outcomes, green triangles the deterministic Paar baseline and gray diamonds the published SLP benchmarks recorded in `published_slp.csv` (from the supplied manuscript: Kranz et al. 2017 and Xiang et al. 2020). Published benchmark values are not newly executed runs. Overlapping symbols keep the same numerical coordinates.

The generated PDF and PNG figures and the two plotted-point CSVs are written to `output`.
