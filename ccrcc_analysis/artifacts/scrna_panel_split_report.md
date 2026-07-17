# Panel-selection circularity check (concern 5)

## A-priori glycolysis coordination (selection-free by construction)
- full data:           normal 0.069 -> malignant 0.235, MWU p=0.0083
- inference half only:  normal 0.084 -> malignant 0.250, MWU p=0.0119
- glycolysis genes are fixed a-priori, so this test never depends on the variance panel; it replicates on held-out cells.

## Genome-wide patient-level rewired fraction: naive vs selection/inference split
- naive (select & test on all cells):              0.601
- split (select on half A, test on disjoint half B): 0.527
- units: 7 malignant patients, 3 normal donors.
- a similar fraction under an honest selection/inference split indicates the panel selection is not what creates the rewiring signal (concern 5).
