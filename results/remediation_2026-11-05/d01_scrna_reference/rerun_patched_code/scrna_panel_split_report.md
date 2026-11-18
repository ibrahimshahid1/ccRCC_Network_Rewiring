# Panel-selection circularity check (concern 5)

## Curated glycolysis coordination, restricted to genes inside the variance panel
- full data:           normal 0.069 -> malignant 0.235, MWU p=0.0083
- inference half only:  normal 0.084 -> malignant 0.250, MWU p=0.0119
- the gene list is curated but this test uses only its members inside the variance panel, so it depends on that panel; all-gene and depth-matched versions are in the D19 output.

## Genome-wide patient-level rewired fraction: naive vs selection/inference split
- naive (select & test on all cells):              0.000
- split (select on half A, test on disjoint half B): 0.000
- units: 7 malignant patients, 3 normal donors.
- a similar fraction under an honest selection/inference split indicates the panel selection is not what creates the rewiring signal (concern 5).
