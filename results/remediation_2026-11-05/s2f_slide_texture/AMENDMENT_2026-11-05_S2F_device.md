# S2F implementation note, 2026-11-05 evening

Written after the first CPU slide took 535 seconds under memory pressure, with no class share read. Inference moved from CPU to the Apple MPS device; still one process. On the first slide, MPS against the saved CPU softmax: tile label agreement 1.0, largest absolute probability difference 1.13e-06, mean 5.57e-08, 38.5 seconds without the MD5 and TTA steps. No threshold, tile rule, cohort, or analysis changed.
