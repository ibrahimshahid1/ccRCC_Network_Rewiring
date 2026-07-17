# External validation: PT-identity prognostic module in CPTAC ccRCC

CPTAC patients with survival: 110, deaths: 21.
PT-identity genes measured: RNA 11/11, protein 11/11.
Low event count -> interpret as replication of effect direction/size.

## Cox replication (HR per SD; HR<1 = PT-identity protective, as in TCGA)

### PT-identity (RNA)
- univariate: HR 0.756 [0.483,1.183] p=0.221  C=0.647  (n=105, events=21)
- +age/sex/grade/stage: HR 0.702 [0.423,1.164] p=0.17  C=0.778  (n=104, events=21, PH p=0.027)

### PT-identity (protein)
- univariate: HR 0.777 [0.521,1.159] p=0.216  C=0.657  (n=105, events=21)
- +age/sex/grade/stage: HR 0.661 [0.380,1.150] p=0.143  C=0.786  (n=104, events=21, PH p=0.057)

### HIF/glycolysis (RNA, contrast)
- univariate: HR 2.139 [1.347,3.399] p=0.00128  C=0.692  (n=105, events=21)
- +age/sex/grade/stage: HR 1.732 [1.096,2.738] p=0.0187  C=0.782  (n=104, events=21, PH p=0.661)

## PT-identity protein-module coherence
- mean pairwise protein correlation = +0.790 (11 proteins)
