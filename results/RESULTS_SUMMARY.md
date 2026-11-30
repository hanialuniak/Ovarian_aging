# Results summary

## GTEx v8 bulk ovary (180 donors; brackets 20s-70s: 22, 14, 37, 61, 42, 4)

| Analysis | Result |
| --- | --- |
| Module vs age (pre-specified) | rho -0.124, p 0.098; empirical p 0.39 against random modules |
| Individual genes, unadjusted | 15 of 30 nominal p < 0.05 (10 falling, 5 rising) |
| A2: adjusted for ischemic time, RNA quality, death type | No gene passes 5% FDR (best GSR, FDR 0.086); rising group collapses |
| A3: robustness | All 15 keep their sign; GSR depends on the 20s, PRDX2 on the 60s |
| B1: composition proxies | PGD, PRDX4, TXNRD1, GCLM, PRDX3, GSS, GPX3 declines removed; PRDX2 stays (-0.139 per bracket, p 0.017, three-axis version) |
| B3: other female tissues | Concordance: vagina 12, uterus 10, breast 7 of 15; Nrf2 targets also fall in blood; PRDX2 rises in blood |
| D2: genome-wide | 6,976 of 18,530 genes (37.6%) have an age trend at 5% FDR |
| D2: hallmark pathways | 49 of 50 fall; ROS pathway NES -1.51 (FDR 0.013), 33rd of 50 |
| D3: elastic-net age prediction (cross-validated rho) | covariates 0.21, redox module 0.41, random sets median 0.52, top 2,000 genes 0.80 |

## Single-cell replication (donor-level; older vs young, log2)

| Test | Change | Donor-level p | Verdict |
| --- | --- | --- | --- |
| Jin: 15-gene whole-tissue rule | 8 of 14 matched | n/a | Not met |
| Jin: GSR in granulosa | -0.47 | 0.11 | Predicted direction, not significant |
| Jin: IDH1, PRDX4, NDUFB10 in granulosa | -0.19, -0.06, -0.21 | 0.49, 0.20, 0.20 | Predicted direction, not significant |
| Jin: TXNIP in granulosa | +0.40 | 0.34 | Opposite |
| Jin: PRDX2 | not measurable | | Zero counts; GPX1 absent |
| Primate: GSR in oocytes | -0.19 | 0.11 (cell-level 0.000005) | Predicted direction, not significant |
| Primate: GPX1 in oocytes | +0.20 | 0.89 | Opposite |
| GSE267315: 15-gene whole-tissue rule | 7 of 15 matched | n/a | Not met; ages 12-42 only |

Result tables: `results/single_cell/`.
