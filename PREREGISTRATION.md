# Predictions and decision rules

Recorded before each test was run. Fill in the date each item was emailed to the supervisor.

## 1. GTEx pilot (date: ____)
- Pre-specified 30-gene redox module (glutathione, thioredoxin/peroxiredoxin, superoxide, Nrf2 pathway):
  GCLC, GCLM, GSS, GSR, GPX1, GPX3, GPX4, G6PD, PGD, TXN, TXN2, TXNIP, TXNRD1, TXNRD2, PRDX1-6, SRXN1,
  SOD1-3, NFE2L2, NQO1, HMOX1, PARK7, GSTP1, GSTO1.
- Test: Spearman correlation of the module score with age bracket, against 1,000 expression-matched
  random modules.

## 2. Locked GTEx-derived predictions (date: ____)
Exploratory in GTEx, so tested only in independent data.
- Predicted to fall with age: TXNRD1, TXNIP, GCLM, GSR, NQO1, SRXN1, GPX3, PGD, PRDX2, GCLC.
- Predicted to rise with age: PRDX6, SOD1, GSTO1, PARK7, PRDX5.
- Whole-tissue rule: at least 12 of 15 genes in the predicted direction.

## 3. Priorities after the full GTEx analysis (date: ____)
- Primary target: PRDX2 falls with age. Secondary: GSR and TXNIP fall with age.
- Primary cell types: granulosa and stroma. Minimum 20 nuclei per donor and cell type.
- PRDX2 decision rule: within-cell-type change at least half the whole-tissue change = mainly within-cell;
  less than a fifth = mainly composition; in between = mixed. Sizes of change reported beside every correlation.
- Expected not ovary-specific: TXNRD1, GCLM, SRXN1, NQO1. Exploratory: SOD3.

## 4. Literature set, Wang et al. 2020 (date: ____)
- IDH1, PRDX4, NDUFB10 fall in granulosa cells; GPX1 and GSR fall in oocytes.
- Tested at donor level only; with 4 vs 4 animals a pass requires p = 0.029 (complete separation).
- GSE130664 granulosa cell-line RNA-seq: exploratory only.

## 5. Dataset notes (date: ____)
- Jin atlas: fifth donor labelled 47 in the metadata, 49 on GEO; 47 used.
- PRDX2 and GPX1 tested in Jin from the original per-donor files, because the processed file lacks them
  (PRDX2 then showed zero counts in every nucleus).
