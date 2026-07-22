# Cohort Level: classify compositional shifts heatmaps


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [=============================================================================](#section)
- [CHUNK 0 — Session setup](#chunk-0--session-setup)
- [Must run before chunck1 and
  chunck2.](#must-run-before-chunck1-and-chunck2)
- [Paste this as a fenced code chunk at the top of the
  QMD:](#paste-this-as-a-fenced-code-chunk-at-the-top-of-the-qmd)
  - [Chunk 1 — Data preparation](#chunk-1--data-preparation)
  - [Chunk 2 — Heatmap visualisation](#chunk-2--heatmap-visualisation)
- [Interpretation](#interpretation)
- [Chunk 3 — Appendix](#chunk-3--appendix)

# Purpose

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

# Workflow overview

``` mermaid
flowchart TD
    A[Input data] --> B[Processing]
    B --> C[Results]
    C --> D[Biological interpretation]
```

# Inputs

| Input | File / object | Description |
|-------|---------------|-------------|
|       |               |             |

# Outputs

| Output | Type | Description |
|--------|------|-------------|
|        |      |             |

# Assumptions

> [!NOTE]
>
> List the assumptions that must hold before executing this workflow
> (e.g. upstream objects that must be in the R environment,
> pre-processing steps that must have completed).

# Methodological decisions

Explain the principal methodological choices adopted in this workflow
and their rationale (e.g. distance metric, clustering algorithm, colour
scale).

# Main functions

| Function / source | Role |
|-------------------|------|
|                   |      |

# Example

# =============================================================================

# CHUNK 0 — Session setup

# Must run before chunck1 and chunck2.

# Paste this as a fenced code chunk at the top of the QMD:

## Chunk 1 — Data preparation

Describe one representative use case. Non-executed code illustrating the
calling pattern:


    ========================================
    Processing: hea1_pat17 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea1_pat17.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea1_pat17.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 511145_Escherichia_coli, 751585_Coprococcus_sp_ART55_1, 483217_Bacteroides_dorei 
      wHat vs wRef: 762984_Bacteroides_clarus, 547043_Bifidobacterium_pseudocatenulatum, 702459_Bifidobacterium_bifidum 
      wRef vs wStart: 511145_Escherichia_coli, 751585_Coprococcus_sp_ART55_1, 483217_Bacteroides_dorei 
    Found 11 modulated bacteria

    ========================================
    Processing: hea2_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea2_pat1.pdf 
    Number of modulated bacteria: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea2_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 6 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis 
      wHat vs wRef: 1256908_Eubacterium_ramulus, 1226323_Oscillibacter_sp_KLE_1745, 411470_Ruminococcus_gnavus 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis 
    Found 6 modulated bacteria

    ========================================
    Processing: hea3_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea3_pat9.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea3_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 657321_Ruminococcus_bromii, 349741_Akkermansia_muciniphila, 471875_Ruminococcus_lactaris 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411474_Coprococcus_eutactus, 1302863_Streptococcus_cristatus_AS_1_3089 
      wRef vs wStart: 657321_Ruminococcus_bromii, 349741_Akkermansia_muciniphila, 471875_Ruminococcus_lactaris 
    Found 8 modulated bacteria

    ========================================
    Processing: hea4_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea4_pat8.pdf 
    Number of modulated bacteria: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea4_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 9 

    Top 3 bacteria by distance:
      wHat vs wStart: 411479_Bacteroides_uniformis, 435590_Bacteroides_vulgatus, 2585118_Bacteroidales_bacterium_ph8 
      wHat vs wRef: 28118_Odoribacter_splanchnicus, 649757_Lachnospiraceae_bacterium_8_1_57FAA, 204516_Bacteroides_massiliensis 
      wRef vs wStart: 411479_Bacteroides_uniformis, 435590_Bacteroides_vulgatus, 2585118_Bacteroidales_bacterium_ph8 
    Found 9 modulated bacteria

    ========================================
    Processing: hea5_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea5_pat9.pdf 
    Number of modulated bacteria: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea5_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 7 

    Top 3 bacteria by distance:
      wHat vs wStart: 511145_Escherichia_coli, 657317_Eubacterium_rectale, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 411903_Collinsella_aerofaciens, 28118_Odoribacter_splanchnicus, 457424_Bacteroides_fragilis 
      wRef vs wStart: 511145_Escherichia_coli, 657317_Eubacterium_rectale, 657322_Faecalibacterium_prausnitzii 
    Found 7 modulated bacteria

    ========================================
    Processing: hea6_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea6_pat1.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea6_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 483216_Bacteroides_eggerthii, 483217_Bacteroides_dorei 
      wHat vs wRef: 457412_Ruminococcus_sp_5_1_39BFAA, 657314_Ruminococcus_obeum, 658082_Lachnospiraceae_bacterium_2_1_58FAA 
      wRef vs wStart: 657317_Eubacterium_rectale, 483216_Bacteroides_eggerthii, 483217_Bacteroides_dorei 
    Found 8 modulated bacteria

    ========================================
    Processing: hea7_pat6 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea7_pat6.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea7_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 435590_Bacteroides_vulgatus, 592028_Dialister_invisus 
      wHat vs wRef: 264199_Streptococcus_thermophilus, 500632_Clostridium_nexile, 411476_Bacteroides_ovatus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 435590_Bacteroides_vulgatus, 592028_Dialister_invisus 
    Found 8 modulated bacteria

    ========================================
    Processing: hea8_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea8_pat10.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea8_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 537011_Prevotella_copri, 626939_Phascolarctobacterium_succinatutens 
      wHat vs wRef: 702459_Bifidobacterium_bifidum, 411460_Ruminococcus_torques, 665950_Lachnospiraceae_bacterium_3_1_46FAA 
      wRef vs wStart: 657317_Eubacterium_rectale, 537011_Prevotella_copri, 626939_Phascolarctobacterium_succinatutens 
    Found 11 modulated bacteria

    ========================================
    Processing: hea9_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea9_pat1.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea9_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 537011_Prevotella_copri, 411479_Bacteroides_uniformis 
      wHat vs wRef: 1226323_Oscillibacter_sp_KLE_1745, 658081_Lachnospiraceae_bacterium_1_1_57FAA, 388919_Streptococcus_sanguinis 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 537011_Prevotella_copri, 411479_Bacteroides_uniformis 
    Found 8 modulated bacteria

    ========================================
    Processing: hea10_pat13 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea10_pat13.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea10_pat13.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 428128_Eubacterium_siraeum, 411479_Bacteroides_uniformis, 511145_Escherichia_coli 
      wHat vs wRef: 471870_Bacteroides_intestinalis, 411901_Bacteroides_caccae, 483215_Bacteroides_finegoldii 
      wRef vs wStart: 428128_Eubacterium_siraeum, 411479_Bacteroides_uniformis, 511145_Escherichia_coli 
    Found 11 modulated bacteria

    ========================================
    Processing: hea11_pat18 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea11_pat18.pdf 
    Number of modulated bacteria: 12 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea11_pat18.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 12 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 511680_Butyrivibrio_crossotus, 451640_Catenibacterium_mitsuokai 
      wHat vs wRef: 742821_Sutterella_wadsworthensis, 310297_Bacteroides_plebeius, 473819_Bifidobacterium_dentium 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 511680_Butyrivibrio_crossotus, 451640_Catenibacterium_mitsuokai 
    Found 12 modulated bacteria

    ========================================
    Processing: hea12_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea12_pat10.pdf 
    Number of modulated bacteria: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea12_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 5 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 515620_Eubacterium_eligens, 657321_Ruminococcus_bromii 
      wHat vs wRef: 702459_Bifidobacterium_bifidum, 537937_Bifidobacterium_longum, 310298_Bacteroides_coprocola 
      wRef vs wStart: 657317_Eubacterium_rectale, 515620_Eubacterium_eligens, 657321_Ruminococcus_bromii 
    Found 5 modulated bacteria

    ========================================
    Processing: hea13_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea13_pat1.pdf 
    Number of modulated bacteria: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea13_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 7 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 428128_Eubacterium_siraeum, 435590_Bacteroides_vulgatus 
      wHat vs wRef: 702447_Bacteroides_xylanisolvens, 411476_Bacteroides_ovatus, 411901_Bacteroides_caccae 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 428128_Eubacterium_siraeum, 435590_Bacteroides_vulgatus 
    Found 7 modulated bacteria

    ========================================
    Processing: hea14_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea14_pat1.pdf 
    Number of modulated bacteria: 10 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea14_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 10 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 411479_Bacteroides_uniformis, 445970_Alistipes_putredinis 
      wHat vs wRef: 1226323_Oscillibacter_sp_KLE_1745, 388919_Streptococcus_sanguinis, 888048_Streptococcus_parasanguinis 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 411479_Bacteroides_uniformis, 445970_Alistipes_putredinis 
    Found 10 modulated bacteria

    ========================================
    Processing: hea15_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea15_pat9.pdf 
    Number of modulated bacteria: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea15_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 9 

    Top 3 bacteria by distance:
      wHat vs wStart: 537011_Prevotella_copri, 657321_Ruminococcus_bromii, 592028_Dialister_invisus 
      wHat vs wRef: 411474_Coprococcus_eutactus, 751585_Coprococcus_sp_ART55_1, 1302863_Streptococcus_cristatus_AS_1_3089 
      wRef vs wStart: 537011_Prevotella_copri, 657321_Ruminococcus_bromii, 592028_Dialister_invisus 
    Found 9 modulated bacteria

    ========================================
    Processing: hea16_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea16_pat10.pdf 
    Number of modulated bacteria: 4 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea16_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 4 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 657322_Faecalibacterium_prausnitzii, 537011_Prevotella_copri 
      wHat vs wRef: 518637_Eubacterium_biforme, 665950_Lachnospiraceae_bacterium_3_1_46FAA, 411460_Ruminococcus_torques 
      wRef vs wStart: 657317_Eubacterium_rectale, 657322_Faecalibacterium_prausnitzii, 537011_Prevotella_copri 
    Found 4 modulated bacteria

    ========================================
    Processing: hea17_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea17_pat1.pdf 
    Number of modulated bacteria: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea17_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 7 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 483216_Bacteroides_eggerthii, 411479_Bacteroides_uniformis 
      wHat vs wRef: 457412_Ruminococcus_sp_5_1_39BFAA, 411460_Ruminococcus_torques, 657314_Ruminococcus_obeum 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 483216_Bacteroides_eggerthii, 411479_Bacteroides_uniformis 
    Found 7 modulated bacteria

    ========================================
    Processing: hea18_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea18_pat9.pdf 
    Number of modulated bacteria: 7 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea18_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 7 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 657321_Ruminococcus_bromii, 657317_Eubacterium_rectale 
      wHat vs wRef: 349741_Akkermansia_muciniphila, 457424_Bacteroides_fragilis, 411474_Coprococcus_eutactus 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 657321_Ruminococcus_bromii, 657317_Eubacterium_rectale 
    Found 7 modulated bacteria

    ========================================
    Processing: hea19_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea19_pat1.pdf 
    Number of modulated bacteria: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea19_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 9 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 537011_Prevotella_copri, 411479_Bacteroides_uniformis 
      wHat vs wRef: 702447_Bacteroides_xylanisolvens, 457412_Ruminococcus_sp_5_1_39BFAA, 411476_Bacteroides_ovatus 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 537011_Prevotella_copri, 411479_Bacteroides_uniformis 
    Found 9 modulated bacteria

    ========================================
    Processing: hea20_pat9 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea20_pat9.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea20_pat9.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 428128_Eubacterium_siraeum, 657321_Ruminococcus_bromii, 449673_Bacteroides_stercoris 
      wHat vs wRef: 411474_Coprococcus_eutactus, 751585_Coprococcus_sp_ART55_1, 1302863_Streptococcus_cristatus_AS_1_3089 
      wRef vs wStart: 428128_Eubacterium_siraeum, 657321_Ruminococcus_bromii, 449673_Bacteroides_stercoris 
    Found 8 modulated bacteria

    ========================================
    Processing: hea21_pat11 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea21_pat11.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea21_pat11.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 349741_Akkermansia_muciniphila, 445970_Alistipes_putredinis, 411479_Bacteroides_uniformis 
      wHat vs wRef: 1077285_Bacteroides_faecis, 483215_Bacteroides_finegoldii, 411464_Desulfovibrio_piger 
      wRef vs wStart: 349741_Akkermansia_muciniphila, 445970_Alistipes_putredinis, 411479_Bacteroides_uniformis 
    Found 11 modulated bacteria

    ========================================
    Processing: hea22_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea22_pat10.pdf 
    Number of modulated bacteria: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea22_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 9 

    Top 3 bacteria by distance:
      wHat vs wStart: 428128_Eubacterium_siraeum, 657317_Eubacterium_rectale, 537011_Prevotella_copri 
      wHat vs wRef: 310298_Bacteroides_coprocola, 592028_Dialister_invisus, 457412_Ruminococcus_sp_5_1_39BFAA 
      wRef vs wStart: 428128_Eubacterium_siraeum, 657317_Eubacterium_rectale, 537011_Prevotella_copri 
    Found 9 modulated bacteria

    ========================================
    Processing: hea23_pat11 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea23_pat11.pdf 
    Number of modulated bacteria: 9 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea23_pat11.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 9 

    Top 3 bacteria by distance:
      wHat vs wStart: 349741_Akkermansia_muciniphila, 537011_Prevotella_copri, 445970_Alistipes_putredinis 
      wHat vs wRef: 751585_Coprococcus_sp_ART55_1, 1077285_Bacteroides_faecis, 515620_Eubacterium_eligens 
      wRef vs wStart: 349741_Akkermansia_muciniphila, 537011_Prevotella_copri, 445970_Alistipes_putredinis 
    Found 9 modulated bacteria

    ========================================
    Processing: hea24_pat6 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea24_pat6.pdf 
    Number of modulated bacteria: 5 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea24_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 5 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 449673_Bacteroides_stercoris, 367928_Bifidobacterium_adolescentis 
      wHat vs wRef: 500632_Clostridium_nexile, 537012_Bacteroides_cellulosilyticus, 515620_Eubacterium_eligens 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 449673_Bacteroides_stercoris, 367928_Bifidobacterium_adolescentis 
    Found 5 modulated bacteria

    ========================================
    Processing: hea25_pat1 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea25_pat1.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea25_pat1.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 483216_Bacteroides_eggerthii, 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis 
      wHat vs wRef: 470146_Coprococcus_comes, 888048_Streptococcus_parasanguinis, 1226323_Oscillibacter_sp_KLE_1745 
      wRef vs wStart: 483216_Bacteroides_eggerthii, 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis 
    Found 8 modulated bacteria

    ========================================
    Processing: hea26_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea26_pat8.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea26_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 411479_Bacteroides_uniformis, 657322_Faecalibacterium_prausnitzii, 435590_Bacteroides_vulgatus 
      wHat vs wRef: 483217_Bacteroides_dorei, 435590_Bacteroides_vulgatus, 679935_Alistipes_finegoldii 
      wRef vs wStart: 411479_Bacteroides_uniformis, 657322_Faecalibacterium_prausnitzii, 435590_Bacteroides_vulgatus 
    Found 11 modulated bacteria

    ========================================
    Processing: hea27_pat6 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea27_pat6.pdf 
    Number of modulated bacteria: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea27_pat6.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 6 

    Top 3 bacteria by distance:
      wHat vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 411903_Collinsella_aerofaciens, 264199_Streptococcus_thermophilus 
      wRef vs wStart: 411470_Ruminococcus_gnavus, 411477_Parabacteroides_merdae, 411476_Bacteroides_ovatus 
    Found 6 modulated bacteria

    ========================================
    Processing: hea28_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea28_pat8.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea28_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 751585_Coprococcus_sp_ART55_1, 411479_Bacteroides_uniformis, 435590_Bacteroides_vulgatus 
      wHat vs wRef: 457424_Bacteroides_fragilis, 435591_Parabacteroides_distasonis, 226186_Bacteroides_thetaiotaomicron 
      wRef vs wStart: 751585_Coprococcus_sp_ART55_1, 411479_Bacteroides_uniformis, 435590_Bacteroides_vulgatus 
    Found 11 modulated bacteria

    ========================================
    Processing: hea29_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea29_pat8.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea29_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 411479_Bacteroides_uniformis, 428128_Eubacterium_siraeum, 657322_Faecalibacterium_prausnitzii 
      wHat vs wRef: 649757_Lachnospiraceae_bacterium_8_1_57FAA, 658089_Lachnospiraceae_bacterium_5_1_63FAA, UP000008960_Anaerostipes_hadrus 
      wRef vs wStart: 411479_Bacteroides_uniformis, 428128_Eubacterium_siraeum, 657322_Faecalibacterium_prausnitzii 
    Found 11 modulated bacteria

    ========================================
    Processing: hea30_pat10 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea30_pat10.pdf 
    Number of modulated bacteria: 6 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea30_pat10.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 6 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum 
      wHat vs wRef: 702459_Bifidobacterium_bifidum, 537937_Bifidobacterium_longum, 310298_Bacteroides_coprocola 
      wRef vs wStart: 657317_Eubacterium_rectale, 367928_Bifidobacterium_adolescentis, 537937_Bifidobacterium_longum 
    Found 6 modulated bacteria

    ========================================
    Processing: hea31_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea31_pat8.pdf 
    Number of modulated bacteria: 8 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea31_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 8 

    Top 3 bacteria by distance:
      wHat vs wStart: 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis, 428128_Eubacterium_siraeum 
      wHat vs wRef: 649757_Lachnospiraceae_bacterium_8_1_57FAA, 679935_Alistipes_finegoldii, 658089_Lachnospiraceae_bacterium_5_1_63FAA 
      wRef vs wStart: 657317_Eubacterium_rectale, 411479_Bacteroides_uniformis, 428128_Eubacterium_siraeum 
    Found 8 modulated bacteria

    ========================================
    Processing: hea32_pat8 
    ========================================

    Heatmap saved: wVecHeatmapScientName_hea32_pat8.pdf 
    Number of modulated bacteria: 11 
    Distance summary table saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea32_pat8.csv 
      Total bacteria in CSV: 317 
      Modulated bacteria (threshold > 3.5 ): 11 

    Top 3 bacteria by distance:
      wHat vs wStart: 657322_Faecalibacterium_prausnitzii, 435590_Bacteroides_vulgatus, 411479_Bacteroides_uniformis 
      wHat vs wRef: 657321_Ruminococcus_bromii, 483217_Bacteroides_dorei, 435590_Bacteroides_vulgatus 
      wRef vs wStart: 657322_Faecalibacterium_prausnitzii, 411479_Bacteroides_uniformis, 435590_Bacteroides_vulgatus 
    Found 11 modulated bacteria

    Total bacteria across cohort: 317 

    Cohort minimum non-zero value: 0.0003593336 

    Pseudocount used for zero replacement: 1e-06 

    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea1_pat17.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea1_pat17.csv 
         E_micro   (effectiveness): 0.0927 
         eta_micro (efficiency)    : 1.4293 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea10_pat13.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea10_pat13.csv 
         E_micro   (effectiveness): 0.1193 
         eta_micro (efficiency)    : 1.2441 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea11_pat18.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea11_pat18.csv 
         E_micro   (effectiveness): -0.001 
         eta_micro (efficiency)    : 1.2269 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea12_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea12_pat10.csv 
         E_micro   (effectiveness): 0.0597 
         eta_micro (efficiency)    : 1.3085 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea13_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea13_pat1.csv 
         E_micro   (effectiveness): 0.1503 
         eta_micro (efficiency)    : 1.5059 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea14_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea14_pat1.csv 
         E_micro   (effectiveness): 0.0727 
         eta_micro (efficiency)    : 1.3642 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea15_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea15_pat9.csv 
         E_micro   (effectiveness): -0.0132 
         eta_micro (efficiency)    : 1.7195 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea16_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea16_pat10.csv 
         E_micro   (effectiveness): 0.0114 
         eta_micro (efficiency)    : 1.218 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea17_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea17_pat1.csv 
         E_micro   (effectiveness): 0.1358 
         eta_micro (efficiency)    : 1.3888 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea18_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea18_pat9.csv 
         E_micro   (effectiveness): -0.0263 
         eta_micro (efficiency)    : 1.282 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea19_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea19_pat1.csv 
         E_micro   (effectiveness): 0.1099 
         eta_micro (efficiency)    : 1.6562 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea2_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea2_pat1.csv 
         E_micro   (effectiveness): 0.1046 
         eta_micro (efficiency)    : 1.3384 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea20_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea20_pat9.csv 
         E_micro   (effectiveness): -0.0308 
         eta_micro (efficiency)    : 1.5272 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea21_pat11.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea21_pat11.csv 
         E_micro   (effectiveness): 0.1066 
         eta_micro (efficiency)    : 1.3199 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea22_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea22_pat10.csv 
         E_micro   (effectiveness): 0.0378 
         eta_micro (efficiency)    : 1.3661 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea23_pat11.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea23_pat11.csv 
         E_micro   (effectiveness): 0.0274 
         eta_micro (efficiency)    : 1.3819 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea24_pat6.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea24_pat6.csv 
         E_micro   (effectiveness): 0.088 
         eta_micro (efficiency)    : 1.5888 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea25_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea25_pat1.csv 
         E_micro   (effectiveness): 0.1698 
         eta_micro (efficiency)    : 1.324 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea26_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea26_pat8.csv 
         E_micro   (effectiveness): 0.0268 
         eta_micro (efficiency)    : 1.4406 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea27_pat6.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea27_pat6.csv 
         E_micro   (effectiveness): -0.009 
         eta_micro (efficiency)    : 1.7418 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea28_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea28_pat8.csv 
         E_micro   (effectiveness): 0.1384 
         eta_micro (efficiency)    : 1.5127 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea29_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea29_pat8.csv 
         E_micro   (effectiveness): 0.2208 
         eta_micro (efficiency)    : 1.5449 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea3_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea3_pat9.csv 
         E_micro   (effectiveness): 0.0866 
         eta_micro (efficiency)    : 1.4821 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea30_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea30_pat10.csv 
         E_micro   (effectiveness): 0.0402 
         eta_micro (efficiency)    : 1.1487 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea31_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea31_pat8.csv 
         E_micro   (effectiveness): 0.0677 
         eta_micro (efficiency)    : 1.6613 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea32_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea32_pat8.csv 
         E_micro   (effectiveness): 0.0457 
         eta_micro (efficiency)    : 1.308 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea4_pat8.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea4_pat8.csv 
         E_micro   (effectiveness): 0.1706 
         eta_micro (efficiency)    : 1.4745 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea5_pat9.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea5_pat9.csv 
         E_micro   (effectiveness): 0.0014 
         eta_micro (efficiency)    : 1.7167 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea6_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea6_pat1.csv 
         E_micro   (effectiveness): 0.131 
         eta_micro (efficiency)    : 1.4488 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea7_pat6.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea7_pat6.csv 
         E_micro   (effectiveness): 0.0885 
         eta_micro (efficiency)    : 1.3281 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea8_pat10.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea8_pat10.csv 
         E_micro   (effectiveness): 0.0633 
         eta_micro (efficiency)    : 1.2532 
    Processing: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_rawdata_singleIndividualLevel_trajectoryAnalysis/relAbu_distanceSummary_allPairs_hea9_pat1.csv 
      → Saved: /home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest/clr_transformed_zerosRplcmnt_hea9_pat1.csv 
         E_micro   (effectiveness): 0.1637 
         eta_micro (efficiency)    : 1.425 


    All files processed successfully!

![](cl-classify-compositional-shifts-heatmapsv1_files/figure-commonmark/chunck1-1.png)

    null device 
              1 

                                                 RUNS wirbelSamples
    pat17                                  ERR2726503  SAMEA4817959
    pat18 ERR2726507,ERR2726508,ERR2726509,ERR2726510  SAMEA4817963
    pat19 ERR2726513,ERR2726514,ERR2726515,ERR2726516  SAMEA4817966
    pat20 ERR2726518,ERR2726519,ERR2726520,ERR2726521  SAMEA4817968
    pat21 ERR2726522,ERR2726523,ERR2726524,ERR2726525  SAMEA4817969
    pat22 ERR2726527,ERR2726528,ERR2726529,ERR2726530  SAMEA4817971
                                SAMPLENAME PROJECTNAME   study_name
    pat17 WIRB19-1_SAMEA4817959-S001_METAG    WIRB19-1 WirbelJ_2018
    pat18 WIRB19-1_SAMEA4817963-S001_METAG    WIRB19-1 WirbelJ_2018
    pat19 WIRB19-1_SAMEA4817966-S001_METAG    WIRB19-1 WirbelJ_2018
    pat20 WIRB19-1_SAMEA4817968-S001_METAG    WIRB19-1 WirbelJ_2018
    pat21 WIRB19-1_SAMEA4817969-S001_METAG    WIRB19-1 WirbelJ_2018
    pat22 WIRB19-1_SAMEA4817971-S001_METAG    WIRB19-1 WirbelJ_2018
                    sample_id          subject_id body_site antibiotics_current_use
    pat17 CCMD79349503ST-11-0 CCMD79349503ST-11-0     stool                      NA
    pat18 CCMD89306485ST-11-0 CCMD89306485ST-11-0     stool                      NA
    pat19 CCMD92404903ST-11-0 CCMD92404903ST-11-0     stool                      NA
    pat20 CCMD95431029ST-11-0 CCMD95431029ST-11-0     stool                      NA
    pat21 CCMD95676152ST-11-0 CCMD95676152ST-11-0     stool                      NA
    pat22 CCMD98531134ST-11-0 CCMD98531134ST-11-0     stool                      NA
          study_condition disease age age_category gender  BMI country
    pat17             CRC     CRC  60        adult female 21.9     DEU
    pat18             CRC     CRC  52        adult   male 29.9     DEU
    pat19             CRC     CRC  66       senior female 13.3     DEU
    pat20             CRC     CRC  84       senior   male 24.0     DEU
    pat21             CRC     CRC  73       senior   male 26.6     DEU
    pat22             CRC     CRC  59        adult   male 26.5     DEU
          non_westernized sequencing_platform DNA_extraction_kit     PMID
    pat17              no       IlluminaHiSeq              Gnome 30936547
    pat18              no       IlluminaHiSeq              Gnome 30936547
    pat19              no       IlluminaHiSeq              Gnome 30936547
    pat20              no       IlluminaHiSeq              Gnome 30936547
    pat21              no       IlluminaHiSeq              Gnome 30936547
    pat22              no       IlluminaHiSeq              Gnome 30936547
          number_reads number_bases minimum_read_length median_read_length ajcc
    pat17     22170914   2649826307                  45                138    i
    pat18     70529986   7093908496                  45                113   ii
    pat19     74399337   7585743831                  45                114   ii
    pat20     48225723   4884486871                  45                116   ii
    pat21     78873477   7981205221                  45                112    i
    pat22     83656288   8588614425                  45                114   iv
             tnm                   curator
    pat17 t1n0m0 Jacob_Wirbel;Paolo_Manghi
    pat18 t3n0m0 Jacob_Wirbel;Paolo_Manghi
    pat19 t3n0m0 Jacob_Wirbel;Paolo_Manghi
    pat20 t3n0m0 Jacob_Wirbel;Paolo_Manghi
    pat21 t2n0m0 Jacob_Wirbel;Paolo_Manghi
    pat22 t3n1m1 Jacob_Wirbel;Paolo_Manghi

## Chunk 2 — Heatmap visualisation

``` r
#setwd("/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/")

source(file.path(SRC_DIR,"trajectory_heatmap_workflow_v16.R"))
```

![](cl-classify-compositional-shifts-heatmapsv1_files/figure-commonmark/chunck3-1.png)


    decreased  depleted     extra increased no_change 
          598       703       173       949      7721 

``` r
wHat_wide <- singleIndiList2compositionsHM$wHat_wide

PAGE_H <- min(120, max(10, nrow(wHat_wide) * 0.22 + 4))
PAGE_W <- 18

#pdf("trajectory_heatmaps.pdf", width = PAGE_W, height = PAGE_H)

# ── Heatmap A: wHat abundance ─────────────────────────────────────────────────
col_fun_abundance <- colorRamp2(
  c(0, max(wHat_wide) * 0.33, max(wHat_wide)),
  c("white", "#74C2E1", "#003F5C")
)
htA <- Heatmap(
  wHat_wide,
  name               = "wHat abundance",
  col                = col_fun_abundance,
  cluster_rows       = TRUE,
  cluster_columns    = FALSE,
  show_row_dend      = TRUE,
  row_dend_width     = unit(15, "mm"),
  row_names_gp       = gpar(fontsize = 7),
  column_names_gp    = gpar(fontsize = 8, fontface = "bold"),
  column_names_rot   = 45,
  column_title       = "A — Target abundance (wHat) per trajectory",
  column_title_gp    = gpar(fontsize = 11, fontface = "bold"),
  left_annotation    = row_anno,
  heatmap_legend_param = list(title_gp  = gpar(fontsize = 9, fontface = "bold"),
                              labels_gp = gpar(fontsize = 8))
)
draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv1_files/figure-commonmark/chunck3-2.png)

``` r
# ── Heatmap B: delta (wHat − wStart) ─────────────────────────────────────────
abs_max_delta <- max(abs(delta_wide), na.rm = TRUE)
if (abs_max_delta < 1e-9) abs_max_delta <- 1
col_fun_delta <- colorRamp2(
  c(-abs_max_delta, 0, abs_max_delta),
  c("#D73027", "white", "#1A9850")
)
htB <- Heatmap(
  delta_wide,
  name               = "delta wHat-wStart",
  col                = col_fun_delta,
  cluster_rows       = TRUE,
  cluster_columns    = FALSE,
  row_names_gp       = gpar(fontsize = 7),
  column_names_gp    = gpar(fontsize = 8, fontface = "bold"),
  column_names_rot   = 45,
  column_title       = "B — Change direction per trajectory  (green = increased, red = depleted)",
  column_title_gp    = gpar(fontsize = 11, fontface = "bold"),
  left_annotation    = row_anno,
  heatmap_legend_param = list(title_gp  = gpar(fontsize = 9, fontface = "bold"),
                              labels_gp = gpar(fontsize = 8))
)
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv1_files/figure-commonmark/chunck3-3.png)

``` r
# ── Heatmap C: summary counts across all trajectories ────────────────────────
n_traj <- dplyr::n_distinct(combined$trajectory)   # FIX 8: explicit namespace
col_fun_counts <- colorRamp2(
  c(0, ceiling(n_traj / 2), n_traj),
  c("white", "#FDB863", "#E66101")
)
status_col_anno <- columnAnnotation(
  Status = c("increased", "depleted", "extra", "removed"),
  col = list(Status = c(increased = "#1A9850", depleted = "#D73027",
                        extra     = "#7B2D8B", removed  = "#636363")),
  show_legend = TRUE,
  annotation_legend_param = list(
    Status = list(title = "Status", labels_gp = gpar(fontsize = 9))
  )
)
common_taxa <- intersect(rownames(wHat_wide), rownames(status_matrix))
sm_aligned  <- status_matrix[common_taxa, , drop = FALSE]

htC <- Heatmap(
  sm_aligned,
  name               = "n trajectories",
  col                = col_fun_counts,
  cluster_rows       = TRUE,
  cluster_columns    = FALSE,
  row_names_gp       = gpar(fontsize = 7),
  column_names_gp    = gpar(fontsize = 9, fontface = "bold"),
  column_title       = "C — How many trajectories selected each bacterium (counts)",
  column_title_gp    = gpar(fontsize = 11, fontface = "bold"),
  top_annotation     = status_col_anno,
  left_annotation    = rowAnnotation(
    Subgroup = subgroup_vec[common_taxa],
    col      = list(Subgroup = subgroup_colours)
  ),
  heatmap_legend_param = list(title_gp  = gpar(fontsize = 9, fontface = "bold"),
                              labels_gp = gpar(fontsize = 8)),
  layer_fun = function(j, i, x, y, width, height, fill) {
    v    <- pindex(sm_aligned, i, j)
    show <- v > 0
    if (any(show)) {
      grid.text(
        label = as.character(v[show]),
        x = x[show], y = y[show],
        gp = gpar(fontsize = 7, fontface = "bold",
                  col = ifelse(v[show] >= n_traj * 0.5, "white", "grey20"))
      )
    }
  }
)
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")
```

![](cl-classify-compositional-shifts-heatmapsv1_files/figure-commonmark/chunck3-4.png)

``` r
#dev.off()
message("✓  PDF saved: trajectory_heatmaps.pdf")

# FIX 3 cont.: final absolute load() replaced
#load(file.path(DATA_DIR, "wirbel_meta.rdata"))
#tail(wirbel_meta)
```

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

# Chunk 3 — Appendix

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>
