# microbiomeDeconvolution: reference-guided reconstruction of microbial communities towards a target metabolic potential
Maria Persico, Daniela De Canditiis, Kateřina Šumberová, Eva Budinská<br>
Masarykova univerzita, Faculty of Science, RECETOX<br>
IAC CNR Istituto per le Applicazioni del Calcolo 2<br>
2026-09-06
> Community metabolic potential is an emergent yet decomposable property. microbiomeDeconvolution enables reference-guided inverse design of personalized microbiomes.

<p align="center">
  <!-- Main paper figure goes here -->
  <img src="schematic/newoverview.png" width="950"/>
</p>


### Navigation

Start with the project overview, then explore the core method or jump to the colorectal cancer (CRC) application.

| Workflow | Report | What you’ll find |
| --- | --- | --- |
| **Project overview by schematics** | [`schematics.md`](docs/schematics.md) | Introduction to reference-guided reconstruction and the analysis workflow using schematics and mermaid diagrams. |
| **Core method** | [`preamble-main-core-functions-simulated_smat_wvec_v4.md`](docs/Preamble/preamble-main-core-functions-simulated_smat_wvec_v4.md) | Walkthrough of the core deconvolution functions using simulated and real data inputs. |
| **CRC application** | [`ResultsCRC/`](docs/ResultsCRC/) | Analyses of the Wirbel colorectal cancer microbiome cohort. |
| ↳ Reference selection | [`01_reference_selection_reconstruction_v3.md`](docs/ResultsCRC/ReferenceSelectionAndVariabilityInReconstructionPerformance/01_reference_selection_reconstruction_v3.md) | How the choice of reference affects reconstruction performance. |
| ↳ Individual reconstruction | [`KEGG_module_activity_individual_reconstruction.md`](docs/ResultsCRC/Dissecting%20reference-guided%20reconstruction%20at%20the%20individual%20level/KEGG%20module%20activity%20provides%20a%20functional%20interpretation%20of%20individual%20reconstruction/KEGG_module_activity_individual_reconstruction.md) | Functional interpretation of an individual reconstruction using KEGG modules. |
| **Cohort-level post deconvolution analysis** | | Code for analysing cohort level transitions and identifying patterns in trajectories. |
| ↳ Cohort-level patterns | [`Cohort_level_patterns_of_KEGG_module_activity.md`](docs/ResultsCRC/Cohort-level%20patterns%20of%20KEGG%20module%20activity/Cohort_level_patterns_of_KEGG_module_activity.md) | KEGG module activity across reconstructed trajectories. |
| **Individuals stratification** | | Code for assembling the input for multi panel figure and tables related to Latent-factors based analysis. |
| ↳ Trajectory routes and convergence | [`02_factors_routes_equifinalityV8.md`](docs/ResultsCRC/Latent-factors-capture-coordinated-microbial%E2%80%93metabolic-trajectory-patterns/02_factors_routes_equifinalityV8.md) · [`02_factors_routes_DIABLO_equifinality.md`](docs/ResultsCRC/Latent-factors-capture-coordinated-microbial%E2%80%93metabolic-trajectory-patterns/02_factors_routes_DIABLO_equifinality.md) | Factor-based and DIABLO analyses of whether different routes converge on similar outcomes. Tables supporting the equifinality concept. |
| ↳ Cohort-level individuals stratification | [`03_draw_multipanelFig20.md`](docs/ResultsCRC/Latent-factors-capture-coordinated-microbial%E2%80%93metabolic-trajectory-patterns/03_draw_multipanelFig20.md) | Code for assembling the trajectory and convergence figures. |
| **Appendix: framework stressing** | | Code for observing the method's behaviour at boundaries of method's assumptions and extreme input presentation. |
| ↳ Simulation materials | [`ResultsSimulation/`](docs/ResultsSimulation/) | Folder for simulation materials. |
| **Appendix: Latent factors based model selection** | [`01_mofa_model_22Oct2026.md`](docs/ResultsCRC/Latent-factors-capture-coordinated-microbial%E2%80%93metabolic-trajectory-patterns/01_mofa_model_22Oct2026.md) | Selecting a Latent factors based model that capture coordinated microbial and metabolic patterns. |
| **Utilities** | | Code for assembling annotation_vectors. |
| ↳ Annotation setup | [`00_prepare_annotation_vectors.md`](docs/Preamble/00_prepare_annotation_vectors.md) | How to prepare the annotation vectors used in the analyses. |

---

# Citation

If you use this repository, please cite
Maria Persico, Eva Budinska, Katerina Sumberova
<https://zenodo.org/records/22546032>
- ONCOBIOME project
- (paper reference)

---

# License
MIT
