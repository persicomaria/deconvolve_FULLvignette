# deconvolve_FULLvignette
deconvolve: single and multiple source target macro scenarios are described

This is a line from RStudio

We selected samples from 22 CRC and 32 healthy individuals from the Wirbel et al, 2019 study (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7984229/#S10). The description of sample selection is described in the respective study Methods section as follows: "DE study recruitment and sequencing: ... The fecal metagenomes from additional 22 CRC patients recruited for the same ColoCare study (DKFZ, Heidelberg, [61, 62]) were sequenced later as part of this work. All fecal samples were collected after colonoscopy. Sixty gender- and age-matched participants of the PRÄVENT study run by the same clinical investigators were included as healthy controls; as these were not subjected to colonoscopy, the presence of undiagnosed colorectal carcinomas cannot be completely ruled out but is expected to be unlikely due to low prevalence of preclinical CRC in the general population".
From the 60 controls, we selected only 32 healthy subjects that were not overweight, obese or underweight.

We used the already published species resolution data on microbial composition of the samples, as published in the Gupta et al. 2020 (). Since from the biological point of view, strain-level resolution is of utmost importance in terms of differences in the biological functions with respect to the disease, we used the AGORA catalogue to assign strains to the species in the dataset. The algorithm of assignment is as follows:

1. In case of one-to-one correspondece of species from our dataset to AGORA strain, that strain is selected
2. In case of one-to-many correspondence of a species from our dataset to AGORA strains, a randomly selected strain is chosen
3. In case of no strain available in the AGORA catalogue for our species, a manual selection was performed by a microbiologist to select the most common gut strain
  
This resolved in the following table of strains:

TABLE OF STRAIN TO SPECIES

OUR SPECIES NAME       |            STRAIN NAME       |  TAXON ID |  ORIGIN OF SELECTION |  ADDITIONAL INFO |

Bacteroides fragilis   | Bacterioides fragilis STM183 |    52010  |         AGORA        |  one-to-one      |

Bacteroides uniformis  | Bacterioides uniformis STG52 |    12568  |         AGORA        |  one-to-one      |

Lactobacillus reuterii | Lactobacillus reuterii AG526 |    54863  |         MANUAL       |                  |



