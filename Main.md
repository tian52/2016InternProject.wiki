# Development of hierarchical models for proteomics data analysis
A summer project for Yuan Tian @ PNNL with Vlad Petyuk. May - August, 2016.
Briefly, the objective is to develop hierarchical models that integrate the proteomics 
data from the bottom (spectra or peptides) to the top level (proteins, proteoforms or pathways).
Additionally the fully integrated model would allow for effective leveraging the 
information across the measured analytes and shrink the estimates of the within-group variance
and effect sizes. Comprehensive fully integrated models would allow for the most 
accurate statistical analysis of complex proteomics data. The flow of summer project will 
start with the simplest case and ramp up complexity.

## Models
* [model 1](/tian52/2016InternProject/wiki/Hierarchical-model-established-for-multiple-proteins-devided-into-two-groups)
* One protein, two groups. Find the posterior distribution of the difference in means.
* Multiple proteins, two groups. Find the posterior distribution of the difference in means for each protein. ([Hierarchical model illustration](https://docs.google.com/drawings/d/1moqjlPx2rnVWTTcOwutsXpWIKLFSIgBt1cvU-2EAqmo/edit?usp=sharing))
* Same as above but with shrinkage of the variance estimates.
* Same as above and now with additional shrinkage on the effect size (difference in means).

## Resources
* <http://doingbayesiandataanalysis.blogspot.com/>
* [list of exemplary github wikis](https://github.com/showcases/projects-with-great-wikis)
