# MetaHD: A multivariate meta-analysis model for high-dimensional data <img src="man/figures/logo.png" align="right" height="140" alt=""/>

<!-- badges: start -->
[![CRAN status](https://badges.cranchecks.info/worst/MetaHD.svg)](https://CRAN.R-project.org/package=MetaHD)
[![CRAN release dates](http://www.r-pkg.org/badges/version-ago/MetaHD)](https://CRAN.R-project.org/package=MetaHD)
[![CRAN Downloads/month](https://cranlogs.r-pkg.org/badges/last-month/MetaHD)](https://cran.r-project.org/package=MetaHD)
[![CRAN Total downloads](https://cranlogs.r-pkg.org/badges/grand-total/MetaHD)](https://cran.r-project.org/package=MetaHD)
<!-- badges: end -->


Performs multivariate meta-analysis for high-dimensional data to integrate and collectively analyse individual-level data from multiple studies, as well as to combine summary estimates. This approach accounts for correlation between outcomes, incorporates within- and between-study variability, handles missing values, and uses shrinkage estimation to accommodate high dimensionality.

The `MetaHD` R package provides access to our multivariate meta-analysis approach, along with a comprehensive suite of existing meta-analysis methods, including fixed-effects and random-effects models, Fisher's method, Stouffer's method, the weighted Z method, Lancaster's method, the weighted Fisher's method, and vote-counting approach. Visualisation tools are provided for interpreting and comparing results across methods, including Venn diagrams, UpSet plots, and ROC curves, heatmaps of pooled effect sizes and correlations among outcomes.

# Installation
The latest version of MetaHD on CRAN can be installed directly within R as follows:
```{r eval=FALSE}
install.packages("MetaHD")
```
Alternatively, the development version can be downloaded using GitHub. To install this version, the user needs to make sure that Rtools has been installed and integrated prior.
```{r eval=FALSE}
# install.packages("devtools")
library(devtools)
devtools::install_github("metaanalysisR/MetaHD")
```
# Tutorial
[Using MetaHD: A multivariate meta-analysis model for high-dimensional data](https://alyshadelivera.github.io/MetaHD_vignette/)

# To cite
- Liyanage, J.C., Prendergast, L. & De Livera, A.M. Evidence synthesis of high-dimensional data. *Sci Rep* (2026). [freely available [here](https://doi.org/10.1038/s41598-026-84538-4)] 
- Liyanage Jayamini C, Prendergast Luke, Staudte Robert, De Livera Alysha M. MetaHD: a multivariate meta-analysis model for metabolomics data. *Bioinformatics*. 2024;40(7) [freely available [here](https://doi.org/10.1093/bioinformatics/btae470)]
